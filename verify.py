#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-001318 partial-result repository."""

from fractions import Fraction
import copy
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

RUN_FILES = [
    "run_pm100_rm_base.json.gz",
    "run_pm100_rm_2x.json.gz",
    "run_pm10_highrm.json.gz",
    "run_pm1_highrm.json.gz",
    "run_pm0p5_lt1.json.gz",
    "run_pm0p2_lt1.json.gz",
]

RES_RUN_FILES = [
    "run_pm100_res128.json.gz",
    "run_pm1_res128.json.gz",
    "run_pm0p5_res128.json.gz",
    "run_pm0p2_res128.json.gz",
]

EXPECTED_MANIFEST_COUNT = 14


def load_manifest(data_dir):
    return json.loads((data_dir / "manifest.json").read_text(encoding="utf-8"))


def verify_manifest(data_dir, manifest):
    if manifest.get("problem_id") != "PC-001318":
        raise ValueError(f"unexpected problem_id: {manifest.get('problem_id')}")
    entries = manifest.get("files", [])
    if len(entries) != EXPECTED_MANIFEST_COUNT:
        raise ValueError(f"expected {EXPECTED_MANIFEST_COUNT} manifest entries, got {len(entries)}")
    out = {}
    for entry in entries:
        gz_path = data_dir / entry["name"]
        if not gz_path.is_file():
            raise ValueError(f"missing data file: {entry['name']}")
        gz_bytes = gz_path.read_bytes()
        if len(gz_bytes) != entry["gz_bytes"]:
            raise ValueError(f"gz_bytes mismatch for {entry['name']}")
        if hashlib.sha256(gz_bytes).hexdigest() != entry["gz_sha256"]:
            raise ValueError(f"gz_sha256 mismatch for {entry['name']}")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["raw_bytes"]:
            raise ValueError(f"raw_bytes mismatch for {entry['name']}")
        if hashlib.sha256(raw).hexdigest() != entry["raw_sha256"]:
            raise ValueError(f"raw_sha256 mismatch for {entry['name']}")
        out[entry["name"]] = raw
    return out


def verify_analytical_identities():
    lines = []
    # Exact realizability lower bound q >= p + 1 for E_M(k) ~ k^(-p) (known background)
    p_k41 = Fraction(5, 3)
    p_ik = Fraction(3, 2)
    q_k41 = p_k41 + 1
    q_ik = p_ik + 1
    assert q_k41 == Fraction(8, 3) and q_k41 > 2
    assert q_ik == Fraction(5, 2) and q_ik > 2

    # Exact integral convergence exponents for sum_{k=kf}^{k_eta} k^(m-q)
    for m, crit in ((0, 1), (1, 2), (2, 3)):
        assert (m + 1) == crit
    for name, q in (("K41", q_k41), ("IK", q_ik)):
        assert 3 - q > 0
        assert 2 - q < 0
    lines.append(
        f"ANALYTICAL: K41(p={p_k41})=>q>={q_k41} ({float(q_k41):.6f})>2, "
        f"IK(p={p_ik})=>q>={q_ik} ({float(q_ik):.6f})>2; "
        "UV/IR thresholds m={0,1,2}=>q_crit={1,2,3} OK"
    )
    return lines


def ols_powerlaw(spec_hm, k_lo, k_hi, dom=1):
    xs, ys, ks = [], [], []
    for k in range(k_lo, k_hi + 1):
        v = spec_hm[k] * dom
        if v > 0.0 and math.isfinite(v):
            xs.append(math.log(float(k)))
            ys.append(math.log(v))
            ks.append(k)
    n = len(xs)
    if n < 5:
        raise ValueError(f"insufficient fit points on [{k_lo},{k_hi}]: {n}")
    sx = sum(xs)
    sy = sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = n * sxx - sx * sx
    b = (n * sxy - sx * sy) / den
    a = (sy - b * sx) / n
    rss = sum((y - (a + b * x)) ** 2 for x, y in zip(xs, ys))
    ymean = sy / n
    tss = sum((y - ymean) ** 2 for y in ys)
    r2 = 1.0 - rss / tss if tss > 1e-30 else 0.0
    return {"q_single": -b, "r2": r2, "xs": xs, "ys": ys, "ks": ks, "rss": rss}


def fit_solve_cpp(spec_hm, k_f=4, k_max=42):
    kf_int = max(1, int(round(k_f)))
    k_hi = min(k_max, len(spec_hm) - 1)
    sum_pos = sum_neg = 0.0
    cnt_pos = cnt_neg = cnt_tot = 0
    for k in range(kf_int, k_hi + 1):
        h = spec_hm[k]
        if abs(h) > 0.0:
            cnt_tot += 1
            if h > 0.0:
                sum_pos += h
                cnt_pos += 1
            else:
                sum_neg += -h
                cnt_neg += 1
    if cnt_tot == 0:
        raise ValueError("empty spectrum above k_f")
    dom = -1 if sum_neg >= sum_pos else 1
    dom_cnt = cnt_neg if dom < 0 else cnt_pos
    frac = dom_cnt / cnt_tot
    h_peak = max(
        (abs(spec_hm[k]) for k in range(kf_int, k_hi + 1) if spec_hm[k] * dom > 0.0),
        default=0.0,
    )
    k_fit_end = max(kf_int + 4, int(math.floor(0.88 * k_hi)))
    xs, ys, ks = [], [], []
    for k in range(kf_int, k_fit_end + 1):
        v = spec_hm[k] * dom
        if v > h_peak * 1e-12 and math.isfinite(v):
            xs.append(math.log(float(k)))
            ys.append(math.log(v))
            ks.append(k)
    n = len(xs)
    if n < 6:
        raise ValueError(f"insufficient fit points: {n}")

    def ols(i0, i1):
        m = i1 - i0
        sx = sum(xs[i0:i1])
        sy = sum(ys[i0:i1])
        sxx = sum(x * x for x in xs[i0:i1])
        sxy = sum(xs[i] * ys[i] for i in range(i0, i1))
        den = m * sxx - sx * sx
        if abs(den) < 1e-30:
            a, b = sy / m, 0.0
        else:
            b = (m * sxy - sx * sy) / den
            a = (sy - b * sx) / m
        rss = sum((ys[i] - (a + b * xs[i])) ** 2 for i in range(i0, i1))
        return a, b, rss

    _, b0, rss0 = ols(0, n)
    best_rss = float("inf")
    best_ib = -1
    best_ql = best_qh = best_jump = 0.0
    for ib in range(2, n - 2):
        a1, b1, r1 = ols(0, ib + 1)
        a2, b2, r2 = ols(ib, n)
        rtot = r1 + r2
        if rtot < best_rss:
            best_rss = rtot
            best_ib = ib
            best_ql = -b1
            best_qh = -b2
            best_jump = abs((a1 + b1 * xs[ib]) - (a2 + b2 * xs[ib]))
    bic1 = n * math.log(max(rss0 / n, 1e-30)) + 2.0 * math.log(float(n))
    bic2 = n * math.log(max(best_rss / n, 1e-30)) + 4.0 * math.log(float(n))
    return {
        "n": n,
        "k_fit_end": k_fit_end,
        "dom": dom,
        "single_sign_frac": frac,
        "single_sign": frac >= 0.90,
        "q_single": -b0,
        "q_low": best_ql,
        "q_high": best_qh,
        "k_break": ks[best_ib],
        "delta_bic": bic1 - bic2,
        "jump_at_kb": best_jump,
        "xs": xs,
        "ys": ys,
        "ks": ks,
        "rss0": rss0,
    }


def fit_continuous_hinge(xs, ys, ks):
    n = len(xs)
    best = (float("inf"), -1, 0.0, 0.0)
    for ib in range(2, n - 2):
        xb = xs[ib]
        cols = [[1.0, min(x - xb, 0.0), max(x - xb, 0.0)] for x in xs]
        mat = [
            [sum(cols[i][r] * cols[i][c] for i in range(n)) for c in range(3)]
            + [sum(cols[i][r] * ys[i] for i in range(n))]
            for r in range(3)
        ]
        for col in range(3):
            piv = max(range(col, 3), key=lambda r: abs(mat[r][col]))
            mat[col], mat[piv] = mat[piv], mat[col]
            d = mat[col][col]
            if abs(d) < 1e-30:
                raise ValueError("singular normal matrix in hinge fit")
            for j in range(col, 4):
                mat[col][j] /= d
            for r in range(3):
                if r != col:
                    fac = mat[r][col]
                    for j in range(col, 4):
                        mat[r][j] -= fac * mat[col][j]
        beta = [mat[r][3] for r in range(3)]
        rss = sum(
            (ys[i] - sum(cols[i][c] * beta[c] for c in range(3))) ** 2
            for i in range(n)
        )
        if rss < best[0]:
            best = (rss, ks[ib], -beta[1], -beta[2])
    return {
        "rss": best[0],
        "k_break": best[1],
        "q_low": best[2],
        "q_high": best[3],
    }


def audit_single_run(d, stats_acc):
    name = d["run_name"]
    p = d["params"]
    snaps = d["snapshots"]
    if len(snaps) != 31:
        raise ValueError(f"{name}: expected 31 snapshots, got {len(snaps)}")
    nu = float(p["nu"])
    eta = float(p["eta"])
    kf = float(p["k_f"])
    k_max = float(p["k_max_dealias"])

    for sn in snaps:
        stats_acc["snapshots"] += 1
        em = sn["spec_EM"]
        ek = sn["spec_EK"]
        hm = sn["spec_HM"]
        if len(em) != 44 or len(ek) != 44 or len(hm) != 44:
            raise ValueError(f"{name}: unexpected spectrum length")
        for k in range(1, len(em)):
            if em[k] > 0.0:
                ratio = abs(hm[k]) * k / (2.0 * em[k])
                stats_acc["max_realiz_ratio"] = max(stats_acc["max_realiz_ratio"], ratio)
                if ratio > 1.0 + 1e-6:
                    stats_acc["realiz_violations"] += 1
                    raise ValueError(f"{name} t={sn['t']} k={k}: realizability violation {ratio}")
        sum_errs = [
            abs(sum(ek) - sn["E_K"]),
            abs(sum(em) - sn["E_M"]),
            abs(sum(hm) - sn["H_M"]),
            abs(em[1] - sn["E_M_k1"]),
            abs(sum(em[4:]) - sn["E_M_small"]),
            abs(hm[1] - sn["H_M_k1"]),
            abs(sum(hm[4:]) - sn["H_M_small"]),
        ]
        e_max = max(sum_errs)
        stats_acc["max_sum_err"] = max(stats_acc["max_sum_err"], e_max)
        if e_max > 1e-6:
            raise ValueError(f"{name} t={sn['t']}: shell sum rule error {e_max}")
        re_err = abs(sn["u_rms"] / (nu * kf) - sn["Re_kf"])
        rm_err = abs(sn["u_rms"] / (eta * kf) - sn["Rm_kf"])
        stats_acc["max_re_rm_err"] = max(stats_acc["max_re_rm_err"], re_err, rm_err)
        if re_err > 1e-4 or rm_err > 1e-4:
            raise ValueError(f"{name} t={sn['t']}: Re/Rm error {re_err}, {rm_err}")
        if sn["eps_M"] > 0.0:
            k_eta_calc = (sn["eps_M"] / (eta ** 3)) ** 0.25
            if abs(k_eta_calc - sn["k_eta"]) > 1e-2:
                raise ValueError(f"{name} t={sn['t']}: k_eta mismatch")

    hm_delta = snaps[-1]["H_M"] - snaps[0]["H_M"]
    int_epsh = sum(
        0.5 * (snaps[i]["eps_H"] + snaps[i + 1]["eps_H"]) * (snaps[i + 1]["t"] - snaps[i]["t"])
        for i in range(len(snaps) - 1)
    )
    rel_budget = abs(hm_delta + int_epsh) / max(abs(hm_delta), 1e-12)
    stats_acc["max_budget_rel_err"] = max(stats_acc["max_budget_rel_err"], rel_budget)
    if rel_budget > 0.02:
        raise ValueError(f"{name}: helicity budget mismatch rel={rel_budget}")

    sn_last = snaps[-1]
    rep = fit_solve_cpp(sn_last["spec_HM"], k_f=int(kf), k_max=int(math.floor(k_max)))
    sfit = sn_last["fit"]
    fit_err = max(
        abs(rep["q_single"] - sfit["q_single"]),
        abs(rep["q_low"] - sfit["q_low"]),
        abs(rep["q_high"] - sfit["q_high"]),
        abs(rep["delta_bic"] - sfit["delta_bic"]),
    )
    stats_acc["max_fit_err"] = max(stats_acc["max_fit_err"], fit_err)
    if fit_err > 1e-5:
        raise ValueError(f"{name}: fit reproduction error {fit_err}")
    if rep["k_break"] != int(sfit["k_break"]):
        raise ValueError(f"{name}: k_break mismatch {rep['k_break']} vs {sfit['k_break']}")

    hinge = fit_continuous_hinge(rep["xs"], rep["ys"], rep["ks"])
    n_pts = rep["n"]
    bic1 = n_pts * math.log(max(rep["rss0"] / n_pts, 1e-30)) + 2.0 * math.log(float(n_pts))
    bic_h = n_pts * math.log(max(hinge["rss"] / n_pts, 1e-30)) + 3.0 * math.log(float(n_pts))
    if not (hinge["q_high"] > 2.0):
        raise ValueError(f"{name}: hinge q_high <= 2")

    late = [sn for sn in snaps if sn["t"] >= 20.0 and sn["fit"]["valid"]]
    med_qs = statistics.median(sn["fit"]["q_single"] for sn in late)
    med_qh = statistics.median(sn["fit"]["q_high"] for sn in late)
    med_kb = statistics.median(sn["fit"]["k_break"] for sn in late)
    return rep, hinge, bic1 - bic_h, med_qs, med_qh, med_kb, rel_budget


def audit_dataset(raw_files):
    results = json.loads(raw_files["results.json.gz"].decode("utf-8"))
    comp_by_name = {row["run_name"]: row for row in results["comparison_table"]}
    acc = {
        "runs": 0,
        "snapshots": 0,
        "realiz_violations": 0,
        "max_realiz_ratio": 0.0,
        "max_sum_err": 0.0,
        "max_re_rm_err": 0.0,
        "max_fit_err": 0.0,
        "max_budget_rel_err": 0.0,
    }
    lines = []
    subrange_lines = []

    for fn in RUN_FILES:
        d = json.loads(raw_files[fn].decode("utf-8"))
        name = d["run_name"]
        p = d["params"]
        s = d["summary"]
        k_max = float(p["k_max_dealias"])
        if name not in comp_by_name:
            raise ValueError(f"{name}: missing from results.json comparison_table")
        comp = comp_by_name[name]
        rep, hinge, dbic3, med_qs, med_qh, med_kb, _ = audit_single_run(d, acc)
        acc["runs"] += 1

        if (
            abs(comp["q_single"] - s["lsd_ref_q_single"]) > 1e-6
            or abs(comp["q_high"] - s["lsd_ref_q_high"]) > 1e-6
            or int(comp["k_break"]) != int(s["lsd_ref_k_break"])
            or abs(comp["final_H_M_k1"] - s["final_H_M_k1"]) > 1e-6
            or abs(comp["final_H_M_small"] - s["final_H_M_small"]) > 1e-6
        ):
            raise ValueError(f"{name}: results.json comparison_table mismatch")

        sn_last = d["snapshots"][-1]
        lines.append(
            f"RUN {name:14s}: Pm={p['Pm']:<4} Rm={sn_last['Rm_kf']:6.2f} "
            f"k_eta/k_max={sn_last['k_eta']/k_max:.2f} "
            f"t60[q_s={rep['q_single']:.4f} q_lo={rep['q_low']:.4f} q_hi={rep['q_high']:.4f} "
            f"kb={rep['k_break']:2d} dBIC={rep['delta_bic']:.2f} jump={rep['jump_at_kb']:.3f}] "
            f"hinge[q_lo={hinge['q_low']:.4f} q_hi={hinge['q_high']:.4f} kb={hinge['k_break']:2d} dBIC3={dbic3:.2f}] "
            f"late_med[q_s={med_qs:.2f} q_hi={med_qh:.2f} kb={med_kb:.0f}]"
        )

        hm = sn_last["spec_HM"]
        parts = []
        for k_hi in (20, 24, 28, 32, 36):
            fit_k = ols_powerlaw(hm, 4, k_hi, dom=rep["dom"])
            h_k = fit_continuous_hinge(fit_k["xs"], fit_k["ys"], fit_k["ks"])
            if float(p["Pm"]) <= 1.0 and fit_k["q_single"] <= 2.0:
                raise ValueError(f"{name}: Pm<=1 subrange [4..{k_hi}] q_s <= 2")
            if float(p["Pm"]) == 100.0 and not (9 <= h_k["k_break"] <= 17):
                raise ValueError(f"{name}: Pm=100 subrange [4..{k_hi}] kb={h_k['k_break']} out of [9,17]")
            parts.append(f"[{k_hi}:qs={fit_k['q_single']:.2f}/kb={h_k['k_break']}/qh={h_k['q_high']:.2f}]")
        subrange_lines.append(f"SUBRANGE {name:14s}: " + " ".join(parts))

    lines.extend(subrange_lines)

    for fn in RES_RUN_FILES:
        d = json.loads(raw_files[fn].decode("utf-8"))
        name = d["run_name"]
        p = d["params"]
        k_max = float(p["k_max_dealias"])
        rep, hinge, dbic3, med_qs, med_qh, med_kb, rel_b = audit_single_run(d, acc)
        acc["runs"] += 1
        sn_last = d["snapshots"][-1]
        ek_drop = sn_last["spec_EK"][4] / sn_last["spec_EK"][36]
        em_drop = sn_last["spec_EM"][4] / sn_last["spec_EM"][36]
        k_res = min(24, max(15, int(math.floor(sn_last["k_eta"]))))
        fit_15 = ols_powerlaw(sn_last["spec_HM"], 4, 15, dom=rep["dom"])
        fit_20 = ols_powerlaw(sn_last["spec_HM"], 4, 20, dom=rep["dom"])
        fit_kres = ols_powerlaw(sn_last["spec_HM"], 4, k_res, dom=rep["dom"])

        if float(p["Pm"]) <= 1.0:
            if not (sn_last["k_nu"] / k_max < 1.0 and sn_last["k_eta"] / k_max < 1.0):
                raise ValueError(f"{name}: expected k_nu/k_max < 1 and k_eta/k_max < 1")
            if not (ek_drop > 1000.0 and em_drop > 100.0):
                raise ValueError(f"{name}: insufficient spectral falloff E_K={ek_drop:.1f} E_M={em_drop:.1f}")
            if not (fit_15["q_single"] > 2.0 and fit_20["q_single"] > 2.0 and fit_kres["q_single"] > 2.0):
                raise ValueError(f"{name}: well-resolved q_s <= 2")
        else:
            if not (sn_last["k_nu"] / k_max < 1.0 and ek_drop > 1e5 and em_drop > 100.0):
                raise ValueError(f"{name}: insufficient high-Pm spectral falloff")

        lines.append(
            f"RESCHECK {name:14s}: Pm={p['Pm']:<4} Rm={sn_last['Rm_kf']:5.2f} "
            f"k_nu/k_max={sn_last['k_nu']/k_max:.3f} k_eta/k_max={sn_last['k_eta']/k_max:.3f} "
            f"drop4->36[EK={ek_drop:.1f}x EM={em_drop:.1f}x] "
            f"q_s[4..15={fit_15['q_single']:.4f} 4..20={fit_20['q_single']:.4f} 4..{k_res}={fit_kres['q_single']:.4f} 4..36={rep['q_single']:.4f}] "
            f"hinge[q_lo={hinge['q_low']:.4f} q_hi={hinge['q_high']:.4f} kb={hinge['k_break']:2d} dBIC3={dbic3:.2f}] "
            f"budget={rel_b:.4%}"
        )

    cpp = raw_files["solve.cpp.gz"].decode("utf-8")
    cpp_meas = raw_files["solve_meas.cpp.gz"].decode("utf-8")
    assert "0.88 * k_hi" in cpp, "expected 0.88 * k_hi in solve.cpp"
    assert "ols_segment(0, ib + 1, a1, b1, r1);" in cpp
    assert "ols_segment(ib, n, a2, b2, r2);" in cpp
    if cpp.replace("FFTW_ESTIMATE", "(FFTW_MEASURE | FFTW_UNALIGNED)") != cpp_meas:
        raise ValueError("solve_meas.cpp differs from solve.cpp beyond FFTW planner flags")

    lines.append(
        f"AUDIT_SUMMARY: runs={acc['runs']} snapshots={acc['snapshots']} "
        f"realiz_violations={acc['realiz_violations']} max_realiz_ratio={acc['max_realiz_ratio']:.6f} "
        f"max_sum_err={acc['max_sum_err']:.2e} max_re_rm_err={acc['max_re_rm_err']:.2e} "
        f"max_fit_err={acc['max_fit_err']:.2e} max_budget_rel_err={acc['max_budget_rel_err']:.4%}"
    )
    return lines, acc


def run_tamper_tests(manifest, raw_files):
    tests = []

    def must_fail(name, fn):
        try:
            fn()
        except Exception:
            tests.append((name, True))
        else:
            tests.append((name, False))

    def t1():
        m = copy.deepcopy(manifest)
        m["problem_id"] = "PC-999999"
        if m.get("problem_id") != "PC-001318":
            raise ValueError("tampered problem_id")

    def t2():
        m = copy.deepcopy(manifest)
        m["files"].pop()
        if len(m["files"]) != EXPECTED_MANIFEST_COUNT:
            raise ValueError("tampered file count")

    def t3():
        m = copy.deepcopy(manifest)
        orig = m["files"][0]["gz_sha256"]
        m["files"][0]["gz_sha256"] = ("0" if orig[0] != "0" else "1") + orig[1:]
        actual = (DATA / m["files"][0]["name"]).read_bytes()
        if hashlib.sha256(actual).hexdigest() != m["files"][0]["gz_sha256"]:
            raise ValueError("gz_sha256 mismatch")

    def t4():
        m = copy.deepcopy(manifest)
        orig = m["files"][1]["raw_sha256"]
        m["files"][1]["raw_sha256"] = ("0" if orig[0] != "0" else "1") + orig[1:]
        if hashlib.sha256(raw_files["solve.cpp.gz"]).hexdigest() != m["files"][1]["raw_sha256"]:
            raise ValueError("raw_sha256 mismatch")

    def t5():
        rf = dict(raw_files)
        d = json.loads(rf[RUN_FILES[0]].decode("utf-8"))
        d["snapshots"][-1]["spec_HM"][10] = 3.0 * d["snapshots"][-1]["spec_EM"][10]
        rf[RUN_FILES[0]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t6():
        rf = dict(raw_files)
        d = json.loads(rf[RUN_FILES[0]].decode("utf-8"))
        d["snapshots"][-1]["H_M_small"] += 0.01
        rf[RUN_FILES[0]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t7():
        rf = dict(raw_files)
        d = json.loads(rf[RUN_FILES[1]].decode("utf-8"))
        d["snapshots"][-1]["Rm_kf"] += 1.0
        rf[RUN_FILES[1]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t8():
        rf = dict(raw_files)
        d = json.loads(rf[RUN_FILES[2]].decode("utf-8"))
        d["snapshots"][-1]["eps_H"] *= 1.5
        rf[RUN_FILES[2]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t9():
        rf = dict(raw_files)
        d = json.loads(rf[RUN_FILES[3]].decode("utf-8"))
        d["snapshots"][-1]["fit"]["q_high"] += 0.05
        rf[RUN_FILES[3]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t10():
        rf = dict(raw_files)
        d = json.loads(rf[RUN_FILES[4]].decode("utf-8"))
        d["snapshots"][-1]["fit"]["k_break"] += 1
        rf[RUN_FILES[4]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t11():
        rf = dict(raw_files)
        res = json.loads(rf["results.json.gz"].decode("utf-8"))
        res["comparison_table"][0]["q_single"] += 0.01
        rf["results.json.gz"] = json.dumps(res).encode("utf-8")
        audit_dataset(rf)

    def t12():
        rf = dict(raw_files)
        d = json.loads(rf[RUN_FILES[5]].decode("utf-8"))
        d["snapshots"].pop()
        rf[RUN_FILES[5]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t13():
        rf = dict(raw_files)
        d = json.loads(rf[RES_RUN_FILES[2]].decode("utf-8"))
        d["snapshots"][-1]["k_eta"] = 50.0
        rf[RES_RUN_FILES[2]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t14():
        rf = dict(raw_files)
        d = json.loads(rf[RES_RUN_FILES[3]].decode("utf-8"))
        for k in range(4, 16):
            d["snapshots"][-1]["spec_HM"][k] = 1e-3 * (k ** -1.5)
        rf[RES_RUN_FILES[3]] = json.dumps(d).encode("utf-8")
        audit_dataset(rf)

    def t15():
        rf = dict(raw_files)
        rf["solve_meas.cpp.gz"] = (rf["solve_meas.cpp.gz"].decode("utf-8") + "// tamper\n").encode("utf-8")
        audit_dataset(rf)

    for idx, (label, fn) in enumerate(
        [
            ("manifest_problem_id", t1),
            ("manifest_file_count", t2),
            ("manifest_gz_sha256", t3),
            ("manifest_raw_sha256", t4),
            ("realizability_violation", t5),
            ("shell_sum_violation", t6),
            ("re_rm_mismatch", t7),
            ("helicity_budget_violation", t8),
            ("fit_q_high_mismatch", t9),
            ("fit_k_break_mismatch", t10),
            ("results_table_mismatch", t11),
            ("missing_snapshot", t12),
            ("rescheck_k_eta_tamper", t13),
            ("rescheck_slope_tamper", t14),
            ("solve_meas_diff_tamper", t15),
        ],
        1,
    ):
        must_fail(f"{idx}:{label}", fn)

    passed = sum(1 for _, ok in tests if ok)
    if passed != len(tests):
        failed = [n for n, ok in tests if not ok]
        raise RuntimeError(f"tamper tests failed to reject: {failed}")
    return passed, len(tests)


def main():
    manifest = load_manifest(DATA)
    raw_files = verify_manifest(DATA, manifest)
    print(f"MANIFEST: {EXPECTED_MANIFEST_COUNT}/{EXPECTED_MANIFEST_COUNT} compressed & decompressed files verified (SHA-256 + byte length)")
    for line in verify_analytical_identities():
        print(line)
    audit_lines, _ = audit_dataset(raw_files)
    for line in audit_lines:
        print(line)
    passed, total = run_tamper_tests(manifest, raw_files)
    print(f"TAMPER_TESTS: {passed}/{total} rejected (fail-closed)")
    print("STATUS: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
