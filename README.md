# PC-001318: Realizability Bounds, Helicity Budget, and Audited $128^3$ MHD DNS Spectra of Small-Scale Magnetic Helicity

Partial, machine-verified contribution to Physics Commons problem **`PC-001318`** (*Slope of the small-scale magnetic helicity spectrum during closed-box helical dynamo growth at high magnetic Reynolds number*).

## Summary of Verified Results

1. **Background Proposition 1 (Spectral realizability bound & slope corollary; Moffatt 1978; Brandenburg 2001, *ApJ* 550, Eq. 16):**
   For divergence-free fields in Coulomb gauge on $\mathbb{T}^3$, $|H_M(k,t)| \le 2 E_M(k,t)/k$ for every shell $k \ge 1$. A power-law magnetic energy spectrum $E_M(k) \le C k^{-p}$ forces $|H_M(k)| \le 2C k^{-(p+1)}$, yielding $q \ge 8/3$ for Kolmogorov ($p = 5/3$) and $q \ge 5/2$ for Iroshnikov–Kraichnan ($p = 3/2$).
2. **Background Proposition 2 (Exact helicity budget & moment thresholds; Zhou & Blackman 2024, `arXiv:2302.06042`, after Eq. 2):**
   Global magnetic helicity obeys $dH_M/dt = -2\eta\sum_{\mathbf{k}} |\mathbf{k}|^2 H_M(\mathbf{k}, t) = -\epsilon_H(t)$. For a single-sign tail $|H_2(k)| \propto k^{-q}$, the weighted moments $\int_{k_f}^{k_\eta} k^{m-q}\,dk$ cross over from UV-dominated to IR-dominated at $q_{\mathrm{crit}}(m) = m + 1$ ($q = 1, 2, 3$ for $m = 0, 1, 2$).
3. **Complete audit of ten $N = 128^3$ MHD DNS runs (310 snapshots, $P_m \in \{0.2, 0.5, 1, 10, 100\}$):**
   - Verified 14/14 compressed & decompressed SHA-256 digests in `data/manifest.json` (`solve_meas.cpp.gz` differs from `solve.cpp.gz` only by `FFTW_ESTIMATE` $\to$ `(FFTW_MEASURE | FFTW_UNALIGNED)`).
   - `0` realizability violations across all 310 snapshots (`max |k H_M| / (2 E_M) = 0.980201`).
   - Exact shell sum rules (`max_sum_err = 9.59e-09`), $R_e/R_m/k_\eta$ consistency (`max_re_rm_err = 2.00e-05`), and global helicity budget (`max_budget_rel_err = 1.5184%`).
   - Independently reproduced `solve.cpp` power-law fits (`max_fit_err = 3.95e-06`) and documented two code-audit catches: fit cutoff is `floor(0.88 * k_hi) = 36` (comment says 85%), and the broken power-law routine uses two unconstrained overlapping OLS segments without enforcing continuity at $k_b$.
   - Independent **3-parameter continuity-constrained hinge fit** confirms $q_{\mathrm{high}} > 2$ (`2.6584`–`3.7315`) and strong BIC support ($\Delta\mathrm{BIC}_3 \in [21.83, 80.15]$) in all 6 original runs at $t = 60$, shifting $k_b$ by at most 1 shell.
   - **Well-resolved $N = 128^3$ reruns (`run_*_res128.json.gz`, seeds `131821–131824`):** For all three $P_m \le 1$ reruns (`pm0p2_res128`, `pm0p5_res128`, `pm1_res128`), both $k_\nu/k_{\max} \in [0.717, 0.920]$ and $k_\eta/k_{\max} \in [0.368, 0.782]$ are strictly below $1$, $E_K$ falls by $4517\times$–$8459\times$ and $E_M$ falls by $458\times$–$15580\times$ between $k = 4$ and $36$, and refits strictly over well-resolved wavenumbers (`[4..15]`, `[4..20]`, `[4..min(24, floor(k_eta))]`) all satisfy $q_s \in [2.97, 4.36] > 2$. In `pm100_res128` ($k_\nu/k_{\max} = 0.086$, $k_\eta/k_{\max} = 1.379$, $E_K$ drop $4.49\times 10^6\times$, $E_M$ drop $555.6\times$), $k_b = 16$ matches the late-time median of the original $P_m = 100$ runs.
   - **Truncation-free subrange refits of original 6 runs (`[4..20]` and `[4..24]`):** Excluding $k \ge 25$ preserves $q_s > 2$ for all $P_m \le 1$ (`2.61–3.18`), $q_s < 2$ for both $P_m = 100$ runs (`1.75–1.96`), and stable $P_m = 100$ break locations (`9–10` in `pm100_rm_2x`, `13–17` in `pm100_rm_base`).
4. **Honest scope limits:**
   The original moderate-$R_m$ suite ($R_m \le 474.16$, $k_\eta/k_{\max} \in [1.26, 4.89]$) and the well-resolved lower-$R_m$ reruns ($R_{m,k_f} \in [12.79, 35.10]$ for $P_m \le 1$, where $q_{\mathrm{high}} \in [5.94, 8.30]$ reflects dissipation-range falloff; $k_\eta/k_{\max} = 1.379$ in `pm100_res128`) **do not** settle the asymptotic $R_m \to \infty$ question of `PC-001318`.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **15/15 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `c74d90ee5389ac300f81af6c1477976a7a754aa7d6a76b42e8fcd6bba1c0b6ac`

## Repository Contents

- `proof.md` — analytical theorems, full DNS audit table, code-audit findings, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized derivation/verification trace
