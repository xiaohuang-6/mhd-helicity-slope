# PC-001318: Realizability Bounds, Helicity Budget, and Audited $128^3$ MHD DNS Spectra of Small-Scale Magnetic Helicity During Helical Dynamo Growth

**Status:** Honest, machine-verified **partial result** — does **not** resolve the asymptotic $R_m \to \infty$ open question of `PC-001318` (*Slope of the small-scale magnetic helicity spectrum during closed-box helical dynamo growth at high magnetic Reynolds number*).

---

## 1. Problem Context

In incompressible 3D MHD on a triply periodic box $\mathbb{T}^3 = [0, 2\pi)^3$ driven by homogeneous, isotropic, maximally helical forcing at wavenumber $k_f > k_1 = 1$, a helical large-scale dynamo (LSD) amplifies the box-scale ($k_1$) magnetic field while magnetic helicity of the opposite sign accumulates in the small-scale field ($k \ge k_f$). In the analysis of Zhou & Blackman (2024, arXiv:2302.06042), the pre-quenched large-scale field strength stays finite and $R_m$-independent as $R_m \to \infty$ only if the small-scale magnetic helicity spectrum $H_2(k,t)$ decays faster than $k^{-2}$:

- for $P_m < 1$, the inertial-range slope $q$ in $|H_2(k,t)| \propto k^{-q}$ must satisfy $q > 2$;
- for $P_m > 1$, where $H_2(k,t)$ may exhibit a broken power law, a range with $q > 2$ must exist and its break wavenumber $k_b$ must not increase with $R_m$.

This contribution establishes exact analytical realizability and budget identities, and performs a complete, independently reproduced audit of a six-run $N = 128^3$ pseudo-spectral incompressible MHD DNS suite spanning $P_m \in \{0.2, 0.5, 1, 10, 100\}$ ($R_m = u_{\mathrm{rms}}/(\eta k_f)$ up to $474.16$), including the first $P_m < 1$ runs relative to the original setup, **while explicitly documenting finite-resolution and fitting caveats that preclude an asymptotic $R_m \to \infty$ claim**.

---

## 2. Exact Analytical Results

### Theorem 1 (Known Background: Spectral Realizability Bound and Slope Corollary)

*Attribution:* The bound $|H_M(k)| \le 2E_M(k)/k$ below is the classical magnetic-helicity realizability condition (Moffatt 1978; Brandenburg 2001, *ApJ* **550**, 824, Eq. 16) and is restated here solely as known background for auditing the DNS spectra.

Let $\mathbf{B}(\mathbf{x}, t)$ be a divergence-free magnetic field on $\mathbb{T}^3 = [0, 2\pi)^3$ with Fourier coefficients $\hat{\mathbf{B}}(\mathbf{k}, t)$ satisfying $\mathbf{k} \cdot \hat{\mathbf{B}}(\mathbf{k}, t) = 0$. In the Coulomb gauge ($\mathbf{k} \cdot \hat{\mathbf{A}} = 0$), the vector potential satisfies $\hat{\mathbf{A}}(\mathbf{k}, t) = i \mathbf{k} \times \hat{\mathbf{B}}(\mathbf{k}, t) / k^2$ with $k = |\mathbf{k}| > 0$. Define the shell-averaged magnetic energy and magnetic helicity spectra by

$$E_M(k, t) = \frac{1}{2} \sum_{\mathbf{k} \in S_k} |\hat{\mathbf{B}}(\mathbf{k}, t)|^2, \qquad H_M(k, t) = \sum_{\mathbf{k} \in S_k} \mathrm{Re}\!\left(\hat{\mathbf{A}}^*(\mathbf{k}, t) \cdot \hat{\mathbf{B}}(\mathbf{k}, t)\right).$$

Then for every shell $k \ge 1$,

$$|H_M(k, t)| \le \frac{2 E_M(k, t)}{k},$$

with equality if and only if every active mode in the shell is maximally helical ($i \mathbf{k} \times \hat{\mathbf{B}} = \pm k \hat{\mathbf{B}}$).

**Proof.** For each mode $\mathbf{k} \neq 0$, orthogonality $\mathbf{k} \cdot \hat{\mathbf{B}} = 0$ implies $|i\mathbf{k} \times \hat{\mathbf{B}}| = k |\hat{\mathbf{B}}|$, so $|\hat{\mathbf{A}}(\mathbf{k})| = |\hat{\mathbf{B}}(\mathbf{k})| / k$. By Cauchy–Schwarz,

$$\left|\mathrm{Re}\!\left(\hat{\mathbf{A}}^*(\mathbf{k}) \cdot \hat{\mathbf{B}}(\mathbf{k})\right)\right| \le |\hat{\mathbf{A}}(\mathbf{k})|\,|\hat{\mathbf{B}}(\mathbf{k})| = \frac{|\hat{\mathbf{B}}(\mathbf{k})|^2}{k}.$$

Summing over $\mathbf{k} \in S_k$ and applying the triangle inequality yields $|H_M(k,t)| \le \frac{1}{k}\sum_{\mathbf{k}\in S_k} |\hat{\mathbf{B}}(\mathbf{k})|^2 = 2 E_M(k,t)/k$. $\square$

**Corollary (Inertial-range steepness).** If $E_M(k) \le C k^{-p}$ in an inertial range, then $|H_M(k)| \le 2 C k^{-(p+1)}$, so any pure power-law helicity spectrum $|H_M(k)| \propto k^{-q}$ satisfies $q \ge p + 1$. In particular:

- Kolmogorov scaling $p = 5/3 \implies q \ge 8/3 \approx 2.667 > 2$;
- Iroshnikov–Kraichnan scaling $p = 3/2 \implies q \ge 5/2 = 2.500 > 2$.

Note that realizability alone does **not** force $q \ge p + 1$ for a *signed* spectrum whose relative helicity fraction $|k H_M(k)| / (2 E_M(k))$ grows with $k$ (for instance, if the fraction is suppressed at $k_f$ and approaches $1$ at higher $k$), which is why direct numerical or theoretical determination of $q$ remains necessary.

### Theorem 2 (Known Background: Global Magnetic Helicity Conservation and Moment Thresholds)

*Attribution:* Global helicity conservation and the $q > 2$ convergence threshold for the $m = 1$ moment follow Zhou and Blackman (*Mon. Not. R. Astron. Soc.* / `arXiv:2302.06042`, discussion after Eq. 2), restated here solely as background.

*Resolution & provenance note:* All six $128^3$ pseudo-spectral incompressible MHD DNS runs were generated by our own OpenMP/FFTW solver `data/solve.cpp.gz` (`k_f = 4`, `f_amp = 1`, `tau_f = 0.05`, `B0_seed = 0.01`, `t_end = 60`, `cfl = 0.35`, `k_max_dealias = 42.67`, `64` threads, seeds `131801–131806`). Because the resistive wavenumber exceeds the dealiasing cutoff in every run ($k_\eta / k_{\max} \in [1.26, 4.89]$ at $128^3$), the fitted slopes (including $q_s > 2$ for $\mathrm{Pm} \le 1$) are **not** certified free of truncation effects and require higher-resolution reruns before making asymptotic claims.

Under the incompressible induction equation $\partial_t \mathbf{B} = \nabla \times (\mathbf{u} \times \mathbf{B}) + \eta \nabla^2 \mathbf{B}$ on $\mathbb{T}^3$ with Coulomb-gauge vector potential $\mathbf{A}$, the global magnetic helicity $H_M(t) = \langle \mathbf{A} \cdot \mathbf{B} \rangle = \sum_{\mathbf{k}} H_M(\mathbf{k}, t)$ obeys the exact budget

$$\frac{d H_M}{dt} = -2\eta \langle \mathbf{J} \cdot \mathbf{B} \rangle = -2\eta \sum_{\mathbf{k}} |\mathbf{k}|^2 H_M(\mathbf{k}, t) = -\epsilon_H(t),$$

because the ideal electromotive term $\mathbf{E}_{\mathrm{ideal}} \cdot \mathbf{B} = -(\mathbf{u} \times \mathbf{B}) \cdot \mathbf{B} = 0$ vanishes pointwise and boundary fluxes vanish by periodicity.

For a single-sign power-law tail $|H_2(k)| \propto k^{-q}$ on $[k_f, k_\eta]$ with $k_\eta \to \infty$ as $R_m \to \infty$, the weighted moment sum

$$I_m(q; k_f, k_\eta) = \int_{k_f}^{k_\eta} k^{m - q}\,dk$$

exhibits sharp UV/IR crossover thresholds at $q_{\mathrm{crit}}(m) = m + 1$:

| Weight $m$ | Physical quantity | Converges as $k_\eta \to \infty$ iff | Divergence if $q < m+1$ |
|---:|---|---|---|
| $0$ | Small-scale magnetic helicity $H_2 = \int |H_2(k)|\,dk$ | $q > 1$ | $k_\eta^{1-q}$ |
| $1$ | Realizability-weighted helicity $\int k |H_2(k)|\,dk$ | $q > 2$ | $k_\eta^{2-q}$ |
| $2$ | Resistive helicity dissipation $\epsilon_{H,2} = 2\eta \int k^2 |H_2(k)|\,dk$ | $q > 3$ | $k_\eta^{3-q}$ |

At the Kolmogorov and Iroshnikov–Kraichnan realizability bounds ($q = 8/3$ and $q = 5/2$), $2 < q < 3$, so $I_1$ is IR-dominated (finite as $k_\eta \to \infty$) while $I_2$ is UV-dominated (scaling as $k_\eta^{3-q}$).

---

## 3. Numerical Suite and Exact Verification Audit

All six simulations were executed with `solve.cpp` (FFTW3 OpenMP 3D pseudo-spectral incompressible MHD, $N = 128^3$, 2/3 spherical dealiasing $k_{\max} = N/3 = 42.667$, integrating-factor RK2 time stepping with CFL $= 0.35$, Ornstein–Uhlenbeck maximally helical forcing $\sigma = +1$ on $3.5 \le |\mathbf{k}| < 4.5$ with $\tau_f = 0.05$, $k_f = 4$, $t_{\mathrm{end}} = 60$, 31 snapshots per run = **186 snapshots** total).

### 3.1 Verification Checks Passed (Pure Python 3 Stdlib, `verify.py`)

- **Manifest integrity:** 9/9 compressed (`gzip -9 -n`, `mtime=0`) and decompressed artifacts in `data/manifest.json` match exact byte lengths and SHA-256 digests.
- **Spectral realizability (Theorem 1):** **0 violations** across all 186 snapshots and all shells $k \in [1, 43]$; maximum ratio $|k H_M(k)| / (2 E_M(k)) = 0.977446$ (in `pm0p2_lt1`).
- **Shell sum rules:** $\sum E_K(k) = E_K$, $\sum E_M(k) = E_M$, $\sum H_M(k) = H_M$, $E_M(k_1)$, $E_M^{\mathrm{small}} = \sum_{k\ge 4} E_M(k)$, $H_M(k_1)$, and $H_M^{\mathrm{small}} = \sum_{k\ge 4} H_M(k)$ all hold to `max_sum_err = 9.59e-09`.
- **Dimensionless numbers:** $R_{e,k_f} = u_{\mathrm{rms}}/(\nu k_f)$, $R_{m,k_f} = u_{\mathrm{rms}}/(\eta k_f)$, and $k_\eta = (\epsilon_M / \eta^3)^{1/4}$ match to `max_re_rm_err = 2.00e-05` (JSON rounding precision).
- **Global helicity budget (Theorem 2):** $\Delta H_M = H_M(60) - H_M(0)$ agrees with trapezoidal $-\int_0^{60} \epsilon_H(t)\,dt$ to `max_budget_rel_err = 0.9839%` across all 6 runs.
- **Consistency with `results.json`:** Every row of `comparison_table` matches its corresponding `run_*.json` summary.
- **Tamper resistance:** `12/12` fail-closed tamper tests rejected (corrupted manifest ID/count/SHA-256, realizability violation, shell sum error, $R_m$ mismatch, helicity budget violation, fit slope/break mismatch, `results.json` mismatch, missing snapshot).

### 3.2 Spectral Slope Comparison at $t = 60$ and Late-Time Medians ($t \in [20, 60]$)

All six runs exhibit **100% single-sign** small-scale magnetic helicity $H_M(k \ge k_f, t=60) > 0$, opposite in sign to $H_M(k_1, t=60) < 0$.

| Run | $P_m$ | $R_{e,k_f}$ | $R_{m,k_f}$ | $k_\eta / k_{\max}$ | `solve.cpp` $q_s$ | `solve.cpp` $(q_{\mathrm{low}}, q_{\mathrm{high}}, k_b)$ | $\Delta\mathrm{BIC}$ | Hinge $(q_{\mathrm{low}}, q_{\mathrm{high}}, k_b)$ | $\Delta\mathrm{BIC}_3$ | Late med. $(q_s, q_{\mathrm{high}}, k_b)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `pm100_rm_base` | 100 | 2.74 | 273.51 | 3.42 | 2.3691 | (1.6937, 3.4142, 17) | 76.89 | (1.7070, 3.4569, 17) | 80.15 | (1.94, 2.84, 16) |
| `pm100_rm_2x` | 100 | 4.74 | 474.16 | 4.89 | 2.2017 | (1.0850, 2.6685, 10) | 64.51 | (1.0390, 2.6584, 10) | 67.69 | (1.69, 2.67, 16) |
| `pm10_highrm` | 10 | 25.41 | 254.12 | 3.07 | 2.6603 | (2.1442, 3.4616, 16) | 61.21 | (2.1599, 3.4824, 17) | 64.43 | (2.39, 3.25, 13) |
| `pm1_highrm` | 1 | 128.41 | 128.41 | 1.98 | 2.9917 | (1.7370, 3.3634, 9) | 62.21 | (1.7213, 3.3654, 9) | 65.83 | (2.86, 3.36, 11) |
| `pm0p5_lt1` | 0.5 | 285.67 | 142.83 | 2.14 | 2.9389 | (2.3617, 3.3025, 11) | 18.33 | (2.3668, 3.3025, 12) | 21.83 | (2.85, 3.35, 9) |
| `pm0p2_lt1` | 0.2 | 334.43 | 66.89 | 1.26 | 3.3843 | (2.4773, 3.7300, 9) | 37.87 | (2.5007, 3.7315, 10) | 41.35 | (3.22, 3.75, 10) |

Key physical observations:
1. **Low-$P_m$ and $P_m = 1$ runs (`0.2`, `0.5`, `1`):** Even the single-power-law slope $q_s$ remains strictly above $2$ throughout the entire $t \in [20, 60]$ window (medians `3.22`, `2.85`, `2.86`), and the high-$k$ slope $q_{\mathrm{high}}$ is well above $2$ (medians `3.75`, `3.35`, `3.36`).
2. **High-$P_m$ runs (`100`):** Across $t \in [20, 60]$, the single-power-law median $q_s$ lies **below $2$** (`1.94` at $R_m = 273.5$, `1.69` at $R_m = 474.2$), while the broken-power-law upper branch satisfies $q_{\mathrm{high}} > 2$ (medians `2.84`, `2.67`) with identical late-time median break wavenumber $k_b = 16$ ($\approx 4 k_f$). At the single final snapshot $t = 60$, $k_b$ drops from $17$ to $10$ and $q_{\mathrm{high}}$ decreases from $3.414$ to $2.668$.

### 3.3 Independent `solve.cpp` Code-Audit Findings

Re-implementing `fit_helicity_spectrum()` from `solve.cpp` reproduces all reported fits to `max_fit_err = 3.95e-06` and reveals two minor discrepancies between comments and implementation:

1. **Upper fit cutoff:** Line 154 comments "stops at 85% of `k_max_dealias`", while line 155 actually uses `floor(0.88 * k_hi) = 36` (for `k_hi = 42`).
2. **Continuity at $k_b$:** Line 206 comments "Continuous broken power-law", while lines 213–214 fit two **unconstrained overlapping** OLS segments (`[0, ib+1)` and `[ib, n)`) without enforcing continuity at $\ln k_b$, introducing a small vertical jump (`0.007` to `0.116` in $\ln|H_M|$) and double-counting the break point.

Refitting with a **true 3-parameter continuity-constrained hinge model** ($y = c + b_1 \min(x - x_b, 0) + b_2 \max(x - x_b, 0)$) yields zero jump, shifts $k_b$ by at most 1 shell (`9 -> 10`, `11 -> 12`, `16 -> 17`, unchanged at `10`, `17`, `9`), preserves $q_{\mathrm{high}} > 2$ in all 6 runs (`2.6584` to `3.7315`), and increases BIC support ($\Delta\mathrm{BIC}_3 \in [21.83, 80.15]$).

---

## 4. Explicit Scope Limits

This submission **does not** settle `PC-001318`:
1. **Moderate $R_m$:** The maximum $R_{m,k_f} = 474.16$ is comparable to Zhou & Blackman (2024), not in the asymptotic $R_m \gg 10^3$ regime.
2. **Under-resolved resistive scale:** At $N = 128^3$ ($k_{\max} = 42.67$), the estimated Kolmogorov-like resistive wavenumber exceeds the dealiasing cutoff in every run ($k_\eta / k_{\max} \in [1.26, 4.89]$), so the high-$k$ tail is influenced by finite-resolution truncation and numerical dissipation.
3. **Single realization per parameter point:** Each run uses a single random seed and stops at $t = 60$; robust error bars and $R_m$-independence of $k_b$ require higher-resolution ($N \ge 512^3$) multi-seed ensembles.

---

## 5. References

1. Hongzhe Zhou and Eric G. Blackman, *"Helical dynamo growth and saturation at modest versus extreme magnetic Reynolds numbers"*, **Physical Review E 109, 015206** (2024), https://arxiv.org/abs/2302.06042.
2. Axel Brandenburg, *"The Inverse Cascade and Nonlinear Alpha-Effect in Simulations of Isotropic Helical Hydromagnetic Turbulence"*, **The Astrophysical Journal 550, 824** (2001), https://arxiv.org/abs/astro-ph/0006186.
