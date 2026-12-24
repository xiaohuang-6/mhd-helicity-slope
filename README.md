# PC-001318: Realizability Bounds, Helicity Budget, and Audited $128^3$ MHD DNS Spectra of Small-Scale Magnetic Helicity

Partial, machine-verified contribution to Physics Commons problem **`PC-001318`** (*Slope of the small-scale magnetic helicity spectrum during closed-box helical dynamo growth at high magnetic Reynolds number*).

## Summary of Verified Results

1. **Theorem 1 (Spectral realizability bound & slope corollary):**
   For divergence-free fields in Coulomb gauge on $\mathbb{T}^3$, $|H_M(k,t)| \le 2 E_M(k,t)/k$ for every shell $k \ge 1$. A power-law magnetic energy spectrum $E_M(k) \le C k^{-p}$ forces $|H_M(k)| \le 2C k^{-(p+1)}$, yielding $q \ge 8/3$ for Kolmogorov ($p = 5/3$) and $q \ge 5/2$ for Iroshnikov–Kraichnan ($p = 3/2$).
2. **Theorem 2 (Exact helicity budget & moment thresholds):**
   Global magnetic helicity obeys $dH_M/dt = -2\eta\sum_{\mathbf{k}} |\mathbf{k}|^2 H_M(\mathbf{k}, t) = -\epsilon_H(t)$. For a single-sign tail $|H_2(k)| \propto k^{-q}$, the weighted moments $\int_{k_f}^{k_\eta} k^{m-q}\,dk$ cross over from UV-dominated to IR-dominated at $q_{\mathrm{crit}}(m) = m + 1$ ($q = 1, 2, 3$ for $m = 0, 1, 2$).
3. **Complete audit of six $N = 128^3$ MHD DNS runs (186 snapshots, $P_m \in \{0.2, 0.5, 1, 10, 100\}$):**
   - Verified 9/9 compressed & decompressed SHA-256 digests in `data/manifest.json`.
   - `0` realizability violations across all 186 snapshots (`max |k H_M| / (2 E_M) = 0.977446`).
   - Exact shell sum rules (`max_sum_err = 9.59e-09`), $R_e/R_m/k_\eta$ consistency (`max_re_rm_err = 2.00e-05`), and global helicity budget (`max_budget_rel_err = 0.9839%`).
   - Independently reproduced `solve.cpp` power-law fits (`max_fit_err = 3.95e-06`) and documented two code-audit catches: fit cutoff is `floor(0.88 * k_hi) = 36` (comment says 85%), and the broken power-law routine uses two unconstrained overlapping OLS segments without enforcing continuity at $k_b$.
   - Independent **3-parameter continuity-constrained hinge fit** confirms $q_{\mathrm{high}} > 2$ (`2.6584`–`3.7315`) and strong BIC support ($\Delta\mathrm{BIC}_3 \in [21.83, 80.15]$) in all 6 runs at $t = 60$, shifting $k_b$ by at most 1 shell.
   - Late-time ($t \in [20, 60]$) medians show $q_s > 2$ throughout for $P_m \le 1$, whereas at $P_m = 100$ median $q_s < 2$ (`1.94`, `1.69`) while median $q_{\mathrm{high}} > 2$ (`2.84`, `2.67`) with median $k_b = 16$ in both runs.
4. **Honest scope limits:**
   These moderate-$R_m$ ($R_m \le 474.16$), under-resolved ($k_\eta/k_{\max} \in [1.26, 4.89]$), single-seed $N = 128^3$ DNS **do not** settle the asymptotic $R_m \to \infty$ question of `PC-001318`.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `1e5c38528c374e854bcfb0f22e92154425d2f383ed805fc5e74934f1f4cacb60`

## Repository Contents

- `proof.md` — analytical theorems, full DNS audit table, code-audit findings, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized derivation/verification trace
