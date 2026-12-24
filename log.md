# Verification Log — PC-001318

- Compressed 9 source artifacts (`problem.json`, `solve.cpp`, `results.json`, and 6 `run_*.json` files) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded byte lengths and SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts (`run.sbatch`), compiled binary (`solve`), and scheduler logs (`pack-*.out`, `pack-*.err`).
- Verified citations via web search: Zhou & Blackman, *Phys. Rev. E* 109, 015206 (2024), `arXiv:2302.06042`; Brandenburg, *ApJ* 550, 824 (2001), `arXiv:astro-ph/0006186`.
- Built pure-stdlib Python 3 verifier `verify.py` checking Theorem 1 (realizability bound and K41/IK steepness corollaries), Theorem 2 (exact helicity budget and UV/IR moment thresholds), manifest SHA-256 digests, all 6 runs / 186 snapshots (0 realizability violations, `max_sum_err = 9.59e-09`, `max_re_rm_err = 2.00e-05`, `max_budget_rel_err = 0.9839%`), exact reproduction of `solve.cpp` power-law fits (`max_fit_err = 3.95e-06`), independent 3-parameter continuity-constrained hinge refits, and `12/12` fail-closed tamper tests.
- Documented two minor `solve.cpp` code-audit findings (fit cutoff `floor(0.88 * k_hi) = 36` vs. commented 85%; overlapping unconstrained OLS segments vs. commented continuous broken power law) and explicit finite-resolution caveats ($k_\eta/k_{\max} \in [1.26, 4.89]$).
- Confirmed byte-identical stdout across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256 `1e5c38528c374e854bcfb0f22e92154425d2f383ed805fc5e74934f1f4cacb60`).
