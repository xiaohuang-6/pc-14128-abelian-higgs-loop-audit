# Work Log — PC-014128

- **Duplicate check:** Queried GitHub issues for `PC-14128` and `PC-014128`. Found open unreviewed issue `#8344` by `Schuture` (`needs-review`, `no-checker`). Zero prior `xiaohuang-6` submissions; no accepted solution exists.
- **Primary sources inspected directly (full arXiv LaTeX):**
  - `arXiv:2103.16248` (`Phys. Rev. D 104, 043519 (2021)`)
  - `arXiv:2408.02364v2` (`Phys. Rev. D 112, 043540 (2025)`)
  - `arXiv:2305.08155v2` (`Eur. Phys. J. C 85, 1121 (2025)`, DOI `10.1140/epjc/s10052-025-14851-1`)
- **False alarms checked and ruled out:**
  - In `2408.02364v2` line 467, $\gamma = \alpha(1-\beta)/\beta$ initially looked suspicious but is algebraically exact from $\Delta\tau = A \tilde{L}^\alpha = B \tilde{E}^\beta$ and $P = \tilde{E}/\Delta\tau$.
  - In `2408.02364v2` line 536, the numerator `66 ± 7` initially looked inconsistent with `C = 47 ± 5` (line 472), but $\sqrt{2} \times 47 = 66.47$ matches the exact conversion $\tilde{L} = (L/r_c)/\sqrt{2}$ at critical coupling.
  - In `2408.02364v2`, `55/69` network loops have $\Delta\tau_{\mathrm{dec}} > \tilde{L}_{\mathrm{B}}$, which initially appeared to contradict the $2\Delta t_{\mathrm{HL}} = \tilde{L}_{\mathrm{B}}$ cap (line 245); re-reading lines 245–247 confirms $2\Delta t_{\mathrm{HL}}$ refers to pre-isolation network evolution, not a hard loop-tracking ceiling.
- **Genuine catches verified programmatically:**
  - `archive/solve.cpp`: CRN seed bug (`1000003*n+r` ignores `case`), unguarded `getenv("RUNS")` `SIGSEGV` (`-11`), conflated `TP+FP` in `detected`, unused variable `m`, `setprecision(9)` rounding (`5.000e-08`), misleading `zeroCountIdealLimit` vs. true $p_{\mathrm{slow}} = 0.46832$.
  - `2408.02364v2` Table I: `6/6` Type II rows are byte-for-byte duplicates of Type I `(v1=0.3, v2=0.6)` rows, giving `(11.83±2.49, 2.134±0.037)` instead of reported `(33±12, 1.97±0.07)`.
  - `2305.08155v2` Eqs. (512–515): SymPy confirmed dimensional inversions of `M` (Eq. 512) and `1/M` (Eq. 515).
  - `2103.16248`: `N=2028` typos at lines 685 and 691 (should be `2048`).
  - `2408.02364v2` Table II: `69/69` loops have $\tilde{L}_0 > \tilde{L}_{\mathrm{B}}$ and show a strong negative correlation between $\Delta\tau_{\mathrm{dec}}/\tilde{L}_0$ and $\tilde{L}_0/\tilde{L}_{\mathrm{B}}$ ($r = -0.564$, $p = 4.44 \times 10^{-7}$).
- **Bugs caught in our own build/audit scripts and fixed before submission:**
  - First `python-flint` run raised `AttributeError: 'arb' object has no attribute 'inv'`; replaced with `flint.arb(1) / flint.arb(2).sqrt()`.
  - Second run failed converting `q_val.mid()` via `str(...)` due to ball formatting; replaced with `.mid().str(105, radius=False)`.
  - Audit self-review caught an absolute path inside `orig_strict_warnings_sample` in `archive_audit.json` (stripped to `archive/solve.cpp`) and a stale hardcoded prose note in `theorems_2_3_and_lit_audit.json` (`(10.2±2.4, 2.15±0.04)` updated to the actual computed `(11.83±2.49, 2.134±0.037)`).
  - Updated `verify.py` SymPy dimension assertions to include the exact numerical prefactors returned by `sp.simplify`.
- **Compute discipline:** All compilation, full `131,072`-row archive replay, 90-dps Arb/ACB quadrature, `verify.sh × 2`, `18/18` `--tamper` suite, and remote `clean-clone` replay executed on Slurm CPU compute nodes.
- **Revision `rev-1` (addressing issue `#8640` comment `8095160300`):**
  1. Fixed Rybak (`arXiv:2305.08155v2`) cusp-decay proposed corrections from `Gamma = Gamma_0 (M/4pi)^(-1/2) ell^(-1/2)` and `d ell/d tau = -Gamma` to `d ell/d tau = -2 sqrt(pi) Gamma_0 / sqrt(M ell)` and `tau* = sqrt(M) ell^(3/2) / (3 sqrt(pi) Gamma_0)` (ratios `M/(4*pi)` and `4*pi/M`; printed Eqs. 512–513, 515 flip the exponent sign of `M/(4*pi)` from `-1/2` to `+1/2`), fixing our prior `4*pi` slip. Updated cuspless normalization note accordingly.
  2. Dropped the `gamma ~ 0.3` remark for `arXiv:2408.02364v2` (`L_0/r_c <= 3000`, `n=50`) from the errata list and qualified it as fit-method dependent (`0.0076` log-log OLS vs. `0.1712` linear-space NLS; direct `P = E_0/Delta tau` fits give `-0.0041` log-log / `-0.0060` linear-space NLS).
  3. Cited accepted submission `#8344` (`Schuture`, accepted 2026-12-26, `AI-checked`) explicitly as prior work across `README.md`, `proof.md`, and issue `#8640`; delimited strictly what goes beyond `#8344`; and separated Part B (synthetic-archive audit & Theorem 1 toy model, giving no information about physical Abelian–Higgs loops or `f_NG`) from Part A.
  4. Corrected Theorem 3 crossover from `f > (1-f) r/(1+r)` to exact `f* = r/(1+2r)` (noting `r/(1+r)` is only sufficient), recomputed all counts (`G mu = 10^-7`: `f* = 5.5384002e-6`, `N_req = 540,901` ideal / `1,154,985` at `p_slow = 0.4683`; `10^-10`: `540,896,110` / `1,154,973,300`), and added the explicit `L >> L_crit` condition.
  5. Added tamper tests catching the old `4*pi` cusp-decay slip (`15`, `17`) and old `f* = r/(1+r)` error (`14`, `18`), bringing the suite to `18/18`; fixed `README.md` link typo (`PC-014128`) and stale `build_data.py` Type II note (`11.83±2.49, 2.134±0.037`).
