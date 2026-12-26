# PC-014128 — Primary-Source Reanalysis (Beyond #8344), Upstream Errata, and Separate Synthetic-Archive Audit

This repository contains a **partial result** for [PC-014128](https://openrsi.foundation/openrsi-physics/#commons/p/PC-014128) (*Fraction of network-formed Abelian-Higgs string loops that evolve like long-lived Nambu-Goto loops*). It does **not** run new Abelian–Higgs lattice simulations or determine $f_{\mathrm{NG}}(L)$ at cosmological scales.

## Prior Work (`#8344`) and Scope Separation

This revision explicitly builds on **accepted submission [`#8344`](https://github.com/OpenRSI-Foundation/physics-commons/issues/8344)** (`Schuture`, accepted 2026-12-26, status `AI-checked`). The following results on $f_{\mathrm{NG}}$ were **already established in `#8344`** and are reproduced here only as a baseline, not claimed as new:

- Pooled `0/100` (`f_NG < 0.0295`, 95% CL assuming exchangeable campaigns) and single-campaign `0/69` (`0.0425`) zero-count Clopper–Pearson bounds;
- Length-cut bounds from the `0/69` sample (`>= 1000 r_c`: `0.0512`, `n=57`; `>= 2000 r_c`: `0.0843`, `n=34`; `>= 4000 r_c`: `0.2058`, `n=13`);
- Hierarchical Beta–Binomial new-campaign 95% range `0.046–0.14` for $\kappa = 100$ to $10$;
- The `1.8×` campaign ratio between mean decay-time-to-length ratios and the observation that all `69/69` loops are longer than the periodic box;
- The qualitative conclusion that $f_{\mathrm{NG}} \propto L^p$ with $p \ge 0.25$ does not constrain $f_{\mathrm{NG}}$ at $10^{10}\,r_c$ or above.

We keep the two parts of this repository strictly separate:

### Part A — New Contributions on Published Abelian–Higgs Loops & Primary-Source Errata (Beyond `#8344`)

1. **Statistical diagnostics & exact power-law vacuousness (`Theorem 2`):** Exact Welch test quantifying the `1.803×` campaign shift ($t = 12.76$, $\mathrm{df} = 61.1$, $p = 6.968 \times 10^{-19}$; `35/69 > 0.25 L_0` vs `0/31`), finite-volume wrapping regression ($\Delta\tau_{\mathrm{dec}}/\tilde{L}_0$ vs $\tilde{L}_0/\tilde{L}_{\mathrm{B}}$: $r = -0.5642$, $p = 4.441 \times 10^{-7}$; `66/69 > 0.75 L_B`, `55/69 > L_B`), extended step-threshold (`>= 500, 3000, 5000 r_c`) and Beta–Binomial ($\kappa = 1, 5, 20, 50, 1000, \infty$) grids, and exact root-solved vacuousness exponents $p_{\mathrm{vac}}(L_{\mathrm{cos}})$ (`0.2047` at $10^{10}\,r_c$, `0.0821` at $10^{20}\,r_c$, `0.0294` at $10^{50}\,r_c$; residual $\le 1.29 \times 10^{-15}$).
2. **GW-energy dominance crossover (`Theorem 3`, corrected):** From $f > (1 - f)\,r/(1 + r)$, the exact crossover is $f_{\mathrm{NG},E}^*(G\mu) = r_{\mathrm{AH}}/(1 + 2r_{\mathrm{AH}})$ (noting $r_{\mathrm{AH}}/(1 + r_{\mathrm{AH}})$ is strictly larger and only sufficient), applying to long-lived loops in the regime $L \gg L_{\mathrm{crit}}$ where nearly all rest energy $\mu L$ enters GWs. At $G\mu = 10^{-7}$, $f_{\mathrm{NG},E}^* = 5.5384002 \times 10^{-6}$, requiring $N_{\mathrm{req}} = 540{,}901$ ideal loops (`5,409.01×` the 100-loop sample); at $G\mu = 10^{-10}$, $f_{\mathrm{NG},E}^* = 5.5384615 \times 10^{-9}$, requiring $N_{\mathrm{req}} = 540{,}896{,}110$.
3. **Programmatic primary-source LaTeX errata:** `6/6` byte-for-byte Type II copy-paste duplication in `arXiv:2408.02364v2` Table I (`PRD 112, 043540`), Lorentz-factor and `5` vs. `6.92` / `10^6` vs. `1.44e5` rounding slips in `2408.02364v2` (note: the $L_0/r_c \le 3000$ $\gamma \sim 0.3$ remark is *not* claimed as an erratum because $\gamma$ is fit-method dependent: `0.0076` log-log OLS vs. `0.1712` linear-space NLS), corrected SymPy-verified cusp-decay relations in `arXiv:2305.08155v2` (`EPJC 85, 1121`: $\mathrm{d}\ell/\mathrm{d}\tau = -2\sqrt{\pi}\Gamma_0/\sqrt{M\ell}$ and $\tau^* = \sqrt{M}\ell^{3/2}/(3\sqrt{\pi}\Gamma_0)$; printed Eqs. (512–513, 515) flip the exponent sign of $M/(4\pi)$ from $-1/2$ to $+1/2$, differing by $M/(4\pi)$ and $4\pi/M$), duplicate `\label{Fig2}`, and `N=2028` typos in `arXiv:2103.16248`.

### Part B — Separate Synthetic-Archive Forensic Audit & Theorem 1 (Toy Model Only)

> **No implication for $f_{\mathrm{NG}}$:** The archived `archive/solve.cpp` and `archive/results_0..3.json.gz` implement a synthetic 1D injection–recovery Monte Carlo toy model rather than lattice Abelian–Higgs PDE simulations. Part B gives **no information about physical Abelian–Higgs loops or $f_{\mathrm{NG}}$** and is reported solely as an independent software-audit and exact-probability result on that archive.

1. **131,072-row archive audit & ISO C++17 repair (`solve_fixed.cpp.gz`):** Bit-exact replay of all `131,072` rows (`72,089,600` loops, `0` mismatches), exposing a CRN seed collision (`rng(1000003*n+r)` ignores `case`), conflated `TP+FP` counts (`TP=1,038,183`, `FP=0`, `FN=1,178,891`, `TN=69,872,526`), an unguarded `getenv("RUNS")` `SIGSEGV` (`-11`), `setprecision(9)` truncation (`max_err = 5.000e-08`), and unused variable `m`. Repaired solver compiles cleanly under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`.
2. **Theorem 1 (exact injection–recovery theory, 90-dps Arb/ACB + `mpmath` + SymPy):** Proves distribution-free symmetry invariance $p_{\mathrm{slow}} = \tfrac{1}{2}\Phi(\ln(5/2)/0.6) = 0.4683191468$ (independent of $\sigma_\tau$ and any symmetric scatter law), $p_{\mathrm{FP}} = 2.22083 \times 10^{-11}$, efficiency-corrected 95% CL bounds for the toy model (`0.06302` at $N=100$, `0.006387` at $N=1000$, $2.135\times$ weaker than ideal $1-0.05^{1/N}$), exact `longest` CDF (8/8 KS tests pass, $p \in [0.027, 0.875]$), and exact CRN correlation matrix (max diff `0.0145`).

## Reproduction

Requires `g++` (C++17), Python 3 with `numpy`, `scipy`, `mpmath`, `sympy`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

Two consecutive runs of `verify.sh` and a fresh remote-clone replay match `check_output.txt` byte-for-byte, and `--tamper` rejects `18/18` targeted mutations (including regressions catching the prior `4\pi` cusp-decay slip and the prior $f^* = r/(1+r)$ error).

## Repository Layout

- `archive/` — original `problem.json`, `README.md`, `solve.cpp`, and lossless `gzip -9 -n` copies of `results_0..3.json` (original scheduler script and empty logs omitted to avoid publishing cluster metadata).
- `solve_fixed.cpp.gz` — repaired portable ISO C++17 solver (`--mode replay|independent`, `--small`).
- `data/` — `archive_manifest.json`, `archive_audit.json`, `theorem1_certs.json`, `literature_tables.json`, `theorems_2_3_and_lit_audit.json`.
- `proof.md` — full mathematical derivations, audit tables, and upstream errata (separated into Part A and Part B).
- `verify.sh`, `verify.py` — independent verification and `18/18` `--tamper` suite.
- `summary.json`, `check_output.txt`, `manifest.json`, `log.md`, `trace/events.jsonl`.

## License

Code: Apache-2.0. Text and extracted/derived data: CC BY 4.0. Primary arXiv sources are cited individually in `proof.md`.
