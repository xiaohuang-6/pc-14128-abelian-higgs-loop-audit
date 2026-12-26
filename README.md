# PC-014128 — Forensic Audit, Exact Detection Theory, and Primary-Source Reanalysis for Abelian–Higgs String Loops

This repository contains a **partial result** for [PC-014128](https://openrsi.foundation/openrsi-physics/#commons/p/PC-0014128) (*Fraction of network-formed Abelian-Higgs string loops that evolve like long-lived Nambu-Goto loops*). It does **not** run new Abelian–Higgs lattice simulations or determine $f_{\mathrm{NG}}(L)$ at cosmological scales.

## What Is Proved and Audited

1. **131,072-row archive forensic audit & ISO C++17 repair (`solve_fixed.cpp.gz`):** Bit-exact replay of all `131,072` rows (`72,089,600` loops, `0` mismatches) across `archive/results_0..3.json.gz`, exposing a CRN seed collision (`rng(1000003*n+r)` ignores `case`), conflated `TP+FP` counts (`TP=1,038,183`, `FP=0`, `FN=1,178,891`, `TN=69,872,526`), an unguarded `getenv("RUNS")` `SIGSEGV` (`-11`), `setprecision(9)` truncation (`max_err = 5.000e-08`), and a `-Wunused-variable` warning (`m`). Repaired solver compiles cleanly under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`.
2. **Theorem 1 (exact injection–recovery theory, 90-dps Arb/ACB + `mpmath` + SymPy):** Proves exact distribution-free symmetry invariance $p_{\mathrm{slow}} = \tfrac{1}{2}\Phi(\ln(5/2)/0.6) = 0.4683191468$ (independent of $\sigma_\tau$ and any symmetric scatter law), $p_{\mathrm{FP}} = 2.22083 \times 10^{-11}$, efficiency-corrected 95% CL bounds ($0.06302$ at $N=100$, $0.006387$ at $N=1000$, $2.135\times$ weaker than ideal $1-0.05^{1/N}$), exact `longest` CDF (8/8 KS tests pass, $p \in [0.027, 0.875]$), and exact CRN correlation matrix (max diff `0.0145`).
3. **Theorem 2 (primary-source `0/31` and `0/69` reanalysis):** Programmatic extraction of `arXiv:2103.16248` Table I (`98 = 53 + 14 + 31`) and `arXiv:2408.02364v2` Table II (69 loops), revealing campaign non-exchangeability ($35/69 > 0.25 L_0$, Welch $t=12.76$, $p = 6.968 \times 10^{-19}$), finite-volume wrapping in `69/69` loops ($\tilde{L}_0 > \tilde{L}_{\mathrm{B}}$, $r = -0.564$, $p = 4.44 \times 10^{-7}$), Beta–Binomial hierarchical bounds, step-threshold bounds, and exact power-law vacuousness exponents ($p_{\mathrm{vac}} = 0.2047$ at $10^{10} r_c$, $0.0821$ at $10^{20} r_c$).
4. **Theorem 3 (GW-energy dominance threshold & upstream errata):** Proves single-loop crossover $f_{\mathrm{NG},E}^*(G\mu) \approx 55.38\,G\mu$ ($5.538 \times 10^{-6}$ at $G\mu=10^{-7}$, requiring $N_{\mathrm{req}}=540{,}898$ ideal loops), and documents verbatim upstream catches: `6/6` byte-for-byte Type II copy-paste duplication in `arXiv:2408.02364v2` Table I (`PRD 112, 043540`), $M^{\pm 1/2}$ dimensional inversion in `arXiv:2305.08155v2` cusp decay Eqs. (512–515) (`EPJC 85, 1121`), and `N=2028` / Lorentz-factor typos.

## Reproduction

Requires `g++` (C++17), Python 3 with `numpy`, `scipy`, `mpmath`, `sympy`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

Two consecutive runs of `verify.sh` and a fresh remote-clone replay match `check_output.txt` byte-for-byte, and `--tamper` rejects `16/16` targeted mutations.

## Repository Layout

- `archive/` — original `problem.json`, `README.md`, `solve.cpp`, and lossless `gzip -9 -n` copies of `results_0..3.json` (original scheduler script and empty logs omitted to avoid publishing cluster metadata).
- `solve_fixed.cpp.gz` — repaired portable ISO C++17 solver (`--mode replay|independent`, `--small`).
- `data/` — `archive_manifest.json`, `archive_audit.json`, `theorem1_certs.json`, `literature_tables.json`, `theorems_2_3_and_lit_audit.json`.
- `proof.md` — full mathematical derivations, audit tables, and upstream errata.
- `verify.sh`, `verify.py` — independent verification and `16/16` `--tamper` suite.
- `summary.json`, `check_output.txt`, `manifest.json`, `log.md`, `trace/events.jsonl`.

## License

Code: Apache-2.0. Text and extracted/derived data: CC BY 4.0. Primary arXiv sources are cited individually in `proof.md`.
