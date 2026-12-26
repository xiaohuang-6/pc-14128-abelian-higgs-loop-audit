# Mathematical Derivations, Forensic Archive Audit, and Primary-Source Analysis for PC-014128

> **Scope notice (honest `partial result`).** This document does **not** determine the true fraction $f_{\mathrm{NG}}(L)$ of network-formed Abelian–Higgs string loops evolving like long-lived Nambu–Goto loops at cosmological scales, and does **not** report new lattice field-theory simulations of Abelian–Higgs networks. The archived `solve.cpp` and `results_0..3.json.gz` implement a synthetic 1D injection–recovery Monte Carlo toy model (log-uniform lengths $x \in [100, 10000]$, log-normal lifetimes and censoring). What we prove rigorously here are:
>
> 1. A complete forensic audit and portable ISO C++17 repair of the 131,072-row (72,089,600-loop) synthetic archive;
> 2. **Theorem 1:** exact closed-form detection theory, distribution-free symmetry invariance, false-positive probability, imperfect-efficiency Clopper–Pearson bounds, exact maximum-lifetime CDF, and exact common-random-numbers (CRN) covariance for the archived injection–recovery model (certified to 90+ digits with Arb/ACB and `mpmath`);
> 3. **Theorem 2:** exact statistical reanalysis of the primary critical-coupling lattice samples (`arXiv:2103.16248`, `PRD 104, 043519 (2021)`, $0/31$; `arXiv:2408.02364v2`, `PRD 112, 043540 (2025)`, $0/69$), including campaign non-exchangeability tests, finite-volume wrapping correlation ($69/69$ loops satisfy $\tilde{L}_0 > \tilde{L}_{\mathrm{B}}$), hierarchical Beta–Binomial posterior predictive bounds, step-threshold bounds, and exact power-law vacuousness exponents $p_{\mathrm{vac}}(L_{\mathrm{cos}})$;
> 4. **Theorem 3:** exact single-loop GW-energy dominance crossover $f_{\mathrm{NG},E}^*(G\mu)$ and finite-sample detectability gap relative to published lattice emission powers, plus a programmatic audit of primary-source errata across `arXiv:2103.16248`, `arXiv:2408.02364v2`, and `arXiv:2305.08155v2` (`EPJC 85, 1121 (2025)`).

---

## 1. Forensic Audit and Portable ISO C++17 Repair of the Archive

The precomputed archive contains four task shards (`results_0.json.gz`–`results_3.json.gz`, lossless `gzip -9 -n`, SHA-256 verified in `data/archive_manifest.json`) produced by `archive/solve.cpp` for problem ID `14128`. Each task covers two cases $c \in \{2t, 2t+1\}$ with $a = c \bmod 4$, $b = \lfloor c/4 \rfloor$, true injected slow fraction $f_a \in \{0, 0.003, 0.03, 0.09\}$, sample size $N_b = 100$ ($b=0$) or $1000$ ($b=1$), and $16{,}384$ realizations ($\mathrm{rep} \in \{0,\dots,16383\}$), giving $4 \times 32{,}768 = 131{,}072$ rows and $72{,}089{,}600$ simulated loops (`failed = 0` on all four shards).

### 1.1 Defects identified in `archive/solve.cpp`

1. **Common-Random-Numbers (CRN) seed collision (`solve.cpp:9`):** `Run` initializes `rng(1000003ULL*n + r)`, ignoring the case index `c` (both `a` and `b`). Consequently:
   - All four injected-fraction cases $a \in \{0,1,2,3\}$ at fixed $(b,\mathrm{rep})$ reuse identical draws $(X_i, t_{\max,i}, U_{\mathrm{slow},i}, Z_{\tau,i})$.
   - For fixed $\mathrm{rep}$, the entire $N = 100$ realization ($b=0$) is identical to the first $100$ loops of the $N = 1000$ realization ($b=1$).
   - Empirically across all $16{,}384$ realizations: `detected` is monotonically nondecreasing across $a = 0 \le 1 \le 2 \le 3$ on **$16{,}384/16{,}384$** reps for both $b=0$ and $b=1$; $b=0$ is bounded above by $b=1$ on **$16{,}384/16{,}384$** reps for `longest` ($f=0$), `detected` ($f=0, 0.09$), and `missed` ($f=0.09$); `longest` at $f=0.003$ equals `longest` at $f=0$ on **$12{,}776/16{,}384$** ($77.98\%$) reps for $N=100$ and **$1{,}698/16{,}384$** ($10.36\%$) reps for $N=1000$.
2. **Conflated confusion matrix (`solve.cpp:71`):** `detected` sums true positives and false positives ($\mathrm{TP} + \mathrm{FP}$), whereas `missed` counts only false negatives ($\mathrm{FN}$). Archived JSON alone cannot separate $\mathrm{TP}$ from $\mathrm{FP}$ when $f_a > 0$; exact replay recovers $\mathrm{TP} = 1{,}038{,}183$, $\mathrm{FP} = 0$, $\mathrm{FN} = 1{,}178{,}891$, $\mathrm{TN} = 69{,}872{,}526$ (sum $= 72{,}089{,}600$).
3. **Unguarded `getenv("RUNS")` crash (`solve.cpp:23`):** Invoking the compiled binary with `argc == 5` and `RUNS` unset executes `atoi(nullptr)`, triggering `SIGSEGV` (observed exit code `-11`).
4. **Portability, dead code, and formatting precision:** Uses non-standard `<bits/stdc++.h>`, requires OpenMP even for single-threaded replay, triggers `-Wunused-variable` on `m` (line 85) with 8 additional variables unused in the `pc==14128` branch, and truncates floating-point output via `setprecision(9)`, causing `max |longest_arch - longest_replay| = 5.000e-08` and `max |zeroCountIdealLimit_arch - exact| = 7.040e-12`.
5. **Misleading ideal bound label (`solve.cpp:73`):** `zeroCountIdealLimit` computes $1 - 0.05^{1/N}$ ($0.02951305$ for $N=100$; $0.00299125$ for $N=1000$), assuming perfect slow-loop detection ($p_{\mathrm{slow}} = 1$). Under the simulator's own physics, $p_{\mathrm{slow}} = 0.46832$ (53.17% miss rate), making the true efficiency-corrected 95% CL zero-count bound $2.135\times$ weaker.

### 1.2 Portable repair (`solve_fixed.cpp.gz`)

`solve_fixed.cpp.gz` uses pure ISO C++17 (no `<bits/stdc++.h>`, no OpenMP dependency), compiles cleanly under `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror` with zero warnings, validates all CLI arguments strictly (rejecting missing args and invalid `--mode` with exit code `2`), records `(truePos, falsePos, falseNeg, trueNeg)` at `setprecision(17)`, computes `-expm1(log(0.05)/N)` cancellation-safely, and supports both `--mode replay` (bit-exact legacy seed matching `0` mismatches across all `131,072` rows) and `--mode independent` (SplitMix64-mixed per-`(pc, case, rep)` seeds, reducing max off-diagonal Pearson correlation across all 8 cases to $0.0222$ for `detected` and $0.0162$ for `longest`).

---

## 2. Theorem 1 — Exact Theory of the Injection–Recovery Model

In `solve.cpp:69–71`, each loop draws independent random variables
$$U = \frac{\ln(X/x_{\min})}{\ln(x_{\max}/x_{\min})} \sim \mathrm{Uniform}(0,1), \qquad Z_1, Z_2 \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0,1), \qquad S \sim \mathrm{Bernoulli}(f),$$
with $x_{\min} = 100$, $x_{\max} = 10000$, censoring $t_{\max}/X = c_c e^{\sigma_c Z_1}$ ($c_c = 5$, $\sigma_c = 0.6$), lifetime $\tau/X = (c_{\mathrm{NG}} X)^S c_{\mathrm{AH}}^{1-S} e^{\sigma_\tau Z_2}$ ($c_{\mathrm{NG}} = 0.002$, $c_{\mathrm{AH}} = 0.2$, $\sigma_\tau = 0.35$), and detection event $D = \{\min(\tau, t_{\max}) > \theta X\}$ ($\theta = 2$).

### Theorem 1(a) (Exact closed-form detection rate & distribution-free symmetry invariance)

Let $\Phi$ and $\phi$ denote the standard normal CDF and PDF, and define $G(u) = u\Phi(u) + \phi(u)$ (so $G'(u) = \Phi(u)$, verified identically by SymPy with residual `0`). Setting $a = \ln(c_{\mathrm{NG}} x_{\min}/\theta)$ and $b = \ln(c_{\mathrm{NG}} x_{\max}/\theta)$, the exact slow-loop detection probability is
$$p_{\mathrm{slow}} = \Phi\!\left(\frac{\ln(c_c/\theta)}{\sigma_c}\right) \cdot \frac{\sigma_\tau}{b - a}\left[G\!\left(\frac{b}{\sigma_\tau}\right) - G\!\left(\frac{a}{\sigma_\tau}\right)\right].$$
Moreover, if $a + b = 0$ — equivalently $\theta / c_{\mathrm{NG}} = \sqrt{x_{\min} x_{\max}}$ — then for **any** continuous scatter law $Z_2$ symmetric about $0$ ($Z_2 \stackrel{d}{=} -Z_2$, independent of its scale $\sigma_\tau > 0$ or tail shape),
$$p_{\mathrm{slow}} = \frac{1}{2}\,\Phi\!\left(\frac{\ln(c_c/\theta)}{\sigma_c}\right).$$

**Proof.** By independence of $(X, Z_2)$ and $Z_1$, $p_{\mathrm{slow}} = \mathbb{P}(c_c e^{\sigma_c Z_1} > \theta)\,\mathbb{E}_X[\mathbb{P}(c_{\mathrm{NG}} X e^{\sigma_\tau Z_2} > \theta \mid X)]$. Letting $Y = \ln(c_{\mathrm{NG}} X/\theta) \sim \mathrm{Uniform}(a, b)$, for Gaussian $Z_2$ the inner expectation is $(b-a)^{-1}\int_a^b \Phi(y/\sigma_\tau)\,\mathrm{d}y = \sigma_\tau (b-a)^{-1}[G(b/\sigma_\tau) - G(a/\sigma_\tau)]$. When $a = -b$, $Y \stackrel{d}{=} -Y$ is symmetric around $0$. For any continuous symmetric distribution $F_{Z_2}(z) + F_{Z_2}(-z) = 1$, letting $h(y) = 1 - F_{Z_2}(-y/\sigma_\tau) = F_{Z_2}(y/\sigma_\tau)$ gives $h(y) + h(-y) = 1$ everywhere, so $\mathbb{E}[h(Y)] = \frac{1}{2}\mathbb{E}[h(Y) + h(-Y)] = \frac{1}{2}$. $\square$

For the archived parameters, $\theta/c_{\mathrm{NG}} = 2/0.002 = 1000 = \sqrt{100 \times 10000}$ holds **exactly** ($a = -\ln 10$, $b = +\ln 10$). Using 100-dps `python-flint` Arb/ACB and 110-dps `mpmath`:
- $p_{\mathrm{cens}} = \Phi(\ln(5/2)/0.6) = 0.93663829354316395\dots$ (`arb_rad = 1.217e-101`),
- $p_{\mathrm{slow}} = \tfrac{1}{2} p_{\mathrm{cens}} = 0.46831914677158198\dots$ (`arb_rad = 6.084e-102`),
- $p_{\mathrm{miss}} = 1 - p_{\mathrm{slow}} = 0.53168085322841802\dots$.

Adaptive Arb/ACB ball quadrature (`acb.integral`) confirms the closed-form formula on 6 test cases ($\sigma_\tau \in \{0.05, 0.35, 1.0, 3.0\}$, asymmetric $\theta = 4.0$, and `2408`-like $c_{\mathrm{NG}} = 0.015$) with max error **`2.729e-100`**, and `mpmath` confirms $p_{\mathrm{slow}}/p_{\mathrm{cens}} = 0.5$ to `0.0` error for Laplace, Uniform, Cauchy, and Logistic scatter laws.

### Theorem 1(b) (Exact false-positive rate and imperfect-efficiency bounds)

For fast loops ($S=0$), $p_{\mathrm{FP}} = \Phi(\ln(c_c/\theta)/\sigma_c)\,\Phi(\ln(c_{\mathrm{AH}}/\theta)/\sigma_\tau) = 2.22083392228\ldots \times 10^{-11}$ (`arb_rad = 3.346e-102`). Expected false positives across all $72{,}089{,}600$ archived loops equal $0.001601$ (observed: **`0`**). With marginal detection rate $p_{\mathrm{det}}(f) = p_{\mathrm{FP}} + (p_{\mathrm{slow}} - p_{\mathrm{FP}}) f$, observing $k = 0$ detections in $N$ i.i.d. trials gives the exact one-sided $(1-\alpha)$ Clopper–Pearson upper bound
$$f_{1-\alpha}(0; N, p_{\mathrm{slow}}, p_{\mathrm{FP}}) = \min\!\left(1,\;\frac{\max\!\left(0,\, 1 - \alpha^{1/N} - p_{\mathrm{FP}}\right)}{p_{\mathrm{slow}} - p_{\mathrm{FP}}}\right).$$
At $\alpha = 0.05$: $N=100$ gives $f_{0.95} = 0.063019$ (vs. ideal $0.029513$, factor $2.1353\times$ weaker); $N=1000$ gives $f_{0.95} = 0.0063872$ (vs. ideal $0.0029912$). For $95\%$ discovery power ($\mathbb{P}(K \ge 1) \ge 0.95$) at $f = 10^{-3}$, $N_{\mathrm{req}} = 6{,}396$ loops (vs. $2{,}995$ ideal).

### Theorem 1(c) (Exact maximum-ratio CDF)

For $M_N = \max_{1 \le i \le N} \min(\tau_i, t_{\max,i})/X_i$, the exact CDF is $F_{M_N}(r; f) = [1 - S_1(r; f)]^N$, where
$$S_1(r; f) = \Phi\!\left(\frac{\ln(5/r)}{0.6}\right)\!\left[f\,\frac{0.35}{\ln 100}\!\left(G\!\left(\frac{\ln(20/r)}{0.35}\right) - G\!\left(\frac{\ln(0.2/r)}{0.35}\right)\right) + (1-f)\,\Phi\!\left(\frac{\ln(0.2/r)}{0.35}\right)\right].$$
Across all 8 archived cases ($16{,}384$ realizations each), Kolmogorov–Smirnov tests give $p \in [0.0273, 0.8751]$ (zero rejections), and all 6 nonzero-$f$ cases match $p_{\mathrm{slow}}$ with $|z| \le 1.20$.

### Theorem 1(d) (Exact CRN correlation matrix)

Under `solve.cpp`'s shared seed `1000003*pc + rep`, loop $i < \min(N_{b_1}, N_{b_2})$ shares $(X_i, t_{\max,i}, U_{\mathrm{slow},i}, Z_{\tau,i})$, yielding $\mathbb{P}(S^{(f_1)}_i = S^{(f_2)}_i = 1) = \min(f_1, f_2)$ and $\mathbb{P}(S^{(f_1)}_i = S^{(f_2)}_i = 0) = 1 - \max(f_1, f_2)$. Hence for total detections $K_{c_1}, K_{c_2}$:
$$\mathrm{Cov}(K_{c_1}, K_{c_2}) = \min(N_{b_1}, N_{b_2})\!\left[\min(f_1, f_2)\,p_{\mathrm{slow}} + (1 - \max(f_1, f_2))\,p_{\mathrm{FP}} - p_{\mathrm{det}}(f_1)\,p_{\mathrm{det}}(f_2)\right].$$
In particular, $\mathrm{Corr}(K_{a,0}, K_{a,1}) = \sqrt{100/1000} = 1/\sqrt{10} \approx 0.31623$. Against the archived 131,072-row matrix on all nonzero-variance cases, $\max|\rho_{\mathrm{emp}} - \rho_{\mathrm{thm}}| = 0.01445$ (within $\sim 1.85\sigma$ of the $1/\sqrt{16384} = 0.00781$ sampling SE).

---

## 3. Theorem 2 — Primary-Source Reanalysis, Non-Exchangeability, and Cosmological Power-Law Bounds

All primary lattice data were parsed programmatically from the arXiv LaTeX sources (`data/literature_tables.json`):
- **Hindmarsh, Lizarraga, Urio & Urrestilla (`arXiv:2103.16248`, `PRD 104, 043519 (2021)`):** Table I balances across all 9 parameter rows ($98 = 53$ infinite $+ 14$ IC $+ 31$ intersection loops). Zero of 31 network loops exceeded $t_{\mathrm{life}}/\ell_{\mathrm{init}} = 0.25$ (mean $0.14 \pm 0.04$). The paper's "rule of three" quotes $3/31 = 0.0968 < 0.1$; the exact one-sided 95% Clopper–Pearson bound is $1 - 0.05^{1/31} = 0.092114$.
- **Baeza-Ballesteros, Copeland, Figueroa & Lizarraga (`arXiv:2408.02364v2`, `PRD 112, 043540 (2025)`):** Table II lists 69 network loops with $\tilde{L}_0 \in [201.3, 4144.3]$, corresponding to $L_0/r_c = \sqrt{2}\tilde{L}_0 \in [284.7, 5860.9]$ (since critical coupling $e^2/\lambda = 2$ gives $m_s = m_g = \sqrt{2\lambda}v$ and $\tilde{L} = \sqrt{\lambda}v L$). Direct OLS and log-log refits reproduce the paper's published numbers: $(c_1, c_2) = (0.2465 \pm 0.0097, 3.4 \pm 18.6)$, $(A, \alpha) = (0.349 \pm 0.077, 0.953 \pm 0.031)$, $(d_1, d_2) = (0.1291 \pm 0.0048, -1.8 \pm 17.8)$, $(B, \beta) = (0.140 \pm 0.036, 0.988 \pm 0.032)$, and $\gamma = \alpha(1-\beta)/\beta = 0.0119$. (Notably, restricting to $L_0/r_c \le 3000$ gives $n = 50$ and $\gamma = 0.0076$, rather than the $\gamma \sim 0.3$ remark in line 467.)

### 3.1 Non-exchangeability and finite-volume wrapping audit

1. **Campaign shift:** In `2408.02364v2`, $\Delta\tau_{\mathrm{dec}}/\tilde{L}_0$ has mean $0.2525 \pm 0.0424$ (min $0.1745$, max $0.3664$), and **$35/69$** ($50.7\%$) loops exceed $0.25$, compared with $0/31$ and $0.14 \pm 0.04$ in `2103.16248`. A two-sample Welch test rejects equal mean lifetime ratios overwhelmingly: $t = 12.76$, $\mathrm{df} = 61.1$, $p = 6.968 \times 10^{-19}$ (ratio of means $1.803\times$), reflecting differing evolution protocols (RD $\to$ Minkowski + extra-fattening vs. pure Minkowski) and length estimators (plaquette vs. Lagrangian-weighted).
2. **Finite-volume wrapping:** **$69/69$** network loops in `2408.02364v2` satisfy $\tilde{L}_0 > \tilde{L}_{\mathrm{B}}$ ($\tilde{L}_0/\tilde{L}_{\mathrm{B}} \in [1.187, 9.608]$). Furthermore, $\Delta\tau_{\mathrm{dec}}/\tilde{L}_0$ correlates strongly and negatively with the wrapping ratio $\tilde{L}_0/\tilde{L}_{\mathrm{B}}$ ($r = -0.5642$, $p = 4.441 \times 10^{-7}$), even though its correlations with $\tilde{L}_0$ ($r = -0.1535$, $p = 0.208$) and $\tilde{L}_{\mathrm{B}}$ ($r = +0.1466$, $p = 0.229$) separately are insignificant. Also $66/69$ loops have $\Delta\tau_{\mathrm{dec}} > 0.75\tilde{L}_{\mathrm{B}}$ and $55/69$ have $\Delta\tau_{\mathrm{dec}} > \tilde{L}_{\mathrm{B}}$ (max $1.989\tilde{L}_{\mathrm{B}}$), showing that the $2\Delta t_{\mathrm{HL}} = \tilde{L}_{\mathrm{B}}$ limit in Sec. II.A bounds the pre-isolation network evolution, not loop tracking.

### 3.2 Hierarchical, step-threshold, and exact power-law vacuousness bounds

- **Pooled vs. single-campaign 95% CL zero-count bounds:** Pooled $0/100$ (assuming exchangeability): $0.029513$; single `2408.02364v2` $0/69$: $0.042487$; single `2103.16248` $0/31$: $0.092114$.
- **Hierarchical Beta–Binomial posterior predictive bounds** for a new campaign ($p_j \sim \mathrm{Beta}(\kappa m, \kappa(1-m))$, uniform prior on $m$, exact marginal likelihood $L(m) = \prod_{j=1}^2 \prod_{r=0}^{n_j-1} (\kappa(1-m)+r)/(\kappa+r)$): $0.029225$ ($\kappa = \infty$), $0.045742$ ($\kappa = 100$), $0.059736$ ($\kappa = 50$), $0.094702$ ($\kappa = 20$), $0.143289$ ($\kappa = 10$), $0.226627$ ($\kappa = 5$), $0.711861$ ($\kappa = 1$). Without exchangeability, no finite-sample bound transfers across campaigns.
- **Step-threshold bounds ($0/69$ sample, $L_0/r_c \ge L_{\mathrm{cut}}$):** $\ge 500$ ($n=67$): $0.043728$; $\ge 1000$ ($n=57$): $0.051199$; $\ge 2000$ ($n=34$): $0.084340$; $\ge 3000$ ($n=19$): $0.145869$; $\ge 4000$ ($n=13$): $0.205817$; $\ge 5000$ ($n=3$): $0.631597$.

**Theorem 2 (Exact power-law vacuousness exponent).** Suppose $f_{\mathrm{NG}}(L) = \min(1, f_{\mathrm{cos}}(L/L_{\mathrm{cos}})^p)$ with $p > 0$ and detection probabilities $p_{\mathrm{det}}(L_i) \in (0, 1]$ at observed lengths $\{L_i\}_{i=1}^{69}$ satisfying $L_i < L_{\mathrm{cos}}$. Because $g(p) = \sum_{i=1}^{69} \ln(1 - p_{\mathrm{det}}(L_i)(L_i/L_{\mathrm{cos}})^p)$ is strictly increasing in $p$ with $\lim_{p \to \infty} g(p) = 0$, the exact zero-count $(1-\alpha)$ upper bound reaches the trivial ceiling $f_{\mathrm{NG}}(L_{\mathrm{cos}}) = 1$ precisely when $p \ge p_{\mathrm{vac}}(L_{\mathrm{cos}})$, the unique root of
$$\prod_{i=1}^{69}\left(1 - p_{\mathrm{det}}(L_i)\left(\frac{L_i}{L_{\mathrm{cos}}}\right)^{p_{\mathrm{vac}}}\right) = \alpha.$$

At $\alpha = 0.05$ with ideal $p_{\mathrm{det}} = 1$ (and, in parentheses, under the `solve.cpp`-like $0.002 x^2$ censoring model with $p_{\mathrm{det}}(L_i) < 1$):

| Target $L_{\mathrm{cos}}/r_c$ | $p_{\mathrm{vac}}$ (ideal) | $p_{\mathrm{vac}}$ (censored) | $f_{0.95}$ ($p=0.10$) | $f_{0.95}$ ($p=0.25$) |
| --- | ---: | ---: | ---: | ---: |
| $10^6$ | $0.5133$ | $0.4815$ | $0.0793$ | $0.2006$ |
| $10^{10}$ | $0.2047$ | $0.1894$ | $0.1992$ | $1.0$ |
| $10^{15}$ | $0.1172$ | $0.1079$ | $0.6300$ | $1.0$ |
| $10^{20}$ | $0.0821$ | $0.0754$ | $1.0$ | $1.0$ |
| $10^{30}$ | $0.0513$ | $0.0471$ | $1.0$ | $1.0$ |
| $10^{40}$ | $0.0374$ | $0.0342$ | $1.0$ | $1.0$ |
| $10^{50}$ | $0.0294$ | $0.0269$ | $1.0$ | $1.0$ |

(All ideal $p_{\mathrm{vac}}$ roots satisfy the survival identity to residual $\le 1.29 \times 10^{-15}$.) Even a mild growth exponent $p \ge 0.083$ leaves $f_{\mathrm{NG}}(10^{20} r_c)$ completely unconstrained ($f_{\mathrm{NG}} = 1$ allowed at 95% CL).

---

## 4. Theorem 3 — GW-Energy Dominance Threshold and Detectability Gap

In `2408.02364v2` conventions, $\mu = \pi v^2$ and $G = (8\pi m_{\mathrm{p}}^2)^{-1}$ imply $(v/m_{\mathrm{p}})^2 = 8 G\mu$. Network loops emit gravitational waves and particles at the scale-invariant ratio (line 555)
$$r_{\mathrm{AH}} \equiv \frac{P_{\mathrm{GW}}^{\mathrm{AH}}}{P_{\mathrm{part}}^{\mathrm{AH}}} = \frac{54 \pm 16}{7.8 \pm 0.3}\left(\frac{v}{m_{\mathrm{p}}}\right)^2 = (55.38 \pm 16.55)\,G\mu.$$
For cosmological loops exceeding the artificial critical length $L > L_{\mathrm{crit}} \approx 2.8\,r_c (v/m_{\mathrm{p}})^{-2}$, a Nambu–Goto-like loop loses nearly all its rest energy $\mu L$ into GWs, whereas a linear-lived network loop loses only a fraction $r_{\mathrm{AH}}/(1 + r_{\mathrm{AH}})$ into GWs.

**Theorem 3 (Single-loop GW-energy crossover).** Neglecting the additional cosmological redshift enhancement from delayed decay of long-lived loops (which makes the true stochastic-background threshold even smaller in radiation domination), a rare fraction $f_{\mathrm{NG}}$ of Nambu–Goto-like loops radiates more total GW energy than the $(1 - f_{\mathrm{NG}})$ bulk Abelian–Higgs population whenever
$$f_{\mathrm{NG}} > f_{\mathrm{NG},E}^*(G\mu) = \frac{r_{\mathrm{AH}}}{1 + r_{\mathrm{AH}}} \approx 55.38\,G\mu \qquad (L > L_{\mathrm{crit}}).$$
Excluding $f_{\mathrm{NG},E}^*$ at 95% CL from zero detections requires $N_{\mathrm{req}} = \lceil \ln 0.05 / \ln(1 - p_{\mathrm{slow}} f_{\mathrm{NG},E}^*) \rceil$:
- At the CMB bound $G\mu = 10^{-7}$: $f_{\mathrm{NG},E}^* = 5.538 \times 10^{-6}$, requiring $N_{\mathrm{req}} = 540{,}898$ ideal loops ($1{,}154{,}979$ at $p_{\mathrm{slow}} = 0.4683$) — **$5{,}409\times$** larger than the pooled 100-loop sample.
- At $G\mu = 10^{-10}$ (Nambu–Goto PTA scale): $f_{\mathrm{NG},E}^* = 5.538 \times 10^{-9}$, requiring $N_{\mathrm{req}} = 5.409 \times 10^8$ ideal loops ($1.155 \times 10^9$ at $p_{\mathrm{slow}} = 0.4683$).
- Even at the much looser `2103.16248` CMB/NANOGrav threshold $f_{\mathrm{NG}} = 10^{-3}$, ruling it out at 95% CL requires $N_{\mathrm{req}} = 2{,}995$ ideal loops ($6{,}396$ at $p_{\mathrm{slow}} = 0.4683$).

---

## 5. Primary-Source Audit and Verbatim Upstream Errata

Direct programmatic inspection of the downloaded arXiv LaTeX sources identified the following concrete issues:

1. **`arXiv:2408.02364v2` (`PRD 112, 043540 (2025)`):**
   - **Table I (`tab:artificialIC`) Type II copy-paste duplication (lines 623–628 vs. 634–639):** All **$6/6$** printed Type II rows (`L_B = 126..252`, `L_av0 = 213.8..408.5`, `E_av0 = 480.7..936.3`, `dt_dec = 1088.4..4382.9`) are **byte-for-byte identical** to the six Type I `(v1=0.3, v2=0.6)` rows, contradicting the text statement that Type II loops are much smaller than Type I loops at the same box size (line 396) and yielding power-law refit $(A \times 10^3, \alpha) = (11.83 \pm 2.49, 2.134 \pm 0.037)$ instead of the reported Type II fit $(33 \pm 12, 1.97 \pm 0.07)$ (line 470).
   - **Lorentz factor typo (line 266):** Printed as `$\gamma_1=(1-v_1^2)^{1/2}$` instead of `$(1-v_1^2)^{-1/2}$`.
   - **Order-of-magnitude rounding in conclusions (lines 555, 573, 587):** Eq. (555) gives $(54/7.8)(v/m_{\mathrm{p}})^2 = (6.92 \pm 2.07)(v/m_{\mathrm{p}})^2$ (so at $v_{\mathrm{CMB}} = 10^{-3} m_{\mathrm{p}}$, $P_{\mathrm{part}}/P_{\mathrm{GW}} = 1.44 \times 10^5$), whereas line 573 rounds the coefficient to `5` and line 587 writes `10^6 (v/v_CMB)^{-2}`.
   - **Subset $\gamma$ discrepancy (line 467):** Restricting the 69-row Table II to $L_0/r_c \le 3000$ ($n = 50$) yields $\gamma = 0.0076$, not `~0.3`.
   - *(Verified NOT to be bugs:)* Line 467's formula $\gamma = \alpha(1-\beta)/\beta$ is algebraically exact, and line 536's `66 ± 7` correctly equals $\sqrt{2} \times (47 \pm 5)$ from line 472.
2. **`arXiv:2305.08155v2` (`EPJC 85, 1121 (2025)`, I. Rybak):**
   - **Dimensional inversion of $M^{\pm 1/2}$ in cusp decay (lines 509, 512–513, 515):** Eq. (509) correctly gives dimensionless $\Gamma(\ell) \approx \Gamma_0 (M/(4\pi))^{-0.53} \ell^{-0.53}$. However, rounding $-0.53 \to -1/2$ in natural units ($[M]=m$, $[\ell]=[\tau]=m^{-1}$), SymPy confirms:
     - Eq. (512) prints $-\Gamma_0 \sqrt{M}/(2\sqrt{\ell\pi})$ (dimension `m`, wrong by factor **`M`**) instead of $-\Gamma_0/(2\sqrt{\pi M \ell})$ (dimensionless);
     - Eq. (513) carries the same $\sqrt{M/\pi}$ inversion;
     - Eq. (515) prints $\tau^* = \frac{4\ell^{3/2}}{3\Gamma_0}\sqrt{\pi/M}$ (dimension `m^{-2}`, wrong by factor **`1/M`**) instead of $\frac{4\ell^{3/2}}{3\Gamma_0}\sqrt{\pi M}$ (dimension `m^{-1}`).
   - **Cuspless normalization note (lines 467 vs. 471):** With $\mu_0 = \pi\eta^2$ (matching the cusp factor of $4\pi$), $\Gamma(\ell) = 4\pi\Gamma_0/(M\ell)$ yields $\mathrm{d}\ell/\mathrm{d}\tau = -4\Gamma_0/(M\ell)$ rather than $-4\pi\Gamma_0/(M\ell)$.
   - **Duplicate LaTeX label:** `\label{Fig2}` appears on both Fig. 2 and Fig. 3 (lines 506, 538).
3. **`arXiv:2103.16248` (`PRD 104, 043519 (2021)`):**
   - **Lattice size typo (lines 685, 691):** Text and Fig. 6 caption write `$N=2028$` instead of `$N=2048$` (cf. Table I lines 662–663).
