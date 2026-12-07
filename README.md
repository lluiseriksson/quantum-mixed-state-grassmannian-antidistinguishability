# Quantized $1/q$ Uhlmann-Fidelity and $1/\sqrt{q}$ Chordal Phase Transitions, Exact Linear-in-$q$ Spectral Overlap Law, and General Mixed-State Thresholds for Quantum Antidistinguishability on Grassmannians $\mathrm{Gr}(q, \mathbb{F}^d)$

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

100% self-contained manuscript (zero external preprint dependencies!), constructive zero-import Lean 4.36.0 formalization (`30/30` theorems, `0 sorry`, `0 Classical.choice`), AST-pure zero-float exact-$\mathbb{Q}$ verification suite (`C01–C16`), adversarial `pytest` suite, and reproducible 300-DPI figures.

## Headline Results

For rank-$q$ mixed quantum states $\rho_i = \frac{1}{q}\Pi_{V_i}$ ($V_i \in \mathrm{Gr}(q, \mathbb{F}^d)$, $\mathbb{F} \in \{\mathbb{R}, \mathbb{C}\}$, $d_{\mathbb{R}} = 1$, $d_{\mathbb{C}} = 2$), the pure-state paradigm $\lim_{n\to\infty} c_{\mathrm{opt}}^{\mathbb{F}}(n) = 1$ bifurcates sharply across the three canonical Grassmannian overlap metrics:

1. **Exact Quantized $\frac{1}{q}$ Uhlmann-Fidelity & $\frac{1}{\sqrt{q}}$ Chordal Phase Transitions (Rank-Independent Constant-$1$ Corridor!):**
   $$\lim_{n\to\infty} F_{\mathrm{opt}}^{\mathbb{F}}(n; q) = \frac{1}{q}, \qquad \lim_{n\to\infty} c_{\mathrm{HS,opt}}^{\mathbb{F}}(n; q) = \frac{1}{\sqrt{q}},$$
   with completely **rank-independent** two-sided corridors (pinned within **$< 4.835\times$** for EVERY $q \ge 1$ via universal rank-$1$ spectral concentration $\lambda_1 \ge 1 - \eta_n$ at $\eta_n = \frac{5 d_{\mathbb{F}}(q-1)}{\ln n}$!):
   $$L^{\mathbb{F}}(1) \le \liminf_{n\to\infty}(\ln n)\bigl(1 - q\,F_{\mathrm{opt}}^{\mathbb{F}}(n; q)\bigr) \le \limsup_{n\to\infty}(\ln n)\bigl(1 - q\,F_{\mathrm{opt}}^{\mathbb{F}}(n; q)\bigr) \le \frac{d_{\mathbb{F}}}{2}.$$
2. **Sharp Bifurcation — Exact Two-Sided Linear-in-$q$ Spectral-Overlap Law (Haar Stiefel Lifting):**
   For the maximum principal cosine $s_{\max}(V_i, V_j) = \|\Pi_{V_i}\Pi_{V_j}\|_{\mathrm{op}}$, $\lim_{n\to\infty} s_{\max,\mathrm{opt}}^{\mathbb{F}}(n; q) = 1$ and **both** asymptotic endpoints grow strictly linearly in $q$:
   $$q\,L^{\mathbb{F}}(1) \le \liminf_{n\to\infty}(\ln n)\bigl(1 - s_{\max,\mathrm{opt}}^{\mathbb{F}}(n; q)\bigr) \le \limsup_{n\to\infty}(\ln n)\bigl(1 - s_{\max,\mathrm{opt}}^{\mathbb{F}}(n; q)\bigr) \le \frac{d_{\mathbb{F}}}{2}\,q,$$
   keeping the corridor width ratio strictly invariant at **$< 4.835\times$** across all ranks $q \ge 1$!
3. **General Non-Uniform Mixed States ($\lambda_{\min}^+(\rho_i) \ge \alpha$):** Exact quantized fidelity wall $\lim_{n\to\infty} F_{\mathrm{opt}}^{\mathbb{F}}(n; \alpha) = \alpha$ on $\alpha \in (0, \frac{1}{2}] \cup \{1\}$ with universal corridor $\alpha(1 - \Theta(1/\ln n))$, and an exact discontinuous pure-state jump to $1$ on $\alpha \in (\frac{1}{2}, 1)$ (where $\lfloor 1/\alpha\rfloor = 1$ enforces purity!).
4. **Hyperplane Radial Isotropy Duality ($d = q + 1$) & Full-Spark Grassmannian $k$-Collapse ($d \le q k$):** Exact Parseval-frame characterization at $d = q + 1$, exact non-antidistinguishability for every triple of $q$-hyperplanes with non-orthogonal normals, and the rank-independent Welch–Grassmannian lower floor $c_{\mathrm{HS,opt}}^{\mathbb{F}}(n,k;q;d\le qk) \ge \sqrt{\frac{n-k}{k(n-1)}}$ at $d \le q k$.
