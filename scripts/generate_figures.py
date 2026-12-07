#!/usr/bin/env python3
"""Generate 3 publication-grade 300-DPI figures for:
  quantum-mixed-state-grassmannian-antidistinguishability
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "stix",
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "figure.dpi": 300,
})

L_C1 = 0.20683329
L_R1 = 0.5 * L_C1


def make_fig1() -> None:
    qs = np.arange(1, 13)
    s_wall = np.ones_like(qs, dtype=float)
    ch_wall = 1.0 / np.sqrt(qs)
    uh_wall = 1.0 / qs
    n3_wall = 1.0 / (2.0 * qs)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))

    # Panel (a): Quantized asymptotic walls vs rank q
    ax1.plot(qs, s_wall, "D-", color="#7c3aed", lw=2.1, ms=5.0, label=r"Spectral $s_{\max,\mathrm{opt}} \to 1$ (unquantized)")
    ax1.plot(qs, ch_wall, "s-", color="#2563eb", lw=2.1, ms=4.8, label=r"Chordal $c_{\mathrm{HS,opt}} \to 1/\sqrt{q}$ (quantized)")
    ax1.plot(qs, uh_wall, "o-", color="#059669", lw=2.2, ms=5.0, label=r"Uhlmann $F_{\mathrm{opt}} \to 1/q$ (quantized)")
    ax1.plot(qs, n3_wall, "^--", color="#d97706", lw=1.6, ms=4.4, label=r"$n=3$ ceiling $F_{\mathrm{opt}}(3; q) \leq 1/(2q)$")

    ax1.annotate(
        r"Pure-state limit ($q=1$):" + "\n" + r"all 3 metrics coincide at $1$",
        xy=(1.0, 1.0), xytext=(2.8, 0.84),
        arrowprops=dict(arrowstyle="->", color="#0f172a", lw=1.2),
        fontsize=8.0, color="#0f172a",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fefce8", ec="#ca8a04", alpha=0.95),
    )

    ax1.set_title(r"(a) Quantized Asymptotic Threshold Walls on $\mathrm{Gr}(q, \mathbb{F}^d)$")
    ax1.set_xlabel(r"State rank / subspace dimension $q$")
    ax1.set_ylabel(r"Asymptotic threshold (as $n \to \infty$)")
    ax1.set_xlim(0.6, 12.4)
    ax1.set_ylim(0.0, 1.12)
    ax1.set_xticks(qs)
    ax1.legend(loc="center right", bbox_to_anchor=(0.98, 0.56), frameon=True, framealpha=0.95)

    # Panel (b): Sharp bifurcation of asymptotic 1/ln n rate constants
    q2 = np.arange(1, 11)
    u_spec_C = q2.astype(float)
    l_spec_C = q2 * L_C1
    u_uh_C = np.ones_like(q2, dtype=float)
    l_uh_C = np.full_like(q2, L_C1, dtype=float)

    ax2.plot(q2, u_spec_C, "D-", color="#7c3aed", lw=2.1, ms=4.8, label=r"Spectral upper $U_{s_{\max}}^{\mathbb{C}}(q) = q$")
    ax2.plot(q2, l_spec_C, "o--", color="#6d28d9", lw=1.8, ms=4.3, label=r"Spectral lower $L_{s_{\max}}^{\mathbb{C}}(q) = q\,L^{\mathbb{C}}(1)$ (Stiefel)")
    ax2.fill_between(q2, l_spec_C, u_spec_C, color="#8b5cf6", alpha=0.14)

    ax2.plot(q2, u_uh_C, "s-", color="#059669", lw=2.2, ms=4.8, label=r"Uhlmann/Chordal upper: $1$ (rank-free!)")
    ax2.plot(q2, l_uh_C, "^--", color="#047857", lw=1.7, ms=4.3, label=r"Uhlmann/Chordal lower: $L^{\mathbb{C}}(1) \approx 0.207$")
    ax2.fill_between(q2, l_uh_C, u_uh_C, color="#10b981", alpha=0.18)

    ax2.annotate(
        r"At $q \geq 5$: $L_{s_{\max}}^{\mathbb{C}}(q) > 1$" + "\n(strictly separates from Uhlmann!)",
        xy=(5.0, 5.0 * L_C1), xytext=(4.8, 3.3),
        arrowprops=dict(arrowstyle="->", color="#6d28d9", lw=1.2),
        fontsize=8.0, color="#4c1d95", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#f5f3ff", ec="#7c3aed", alpha=0.95),
    )

    ax2.set_title(r"(b) Bifurcation of Complex $\Theta(1/\ln n)$ Rates (All Ratios $< 4.835$)")
    ax2.set_xlabel(r"State rank / subspace dimension $q$")
    ax2.set_ylabel(r"Rescaled $(\ln n)$ rate constant ($\mathbb{C}$; $\mathbb{R}$ is exact $\frac{1}{2}$)")
    ax2.set_xlim(0.6, 10.4)
    ax2.set_ylim(0.0, 10.8)
    ax2.set_xticks(q2)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_quantized_walls_and_metric_bifurcation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))

    # Panel (a): Rank r >= 2 elimination curve Tr(Pi_i Pi_j) >= 2 - 4 d_C (q-1) / (eta * ln n) at fixed eta = 0.25
    ln_n = np.linspace(10.0, 180.0, 400)
    eta_fixed = 0.25
    colors = ["#2563eb", "#059669", "#d97706", "#dc2626"]
    for q, col in zip([2, 3, 4, 5], colors):
        lb = 2.0 - (4.0 * 2.0 * (q - 1)) / (eta_fixed * ln_n)
        ax1.plot(ln_n, lb, "-", color=col, lw=2.0, label=rf"$q = {q}$ ($\eta = 0.25$, $\mathbb{{C}}$)")

    ax1.axhline(1.0, color="#111827", ls="--", lw=1.5, label=r"Uhlmann/Chordal wall $\mathrm{Tr}(\Pi_i\Pi_j) = 1$")
    ax1.axhline(10.0 / 9.0, color="#0d9488", ls="-.", lw=1.4, label=r"Finite-$n$ proved floor $10/9 \approx 1.11$ ($M_n^2/(2\ln n) > 0.9$)")
    ax1.axhline(1.2, color="#059669", ls=":", lw=1.4, label=r"Asymptotic $\eta_n$ limit $6/5 = 1.2$ ($M_n^2/(2\ln n) \to 1$)")
    ax1.axhspan(1.0, 2.05, color="#10b981", alpha=0.08)

    ax1.annotate(
        r"Forbidden $\lambda_1 < 1 - \eta$ zone" + "\n" + r"($\mathrm{Tr}(\Pi_i\Pi_j) > 1 \Rightarrow F > 1/q$)",
        xy=(45, 1.35), xytext=(15, 1.56),
        fontsize=7.9, color="#065f46", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ecfdf5", ec="#059669", alpha=0.95),
    )

    ax1.set_title(r"(a) Spectral Concentration: Eliminating $\lambda_1 < 1 - \eta$ (Thms 1–2)")
    ax1.set_xlabel(r"Ensemble log-scale $\ln n$")
    ax1.set_ylabel(r"Leading-order overlap bound $\mathrm{Tr}(\Pi_{V_i}\Pi_{V_j})$")
    ax1.set_xlim(10, 180)
    ax1.set_ylim(-0.2, 2.05)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=6.9)

    # Panel (b): Empirical Stiefel lifting amplification of 1 - s_max vs rank q
    rng = np.random.default_rng(202613)
    D = 120
    gamma = 1e-3
    qs = np.arange(1, 9)
    emp_R = []
    emp_C = []
    b2_curve = (qs * (1.0 - gamma)) / (qs * (1.0 - gamma) + D)
    for q in qs:
        b = math.sqrt((q * (1.0 - gamma)) / (q * (1.0 - gamma) + D))
        a = math.sqrt(1.0 - b * b)
        # Sample 18 random Stiefel frames and compute min(1 - s_max)
        for field, lst in [("R", emp_R), ("C", emp_C)]:
            Vs = []
            for _ in range(18):
                M = rng.standard_normal((D, q)) if field == "R" else (rng.standard_normal((D, q)) + 1j * rng.standard_normal((D, q)))
                U, _ = np.linalg.qr(M)
                Vs.append(np.vstack([a * np.eye(q), b * U]))
            max_s = 0.0
            for i in range(len(Vs)):
                for j in range(i + 1, len(Vs)):
                    sv = float(np.linalg.svd(Vs[i].conj().T @ Vs[j], compute_uv=False)[0])
                    if sv > max_s:
                        max_s = sv
            lst.append(1.0 - max_s)

    ax2.plot(qs, b2_curve, "k--", lw=1.6, label=r"Contraction $b^2 = \frac{q(1-\gamma)}{q(1-\gamma)+D}$ ($D=120, \gamma=10^{-3}$)")
    ax2.plot(qs, emp_C, "D-", color="#2563eb", lw=2.1, ms=5.0, label=r"Haar Stiefel $\mathrm{St}(q, \mathbb{C}^{120})$ ($n=18$)")
    ax2.plot(qs, emp_R, "s-", color="#059669", lw=2.1, ms=5.0, label=r"Haar Stiefel $\mathrm{St}(q, \mathbb{R}^{120})$ ($n=18$)")

    ax2.annotate(
        r"Linear-in-$q$ growth of" + "\n" + r"spectral gap $1 - s_{\max}$!",
        xy=(6, emp_C[5]), xytext=(1.5, 0.048),
        arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.2),
        fontsize=8.1, color="#1e3a8a", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#eff6ff", ec="#2563eb", alpha=0.95),
    )

    ax2.set_title(r"(b) Haar Stiefel Lifting Amplification of $1 - s_{\max}$ (Theorem 3)")
    ax2.set_xlabel(r"Subspace rank $q$")
    ax2.set_ylabel(r"Realized spectral gap $1 - \max_{i\neq j} s_{\max}(V_i, V_j)$")
    ax2.set_xlim(0.6, 8.4)
    ax2.set_ylim(0.0, 0.072)
    ax2.set_xticks(qs)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_rank_r_ge_2_elimination_and_stiefel_lifting.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35))

    # Panel (a): General non-uniform mixed-state alpha-wall at n = 10^6 with exact jump at alpha = 1/2
    ln_n6 = math.log(1e6)
    a_lo = np.linspace(0.04, 0.50, 120)
    ub_lo = a_lo * (1.0 - L_C1 / ln_n6)
    lb_lo = a_lo * (1.0 - 1.0 / ln_n6)

    a_hi = np.linspace(0.5001, 1.00, 120)
    wall_hi = np.ones_like(a_hi)
    ub_hi = np.full_like(a_hi, 1.0 - L_C1 / ln_n6)
    lb_hi = np.full_like(a_hi, 1.0 - 1.0 / ln_n6)

    ax1.plot(a_lo, a_lo, "k-", lw=2.0, label=r"Wall: $\alpha$ on $(0, \frac{1}{2}]$, $1$ on $(\frac{1}{2}, 1]$")
    ax1.plot(a_hi, wall_hi, "k-", lw=2.0)
    ax1.plot([0.5, 0.5], [0.5, 1.0], "k:", lw=1.2)
    ax1.plot(a_lo, ub_lo, "--", color="#2563eb", lw=1.6, label=r"Leading upper $\alpha(1 - L^{\mathbb{C}}(1)/\ln n)$ ($n=10^6$)")
    ax1.plot(a_hi, ub_hi, "--", color="#2563eb", lw=1.6)
    ax1.plot(a_lo, lb_lo, "-.", color="#059669", lw=1.6, label=r"Leading lower $\alpha(1 - 1/\ln n)$ ($n=10^6$)")
    ax1.plot(a_hi, lb_hi, "-.", color="#059669", lw=1.6)
    ax1.fill_between(a_lo, lb_lo, ub_lo, color="#10b981", alpha=0.20, label=r"Leading-order asymptotic corridor")
    ax1.fill_between(a_hi, lb_hi, ub_hi, color="#10b981", alpha=0.20)

    # Mark quantized uniform ranks alpha = 1/q and open circle at (0.5, 1.0)
    q_marks = np.array([1, 2, 3, 4, 5])
    a_marks = 1.0 / q_marks
    ax1.plot(a_marks, a_marks, "o", color="#dc2626", ms=5.8, zorder=6, label=r"Uniform rank-$q$ states ($\alpha = 1/q$)")
    ax1.plot([0.5], [1.0], "o", mfc="white", mec="#111827", mew=1.5, ms=5.5, zorder=6)

    ax1.annotate(
        r"Pure-state snap ($\alpha > \frac{1}{2}$):" + "\n" + r"$\lfloor 1/\alpha\rfloor = 1 \Rightarrow F_{\mathrm{opt}} = c_{\mathrm{opt}} \to 1$",
        xy=(0.68, 0.96), xytext=(0.47, 0.24),
        arrowprops=dict(arrowstyle="->", color="#111827", lw=1.2),
        fontsize=7.8, color="#111827", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fefce8", ec="#ca8a04", alpha=0.95),
    )

    ax1.set_title(r"(a) General Mixed-State $\alpha$-Wall ($\lambda_{\min}^+(\rho_i) \geq \alpha$, Thm 4a)")
    ax1.set_xlabel(r"Minimum nonzero eigenvalue floor $\alpha = \min_i \lambda_{\min}^+(\rho_i)$")
    ax1.set_ylabel(r"Uhlmann-fidelity threshold $F_{\mathrm{opt}}^{\mathbb{C}}(n; \alpha)$")
    ax1.set_xlim(0.0, 1.05)
    ax1.set_ylim(0.0, 1.08)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.9)

    # Panel (b): Welch-Grassmannian chordal ceiling at full-spark collapse d <= q*k
    ns = np.arange(2, 26)
    for k, col, mk in [(1, "#dc2626", "o"), (2, "#2563eb", "s"), (3, "#059669", "D"), (5, "#d97706", "^")]:
        n_valid = ns[ns > k]
        w_bound = np.sqrt((n_valid - k) / (k * (n_valid - 1.0)))
        ax2.plot(n_valid, w_bound, f"{mk}-", color=col, lw=1.9, ms=4.2, label=rf"$k = {k}$ ($d \leq {k}q$, floor $\to 1/\sqrt{{{k}}}$)")

    ax2.annotate(
        r"Universal lower floor (rank-free!):" + "\n" + r"$c_{\mathrm{HS,opt}} \geq \sqrt{\frac{n-k}{k(n-1)}}$ ($d \leq qk$)",
        xy=(14, math.sqrt(12 / 26)), xytext=(10.2, 0.77),
        arrowprops=dict(arrowstyle="->", color="#1e3a8a", lw=1.2),
        fontsize=7.9, color="#1e3a8a", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#eff6ff", ec="#2563eb", alpha=0.95),
    )

    ax2.set_title(r"(b) Welch–Grassmannian Lower Floor ($d \leq qk$, Thm 4c)")
    ax2.set_xlabel(r"Number of subspaces $n$")
    ax2.set_ylabel(r"Welch–Grassmannian lower floor on $\max\, c_{\mathrm{HS}}$")
    ax2.set_xlim(1.5, 25.5)
    ax2.set_ylim(0.15, 1.08)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_nonuniform_mixed_states_and_grassmannian_collapse.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    print("FIGURES_GENERATED=3")


if __name__ == "__main__":
    main()
