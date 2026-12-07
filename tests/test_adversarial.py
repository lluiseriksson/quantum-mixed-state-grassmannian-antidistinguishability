#!/usr/bin/env python3
"""Adversarial numerical, Monte Carlo, Stiefel-lifting, and structural test suite for:
  quantum-mixed-state-grassmannian-antidistinguishability
"""

from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import verify_mixed_grassmannian_antidist as vmod


# ---------------------------------------------------------------------------
# 1. Exact-Q Verifier & Lean 4 Integrity
# ---------------------------------------------------------------------------

def test_exact_q_verifier_all_16_checks_and_ast_clean():
    vmod.main()
    manifest = json.loads((ROOT / "MANIFEST.json").read_text(encoding="utf-8"))
    assert manifest["all_verified"] is True
    assert manifest["ast_clean"] is True
    assert manifest["checks_passed"] == 16
    assert manifest["checks_total"] == 16


def test_lean_file_contains_30_theorems_and_zero_sorry():
    lean_path = ROOT / "lean" / "QuantumMixedGrassmannianAntidist.lean"
    src = lean_path.read_text(encoding="utf-8")
    thms = re.findall(r"^\s*theorem\s+(thm\d+_[A-Za-z0-9_]+)", src, flags=re.M)
    assert len(thms) == 30, f"Expected 30 theorems, found {len(thms)}"
    assert len(set(thms)) == 30
    body = src.split("namespace ", 1)[1]
    assert "sorry" not in body.lower()
    assert not re.search(r"^\s*axiom\s+", body, flags=re.M)


# ---------------------------------------------------------------------------
# 2. Theorem 1: Exact Subspace Overlap Identity (Real & Complex, Arbitrary S)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("field", ["R", "C"])
@pytest.mark.parametrize("r", [1, 2, 3, 4])
def test_exact_subspace_overlap_inequality_theorem1(field: str, r: int):
    rng = np.random.default_rng(20261300 + r * 19 + (0 if field == "R" else 7))
    m = 16
    for _ in range(80):
        lams = rng.dirichlet(np.ones(r))
        Lam_half = np.diag(np.sqrt(lams))
        if field == "R":
            Y1 = rng.standard_normal((m, r)) * 0.25
            Y2 = Y1 + rng.standard_normal((m, r)) * 0.08
        else:
            Y1 = (rng.standard_normal((m, r)) + 1j * rng.standard_normal((m, r))) * 0.20
            Y2 = Y1 + (rng.standard_normal((m, r)) + 1j * rng.standard_normal((m, r))) * 0.06
        Phi1 = np.vstack([Lam_half, Y1])
        Phi2 = np.vstack([Lam_half, Y2])
        Q1, _ = np.linalg.qr(Phi1)
        Q2, _ = np.linalg.qr(Phi2)
        svals = np.linalg.svd(Q1.conj().T @ Q2, compute_uv=False)
        tr_prod = float(np.sum(svals ** 2))
        nuc_norm = float(np.sum(svals))
        weighted_diff_sq = float(np.sum((np.abs(Y1 - Y2) ** 2) / lams[None, :]))
        assert nuc_norm >= tr_prod - 1e-12
        assert tr_prod >= r - weighted_diff_sq - 1e-12
        # Also verify exact unit-vector bound at r = 1:
        if r == 1:
            s1 = float(svals[0])
            chord_sq = float(np.linalg.norm(Q1[:, 0] - Q2[:, 0]) ** 2)
            assert chord_sq <= weighted_diff_sq + 1e-12
            assert 1.0 - s1 <= 0.5 * weighted_diff_sq + 1e-12


# ---------------------------------------------------------------------------
# 3. Theorem 2: Orthogonal-Padding Lift & Rank r>=2 Elimination
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("q", [1, 2, 3, 5, 8])
def test_orthogonal_padding_lift_exact_metrics(q: int):
    rng = np.random.default_rng(13001 + q)
    # Build 4 pure states in C^4 with controlled pairwise overlaps, then pad orthogonally to rank q:
    d0 = 4
    n = 4
    A = rng.standard_normal((d0, n)) + 1j * rng.standard_normal((d0, n))
    A /= np.linalg.norm(A, axis=0, keepdims=True)
    d = d0 + n * (q - 1)
    bases = []
    for i in range(n):
        cols = np.zeros((d, q), dtype=complex)
        cols[:d0, 0] = A[:, i]
        for s in range(q - 1):
            cols[d0 + i * (q - 1) + s, 1 + s] = 1.0
        assert np.allclose(cols.conj().T @ cols, np.eye(q), atol=1e-12)
        bases.append(cols)
    for i in range(n):
        for j in range(i + 1, n):
            pure_ov = abs(complex(A[:, i].conj() @ A[:, j]))
            svals = np.linalg.svd(bases[i].conj().T @ bases[j], compute_uv=False)
            F_uh = float(np.mean(svals))
            c_HS = math.sqrt(float(np.mean(svals ** 2)))
            s_max = float(svals[0])
            assert abs(F_uh - pure_ov / q) < 1e-12
            assert abs(c_HS - pure_ov / math.sqrt(q)) < 1e-12
            assert abs(s_max - pure_ov) < 1e-12


@pytest.mark.parametrize("dF", [1, 2])
@pytest.mark.parametrize("q", [2, 3, 5, 10])
def test_rank_ge_2_elimination_eta_n_numerical(dF: int, q: int):
    # At ln n = 15 * dF * (q - 1), verify eta_n < 1/2 and r >= 2 overlap strictly > 1:
    lnN = 15.0 * dF * (q - 1)
    eta = 5.0 * dF * (q - 1) / lnN
    assert eta < 0.5
    lam2_lb = eta / (q - 1)
    tr_lb = 2.0 - (4.0 * dF / lnN) / lam2_lb
    assert abs(tr_lb - 1.2) < 1e-12
    assert tr_lb > 1.0


# ---------------------------------------------------------------------------
# 4. Theorem 3: Haar Stiefel Lifting & Exact Dual Witness Certificate
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("field", ["R", "C"])
@pytest.mark.parametrize("q", [2, 3, 4])
def test_stiefel_lifting_exact_dual_witness_non_antidistinguishable(field: str, q: int):
    """Explicitly construct V_i = range([sqrt(1-b^2) I_q; b U_i]) with b^2 = q(1-gamma)/(q(1-gamma)+D)
    and verify directly that Z = (1/q) I_q oplus (-(1-gamma)/D) I_D satisfies:
      (i) Tr(Z) = gamma > 0,
      (ii) Pi_{V_i^perp} Z Pi_{V_i^perp} <= 0 for EVERY i (proving unconditional non-1-antidistinguishability!),
      (iii) s_max(V_i, V_j) <= (1 - b^2) + b^2 * ||U_i^* U_j||_op!"""
    rng = np.random.default_rng(13300 + q * 13 + (0 if field == "R" else 1))
    D = 20
    gamma = 0.02
    b2 = (q * (1.0 - gamma)) / (q * (1.0 - gamma) + D)
    b = math.sqrt(b2)
    a = math.sqrt(1.0 - b2)
    d = q + D

    Z = np.diag([1.0 / q] * q + [-(1.0 - gamma) / D] * D)
    assert abs(float(np.trace(Z)) - gamma) < 1e-12
    assert float(np.trace(Z)) > 0.0

    Us = []
    Vs = []
    for _ in range(12):
        if field == "R":
            M = rng.standard_normal((D, q))
        else:
            M = rng.standard_normal((D, q)) + 1j * rng.standard_normal((D, q))
        U, _ = np.linalg.qr(M)
        V = np.vstack([a * np.eye(q), b * U])
        assert np.allclose(V.conj().T @ V, np.eye(q), atol=1e-12)
        Pi_perp = np.eye(d) - V @ V.conj().T
        eigs = np.linalg.eigvalsh(Pi_perp @ Z @ Pi_perp)
        assert float(eigs.max()) <= 1e-12, f"Dual witness failed: max eig = {eigs.max()}"
        Us.append(U)
        Vs.append(V)

    for i in range(len(Vs)):
        for j in range(i + 1, len(Vs)):
            smax = float(np.linalg.svd(Vs[i].conj().T @ Vs[j], compute_uv=False)[0])
            op_u = float(np.linalg.svd(Us[i].conj().T @ Us[j], compute_uv=False)[0])
            assert smax <= (1.0 - b2) + b2 * op_u + 1e-12


@pytest.mark.parametrize("delta", [0.05, 0.1, 0.2])
def test_stiefel_bilinear_delta_net_inequality(delta: float):
    rng = np.random.default_rng(5151)
    q = 3
    A = rng.standard_normal((q, q)) + 1j * rng.standard_normal((q, q))
    op_A = float(np.linalg.svd(A, compute_uv=False)[0])
    # Exact SVD maximizers u*, v*:
    U, S, Vh = np.linalg.svd(A)
    x_star, y_star = U[:, 0], Vh[0, :].conj()
    # Perturb by norm <= delta:
    dx = rng.standard_normal(q) + 1j * rng.standard_normal(q)
    dx = dx / np.linalg.norm(dx) * delta
    dy = rng.standard_normal(q) + 1j * rng.standard_normal(q)
    dy = dy / np.linalg.norm(dy) * delta
    x = x_star + dx
    y = y_star + dy
    val = abs(complex(x.conj() @ A @ y))
    # With ||x - x*|| <= delta, ||y - y*|| <= delta, ||x|| <= 1 + delta -> triangle ineq:
    assert (1.0 - 2.0 * delta - delta * delta) * op_A <= val + 1e-12


# ---------------------------------------------------------------------------
# 5. Theorem 4: General Non-Uniform Mixed States, Hyperplanes & Full-Spark Collapse
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("q", [2, 3, 4, 5])
def test_nonuniform_mixed_state_fidelity_lower_bound_and_sharp_witness(q: int):
    rng = np.random.default_rng(9090 + q)
    d = 12
    for _ in range(30):
        A1 = rng.standard_normal((d, q)) + 1j * rng.standard_normal((d, q))
        A2 = rng.standard_normal((d, q)) + 1j * rng.standard_normal((d, q))
        Q1, _ = np.linalg.qr(A1)
        Q2, _ = np.linalg.qr(A2)
        p1 = rng.dirichlet(np.ones(q))
        p2 = rng.dirichlet(np.ones(q))
        alpha = min(float(p1.min()), float(p2.min()))
        s1 = Q1 @ np.diag(np.sqrt(p1)) @ Q1.conj().T
        s2 = Q2 @ np.diag(np.sqrt(p2)) @ Q2.conj().T
        F_uh = float(np.sum(np.linalg.svd(s1 @ s2, compute_uv=False)))
        nuc = float(np.sum(np.linalg.svd(Q1.conj().T @ Q2, compute_uv=False)))
        assert F_uh >= alpha * nuc - 1e-11


@pytest.mark.parametrize("q", [2, 3, 4])
def test_hyperplane_radial_isotropy_and_cone_obstruction(q: int):
    """Verify in R^{q+1} that if all hyperplane normals satisfy <phi_i, e_0>^2 >= c > 1/(q+1),
    then Z = e_0 e_0^T - ((1 - eps)/q) (I - e_0 e_0^T) witnesses non-1-antidistinguishability!"""
    rng = np.random.default_rng(7070 + q)
    d = q + 1
    c = 1.0 / d + 0.08
    # Choose eps so (1 - eps)/q < c / (1 - c)? Wait: exact condition for phi^T Z phi >= 0?
    # Note Pi_{V_i^perp} = phi_i phi_i^T, so Pi_{V_i^perp} Z Pi_{V_i^perp} <= 0 iff phi_i^T Z phi_i <= 0!
    # Wait: flip sign! For Z = -e_0 e_0^T + t*(I - e_0 e_0^T):
    # Tr(Z) = q*t - 1 > 0 iff t > 1/q;
    # phi_i^T Z phi_i = -<phi_i, e_0>^2 + t*(1 - <phi_i, e_0>^2) <= 0 iff t <= c / (1 - c)!
    # Check: c > 1/(q+1) <=> (q+1)c > 1 <=> q*c > 1 - c <=> c/(1-c) > 1/q!!
    # EXACT EQUIVALENCE!!
    t_mid = 0.5 * (1.0 / q + c / (1.0 - c))
    Z = np.diag([-1.0] + [t_mid] * q)
    assert float(np.trace(Z)) > 0.0
    for _ in range(25):
        rest = rng.standard_normal(q)
        rest /= np.linalg.norm(rest)
        phi = np.concatenate([[math.sqrt(c)], math.sqrt(1.0 - c) * rest])
        # Verify phi^T Z phi <= 0 (so Pi_{V_i^perp} Z Pi_{V_i^perp} <= 0!):
        val = float(phi @ Z @ phi)
        assert val < 0.0


@pytest.mark.parametrize("q,k,n", [(2, 1, 5), (2, 2, 6), (3, 2, 8), (2, 3, 9)])
def test_welch_grassmannian_full_spark_collapse(q: int, k: int, n: int):
    """Verify Welch-Grassmannian chordal lower bound max_{i!=j} c_HS(V_i, V_j)^2 >= (n-k)/(k*(n-1))
    on random generic q-planes in d = q * k (where Z = I_d witnesses unconditional non-k-antidistinguishability!)."""
    rng = np.random.default_rng(6060 + q * 100 + k * 10 + n)
    d = q * k
    projs = []
    for _ in range(n):
        A = rng.standard_normal((d, q)) + 1j * rng.standard_normal((d, q))
        Q, _ = np.linalg.qr(A)
        projs.append(Q @ Q.conj().T)
    # Compute average off-diagonal chordal squared overlap:
    tot = 0.0
    max_sq = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            ov2 = float(np.real(np.trace(projs[i] @ projs[j]))) / q
            tot += ov2
            max_sq = max(max_sq, ov2)
    avg_sq = tot / (n * (n - 1) / 2)
    welch_sq = (n - k) / (k * (n - 1))
    assert avg_sq >= welch_sq - 1e-11
    assert max_sq >= welch_sq - 1e-11
