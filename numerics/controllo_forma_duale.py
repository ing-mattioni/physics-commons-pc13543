"""Floating-point check of the paragraph "Equivalent form" (Section 6 of the note); not a proof.

(1) dual:  min tr Z  s.t.  0 <= X_a + Y_b <= Z,  sum tr(X_a A_a) + sum tr(Y_b B_b) = 1;
    its value is compared with the primal eta^jm(A, B).
(2) X' = Z^-1/2 X Z^-1/2, Y' likewise, so 0 <= X'_a + Y'_b <= I; then
    min lambda  s.t.  K >= X'_a,  L >= Y'_b,  K + L <= lambda I.
    By duality 1/eta^jm(A,B) <= lambda <= 1/chi^jm(d); lambda <= 1/eta0(d) is the conjecture,
    proved only when one of the two families has at most d >= 3 members (Proposition 4).
Usage: python controllo_forma_duale.py
"""
import os
import sys
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import cvxpy as cp
import numpy as np

from jm_core import basis_povm, eta0, eta_jm_cvxpy, fourier, haar_iso, povm_from_V

# the solver status is printed in the tables; with these tolerances it is often "optimal_inaccurate"
warnings.filterwarnings("ignore", message="Solution may be inaccurate")

SEED = 20261231
TOL = 1e-6
OPT = dict(tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, tol_ktratio=1e-9, max_iter=200)


def hermitian(n, d):
    return [cp.Variable((d, d), hermitian=True) for _ in range(n)]


def dual(A, B):
    d = A.shape[1]
    X, Y, Z = hermitian(len(A), d), hermitian(len(B), d), cp.Variable((d, d), hermitian=True)
    c = [x + y >> 0 for x in X for y in Y] + [Z - x - y >> 0 for x in X for y in Y]
    c.append(cp.real(sum(cp.trace(x @ M) for x, M in zip(X, A)) + sum(cp.trace(y @ M) for y, M in zip(Y, B))) == 1)
    c.append(Y[-1] == 0)  # gauge X + C, Y - C
    p = cp.Problem(cp.Minimize(cp.real(cp.trace(Z))), c)
    p.solve(solver="CLARABEL", **OPT)
    return float(p.value), np.array([x.value for x in X]), np.array([y.value for y in Y]), Z.value, p.status


def split(X, Y):
    """min lambda s.t. K >= X_a, L >= Y_b, K + L <= lambda I."""
    d = X.shape[1]
    K, L, lam = cp.Variable((d, d), hermitian=True), cp.Variable((d, d), hermitian=True), cp.Variable()
    c = [K - x >> 0 for x in X] + [L - y >> 0 for y in Y] + [lam * np.eye(d) - K - L >> 0]
    p = cp.Problem(cp.Minimize(lam), c)
    p.solve(solver="CLARABEL", **OPT)
    return float(lam.value), p.status


def main():
    print("seed", SEED, "tolerance", TOL)
    pairs = []
    for i in range(12):
        rng = np.random.default_rng([SEED, 60, i])
        nA, nB = (int(x) for x in rng.integers(3, 6, size=2))
        pairs.append((f"random {i}", 3, povm_from_V(haar_iso(nA, 3, rng)), povm_from_V(haar_iso(nB, 3, rng))))
    for d in (3, 4):
        pairs.append((f"MUB d={d}", d, basis_povm(np.eye(d, dtype=complex)), basis_povm(fourier(d))))
    print("| pair | nA | nB | eta^jm primal | dual | dual - primal | min eig Z | 1/eta^jm | lambda | 1/eta0(d) | lambda - 1/eta^jm | 1/eta0 - lambda | [min,max] eig X'+Y' | status |")
    gap, low, high, shifted = 0.0, np.inf, np.inf, []
    for name, d, A, B in pairs:
        v, _, _, st = eta_jm_cvxpy(A, B, full=True)
        w, X, Y, Z, st2 = dual(A, B)
        e, u = np.linalg.eigh((Z + Z.conj().T) / 2)
        zmin = e[0]
        if zmin < 1e-7:
            e = e + 1e-6
            shifted.append(name)
        T = u @ np.diag(e ** -0.5) @ u.conj().T
        X1, Y1 = T @ X @ T, T @ Y @ T
        S = np.linalg.eigvalsh(np.array([x + y for x in X1 for y in Y1]))
        lam, st3 = split(X1, Y1)
        gap, low, high = max(gap, abs(w - v)), min(low, lam - 1 / v), min(high, 1 / eta0(d) - lam)
        print(f"| {name} | {len(A)} | {len(B)} | {v:.8f} | {w:.8f} | {w - v:+.1e} | {zmin:.4f} | {1 / v:.7f} | {lam:.7f} | {1 / eta0(d):.7f} | {lam - 1 / v:+.1e} | {1 / eta0(d) - lam:+.1e} | [{S.min():+.1e}, {S.max():.6f}] | {st}/{st2}/{st3} |")
    print("Z shifted by 1e-6 I before the rescaling:", ", ".join(shifted) if shifted else "none (Z positive definite in every case)")
    print(f"largest |dual - primal| {gap:.1e}; smallest lambda - 1/eta^jm {low:+.1e}; smallest 1/eta0 - lambda {high:+.1e}")
    print("expected relations", "hold" if gap < TOL and low > -TOL and high > -TOL else "FAIL", "within the tolerance")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
