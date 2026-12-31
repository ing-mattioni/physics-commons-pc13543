"""Numerical evidence (not a proof): how often the flat-noise conditions hold for random pairs of rank-one POVMs.

(a): d Phi_A(Q_b) <= I + Q_b for all b (Proposition 6 (a) with u = sqrt d), in at least one of the two orders.
symmetric: the noise left by the parent (60) of [DFK] is flat, i.e. d Phi_B(P_a) <= I + 2 P_a for all a and
d Phi_A(Q_b) <= I + 2 Q_b for all b.
Random POVMs: rows of Haar isometries (jm_core.haar_iso). Fixed seed 7. Needs numpy only.
Usage: python copertura_prop6.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) if len(sys.argv) < 2 else sys.argv[1])
import jm_core as jc  # noqa: E402

TOL = 1e-10


def parts(V):
    A = jc.povm_from_V(V)
    w = np.real(np.einsum("aii->a", A))
    return w, A / w[:, None, None]


def phi(w, P, X):
    return np.einsum("a,aij,jk,akl->il", w, P, X, P)


def cond(wA, P, Q, d, c):
    """d Phi_A(Q_b) <= I + c Q_b for all b"""
    I = np.eye(d)
    return all(np.linalg.eigvalsh(I + c * Qb - d * phi(wA, P, Qb))[0] >= -TOL for Qb in Q)


def main():
    rng = np.random.default_rng(7)
    print("seed 7, tolerance %g" % TOL)
    print("| d | outcomes | pairs | (a) at u = sqrt d, either order | symmetric noise flat |")
    print("|---|---|---|---|---|")
    plan = [(3, s) for s in ((4, 4), (9, 9), (9, 4), (16, 4), (25, 4), (50, 4), (16, 16), (25, 25), (50, 50))]
    plan += [(4, s) for s in ((5, 5), (16, 16), (40, 5), (100, 5), (100, 100))]
    for d, (n, m) in plan:
        na = ns = 0
        for _ in range(40):
            wA, P = parts(jc.haar_iso(n, d, rng)); wB, Q = parts(jc.haar_iso(m, d, rng))
            a = cond(wA, P, Q, d, 1.0) or cond(wB, Q, P, d, 1.0)
            s = cond(wA, P, Q, d, 2.0) and cond(wB, Q, P, d, 2.0)
            na += a; ns += s
        print("| %d | (%d,%d) | 40 | %d | %d |" % (d, n, m, na, ns), flush=True)


if __name__ == "__main__":
    main()
