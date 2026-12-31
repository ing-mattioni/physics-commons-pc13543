"""Floating-point check of the construction of Proposition 5 (Section 8 of the note); not a proof.

For random rank-one pairs (A, B):
  G_ab  = g alpha_a beta_b (U_ab + V_ab),  H0_ab = g/(d-2) alpha_a beta_b D_ab,  g = 1/(2d+4r+2r^2)
  residual pair  CA_a = alpha_a C^B_a/(d-1),  CB_b = beta_b C^A_b/(d-1)
  t = eta^jm(CA, CB) with parents G', H' (semidefinite program, visibility t)
  GG = G + (rho_r/t) H',  HH = H0 + (rho_r/t) G',  s = 1 + rho_r (1-t)/t
Certified visibility: eta_r/s.  Usage: python controllo_prop5.py
"""
import os
import sys
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

from jm_core import eta0, eta_jm_cvxpy, haar_iso, povm_from_V, residuals

# the solver status is printed in the tables; with these tolerances it is often "optimal_inaccurate"
warnings.filterwarnings("ignore", message="Solution may be inaccurate")

SEED = 20261231
CASES = [(3, (np.sqrt(13) - 1) / 2, 10, (3, 6)), (4, 1.4, 5, (4, 6))]  # d, r, pairs, range of outcomes


def eigmin(M):
    return float(np.linalg.eigvalsh((M + M.conj().swapaxes(-1, -2)) / 2).min())


def blocks(A, B, r):
    """Weights, G, H0, residual pair and the constants eta_r, rho_r."""
    d, I = A.shape[1], np.eye(A.shape[1])
    al, be = np.trace(A, axis1=1, axis2=2).real, np.trace(B, axis1=1, axis2=2).real
    P, Q = A / al[:, None, None], B / be[:, None, None]
    g = 1 / (2 * d + 4 * r + 2 * r * r)
    G = np.zeros((len(A), len(B), d, d), complex)
    H0 = np.zeros_like(G)
    for a in range(len(A)):
        for b in range(len(B)):
            c2 = np.trace(P[a] @ Q[b]).real
            ac = P[a] @ Q[b] + Q[b] @ P[a]
            U = P[a] + r * ac + r * r * c2 * Q[b]
            V = Q[b] + r * ac + r * r * c2 * P[a]
            D = (1 - c2) * I - P[a] - Q[b] + ac
            G[a, b] = g * al[a] * be[b] * (U + V)
            H0[a, b] = g / (d - 2) * al[a] * be[b] * D
    phi = lambda w, R, X: np.einsum("k,kij,jl,klm->im", w, R, X, R)
    CA = np.array([al[a] * (d * phi(be, Q, P[a]) - P[a]) / (d - 1) for a in range(len(A))])
    CB = np.array([be[b] * (d * phi(al, P, Q[b]) - Q[b]) / (d - 1) for b in range(len(B))])
    eta_r = g * (d + 1 + 4 * r + (1 + 1 / d) * r * r)
    rho_r = g * r * r * (d - 1) / d
    return G, H0, CA, CB, eta_r, rho_r


def main():
    print("seed", SEED)
    for d, r, pairs, (lo, hi) in CASES:
        _, _, _, _, eta_r, rho_r = blocks(povm_from_V(np.eye(d)), povm_from_V(np.eye(d)), r)
        uni = (eta_r - rho_r) / (1 - rho_r)
        print(f"\nd={d}, r={r:.6f}: eta_r={eta_r:.6f}, rho_r={rho_r:.6f}, bound (eta_r-rho_r)/(1-rho_r)={uni:.6f}, eta0={eta0(d):.6f}")
        print("| pair | nA | nB | t | s | certified eta_r/s | eta^jm(A,B) | difference | min eig GG, HH | identities | solver residual | status |")
        ts, cert, bad = [], [], 0
        for i in range(pairs):
            rng = np.random.default_rng([SEED, 50 + d, i])
            nA, nB = (int(x) for x in rng.integers(lo, hi + 1, size=2))
            A, B = povm_from_V(haar_iso(nA, d, rng)), povm_from_V(haar_iso(nB, d, rng))
            G, H0, CA, CB, eta_r, rho_r = blocks(A, B, r)
            pov = max(np.abs(CA.sum(0) - np.eye(d)).max(), np.abs(CB.sum(0) - np.eye(d)).max())
            assert pov < 1e-12 and min(eigmin(CA), eigmin(CB)) > -1e-12, "residual pair is not a pair of POVMs"
            t, G1, H1, st1 = eta_jm_cvxpy(CA, CB, full=True)
            res = residuals(CA, CB, t, G1, H1)
            GG, HH = G + rho_r / t * H1, H0 + rho_r / t * G1
            s = 1 + rho_r * (1 - t) / t
            ident = max(np.abs(GG.sum(1) - HH.sum(1) - eta_r * A).max(),
                        np.abs(GG.sum(0) - HH.sum(0) - eta_r * B).max(),
                        np.abs(GG.sum((0, 1)) - s * np.eye(d)).max())
            v, _, _, st2 = eta_jm_cvxpy(A, B, full=True)
            e = min(eigmin(GG), eigmin(HH))
            ts.append(t)
            cert.append(eta_r / s)
            bad += not (eta_r / s <= v + 1e-7 and e > -1e-7 and ident < 1e-7)
            print(f"| {i} | {nA} | {nB} | {t:.6f} | {s:.6f} | {eta_r / s:.6f} | {v:.6f} | {v - eta_r / s:+.6f} | {e:+.1e} | {ident:.1e} | {res[0]:.1e} | {st1}/{st2} |")
        print(f"t: min {min(ts):.6f}, median {np.median(ts):.6f}, max {max(ts):.6f}; certified: min {min(cert):.6f}, median {np.median(cert):.6f}, max {max(cert):.6f}")
        print(f"pairs violating positivity, an identity or certified <= eta^jm (tolerance 1e-7): {bad} of {pairs}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
