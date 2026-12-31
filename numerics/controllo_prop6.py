"""Floating-point checks of Proposition 6 (Section 9 of the note, "flat noise"); not a proof.

(1) A = weighted 2-design (Hesse SIC and four mutually unbiased bases in d = 3, five in d = 4) against random
    POVMs B: parents of (b), u^2 = d+1, positive, their identities, and eta^jm(A,B) >= the bound of (b).
(2) Random pairs of rank-one POVMs: how often do the criteria (a) with u = sqrt d and (c) hold, and the
    largest u for which (a) holds.  (c) is the flatness of the symmetric noise left by the parent (60) of [DFK]
    (last paragraph of Section 9): d Phi_B(P_a) <= I + 2 P_a and d Phi_A(Q_b) <= I + 2 Q_b.  The matrix of (a) is
        N'_b(u^2) = tr(B_b) I - (d-1) B_b + u^2 (B_b - Phi_A(B_b)),
    affine in u^2, so its smallest eigenvalue over b is concave in u^2 and the admissible u^2 form an interval
    (possibly empty; for rank-one B_b and d >= 3 it does not contain 0).
Usage: python controllo_prop6.py
"""
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

from controllo_prop4 import mixed_povm
from jm_core import eta0, eta_jm_fast, haar_iso, povm_from_V, residuals

SEED = 20261231
TOL = 1e-12


def eigmin(M):
    return float(np.linalg.eigvalsh((M + M.conj().swapaxes(-1, -2)) / 2).min())


def split(A):
    al = np.trace(A, axis1=1, axis2=2).real
    return al, A / al[:, None, None]


def phi(A, X):
    """Phi_A applied to each element of X, for a rank-one POVM A."""
    al, P = split(A)
    return np.einsum("a,aij,bjk,akl->bil", al, P, X, P)


def t_map(X, Y):
    I = np.eye(len(X))
    x, y = np.trace(X), np.trace(Y)
    return (x * y - np.trace(X @ Y)) * I - y * X - x * Y + X @ Y + Y @ X


def noise_matrix(A, B, u2):
    """N'_b of (a) for all b."""
    d = A.shape[1]
    return np.trace(B, axis1=1, axis2=2).real[:, None, None] * np.eye(d) + (u2 - d + 1) * B - u2 * phi(A, B)


def parents(A, B, u):
    d, I = A.shape[1], np.eye(A.shape[1])
    x2 = 1 / (d + 2 * u + u * u)
    al, P = split(A)
    N = noise_matrix(A, B, u * u)
    G = np.array([[x2 * w * (I + u * R) @ M @ (I + u * R) for M in B] for w, R in zip(al, P)])
    H = np.array([[x2 * w / (d - 2) * t_map(R, X) for X in N] for w, R in zip(al, P)])
    return G, H, N


# ---------------------------------------------------------------- weighted 2-designs
def hesse():
    w, out = np.exp(2j * np.pi / 3), []
    for s in range(3):
        for k in range(3):
            v = np.roll(np.array([0, 1, -1], complex), s) * w ** (k * np.arange(3)) / np.sqrt(2)
            out.append(np.outer(v, v.conj()) / 3)
    return np.array(out)


def mub3():
    w, i = np.exp(2j * np.pi / 3), np.arange(3)
    bases = [np.eye(3, dtype=complex)] + [np.array([w ** (m * i * i + k * i) for k in range(3)]) / np.sqrt(3) for m in range(3)]
    return np.array([np.outer(v, v.conj()) / 4 for b in bases for v in b])


def mub4():
    """Five bases of C^4: common eigenbases of five commuting triples of two-qubit Pauli operators."""
    s = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}
    op = lambda t: np.kron(s[t[0]], s[t[1]]).astype(complex)
    out = []
    for a, b in (("ZI", "IZ"), ("XI", "IX"), ("YI", "IY"), ("XY", "YZ"), ("XZ", "ZY")):
        for x in (1, -1):
            for y in (1, -1):
                out.append((np.eye(4) + x * op(a)) @ (np.eye(4) + y * op(b)) / 4 / 5)
    return np.array(out)


def design_error(A):
    d = A.shape[1]
    al, P = split(A)
    S = np.einsum("a,aij,akl->ikjl", al, P, P)
    I = np.eye(d)
    target = (np.einsum("ij,kl->ikjl", I, I) + np.einsum("il,kj->ikjl", I, I)) / (d + 1)
    return max(np.abs(S - target).max(), np.abs(A.sum(0) - I).max(), np.abs(P @ P - P).max())


def part1():
    print("== (1) criterion (b): 2-designs against random POVMs of mixed ranks, u = sqrt(d+1)")
    allok = True
    for name, A in (("Hesse SIC", hesse()), ("4 MUB, d=3", mub3()), ("5 MUB, d=4", mub4())):
        d = A.shape[1]
        s = np.sqrt(d + 1)
        bound = (1 + s) ** 2 / (2 * d + 1 + 2 * s)
        print(f"\n{name}: {len(A)} outcomes, 2-design error {design_error(A):.1e}, bound (b) {bound:.7f}, eta0 {eta0(d):.7f}")
        print("| B | outcomes | ranks | min eig G | min eig H | identities | max |N'-B| | eta^jm | eta^jm - bound | SDP residual | status |")
        for i in range(10):
            rng = np.random.default_rng([SEED, 70, d, len(A), i])
            B, rk = mixed_povm(d, int(rng.integers(3, 7)), rng, 0.0)
            G, H, N = parents(A, B, s)
            ident = max(np.abs(G.sum(1) - H.sum(1) - bound * A).max(), np.abs(G.sum(0) - H.sum(0) - bound * B).max(),
                        np.abs(G.sum((0, 1)) - np.eye(d)).max(), np.abs(H.sum((0, 1)) - (1 - bound) * np.eye(d)).max())
            v, _, _, _, Gs, Hs, st = eta_jm_fast(A, B, full=True)
            res = residuals(A, B, v, Gs, Hs)
            eg, eh = eigmin(G), eigmin(H)
            ok = eg > -TOL and eh > -TOL and ident < TOL and v > bound - 1e-7
            allok &= ok
            print(f"| {i} | {len(B)} | {','.join(map(str, rk))} | {eg:+.1e} | {eh:+.1e} | {ident:.1e} | {np.abs(N - B).max():.1e} | {v:.7f} | {v - bound:+.6f} | {res[0]:.1e} | {st} |", flush=True)
    print("\nall cases of (1):", "positive, identities within 1e-12, eta^jm >= bound" if allok else "FAIL")


def largest_u(A, B):
    """Largest u with N'_b(u^2) >= 0 for all b (tolerance 1e-11), or None."""
    f = lambda t: eigmin(noise_matrix(A, B, t)) + 1e-11
    lo, hi, q = 0.0, 100.0, (np.sqrt(5) - 1) / 2
    x, y = hi - q * (hi - lo), lo + q * (hi - lo)
    fx, fy = f(x), f(y)
    for _ in range(60):  # golden section: maximum of a concave function of u^2
        if fx < fy:
            lo, x, fx = x, y, fy
            y = lo + q * (hi - lo)
            fy = f(y)
        else:
            hi, y, fy = y, x, fx
            x = hi - q * (hi - lo)
            fx = f(x)
    top = (lo + hi) / 2
    if f(top) < 0:
        return None
    lo, hi = top, 100.0
    assert f(hi) < 0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) >= 0 else (lo, mid)
    return np.sqrt(lo)


def flat_c(A, B):
    """Criterion (c): d Phi_B(P_a) <= I + 2 P_a and d Phi_A(Q_b) <= I + 2 Q_b."""
    d, I = A.shape[1], np.eye(A.shape[1])
    P, Q = split(A)[1], split(B)[1]
    return min(eigmin(I + 2 * P - d * phi(B, P)), eigmin(I + 2 * Q - d * phi(A, Q))) >= -1e-11


def part2():
    print("\n== (2) coverage on 40 random pairs of rank-one POVMs per shape")
    print("(a): in at least one of the two orders; bound = (1+u)^2/(d+2u+u^2) at the largest admissible u, better order")
    print("| d | outcomes | (a) with u = sqrt d | (c) | (a) or (c) | no admissible u in either order | bound - eta0: min | median | max | bound > eta*_d |")
    for d, shapes in ((3, [(3, 3), (4, 4), (5, 5), (6, 6), (9, 9), (4, 9)]), (4, [(5, 5), (8, 8), (16, 16)])):
        rd = d * (np.sqrt(4 * d + 5) - 1) / (2 * (d + 1))
        star = (2 * d * d + (d * d + 1) * rd) / (2 * d * d * (1 + rd))
        for n, m in shapes:
            ca = cc = both = none = above = 0
            gain = []
            for i in range(40):
                rng = np.random.default_rng([SEED, 71, d, n, m, i])
                A, B = povm_from_V(haar_iso(n, d, rng)), povm_from_V(haar_iso(m, d, rng))
                a = max(eigmin(noise_matrix(A, B, d)), eigmin(noise_matrix(B, A, d))) >= -1e-11
                c = flat_c(A, B)
                us = [u for u in (largest_u(A, B), largest_u(B, A)) if u is not None]
                ca, cc, both = ca + a, cc + c, both + (a or c)
                if us:
                    u = max(us)
                    val = (1 + u) ** 2 / (d + 2 * u + u * u)
                    gain.append(val - eta0(d))
                    above += val > star
                    assert not a or u >= np.sqrt(d) - 1e-6
                else:
                    none += 1
            stat = f"{min(gain):+.5f} | {np.median(gain):+.5f} | {max(gain):+.5f}" if gain else "- | - | -"
            print(f"| {d} | ({n},{m}) | {ca}/40 | {cc}/40 | {both}/40 | {none}/40 | {stat} | {above}/40 |", flush=True)
    print("min, median and max are over the pairs with an admissible u; eta*_d is the bound of Theorem 1")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    t0 = time.time()
    print("seed", SEED)
    part1()
    part2()
    print(f"time {time.time() - t0:.0f} s")
