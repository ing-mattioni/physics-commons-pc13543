"""Esperimento 3: controllo in virgola mobile della formula chiusa per A con k >= 3 esiti (non una prova).
 G_ab = g [ (I + r A_a) B_b (I + r A_a) + k mu_b (A_a - A_a^2) ],  r = sqrt k, g = 1/(2 r (r+1)), mu_b = tr B_b / d
 H_ab = g/(k-2) somma_{c<c'; c,c'!=a} [ (A_c-A_c') B_b (A_c-A_c') + mu_b (A_c + A_c' - (A_c-A_c')^2) ]
Uso: python controllo_prop4.py [istanze]"""
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

from jm_core import basis_povm, eta0, eta_jm_fast, fourier, haar_iso, residuals

SEED = 20261231


def mixed_povm(d, n, rng, pzero=0.12, need_nonproj=False):
    """W_a di rango casuale (anche 0), pesi disuguali; A_a = S^-1/2 W_a S^-1/2. -> A, ranghi"""
    while True:
        rk = np.array([0 if rng.random() < pzero else int(rng.integers(1, d + 1)) for _ in range(n)])
        if rk.sum() < d + (1 if need_nonproj else 0):
            continue
        W = np.zeros((n, d, d), complex)
        for a in range(n):
            if rk[a]:
                Z = rng.normal(size=(d, rk[a])) + 1j * rng.normal(size=(d, rk[a]))
                W[a] = np.exp(rng.normal()) * Z @ Z.conj().T
        e, u = np.linalg.eigh(W.sum(0))
        if e[0] < 1e-3 * e[-1]:
            continue
        T = u @ np.diag(e ** -0.5) @ u.conj().T
        A = T @ W @ T
        return (A + A.conj().transpose(0, 2, 1)) / 2, rk


def formula(A, B):
    k, d = len(A), A.shape[1]
    r = np.sqrt(k)
    g = 1 / (2 * r * (r + 1))
    I = np.eye(d)
    mu = np.real(np.einsum("bii->b", B)) / d
    G = np.zeros((k, len(B), d, d), complex)
    H = np.zeros_like(G)
    for a in range(k):
        K = I + r * A[a]
        for b in range(len(B)):
            G[a, b] = g * (K @ B[b] @ K + k * mu[b] * (A[a] - A[a] @ A[a]))
            for c in range(k):
                for e in range(c + 1, k):
                    if a in (c, e):
                        continue
                    D = A[c] - A[e]
                    H[a, b] += g / (k - 2) * (D @ B[b] @ D + mu[b] * (A[c] + A[e] - D @ D))
    return G, H


def viol(A, B, G, H):
    k, d = len(A), A.shape[1]
    e = eta0(k)
    I = np.eye(d)
    herm = lambda M: np.linalg.eigvalsh((M + M.conj().swapaxes(-1, -2)) / 2).min()
    return (np.abs(G.sum(1) - H.sum(1) - e * A).max(), np.abs(G.sum(0) - H.sum(0) - e * B).max(),
            np.abs(G.sum((0, 1)) - I).max(), np.abs(H.sum((0, 1)) - (1 - e) * I).max(), herm(G), herm(H))


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 360
    print("seme", SEED)
    rows, cnt = [], {}
    for t in range(N):
        rng = np.random.default_rng([SEED, 3, t])
        d, k, nb = 2 + t % 5, 3 + (t // 5) % 6, int(rng.integers(2, 10))
        A, ra = mixed_povm(d, k, rng)
        B, rb = mixed_povm(d, nb, rng)
        assert max(np.abs(A.sum(0) - np.eye(d)).max(), np.abs(B.sum(0) - np.eye(d)).max()) < 1e-11
        v = viol(A, B, *formula(A, B))
        rows.append((d, k, nb, int((ra == 0).sum()), int((rb == 0).sum()), int(((ra > 0) & (ra < d)).sum()), k < d) + v)
    R = np.array(rows, float)
    print("istanze %d | (d,k) distinti %d | con k<d %d, k=d %d, k>d %d | con elementi nulli in A %d, in B %d | con elementi di A di rango incompleto %d" % (
        N, len({(r[0], r[1]) for r in rows}), (R[:, 1] < R[:, 0]).sum(), (R[:, 1] == R[:, 0]).sum(), (R[:, 1] > R[:, 0]).sum(),
        (R[:, 3] > 0).sum(), (R[:, 4] > 0).sum(), (R[:, 5] > 0).sum()))
    for j, nm in enumerate(["somma_b (G-H) = eta0(k) A_a", "somma_a (G-H) = eta0(k) B_b", "somma G = I", "somma H = (1-eta0(k)) I"]):
        print("  violazione massima %-32s %.2e" % (nm, R[:, 7 + j].max()))
    print("  autovalore minimo G %.2e   H %.2e" % (R[:, 11].min(), R[:, 12].min()))
    print("  | d | istanze | violazione max | autov. min G | autov. min H |")
    for d in range(2, 7):
        S = R[R[:, 0] == d]
        print("  | %d | %d | %.1e | %.1e | %.1e |" % (d, len(S), S[:, 7:11].max(), S[:, 11].min(), S[:, 12].min()))

    print("\n== SDP eta_jm, 30 coppie con k <= d, A non proiettiva")
    print("| d | k | esiti B | ||A^2-A|| | eta_jm | eta0(k) | diff | diff da eta0(d) |")
    diffs, stats = [], set()
    shapes = [(3, 3), (4, 3), (4, 4), (5, 3), (5, 4), (5, 5)]
    for t in range(30):
        rng = np.random.default_rng([SEED, 4, t])
        d, k = shapes[t % 6]
        while True:
            A, ra = mixed_povm(d, k, rng, 0.0, True)
            np_ = np.abs(A @ A - A).max()
            if np_ > 1e-2:
                break
        if t % 2:  # B base, l'altra meta' POVM di rango misto
            B = basis_povm(haar_iso(d, d, rng))
        else:
            B = mixed_povm(d, int(rng.integers(3, 7)), rng, 0.0)[0]
        v, X, Y, NN, G, H, st = eta_jm_fast(A, B, full=True)
        stats.add(st)
        diffs.append(v - eta0(k))
        print("| %d | %d | %d | %.2f | %.7f | %.7f | %+.6f | %+.6f |" % (d, k, len(B), np_, v, eta0(k), v - eta0(k), v - eta0(d)))
    print("stati", stats, "min diff %+.3e, mediana %+.3e" % (min(diffs), np.median(diffs)))

    print("\n== coppia di saturazione: base di un sottospazio k-dim + complemento, B imparziale nel sottospazio")
    for k, d in ((3, 4), (3, 5), (4, 5), (4, 6)):
        E = np.eye(d, dtype=complex)
        A = np.array([np.outer(E[a], E[a]) for a in range(k)])
        A[-1] += np.diag([0.0] * k + [1.0] * (d - k))
        U = np.eye(d, dtype=complex)
        U[:k, :k] = fourier(k)
        if d - k > 1:
            U[k:, k:] = haar_iso(d - k, d - k, np.random.default_rng([SEED, 5, d]))
        B = basis_povm(U)
        v, X, Y, NN, G, H, st = eta_jm_fast(A, B, full=True)
        r = residuals(A, B, v, G, H)
        f = viol(A, B, *formula(A, B))
        print("  k=%d d=%d: eta_jm=%.9f eta0(k)=%.9f diff %+.1e (%s; residuo %.1e, autov. min %.1e) | formula: violazione %.1e, autov. min %.1e"
              % (k, d, v, eta0(k), v - eta0(k), st, r[0], min(r[1:]), max(f[:4]), min(f[4:])))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
