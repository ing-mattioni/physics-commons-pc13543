"""Controllo numerico in virgola mobile (non una prova) del certificato da un solo lato:
A base ortonormale, B POVM qualsiasi (elementi di rango qualsiasi).
G_ab = gamma (I + sqrt(d) P_a) B_b (I + sqrt(d) P_a),  H_ab = gamma/(d-2) somma_{k<l, k,l != a} (P_k-P_l) B_b (P_k-P_l).
Uso: python controllo_teorema3.py"""
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def rand_unitary(d, rng):
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / np.abs(np.diag(r)))


def rand_povm_any_rank(d, n, rng):
    xs = []
    for i in range(n):
        rk = d if i == 0 else int(rng.integers(1, d + 1))
        m = rng.normal(size=(d, rk)) + 1j * rng.normal(size=(d, rk))
        xs.append(m @ m.conj().T)
    s = sum(xs)
    e, u = np.linalg.eigh(s)
    w = u @ np.diag(e ** -0.5) @ u.conj().T
    return [w @ x @ w for x in xs]


def lmin(m):
    m = (m + m.conj().T) / 2
    try:
        return np.linalg.eigvalsh(m).min()
    except np.linalg.LinAlgError:
        return np.linalg.eigvals(m).real.min()


def main():
    rng = np.random.default_rng(5)
    worst = 0.0
    for d in (3, 4, 5, 7):
        for n in (2, d, d + 1, 2 * d + 1):
            u = rand_unitary(d, rng)
            ps = [np.outer(u[:, a], u[:, a].conj()) for a in range(d)]
            bs = rand_povm_any_rank(d, n, rng)
            eye = np.eye(d)
            r = np.sqrt(d); gam = 1 / (2 * r * (r + 1)); eta0 = (1 + 1 / r) / 2
            g = [[gam * (eye + r * p) @ b @ (eye + r * p) for b in bs] for p in ps]
            h = [[gam / (d - 2) * sum((ps[k] - ps[l]) @ b @ (ps[k] - ps[l]) for k in range(d) for l in range(k + 1, d) if a not in (k, l))
                  for b in bs] for a in range(d)]
            err = 0.0
            for a in range(d):
                err = max(err, np.abs(sum(g[a]) - sum(h[a]) - eta0 * ps[a]).max())
                err = max(err, np.abs(sum(h[a]) - gam * (eye - ps[a])).max())
            for b in range(n):
                err = max(err, np.abs(sum(g[a][b] - h[a][b] for a in range(d)) - eta0 * bs[b]).max())
            err = max(err, np.abs(sum(h[a][b] for a in range(d) for b in range(n)) - (1 - eta0) * eye).max())
            lam = min(min(lmin(g[a][b]), lmin(h[a][b])) for a in range(d) for b in range(n))
            worst = max(worst, err)
            print("d=%d n_B=%d: errore massimo sulle identita' %.1e, autovalore minimo di G e H %+.1e" % (d, n, err, lam))
    print("errore massimo complessivo: %.1e" % worst)


if __name__ == "__main__":
    main()
