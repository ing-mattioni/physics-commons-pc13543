"""Test numerico (non una prova): il rumore residuo del genitore DFK (60),
M_a = [alpha_a (I-P_a) + d Phi_B(A_a) - A_a] / (2(d-1)), N_b analogo,
e' congiuntamente misurabile per coppie di POVM di rango uno casuali?
Si massimizza s con H_ab >= s * alpha_a beta_b / d^2 * I e marginali M, N: s >= 0 significa compatibile.
Uso: python test_rumore_DFK.py [d] [prove] [nA] [nB]"""
import io
import sys

import cvxpy as cp
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def rand_povm(d, n, rng):
    z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    q, r = np.linalg.qr(z)
    q = q * (np.diag(r) / np.abs(np.diag(r)))
    vecs = q[:, :d].conj()
    alpha = np.sum(np.abs(vecs) ** 2, axis=1)
    kets = vecs / np.sqrt(alpha)[:, None]
    return alpha, kets


def luders(alpha, kets, x):
    out = np.zeros_like(x)
    for al, k in zip(alpha, kets):
        p = np.outer(k, k.conj())
        out += al * p @ x @ p
    return out


def noise(alpha, kets, beta, bets, d):
    ms = []
    for al, k in zip(alpha, kets):
        p = np.outer(k, k.conj())
        ms.append((al * (np.eye(d) - p) + d * luders(beta, bets, al * p) - al * p) / (2 * (d - 1)))
    return ms


def jm_margin(ms, ns, wa, wb, d):
    na, nb = len(ms), len(ns)
    hs = [[cp.Variable((d, d), hermitian=True) for _ in range(nb)] for _ in range(na)]
    s = cp.Variable()
    cons = []
    for a in range(na):
        cons.append(sum(hs[a][b] for b in range(nb)) == ms[a])
        for b in range(nb):
            cons.append(hs[a][b] - s * (wa[a] * wb[b] / d ** 2) * np.eye(d) >> 0)
    for b in range(nb):
        cons.append(sum(hs[a][b] for a in range(na)) == ns[b])
    prob = cp.Problem(cp.Maximize(s), cons)
    prob.solve(solver=cp.CLARABEL)
    return s.value, prob.status


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    na = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    nb = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    rng = np.random.default_rng(777 + 10 * na + nb)
    vals = []
    for t in range(trials):
        alpha, kets = rand_povm(d, na, rng)
        beta, bets = rand_povm(d, nb, rng)
        ms = noise(alpha, kets, beta, bets, d)
        ns = noise(beta, bets, alpha, kets, d)
        assert np.allclose(sum(ms), np.eye(d)) and np.allclose(sum(ns), np.eye(d))
        assert min(np.linalg.eigvalsh(m)[0] for m in ms + ns) > -1e-12
        s, st = jm_margin(ms, ns, alpha, beta, d)
        vals.append(s)
    vals = np.array(vals)
    print("d=%d forma=(%d,%d) prove=%d  margine s: min %+.4e  mediana %+.4e  negativi(<-1e-7): %d"
          % (d, na, nb, trials, vals.min(), np.median(vals), int((vals < -1e-7).sum())))


if __name__ == "__main__":
    main()
