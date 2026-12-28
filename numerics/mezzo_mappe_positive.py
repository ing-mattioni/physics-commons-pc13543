"""Test numerico (non una prova): mezzo schema con mappe positive decomponibili, una sola misura A.
Mappe lineari G_a, Z_a (rappresentazione di Heisenberg, applicate poi ai Q_b di un B qualsiasi), ciascuna CP + coCP:
  G_a(I) = (eta/2) P_a + x (I - P_a),  Z_a(I) = x (I - P_a),  somma_a alpha_a (G_a - Z_a) = (eta/2) id,  x = (1-eta)/(2(d-1)).
Si massimizza eta.  modo "cp": solo parti CP;  "dec": CP + coCP.
Uso: python mezzo_mappe_positive.py d n istanze seme modo [conc]"""
import os
import sys

import cvxpy as cp
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cerca_genitore as cg  # noqa: E402


def solve(weights, kets, d, mode, full=False):
    n = len(weights)
    eye = np.eye(d, dtype=complex)
    om = np.eye(d, dtype=complex).reshape(d * d, 1)
    omega = om @ om.conj().T
    eta = cp.Variable()
    x = (1 - eta) / (2 * (d - 1))
    cons = [eta <= 1, eta >= 0]
    tot = 0
    store = []
    for a in range(n):
        p = cg.proj(kets[a])
        parts = {}
        for name in ("g", "z"):
            j1 = cp.Variable((d * d, d * d), hermitian=True)
            cons.append(j1 >> 0)
            j = j1
            if mode == "dec":
                j2 = cp.Variable((d * d, d * d), hermitian=True)
                cons.append(j2 >> 0)
                j = j1 + cp.partial_transpose(j2, [d, d], axis=1)
                parts[name] = (j1, j2)
            else:
                parts[name] = (j1, None)
            target = x * (eye - p) + ((eta / 2) * p if name == "g" else 0)
            cons.append(cp.partial_trace(j, [d, d], axis=1) == target)
            tot = tot + weights[a] * (j if name == "g" else -j)
        store.append(parts)
    cons.append(tot == (eta / 2) * omega)
    prob = cp.Problem(cp.Maximize(eta), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
    except cp.error.SolverError:
        prob.solve(solver=cp.SCS, eps=1e-7, max_iters=200000)
    if full:
        return float(eta.value), prob.status, store
    return float(eta.value), prob.status


def main():
    d, n, count, seed, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    conc = float(sys.argv[6]) if len(sys.argv) > 6 else 0.5
    rng = np.random.default_rng(seed)
    e0 = (1 + 1 / np.sqrt(d)) / 2
    w = np.ones(d); k = [np.eye(d, dtype=complex)[:, i] for i in range(d)]
    print("d=%d n=%d modo=%s eta0=%.6f" % (d, n, mode, e0))
    print("base: eta=%.6f %s" % solve(w, k, d, mode))
    worst = 9
    for i in range(count):
        pv = cg.rand_povm(d, n, rng, conc)
        e, st = solve(pv[0], pv[1], d, mode)
        worst = min(worst, e)
        print("istanza %2d: eta=%.6f (%+.2e) %s" % (i, e, e - e0, st))
    print("minimo:", worst, "eta0:", e0)


if __name__ == "__main__":
    main()
