"""Test numerico (non una prova): "mezzo schema" dipendente dalla coppia.
Variabili g_ab >= 0, z_ab >= 0 con z_ab phi_a = 0 (per unita' di alpha_a beta_b):
 (i)   somma_b beta_b z_ab = x (I - P_a)
 (ii)  somma_b beta_b g_ab = l1 P_a + l2 I
 (iii) somma_a alpha_a (g_ab - z_ab) = mu Q_b + nu I
con x = (1-eta)/(2(d-1)), nu = (eta/2 - mu)/d, l1 = eta - x - mu, l2 = x - nu.  Si massimizza eta.
Se il mezzo schema vale per (A,B) e per (B,A) a eta, allora eta^jm(A,B) >= eta.
Uso: python mezzo_schema.py d istanze seme [S]"""
import os
import sys

import cvxpy as cp
import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cerca_genitore as cg  # noqa: E402


def half(pa, pb, d, in_s=False, full=False, fix_mu=False):
    na, nb = len(pa[0]), len(pb[0])
    eye = np.eye(d, dtype=complex)
    ps = [cg.proj(k) for k in pa[1]]
    qs = [cg.proj(k) for k in pb[1]]
    g = [[cp.Variable((d, d), hermitian=True) for _ in range(nb)] for _ in range(na)]
    z = [[cp.Variable((d, d), hermitian=True) for _ in range(nb)] for _ in range(na)]
    eta, mu = cp.Variable(), cp.Variable()
    x = (1 - eta) / (2 * (d - 1))
    nu = (eta / 2 - mu) / d
    l1 = eta - x - mu
    l2 = x - nu
    cons = [eta <= 1, eta >= 0]
    if fix_mu:
        cons.append(mu == eta / 2)
    for a in range(na):
        for b in range(nb):
            cons += [g[a][b] >> 0, z[a][b] >> 0, z[a][b] @ pa[1][a] == 0]
            if in_s:
                m = np.stack([pa[1][a], pb[1][b]], axis=1)
                u, s, _ = np.linalg.svd(m, full_matrices=True)
                perp = u[:, int((s > 1e-9).sum()):]
                if perp.shape[1]:
                    cons.append(g[a][b] @ perp == 0)
        cons.append(sum(pb[0][b] * z[a][b] for b in range(nb)) == x * (eye - ps[a]))
        cons.append(sum(pb[0][b] * g[a][b] for b in range(nb)) == l1 * ps[a] + l2 * eye)
    for b in range(nb):
        cons.append(sum(pa[0][a] * (g[a][b] - z[a][b]) for a in range(na)) == mu * qs[b] + nu * eye)
    prob = cp.Problem(cp.Maximize(eta), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
    except cp.error.SolverError:
        prob.solve(solver=cp.SCS, eps=1e-7, max_iters=200000)
    if eta.value is None:
        return float('nan'), float('nan'), prob.status
    if full:
        return float(eta.value), float(mu.value), prob.status, [[v.value for v in r] for r in g], [[v.value for v in r] for r in z]
    return float(eta.value), float(mu.value), prob.status


def main():
    d, count, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    in_s = len(sys.argv) > 4 and "S" in sys.argv[4]
    fix_mu = len(sys.argv) > 4 and "M" in sys.argv[4]
    inst = cg.make_instances(d, np.random.default_rng(seed), count)
    e0 = (1 + 1 / np.sqrt(d)) / 2
    worst = 9
    for idx, (pa, pb) in enumerate(inst):
        if len(pa[0]) * len(pb[0]) > 40:
            continue
        e1, m1, s1 = half(pa, pb, d, in_s, fix_mu=fix_mu)
        e2, m2, s2 = half(pb, pa, d, in_s, fix_mu=fix_mu)
        worst = min(worst, e1, e2)
        print("istanza %2d forma (%d,%d): eta_AB %.6f (%+.2e, mu %.4f) %s | eta_BA %.6f (%+.2e, mu %.4f) %s"
              % (idx, len(pa[0]), len(pb[0]), e1, e1 - e0, m1, s1, e2, e2 - e0, m2, s2))
    print("S=%s mu_fisso=%s  minimo: %.6f  eta0: %.6f" % (in_s, fix_mu, worst, e0))


if __name__ == "__main__":
    main()
