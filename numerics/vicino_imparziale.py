"""Prova numerica (non una prova): coppie di POVM non proiettivi vicine a una coppia imparziale, d = 3.
A = POVM piatto a 4 esiti; B_theta = base canonica con il primo vettore sdoppiato in cos(theta) e1 +- sin(theta) e2.
Si stampano eta^jm e i due valori dello schema da un solo lato.  Uso: python vicino_imparziale.py"""
import os
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jm_core as jc  # noqa: E402
import mezzo_schema as ms  # noqa: E402


def main():
    d = 3
    e0 = (1 + 1 / np.sqrt(d)) / 2
    w = np.exp(2j * np.pi / 4)
    fa = np.array([[w ** (b * k) for k in range(d)] for b in range(4)]) / np.sqrt(d)
    pa = (np.full(4, d / 4), fa)
    for th in (0.02, 0.05, 0.1, 0.2, 0.4, 0.6):
        c, s = np.cos(th), np.sin(th)
        kets = np.array([[c, s, 0], [c, -s, 0], [0, 1, 0], [0, 0, 1]], dtype=complex)
        wts = np.array([1 / (2 * c * c), 1 / (2 * c * c), 1 - (s / c) ** 2, 1.0])
        pb = (wts, kets)
        A = [pa[0][a] * np.outer(pa[1][a], pa[1][a].conj()) for a in range(4)]
        B = [pb[0][b] * np.outer(pb[1][b], pb[1][b].conj()) for b in range(4)]
        assert np.abs(sum(A) - np.eye(d)).max() < 1e-12 and np.abs(sum(B) - np.eye(d)).max() < 1e-12
        eta = jc.eta_jm_cvxpy(A, B)
        e1, _, s1 = ms.half(pa, pb, d, False, fix_mu=True)
        e2, _, s2 = ms.half(pb, pa, d, False, fix_mu=True)
        print("theta=%.2f: eta^jm - eta0 = %+.3e | un lato, A invertito: %+.3e (%s) | B invertito: %+.3e (%s)" % (th, eta - e0, e1 - e0, s1, e2 - e0, s2))


if __name__ == "__main__":
    main()
