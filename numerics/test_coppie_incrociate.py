"""Test numerico (non una prova): compatibilita' delle coppie parziali di rumore per POVM di rango uno casuali.
 crociata: (alpha_a (I-P_a)/(d-1))_a  con  ((d Phi_A(B_b) - B_b)/(d-1))_b
 diretta : ((d Phi_B(A_a) - A_a)/(d-1))_a  con  ((d Phi_A(B_b) - B_b)/(d-1))_b
Uso: python test_coppie_incrociate.py d prove nA nB"""
import io
import sys

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from test_rumore_DFK import jm_margin, luders, rand_povm  # noqa: E402


def main():
    d, trials, na, nb = (int(x) for x in sys.argv[1:5])
    rng = np.random.default_rng(4242 + 10 * na + nb)
    cross, direct = [], []
    for _ in range(trials):
        alpha, kets = rand_povm(d, na, rng)
        beta, bets = rand_povm(d, nb, rng)
        eye = np.eye(d)
        m1 = [al * (eye - np.outer(k, k.conj())) / (d - 1) for al, k in zip(alpha, kets)]
        n2 = [(d * luders(alpha, kets, be * np.outer(k, k.conj())) - be * np.outer(k, k.conj())) / (d - 1) for be, k in zip(beta, bets)]
        m2 = [(d * luders(beta, bets, al * np.outer(k, k.conj())) - al * np.outer(k, k.conj())) / (d - 1) for al, k in zip(alpha, kets)]
        cross.append(jm_margin(m1, n2, alpha, beta, d)[0])
        direct.append(jm_margin(m2, n2, alpha, beta, d)[0])
    for name, v in (("crociata", np.array(cross)), ("diretta ", np.array(direct))):
        print("d=%d (%d,%d) %s: min %+.3e mediana %+.3e negativi %d/%d" % (d, na, nb, name, v.min(), np.median(v), int((v < -1e-7).sum()), trials))


main()
