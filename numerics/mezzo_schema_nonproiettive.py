"""Lotto numerico (non una prova): condizione da un solo lato per coppie in cui nessuna misura e' proiettiva.
Per ogni coppia: massimo eta dello schema con rumore invertito sul lato A e sul lato B.
Uso: python mezzo_schema_nonproiettive.py d quante seme"""
import os
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cerca_genitore as cg  # noqa: E402
import mezzo_schema as ms  # noqa: E402


def main():
    d, count, seed = (int(x) for x in sys.argv[1:4])
    rng = np.random.default_rng(seed)
    e0 = (1 + 1 / np.sqrt(d)) / 2
    lo = []
    for i in range(count):
        na, nb = int(rng.integers(d + 1, d + 4)), int(rng.integers(d + 1, d + 4))
        sk = float(rng.choice([0.0, 0.6, 1.3]))
        pa, pb = cg.rand_povm(d, na, rng, sk), cg.rand_povm(d, nb, rng, sk)
        e1, _, s1 = ms.half(pa, pb, d, False, fix_mu=True)
        e2, _, s2 = ms.half(pb, pa, d, False, fix_mu=True)
        lo += [e1 - e0, e2 - e0]
        print("coppia %2d forma (%d,%d) asimmetria %.1f: lato A %.6f (%+.2e) %s | lato B %.6f (%+.2e) %s" % (i, na, nb, sk, e1, e1 - e0, s1, e2, e2 - e0, s2))
    print("d=%d: %d coppie, scarto minimo da eta0: %+.3e" % (d, count, min(lo)))


if __name__ == "__main__":
    main()
