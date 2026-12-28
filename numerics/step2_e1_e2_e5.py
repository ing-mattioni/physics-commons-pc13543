import sys, io, os, time, pickle
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
from jm_core import *

def job(a):
    d, nA, nB, seed = a
    rng = np.random.default_rng([d, nA, nB, seed])
    VA, VB = haar_iso(nA, d, rng), haar_iso(nB, d, rng)
    A, B = povm_from_V(VA), povm_from_V(VB)
    chk = max(abs(A.sum(0) - np.eye(d)).max(), abs(B.sum(0) - np.eye(d)).max())
    r = eta_jm_fast(A, B, tol=1e-9, full=True)
    return a, r[0], r[-1], chk, VA, VB

def e1(a):
    d, n = a
    A = basis_povm(np.eye(d, dtype=complex)); B = flat_povm(d, n)
    assert abs(B.sum(0) - np.eye(d)).max() < 1e-12
    f = eta_jm_fast(A, B, full=True)
    c = eta_jm_cvxpy(list(A), list(B))
    return d, n, f[0], f[-1], c

if __name__ == "__main__":
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace", line_buffering=True)
    log = open(os.path.join(OUT, "step2_e1_e2_e5.log"), "w", encoding="utf-8")
    def pr(*a):
        s = " ".join(str(x) for x in a); print(s); log.write(s + "\n"); log.flush()
    t0 = time.time()
    with Pool(8) as p:
        pr("E1  d n fast status cvxpy fast-eta0")
        for r in p.map(e1, [(3, n) for n in range(3, 13)] + [(4, n) for n in range(4, 11)], chunksize=1):
            pr(f"  {r[0]} {r[1]:2d} {r[2]:.9f} {r[3]} {r[4]:.9f} {r[2]-eta0(r[0]):+.2e}")
        pr(f"t={time.time()-t0:.0f}s")
        best = {}
        plan = [(3, s, 400) for s in ((3,4),(4,4),(3,5),(4,5),(5,5),(3,6),(6,6))] + [(3,(3,9),300),(3,(9,9),200)]
        plan += [(4, s, 100) for s in ((4,5),(5,5),(4,8))]
        for d, sh, n in plan:
            R = p.map(job, [(d, *sh, s) for s in range(n)], chunksize=4)
            v = np.array([r[1] for r in R]); bad = sum(r[2] not in ("Solved", "AlmostSolved") for r in R)
            pr(f"{'E2' if d==3 else 'E5'} d={d} {sh} n={n} min={v.min():.7f} p5={np.percentile(v,5):.7f} med={np.median(v):.7f} sotto={int((v<eta0(d)-1e-6).sum())} status_anomali={bad} maxerrPOVM={max(r[3] for r in R):.0e} t={time.time()-t0:.0f}s")
            o = np.argsort(v)[:12]; best[(d, *sh)] = [(R[i][1], R[i][4], R[i][5]) for i in o]
    pickle.dump(best, open(os.path.join(OUT, "e2_e5_migliori.pkl"), "wb"))
