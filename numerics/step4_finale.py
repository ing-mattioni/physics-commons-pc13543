import sys, io, os, time, pickle, json
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, warnings
warnings.filterwarnings("ignore")
from multiprocessing import Pool
from jm_core import *
from step3_e3_e4 import unpack, lbfgs

def cj(M):
    M = np.asarray(M); return dict(re=M.real.tolist(), im=M.imag.tolist())
def wv(V):
    w = np.sum(abs(V) ** 2, axis=1); return w, V.conj() / np.sqrt(w)[:, None]
def dev(V, W, d):
    """scarto dagli overlap 1/d, solo esiti con peso > 1e-3"""
    a, P = wv(V); b, Q = wv(W); O = abs(P.conj() @ Q.T) ** 2
    return a, b, O, abs(O[a > 1e-3][:, b > 1e-3] - 1 / d).max()

def final(a):
    sh, d, tag, x = a
    WA, WB = unpack(x, *sh, d); VA, VB = polar_iso(WA), polar_iso(WB)
    A, B = povm_from_V(VA), povm_from_V(VB)
    v, G, H, st = eta_jm_cvxpy(list(A), list(B), full=True)
    f = eta_jm_fast(A, B, tol=1e-11, full=True)
    s = eta_jm_cvxpy(list(A), list(B), solver="SCS")
    a_, b_, O, dv = dev(VA, VB, d)
    rec = dict(d=d, shape=sh, origine=tag, eta_jm_cvxpy_clarabel=v, eta_jm_duale=f[0], eta_jm_scs=s, eta0=eta0(d), stato=st,
               residui=residuals(A, B, v, G, H), alpha=a_.tolist(), beta=b_.tolist(), overlap=O.tolist(),
               scarto_max_overlap_da_1_su_d=dv, phi=cj(wv(VA)[1]), psi=cj(wv(VB)[1]), G=cj(G), H=cj(H))
    return rec

if __name__ == "__main__":
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace", line_buffering=True)
    log = open(os.path.join(OUT, "step4_finale.log"), "w", encoding="utf-8")
    def pr(*a):
        s = " ".join(str(x) for x in a); print(s); log.write(s + "\n"); log.flush()
    np.set_printoptions(precision=5, suppress=True, linewidth=140)
    t0 = time.time(); d = 3
    res = pickle.load(open(os.path.join(OUT, "e3_tutti.pkl"), "rb"))
    jobs = []
    for sh, R in res.items():
        R = sorted(R, key=lambda r: r[1]); jobs.append((sh, d, R[0][0], R[0][2]))
        D = np.array([dev(polar_iso(u), polar_iso(w), d)[3] for u, w in (unpack(r[2], *sh, d) for r in R)])
        pr(f"{sh}: n={len(R)} min-eta0={R[0][1]-eta0(d):+.1e} max-eta0={R[-1][1]-eta0(d):+.1e}; sotto eta0-1e-6: {sum(r[1]<eta0(d)-1e-6 for r in R)}; scarto overlap da 1/3 (pesi>1e-3): min={D.min():.1e} mediana={np.median(D):.1e} max={D.max():.1e}")
    with Pool(6) as p:
        for r in p.map(final, jobs, chunksize=1):
            sh = r["shape"]; fn = f"best_d3_{sh[0]}x{sh[1]}.json"
            json.dump(r, open(os.path.join(OUT, fn), "w", encoding="utf-8"))
            pr(f"\n{fn} ({r['origine']}): cvxpy={r['eta_jm_cvxpy_clarabel']:.10f} duale={r['eta_jm_duale']:.10f} scs={r['eta_jm_scs']:.10f} eta0={r['eta0']:.10f} residui={r['residui']}")
            pr("alpha", np.array(r["alpha"]), "beta", np.array(r["beta"])); pr(np.array(r["overlap"]))
        # extra: discesa L-BFGS su forme piu' grandi e d = 4
        for dd, sh, n in ((3, (3, 6), 8), (3, (6, 6), 8), (4, (4, 5), 6), (4, (5, 5), 6)):
            rng = np.random.default_rng([11, dd, *sh])
            R = p.map(lbfgs, [(*sh, dd, rng.normal(size=2 * sum(sh) * dd), str(i)) for i in range(n)], chunksize=1)
            pr(f"extra L-BFGS d={dd} {sh}: valori-eta0:", " ".join(f"{v:+.1e}" for v in sorted(r[1] - eta0(dd) for r in R)), f"t={time.time()-t0:.0f}s")
