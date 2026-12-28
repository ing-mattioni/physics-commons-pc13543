import sys, io, os, time, pickle, json
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from jm_core import *
D3 = 3

def unpack(x, nA, nB, d):
    k = 2 * nA * d
    f = lambda y, n: (y[:n * d] + 1j * y[n * d:]).reshape(n, d)
    return f(x[:k], nA), f(x[k:], nB)
def pack(WA, WB):
    return np.concatenate([WA.real.ravel(), WA.imag.ravel(), WB.real.ravel(), WB.imag.ravel()])
def val(x, nA, nB, d, tol=1e-8):
    WA, WB = unpack(x, nA, nB, d)
    return eta_jm_fast(povm_from_V(polar_iso(WA)), povm_from_V(polar_iso(WB)), tol=tol)

def polar_grad(W, GV):
    """gradiente reale rispetto a W dato quello rispetto a V = polar(W)"""
    U, s, Vh = np.linalg.svd(W, full_matrices=False)
    M = U.conj().T @ GV @ Vh.conj().T
    S = s[:, None] + s[None, :]
    K = (M - M.conj().T) / S
    perp = (GV @ Vh.conj().T - U @ M) / s[None, :]
    return (U @ K + perp) @ Vh

def valgrad(x, nA, nB, d):
    WA, WB = unpack(x, nA, nB, d)
    VA, VB = polar_iso(WA), polar_iso(WB)
    e, X, Y, N, G, H, st = eta_jm_fast(povm_from_V(VA), povm_from_V(VB), tol=1e-9, full=True)
    # d eta = eta [sum tr X_a dA_a + sum tr Y_b dB_b],  A_a = conj(v) v^T
    gB = 2 * e * np.einsum("bj,bji->bi", VB, Y)
    gA = 2 * e * np.einsum("aj,aji->ai", VA, X)
    return e, pack(polar_grad(WA, gA), polar_grad(WB, gB))

def lbfgs(a):
    nA, nB, d, x0, tag = a
    r = minimize(valgrad, x0, args=(nA, nB, d), jac=True, method="L-BFGS-B", options=dict(maxiter=150, maxfun=250))
    return tag, float(r.fun), r.x, int(r.nfev)

def descent(a):
    """senza derivate: perturbazione casuale con passo adattivo, poi Nelder-Mead breve"""
    nA, nB, d, x0, tag, s0, nev, seed = a
    rng = np.random.default_rng(seed)
    x = x0 / np.sqrt(np.mean(x0 ** 2)); f = val(x, nA, nB, d); s = s0; n = 1
    while n < nev and s > 1e-6:
        dx = rng.normal(size=x.size)
        if rng.random() < .5:                       # meta' delle mosse: poche coordinate
            dx *= rng.random(x.size) < 4 / x.size
        y = x + s * dx; g = val(y, nA, nB, d); n += 1
        if g < f: x, f, s = y, g, s * 1.6
        else: s *= 0.93
    return tag, float(f), x, n

def main():
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace", line_buffering=True)
    log = open(os.path.join(OUT, "step3_e3_e4.log"), "a" if len(sys.argv) > 1 else "w", encoding="utf-8")
    def pr(*a):
        s = " ".join(str(x) for x in a); print(s); log.write(s + "\n"); log.flush()
    t0 = time.time(); d = D3
    # controllo del gradiente
    rng = np.random.default_rng(5); x = rng.normal(size=2 * 8 * 3); u = rng.normal(size=x.size); h = 1e-4
    g = valgrad(x, 4, 4, 3)[1] @ u; fd = (val(x + h * u, 4, 4, 3, 1e-11) - val(x - h * u, 4, 4, 3, 1e-11)) / 2 / h
    pr(f"gradiente: analitico={g:.7f} differenze finite={fd:.7f}")
    best = pickle.load(open(os.path.join(OUT, "e2_e5_migliori.pkl"), "rb")) if os.path.exists(os.path.join(OUT, "e2_e5_migliori.pkl")) else {}
    arg = [int(v) for v in sys.argv[1:]]             # opzionale: nA nB n_da_zero n_rifinitura (riprende i risultati)
    n0, n1 = arg[2:] if arg else (1200, 400)
    res = pickle.load(open(os.path.join(OUT, "e3_tutti.pkl"), "rb")) if arg else {}
    with Pool(8) as p:
        for sh in ([tuple(arg[:2])] if arg else [(3, 3), (3, 4), (4, 4), (4, 5), (5, 5)]):
            nA, nB = sh; rng = np.random.default_rng([7, nA, nB])
            st = [(nA, nB, d, rng.normal(size=2 * (nA + nB) * d), f"casuale{i}") for i in range(24)]
            st += [(nA, nB, d, pack(b[1], b[2]), f"E2best{i}") for i, b in enumerate(best.get((d, nA, nB), [])[:8])]
            R1 = p.map(lbfgs, st, chunksize=1)
            v1 = np.sort([r[1] for r in R1])
            pr(f"{sh} L-BFGS ({len(st)} partenze) t={time.time()-t0:.0f}s valori-eta0:", " ".join(f"{v-eta0(d):+.1e}" for v in v1))
            # senza derivate: 8 da zero (4 casuali + 4 migliori E2) + 8 rifiniture dei migliori L-BFGS
            s0 = st[:4] + (st[24:28] or st[4:8])
            J = [(nA, nB, d, s[3], "DF-" + s[4], 0.3, n0, [1, i]) for i, s in enumerate(s0)]
            R1s = sorted(R1, key=lambda r: r[1])[:8]
            J += [(nA, nB, d, r[2], "DFrif-" + r[0], 1e-2, n1, [2, i]) for i, r in enumerate(R1s)]
            R2 = p.map(descent, J, chunksize=1)
            pr(f"{sh} senza derivate da zero t={time.time()-t0:.0f}s valori-eta0:", " ".join(f"{r[1]-eta0(d):+.1e}" for r in R2[:8]))
            pr(f"{sh} rifinitura senza derivate: valori-eta0:", " ".join(f"{r[1]-eta0(d):+.1e}" for r in R2[8:]))
            res[sh] = [(r[0], r[1], r[2]) for r in list(R1) + list(R2)]
            pickle.dump(res, open(os.path.join(OUT, "e3_tutti.pkl"), "wb"))
    pr(f"fine t={time.time()-t0:.0f}s")
if __name__ == "__main__":
    main()
