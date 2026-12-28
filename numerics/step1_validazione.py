import sys, io, os, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace", line_buffering=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from jm_core import *
log = open(os.path.join(OUT, "step1_validazione.log"), "w", encoding="utf-8")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n"); log.flush()
def bloch(t):
    s = np.sin(t); c = np.cos(t)
    P = lambda sg: (np.eye(2) + sg * np.array([[c, s], [s, -c]])) / 2
    return [P(1).astype(complex), P(-1).astype(complex)]
def test(name, A, B, exp=None):
    A = [np.asarray(a, complex) for a in A]; B = [np.asarray(b, complex) for b in B]
    t = time.time(); v, G, H, st = eta_jm_cvxpy(A, B, full=True); t1 = time.time() - t
    t = time.time(); f = eta_jm_fast(A, B, full=True); t2 = time.time() - t
    pr(f"{name}: exp={exp if exp is None else format(exp,'.10f')} cvxpy={v:.10f} ({st},{t1:.2f}s) fast={f[0]:.10f} ({f[-1]},{t2*1e3:.0f}ms)",
       "" if exp is None else f"err_cvxpy={v-exp:.1e} err_fast={f[0]-exp:.1e}")
    pr("   residui cvxpy (eq, minG, minH):", residuals(A, B, v, G, H), " fast:", residuals(A, B, f[0], f[4], f[5]))
    return v, f[0]
test("d2 z/x", bloch(0), bloch(np.pi / 2), 2 * (np.sqrt(2) - 1))
for th, n in ((np.pi / 8, "pi/8"), (np.pi / 6, "pi/6")):
    test("d2 theta=" + n, bloch(th), bloch(-th), 2 / (1 + np.cos(th) + np.sin(th)))
for d in (3, 4):
    test(f"d{d} std/Fourier", basis_povm(np.eye(d, dtype=complex)), basis_povm(fourier(d)), eta0(d))
rng = np.random.default_rng(1)
c, f = [], []
for _ in range(20):
    A = povm_from_V(haar_iso(3, 3, rng)); B = povm_from_V(haar_iso(3, 3, rng))
    c.append(eta_jm_cvxpy(list(A), list(B))); f.append(eta_jm_fast(A, B))
c, f = np.array(c), np.array(f)
pr(f"d3 20 coppie di basi Haar: min cvxpy={c.min():.10f} min fast={f.min():.10f} eta0={eta0(3):.10f} sotto(eta0-1e-7)={int((c<eta0(3)-1e-7).sum())} max|cvxpy-fast|={abs(c-f).max():.1e}")
# coerenza su POVM generali, inclusa stima di velocita'
for sh in ((3, 4), (4, 5), (6, 6), (9, 9)):
    A = povm_from_V(haar_iso(sh[0], 3, rng)); B = povm_from_V(haar_iso(sh[1], 3, rng))
    assert abs(A.sum(0) - np.eye(3)).max() < 1e-12
    test(f"d3 POVM casuale {sh}", A, B)
