"""Esperimento 1: genitori lineari in B. Valore eta^ch(A) (virgola mobile, non una prova).

Convenzione di Choi: J(Phi) = somma_ij Phi(E_ij) (x) E_ij, quindi Phi(X) = Tr_2[J (I (x) X^T)],
Phi(X) = K X K^+  ->  J = |K>><<K| con |K>> = K letto per righe;  Phi(I) = Tr_2 J;  aggiunta di Tr_2: X -> X (x) I.

Primale: max eta, G_a, H_a >= 0 (d^2 x d^2), somma_a (G_a - H_a) = eta Omega, Tr_2(G_a - H_a) = eta A_a, somma_a Tr_2 G_a = I.
Duale risolto (Clarabel): min tr N  s.t.  0 <= W + X_a (x) I <= N (x) I,  tr N = 1 + <W,Omega> + somma_a <X_a,A_a>.
I moltiplicatori dei coni sono i Choi G_a, H_a.
Con Q (isometria d^2 x s) i Choi sono ristretti a Q g Q^+ (usato da ansatz_bimodulo.py).
Variante un lato: Tr_2 H_a = (1-eta) alpha_a (I-P_a)/(d-1), con riduzione facciale (H_a vive su phi_a^perp (x) C^d).

Uso: python canale_identita.py test | run [processi] | min [processi] [d=3|4] | simula
(simula: per le POVM di rango due, condizione necessaria per essere miscela di basi rielaborate, forma della Proposizione 3:
A = somma_m N^m, m = conteggi per esito con somma d, N^m_a >= 0, somma_a N^m_a = p_m I, tr N^m_a = p_m m_a;
t = massima frazione tale che t A + (1-t) (tr A_a / d) I la soddisfa; t < 1 -> A non ha quella forma)
(min: discesa locale di eta^ch sulle POVM di rango uno, gradiente d eta/d A_a = eta X_a)
"""
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import scipy.sparse as sp

from cerca_genitore import rand_povm
from jm_core import _basis, basis_povm, eta0, eta_jm_fast, flat_povm, haar_iso, povm_from_V, residuals

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "logs")
SEED = 20261231


def coords(m, M):
    E = _basis(m)[0]
    M = np.asarray(M)
    return np.real(M.reshape(M.shape[0], -1) @ E.conj().reshape(m * m, -1).T)


def omega(d):
    v = np.eye(d).ravel()
    return np.outer(v, v).astype(complex)


def tr2(J):
    d = int(round(np.sqrt(J.shape[0])))
    return np.einsum("ikjk->ij", J.reshape(d, d, d, d))


def choi_from_kraus(Ks):
    return sum(np.outer(K.ravel(), K.ravel().conj()) for K in Ks)


def apply_choi(J, X):
    d = X.shape[0]
    return np.einsum("ikjl,kl->ij", J.reshape(d, d, d, d), X)


def solve_channel(A, Q=None, onesided=False, tol=1e-9, max_iter=200):
    """-> dict(eta_dual, eta_primal, G, H, status, iter)"""
    import clarabel
    A = np.asarray(A, complex)
    n, d = A.shape[0], A.shape[1]
    D = d * d
    I = np.eye(d)
    if Q is None:
        Q = np.eye(D, dtype=complex)
    s = Q.shape[1]
    Ed = _basis(d)[0]
    Es, Ss = _basis(s)
    Ss = sp.csc_matrix(Ss)
    liftX = np.array([np.kron(e, I) for e in Ed])
    LX = sp.csc_matrix(coords(s, Q.conj().T @ liftX @ Q).T)
    LW = sp.identity(s * s, format="csc")
    om = coords(s, (Q.conj().T @ omega(d) @ Q)[None])[0]
    ac = coords(d, A)
    nW, nX = s * s, D
    ncolX = (n - 1) * nX
    if onesided:
        vs, al = [], []
        for a in range(n):
            e, u = np.linalg.eigh(A[a])
            assert e[-2] < 1e-9 * max(1, e[-1]), "un lato: serve rango uno"
            al.append(e[-1])
            vs.append(u[:, :-1])
        k = d - 1
        Ek = _basis(k)[0]
        nZ = k * k
        nvar = nW + ncolX + n * nZ
        r = np.concatenate([al[a] / (d - 1) * coords(k, np.eye(k, dtype=complex)[None])[0] for a in range(n)])
        mh = k * d
        Eh, Sh = _basis(mh)
        Sh = sp.csc_matrix(Sh)
        Lz = sp.csc_matrix(coords(mh, np.array([np.kron(e, I) for e in Ek])).T)
    else:
        nvar = nW + ncolX + D
        r = coords(d, I[None].astype(complex))[0]
        mh = s
        Sh = Ss
    q = np.zeros(nvar)
    q[nW + ncolX:] = r
    row = np.concatenate([-om, -ac[:-1].ravel(), r])
    rows = [sp.csc_matrix(row[None, :])]

    def blk(a, WP, XP, ZP, za):
        """riga di coni con blocchi su W, X_a, Z"""
        parts = [WP]
        for c in range(n - 1):
            parts.append(XP if c == a else sp.csc_matrix((WP.shape[0], nX)))
        if onesided:
            for c in range(n):
                parts.append(ZP if (ZP is not None and c == za) else sp.csc_matrix((WP.shape[0], nZ)))
        else:
            parts.append(ZP if ZP is not None else sp.csc_matrix((WP.shape[0], D)))
        return sp.hstack(parts, format="csc")

    for a in range(n):
        rows.append(blk(a, -Ss @ LW, -Ss @ LX, None, a))
    for a in range(n):
        if onesided:
            V = np.kron(vs[a], I)
            LWa = sp.csc_matrix(coords(mh, V.conj().T @ Es @ V).T)
            LXa = sp.csc_matrix(coords(mh, V.conj().T @ liftX @ V).T)
            rows.append(blk(a, Sh @ LWa, Sh @ LXa, -Sh @ Lz, a))
        else:
            rows.append(blk(a, Ss @ LW, Ss @ LX, -Ss @ LX, a))
    M = sp.vstack(rows, format="csc")
    M.data[np.abs(M.data) < 1e-15] = 0
    M.eliminate_zeros()
    b = np.zeros(M.shape[0])
    b[0] = 1
    cones = [clarabel.ZeroConeT(1)] + [clarabel.PSDTriangleConeT(2 * s)] * n + [clarabel.PSDTriangleConeT(2 * mh)] * n
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_iter = max_iter
    st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = tol
    st.max_threads = 1
    sol = clarabel.DefaultSolver(sp.csc_matrix((nvar, nvar)), q, M, b, cones, st).solve()
    z = np.array(sol.z)
    lg, lh = Ss.shape[0], Sh.shape[0]
    zg = z[1:1 + n * lg].reshape(n, lg)
    zh = z[1 + n * lg:].reshape(n, lh)
    G = np.einsum("ak,kij->aij", zg @ Ss, Es)
    G = Q @ G @ Q.conj().T
    H = np.einsum("ak,kij->aij", zh @ Sh, _basis(mh)[0])
    if onesided:
        H = np.array([np.kron(vs[a], I) @ H[a] @ np.kron(vs[a], I).conj().T for a in range(n)])
    else:
        H = Q @ H @ Q.conj().T
    X = np.zeros((n, d, d), complex)
    X[:-1] = np.einsum("ak,kij->aij", np.array(sol.x)[nW:nW + ncolX].reshape(n - 1, nX), Ed)
    return dict(eta_dual=float(q @ np.array(sol.x)), eta_primal=float(-z[0]), G=G, H=H, X=X, status=str(sol.status),
                iter=int(sol.iterations))


def check_maps(A, eta, G, H, onesided=False):
    """massima violazione di (i), (ii), (iii) [e del vincolo un lato] e autovalore minimo dei Choi"""
    d = A[0].shape[0]
    n = len(A)
    r = [np.abs(G.sum(0) - H.sum(0) - eta * omega(d)).max()]
    r.append(max(np.abs(tr2(G[a]) - tr2(H[a]) - eta * A[a]).max() for a in range(n)))
    r.append(np.abs(sum(tr2(g) for g in G) - np.eye(d)).max())
    if onesided:
        t = [np.real(np.trace(x)) for x in A]
        r.append(max(np.abs(tr2(H[a]) - (1 - eta) * (t[a] * np.eye(d) - A[a]) / (d - 1)).max() for a in range(n)))
    return float(max(r)), float(min(np.linalg.eigvalsh(G).min(), np.linalg.eigvalsh(H).min()))


# ---------- famiglie di POVM ----------
def rank_povm(d, n, rank, rng):
    W = []
    for _ in range(n):
        Z = rng.normal(size=(d, rank)) + 1j * rng.normal(size=(d, rank))
        W.append(Z @ Z.conj().T)
    W = np.array(W)
    e, u = np.linalg.eigh(W.sum(0))
    T = u @ np.diag(e ** -0.5) @ u.conj().T
    return T @ W @ T


def tetra():
    V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], complex) / np.sqrt(3)
    return 0.75 * np.einsum("ai,aj->aij", V, V.conj())


def sic3():
    w = np.exp(2j * np.pi / 3)
    v = np.array([0, 1, -1], complex) / np.sqrt(2)
    X = np.roll(np.eye(3), 1, axis=0)
    Z = np.diag([1, w, w * w])
    out = []
    for i in range(3):
        for j in range(3):
            u = np.linalg.matrix_power(X, i) @ np.linalg.matrix_power(Z, j) @ v
            out.append(np.outer(u, u.conj()) / 3)
    return np.array(out)


def skew_povm(d, n, rng, sk):
    al, k = rand_povm(d, n, rng, sk)
    return np.einsum("a,ai,aj->aij", al, k, k.conj())


def famiglie():
    """lista di (famiglia, indice, seme, A)"""
    out = []
    spec = [("Haar d3 n4", 3, 4, 15), ("Haar d3 n5", 3, 5, 15), ("Haar d3 n6", 3, 6, 15), ("Haar d3 n9", 3, 9, 15),
            ("Haar d4 n5", 4, 5, 8), ("Haar d4 n6", 4, 6, 8), ("Haar d4 n8", 4, 8, 8)]
    for f, (nm, d, n, c) in enumerate(spec):
        for i in range(c):
            sd = [SEED, f, i]
            out.append((nm, i, sd, povm_from_V(haar_iso(n, d, np.random.default_rng(sd)))))
    out += [("piatto(3,4)", 0, None, flat_povm(3, 4)), ("piatto(3,5)", 0, None, flat_povm(3, 5)),
            ("piatto(4,5)", 0, None, flat_povm(4, 5)), ("tetraedro d3", 0, None, tetra()), ("SIC d3", 0, None, sic3())]
    for f, n in ((20, 3), (21, 4)):
        for i in range(6):
            sd = [SEED, f, i]
            out.append(("rango2 d3 n%d" % n, i, sd, rank_povm(3, n, 2, np.random.default_rng(sd))))
    for f, n in ((30, 4), (31, 6)):  # pesi molto disuguali (aggiunta)
        for i in range(10):
            sd = [SEED, f, i]
            out.append(("sbilanciato d3 n%d" % n, i, sd, skew_povm(3, n, np.random.default_rng(sd), 1.5)))
    for A in [o[3] for o in out]:
        assert np.abs(A.sum(0) - np.eye(A.shape[1])).max() < 1e-12
    return out


def max_ortho(A, tol=1e-9):
    """massimo numero di vettori mutuamente ortogonali tra gli elementi di rango uno"""
    import itertools
    d = A.shape[1]
    t = np.real(np.einsum("aii->a", A))
    ov = np.abs(np.einsum("aij,bji->ab", A, A)) / np.outer(t, t)
    for k in range(d, 1, -1):
        for S in itertools.combinations(range(len(A)), k):
            if all(ov[i, j] < tol for i, j in itertools.combinations(S, 2)):
                return k
    return 1


def job(arg):
    k, nm, i, sd, A, onesided = arg
    t0 = time.time()
    try:
        s = solve_channel(A, onesided=onesided)
        res, mn = check_maps(A, s["eta_primal"], s["G"], s["H"], onesided)
        r = dict(k=k, fam=nm, i=i, seed=sd, d=A.shape[1], n=len(A), onesided=onesided, eta=s["eta_primal"],
                 eta_dual=s["eta_dual"], status=s["status"], iter=s["iter"], res=res, mineig=mn)
    except Exception as ex:
        r = dict(k=k, fam=nm, i=i, seed=sd, d=A.shape[1], n=len(A), onesided=onesided, eta=None, status="ERRORE " + repr(ex))
    r["sec"] = round(time.time() - t0, 1)
    return r


# ---------- prove unitarie ----------
def explicit_basis_maps(d, U):
    P = basis_povm(U)
    g = 1 / (2 * np.sqrt(d) * (np.sqrt(d) + 1))
    I = np.eye(d)
    G, H = [], []
    for a in range(d):
        G.append(g * choi_from_kraus([I + np.sqrt(d) * P[a]]))
        H.append(g / (d - 2) * choi_from_kraus([P[k] - P[l] for k in range(d) for l in range(k + 1, d) if a not in (k, l)]))
    return P, np.array(G), np.array(H)


def primal_cvxpy(A):
    """controllo indipendente: primale letterale"""
    import cvxpy as cp
    n, d = len(A), A[0].shape[0]
    D = d * d
    eta = cp.Variable()
    G = [cp.Variable((D, D), hermitian=True) for _ in range(n)]
    H = [cp.Variable((D, D), hermitian=True) for _ in range(n)]
    Bk = [np.kron(np.eye(d), np.eye(d)[k:k + 1]) for k in range(d)]
    pt = lambda J: sum(b @ J @ b.T for b in Bk)
    c = [x >> 0 for x in G + H] + [sum(G) - sum(H) == eta * omega(d)]
    c += [pt(G[a]) - pt(H[a]) == eta * A[a] for a in range(n)] + [sum(pt(g) for g in G) == np.eye(d)]
    p = cp.Problem(cp.Maximize(eta), c)
    p.solve(solver=cp.CLARABEL)
    return float(eta.value), p.status


def test():
    print("seme base", SEED)
    print("== prova 1: mappe esplicite per una base e valore SDP")
    for d in (3, 4):
        U = haar_iso(d, d, np.random.default_rng([SEED, 900, d]))
        P, G, H = explicit_basis_maps(d, U)
        X = haar_iso(d, d, np.random.default_rng(5))
        K = np.eye(d) + np.sqrt(d) * P[0]
        g = 1 / (2 * np.sqrt(d) * (np.sqrt(d) + 1))
        print("  d=%d convenzione Choi: |G_0(X) - formula| = %.1e" % (d, np.abs(apply_choi(G[0], X) - g * K @ X @ K).max()))
        print("  d=%d mappe esplicite: residuo %.1e, autovalore minimo %.1e" % ((d,) + check_maps(P, eta0(d), G, H, True)))
        for os_ in (False, True):
            s = solve_channel(P, onesided=os_)
            print("  d=%d SDP%s: eta=%.9f (duale %.9f), eta0=%.9f, diff %.1e, %s, residuo %.1e, autov. min %.1e"
                  % ((d, " un lato" if os_ else "", s["eta_primal"], s["eta_dual"], eta0(d), s["eta_primal"] - eta0(d),
                      s["status"]) + check_maps(P, s["eta_primal"], s["G"], s["H"], os_)))
    print("== prova 2: G_ab, H_ab dalle mappe ottime (d=3)")
    for t, n in ((0, 4), (1, 6)):
        A = povm_from_V(haar_iso(n, 3, np.random.default_rng([SEED, 901, t])))
        s = solve_channel(A)
        for u in range(5):
            rng = np.random.default_rng([SEED, 902, t, u])
            B = povm_from_V(haar_iso(3 + u, 3, rng)) if u < 4 else rank_povm(3, 4, 2, rng)
            Gab = np.array([[apply_choi(g, b) for b in B] for g in s["G"]])
            Hab = np.array([[apply_choi(h, b) for b in B] for h in s["H"]])
            r = residuals(A, B, s["eta_primal"], Gab, Hab)
            r = r + (float(np.abs(Gab.sum((0, 1)) - np.eye(3)).max()),)
            ej = eta_jm_fast(A, B)
            print("  A%d (n=%d) B%d (%d esiti): eta_ch=%.7f eta_jm=%.7f diff=%+.1e | residuo %.1e, min eig G %.1e, H %.1e, somma G - I %.1e"
                  % ((t, n, u, len(B), s["eta_primal"], ej, ej - s["eta_primal"]) + r))
    print("== prova 3: confronto con il primale in cvxpy (d=3)")
    for t, A in enumerate([tetra(), flat_povm(3, 5), povm_from_V(haar_iso(4, 3, np.random.default_rng([SEED, 903])))]):
        e, st = primal_cvxpy(A)
        print("  A%d: cvxpy %.8f (%s), diretto %.8f, diff %.1e" % (t, e, st, solve_channel(A)["eta_primal"], e - solve_channel(A)["eta_primal"]))


def tabella(rs, key="eta"):
    fams = []
    for r in rs:
        if r["fam"] not in fams:
            fams.append(r["fam"])
    print("| famiglia | casi | eta0(d) | eta0(n) | min | mediana | max | min-eta0(d) | med-eta0(d) | max-eta0(d) | min-eta0(n) | med-eta0(n) | max-eta0(n) |")
    print("|" + "---|" * 13)
    for f in fams:
        v = np.array([r[key] for r in rs if r["fam"] == f and r[key] is not None])
        r0 = [r for r in rs if r["fam"] == f][0]
        if not len(v):
            continue
        e = [v.min(), np.median(v), v.max()]
        d0, n0 = eta0(r0["d"]), eta0(r0["n"])
        print("| %s | %d | %.6f | %.6f | " % (f, len(v), d0, n0) + " | ".join("%.6f" % x for x in e) + " | "
              + " | ".join("%+.6f" % (x - d0) for x in e) + " | " + " | ".join("%+.6f" % (x - n0) for x in e) + " |")


def run(nproc):
    from multiprocessing import Pool
    F = famiglie()
    print("seme base", SEED, "- istanze", len(F), "- processi", nproc, flush=True)
    jobs = [(k, nm, i, sd, A, False) for k, (nm, i, sd, A) in enumerate(F)]
    jobs += [(k, nm, i, sd, A, True) for k, (nm, i, sd, A) in enumerate(F) if not nm.startswith("rango2")]
    jobs.sort(key=lambda j: -j[4].shape[1] * len(j[4]))
    t0 = time.time()
    rs = []
    with Pool(nproc) as p:
        for r in p.imap_unordered(job, jobs):
            rs.append(r)
            print("%-20s %2d seme=%s un_lato=%d eta=%s %s it=%s res=%s mineig=%s %.1fs" % (
                r["fam"], r["i"], r["seed"], r["onesided"], r["eta"], r["status"], r.get("iter"),
                "%.1e" % r["res"] if "res" in r else None, "%.1e" % r["mineig"] if "mineig" in r else None, r["sec"]), flush=True)
    rs.sort(key=lambda r: (r["onesided"], r["k"]))
    with open(os.path.join(OUTDIR, "canale_identita.json"), "w", encoding="utf-8") as fh:
        json.dump(rs, fh, indent=0)
    for os_ in (False, True):
        sel = [r for r in rs if r["onesided"] == os_]
        print("\n== eta^ch%s" % (" UN LATO" if os_ else ""))
        tabella(sel)
        ok = [r for r in sel if r["eta"] is not None]
        from collections import Counter
        print("stati:", dict(Counter(r["status"] for r in sel)), "| residuo max %.1e | autov. min %.1e | max |primale-duale| %.1e" % (
            max(r["res"] for r in ok), min(r["mineig"] for r in ok), max(abs(r["eta"] - r["eta_dual"]) for r in ok)))
        print("casi con eta >= eta0(d) - 1e-6:", [(r["fam"], r["i"], round(r["eta"] - eta0(r["d"]), 7)) for r in ok if r["eta"] >= eta0(r["d"]) - 1e-6])
    print("\nmassimo numero di elementi mutuamente ortogonali (rango uno; servono d per una base):",
          sorted({(nm, max_ortho(A)) for nm, i, sd, A in F if not nm.startswith("rango2")}))
    print("tempo %.0fs" % (time.time() - t0))


# ---------- simulabilita' con basi (aggiunta) ----------
def t_simula(A):
    import itertools
    import cvxpy as cp
    n, d = len(A), A.shape[1]
    I = np.eye(d)
    t = cp.Variable()
    tot = [0] * n
    c = [t <= 2]
    for S in itertools.combinations_with_replacement(range(n), d):
        m = [S.count(a) for a in range(n)]
        p_ = cp.Variable(nonneg=True)
        N = {a: cp.Variable((d, d), hermitian=True) for a in range(n) if m[a]}
        c += [N[a] >> 0 for a in N] + [cp.real(cp.trace(N[a])) == p_ * m[a] for a in N] + [sum(N.values()) == p_ * I]
        for a in N:
            tot[a] = tot[a] + N[a]
    c += [tot[a] == t * A[a] + (1 - t) * np.real(np.trace(A[a])) / d * I for a in range(n)]
    p = cp.Problem(cp.Maximize(t), c)
    p.solve(solver=cp.CLARABEL)
    return float(t.value), p.status


def simula():
    print("controllo: base d=3 t=%.6f (%s), tetraedro t=%.6f (%s)" % (t_simula(basis_povm(np.eye(3, dtype=complex))) + t_simula(tetra())))
    for nm, i, sd, A in famiglie():
        if nm.startswith("rango2"):
            t, st = t_simula(A)
            print("%s %d seme=%s t=%.6f (%s) -> %s" % (nm, i, sd, t, st, "NON e' miscela di basi" if t < 1 - 1e-5 else "condizione soddisfatta"), flush=True)


# ---------- minimizzazione locale (aggiunta) ----------
def min_job(arg):
    d, n, i, iters = arg
    sd = [SEED, 40, d, n, i]
    v = haar_iso(n, d, np.random.default_rng(sd))  # righe v_a, A_a = |v_a><v_a|

    def f(v):
        A = np.einsum("ai,aj->aij", v, v.conj())
        s = solve_channel(A, tol=1e-8)
        F = s["eta_primal"] * s["X"]
        K = sum(F[a] @ A[a] + A[a] @ F[a] for a in range(n)) / 2
        return s["eta_primal"], 2 * np.array([(F[a] - K) @ v[a] for a in range(n)])

    def retr(w):
        U, _, Vh = np.linalg.svd(w, full_matrices=False)
        return U @ Vh
    e, g = f(v)
    e_in, step, t0 = e, 0.5, time.time()
    for it in range(iters):
        gg = float(np.sum(np.abs(g) ** 2))
        if gg < 1e-12:
            break
        while step > 1e-6:
            w = retr(v - step * g)
            e2, g2 = f(w)
            if e2 < e - 0.1 * step * gg:
                break
            step /= 3
        else:
            break
        dv, dg = w - v, g2 - g
        bb = abs(np.sum(dv.conj() * dg).real)
        step = min(20.0, max(1e-3, float(np.sum(np.abs(dv) ** 2)) / bb)) if bb > 0 else 2 * step
        gain, v, e, g = e - e2, w, e2, g2
        if gain < 1e-9:
            break
    al = np.sum(np.abs(v) ** 2, axis=1)
    ov = np.abs(v.conj() @ v.T) ** 2 / np.outer(al, al)
    return dict(d=d, n=n, i=i, seed=sd, eta_in=e_in, eta=e, it=it + 1, gnorm=float(np.sqrt(np.sum(np.abs(g) ** 2))),
                alpha=sorted(al.round(4).tolist()), ov=sorted(ov[np.triu_indices(n, 1)].round(4).tolist()), sec=round(time.time() - t0))


def minimizza(nproc, dim=3):
    from multiprocessing import Pool
    jobs = [(3, n, i, 80) for n in (4, 5, 6) for i in range(10)] if dim == 3 else [(4, 5, i, 30) for i in range(6)]
    print("seme base", SEED, flush=True)
    rs = []
    with Pool(nproc) as p:
        for r in p.imap_unordered(min_job, jobs):
            rs.append(r)
            print(json.dumps(r), flush=True)
    print("| d | n | partenze | minimo trovato | mediana dei minimi locali | min - eta0(d) | min - eta0(n) |")
    for d, n in sorted({(r["d"], r["n"]) for r in rs}):
        v = np.array([r["eta"] for r in rs if (r["d"], r["n"]) == (d, n)])
        print("| %d | %d | %d | %.6f | %.6f | %+.6f | %+.6f |" % (d, n, len(v), v.min(), np.median(v), v.min() - eta0(d), v.min() - eta0(n)))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    os.makedirs(OUTDIR, exist_ok=True)
    if sys.argv[1] == "test":
        test()
    elif sys.argv[1] == "simula":
        simula()
    elif sys.argv[1] == "min":
        minimizza(int(sys.argv[2]) if len(sys.argv) > 2 else 8, int(sys.argv[3]) if len(sys.argv) > 3 else 3)
    else:
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 8)
