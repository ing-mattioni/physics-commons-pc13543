"""eta^jm(A,B): implementazione cvxpy (primale, come da definizione) e Clarabel diretto (duale ridotto).

Duale: min tr N  s.t.  0 <= X_a + Y_b <= N,  1 + sum tr(X_a A_a) + sum tr(Y_b B_b) = tr N.
I moltiplicatori dei coni danno G_ab e H_ab primali.
"""
import numpy as np
import scipy.sparse as sp

import os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "logs")

def eta0(d):
    return (1 + 1 / np.sqrt(d)) / 2

# ---------- cvxpy, primale ----------
def eta_jm_cvxpy(A, B, solver="CLARABEL", tol=1e-11, full=False, **kw):
    import cvxpy as cp
    d = A[0].shape[0]; nA, nB = len(A), len(B); I = np.eye(d)
    eta = cp.Variable()
    G = [[cp.Variable((d, d), hermitian=True) for _ in range(nB)] for _ in range(nA)]
    H = [[cp.Variable((d, d), hermitian=True) for _ in range(nB)] for _ in range(nA)]
    c = [G[a][b] >> 0 for a in range(nA) for b in range(nB)]
    c += [H[a][b] >> 0 for a in range(nA) for b in range(nB)]
    for a in range(nA):
        c.append(sum(G[a]) == eta * A[a] + sum(H[a]))
    for b in range(nB):
        c.append(sum(G[a][b] for a in range(nA)) == eta * B[b] + sum(H[a][b] for a in range(nA)))
    c.append(sum(H[a][b] for a in range(nA) for b in range(nB)) == (1 - eta) * I)
    p = cp.Problem(cp.Maximize(eta), c)
    if solver == "CLARABEL":
        o = dict(tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, tol_ktratio=1e-9, max_iter=200)
    else:
        o = dict(eps_abs=1e-9, eps_rel=1e-9, max_iters=200000)
    o.update(kw)
    p.solve(solver=solver, **o)
    if not full:
        return float(eta.value)
    Gv = np.array([[G[a][b].value for b in range(nB)] for a in range(nA)])
    Hv = np.array([[H[a][b].value for b in range(nB)] for a in range(nA)])
    return float(eta.value), Gv, Hv, p.status

def residuals(A, B, eta, G, H):
    """max violazione uguaglianze, min autovalore di G e H"""
    d = A[0].shape[0]
    r = [np.abs(G[a].sum(0) - eta * A[a] - H[a].sum(0)).max() for a in range(len(A))]
    r += [np.abs(G[:, b].sum(0) - eta * B[b] - H[:, b].sum(0)).max() for b in range(len(B))]
    r.append(np.abs(H.sum((0, 1)) - (1 - eta) * np.eye(d)).max())
    return float(max(r)), float(np.linalg.eigvalsh(G).min()), float(np.linalg.eigvalsh(H).min())

# ---------- Clarabel diretto ----------
_basis_cache, _struct_cache = {}, {}

def _basis(d):
    """base hermitiana ortonormale (d^2,d,d) e svec dell'immersione reale 2d x 2d (righe) per colonna"""
    if d in _basis_cache:
        return _basis_cache[d]
    E = []
    for i in range(d):
        M = np.zeros((d, d), complex); M[i, i] = 1; E.append(M)
    for i in range(d):
        for j in range(i + 1, d):
            M = np.zeros((d, d), complex); M[i, j] = M[j, i] = 1 / np.sqrt(2); E.append(M)
            M = np.zeros((d, d), complex); M[i, j] = -1j / np.sqrt(2); M[j, i] = 1j / np.sqrt(2); E.append(M)
    E = np.array(E); m = 2 * d
    idx = [(i, j) for j in range(m) for i in range(j + 1)]
    S = np.zeros((len(idx), d * d))
    for k, M in enumerate(E):
        R = np.block([[M.real, -M.imag], [M.imag, M.real]])
        S[:, k] = [R[i, j] * (1 if i == j else np.sqrt(2)) for i, j in idx]
    _basis_cache[d] = (E, S)
    return _basis_cache[d]

def _coords(E, M):
    return np.real(np.einsum("kij,...ji->...k", E, M))

def _structure(d, nA, nB):
    key = (d, nA, nB)
    if key in _struct_cache:
        return _struct_cache[key]
    E, S = _basis(d); D = d * d
    nblk = nA + (nB - 1) + 1            # X_a, Y_b (Y_ultimo = 0, gauge), N
    P0 = sp.lil_matrix((nA * nB, nblk)); P1 = sp.lil_matrix((nA * nB, nblk))
    for a in range(nA):
        for b in range(nB):
            r = a * nB + b
            P0[r, a] = -1; P1[r, a] = 1; P1[r, nblk - 1] = -1
            if b < nB - 1:
                P0[r, nA + b] = -1; P1[r, nA + b] = 1
    M = sp.vstack([sp.kron(P0, S), sp.kron(P1, S)]).tocsc()
    _struct_cache[key] = (E, S, M, nblk)
    return _struct_cache[key]

def eta_jm_fast(A, B, tol=1e-10, full=False):
    """valore duale (limite superiore a meno di tol); full -> eta, X, Y, N, G, H, status"""
    import clarabel
    A = np.asarray(A); B = np.asarray(B)
    d = A.shape[1]; nA, nB = len(A), len(B); D = d * d
    E, S, M, nblk = _structure(d, nA, nB)
    tI = _coords(E, np.eye(d, dtype=complex))
    row = np.concatenate([_coords(E, A).ravel(), _coords(E, B[:-1]).ravel(), -tI])
    # Y_ultimo = 0 e' solo una scelta di gauge
    Amat = sp.vstack([sp.csc_matrix(row[None, :]), M]).tocsc()
    b = np.zeros(Amat.shape[0]); b[0] = -1
    q = np.zeros(nblk * D); q[-D:] = tI
    cones = [clarabel.ZeroConeT(1)] + [clarabel.PSDTriangleConeT(2 * d)] * (2 * nA * nB)
    s = clarabel.DefaultSettings(); s.verbose = False; s.max_iter = 200
    s.tol_gap_abs = s.tol_gap_rel = s.tol_feas = tol
    s.max_threads = 1
    sol = clarabel.DefaultSolver(sp.csc_matrix((nblk * D, nblk * D)), q, Amat, b, cones, s).solve()
    val = float(q @ np.array(sol.x))
    if not full:
        return val
    x = np.array(sol.x).reshape(nblk, D); mats = np.einsum("nk,kij->nij", x, E)
    X = mats[:nA]; Y = np.concatenate([mats[nA:-1], np.zeros((1, d, d), complex)]); N = mats[-1]
    z = np.array(sol.z)[1:].reshape(2, nA, nB, -1)
    GH = np.einsum("...k,kij->...ij", z @ S, E)
    return val, X, Y, N, GH[0], GH[1], str(sol.status)

# ---------- POVM ----------
def povm_from_V(V):
    """V n x d isometria; vettore ket a = coniugato della riga a"""
    return np.einsum("ai,aj->aij", V.conj(), V)

def polar_iso(W):
    U, _, Vh = np.linalg.svd(W, full_matrices=False)
    return U @ Vh

def haar_iso(n, d, rng):
    Z = rng.normal(size=(n, d)) + 1j * rng.normal(size=(n, d))
    Q, R = np.linalg.qr(Z); ph = np.diag(R) / np.abs(np.diag(R))
    return Q * ph

def basis_povm(U):
    """colonne di U = vettori"""
    return np.einsum("ia,ja->aij", U, U.conj())

def fourier(d):
    w = np.exp(2j * np.pi / d)
    return np.array([[w ** (i * j) for j in range(d)] for i in range(d)]) / np.sqrt(d)

def flat_povm(d, n):
    w = np.exp(2j * np.pi / n)
    F = np.array([[w ** (b * k) for k in range(d)] for b in range(n)]) / np.sqrt(d)
    return (d / n) * np.einsum("bi,bj->bij", F, F.conj())
