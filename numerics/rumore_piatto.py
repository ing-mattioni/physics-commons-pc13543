"""Numerical evidence (not a proof): robustness with flat noise only.

eta_flat(A,B) = largest eta for which a positive family G_ab exists with sum_ab G_ab = I and both
residues R_a = sum_b G_ab - eta A_a, S_b = sum_a G_ab - eta B_b positive and flat
(X <= tr(X) I/(d-1)). By Lemma 4 of the note, eta^jm >= eta_flat for d >= 3.
Also kappa(A) = max over unit psi of lambda_max(d Phi_A(psi) - psi) (criterion (a) of Proposition 6
with u = sqrt d holds for every B when kappa(A) <= 1).
Usage: python rumore_piatto.py     (fixed seed 5; needs numpy, scipy, cvxpy, clarabel)
"""
import os
import sys

import numpy as np
import cvxpy as cp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jm_core as jc  # noqa: E402
def eta_flat(A,B,one_sided=False):
    d=A[0].shape[0]; nA,nB=len(A),len(B); I=np.eye(d)
    eta=cp.Variable()
    G=[[cp.Variable((d,d),hermitian=True) for _ in range(nB)] for _ in range(nA)]
    c=[G[a][b]>>0 for a in range(nA) for b in range(nB)]
    for a in range(nA):
        R=sum(G[a])-eta*A[a]
        c+=[R>>0, cp.real(cp.trace(R))*I/(d-1)-R>>0]
    for b in range(nB):
        S=sum(G[a][b] for a in range(nA))-eta*B[b]
        c+=[S>>0, cp.real(cp.trace(S))*I/(d-1)-S>>0]
    c.append(sum(G[a][b] for a in range(nA) for b in range(nB))==I)
    p=cp.Problem(cp.Maximize(eta),c); p.solve(solver="CLARABEL",tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-9)
    return float(eta.value)
def kappa(A,rng,tries=40):
    # max over psi of lambda_max(d Phi_A(psi) - psi), crude random + power-like ascent
    d=A[0].shape[0]; best=-9
    from scipy.optimize import minimize
    def f(x):
        v=x[:d]+1j*x[d:]; v=v/np.linalg.norm(v); Q=np.outer(v,v.conj())
        M=d*sum(np.real(np.trace(Aa@Q))*Aa/np.real(np.trace(Aa)) for Aa in A)-Q
        return -np.linalg.eigvalsh(M)[-1]
    for _ in range(tries):
        r=minimize(f,rng.normal(size=2*d),method="Nelder-Mead",options=dict(maxiter=600,xatol=1e-7,fatol=1e-10))
        best=max(best,-r.fun)
    return best
rng=np.random.default_rng(5)
def povm(n,d): return jc.povm_from_V(jc.haar_iso(n,d,rng))
d=3; e0=jc.eta0(d)
print("validation: MUB d=3 eta_flat=%.6f (eta0 %.6f)"%(eta_flat(jc.basis_povm(np.eye(3,dtype=complex)),jc.basis_povm(jc.fourier(3))),e0),flush=True)
for (n,m) in [(3,3),(3,4),(4,4),(4,5),(5,5),(6,6),(9,9),(4,9)]:
    out=[]
    for _ in range(8):
        A,B=povm(n,d),povm(m,d)
        out.append((eta_flat(A,B)-e0, jc.eta_jm_fast(A,B)-e0))
    out=np.array(out)
    print("d=3 (%d,%d): eta_flat-eta0 min %+.4f med %+.4f | negatives %d/8 | eta_jm-eta0 min %+.4f | jm-flat max %.4f"%(n,m,out[:,0].min(),np.median(out[:,0]),int((out[:,0]<-1e-6).sum()),out[:,1].min(),(out[:,1]-out[:,0]).max()),flush=True)
for n in [4,5,6,7,9,12]:
    ks=[kappa(povm(n,3),rng,12) for _ in range(6)]
    print("kappa(A) d=3 n=%d: min %.3f max %.3f"%(n,min(ks),max(ks)),flush=True)
d=4; e0=jc.eta0(d)
for (n,m) in [(4,4),(5,5),(6,6),(8,8)]:
    out=[]
    for _ in range(4):
        A,B=povm(n,d),povm(m,d)
        out.append((eta_flat(A,B)-e0, jc.eta_jm_fast(A,B)-e0))
    out=np.array(out)
    print("d=4 (%d,%d): eta_flat-eta0 min %+.4f med %+.4f | negatives %d/4 | eta_jm-eta0 min %+.4f"%(n,m,out[:,0].min(),np.median(out[:,0]),int((out[:,0]<-1e-6).sum()),out[:,1].min()),flush=True)
