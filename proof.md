# Jointly measurable noise: bounds for general measurements (PC-13543, partial result)

## Result

Notation of Designolle, Farkas and Kaniewski [DFK]. A pair of POVMs is *compatible* if both are marginals of one POVM (the parent). For a pair $(A,B)$ on $\mathbb C^d$, $\eta^{\rm jm}(A,B)$ is the largest $\eta\in[0,1]$ such that $\eta A+(1-\eta)M$ and $\eta B+(1-\eta)N$ are compatible for some compatible noise pair $(M,N)$. Put $\eta_0(d)=\tfrac12(1+1/\sqrt d)$ and $\chi^{\rm jm}(d)=\inf_{A,B}\eta^{\rm jm}(A,B)$, the infimum over all pairs of POVMs on $\mathbb C^d$ with any numbers of outcomes.

**Theorem 1.** Let $d\ge 3$. For every pair of POVMs on $\mathbb C^d$,
$$\eta^{\rm jm}(A,B)\ \ge\ \eta^*_d:=\frac{2d^2+(d^2+1)\,r_d}{2d^2(1+r_d)},\qquad r_d=\frac{d\,(\sqrt{4d+5}-1)}{2(d+1)} .$$
Moreover $\eta^*_d\ \ge\ \eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}$.

**Theorem 2.** Let $d\ge3$ and let $A_a=\alpha_a|\varphi_a\rangle\langle\varphi_a|$, $B_b=\beta_b|\psi_b\rangle\langle\psi_b|$ be rank-one POVMs with $|\langle\varphi_a|\psi_b\rangle|^2=1/d$ for all $a,b$. Then $\eta^{\rm jm}(A,B)=\eta_0(d)$. Example with $B$ not projective: $A$ the computational basis and $B_b=\frac dn|f_b\rangle\langle f_b|$, $f_b=d^{-1/2}(1,\omega^b,\dots,\omega^{(d-1)b})$, $\omega=e^{2\pi i/n}$, $b=0,\dots,n-1$, for any $n>d$. When one of the two POVMs is a basis, as in this example, the lower bound is a case of Proposition 3. For projective measurements with $d$ outcomes (mutually unbiased measurements) the statement and its two parents are in [TFRBK], Eqs. (B70)–(B80); what is added here is the case of rank-one POVMs with more than $d$ outcomes.

**Proposition 3 (known: it follows from [KMP] and [DFK]; Section 4 adds explicit parents).** Let $d\ge3$, let $A=(P_a)_{a=1}^d$ be a rank-one projective measurement (an orthonormal basis) and let $B$ be any POVM on $\mathbb C^d$, with any number of outcomes and elements of any rank. Then $\eta^{\rm jm}(A,B)\ge\eta_0(d)$. The same holds when $A$ is any projective measurement and, more generally, when $A_a=\sum_kp_k\sum_i\pi_k(a|i)P^k_i$ with rank-one projective measurements $P^k$, probabilities $p_k$ and stochastic matrices $\pi_k$. By Theorem 2 the bound is attained in this class also when $B$ is not projective.

**Proposition 4 (number of outcomes).** Let $A$ be a POVM with $n$ outcomes on $\mathbb C^d$, $d\ge2$, with elements of any rank, and put $k=\max(n,3)$. Then $\eta^{\rm jm}(A,B)\ge\eta_0(k)$ for every POVM $B$ on $\mathbb C^d$, with explicit parents (Section 7). For $3\le k\le d$ the bound is attained. Hence, for $d\ge3$, $\eta^{\rm jm}(A,B)\ge\eta_0(d)$ whenever one of the two measurements has at most $d$ outcomes, or is a mixture of relabelled POVMs with at most $d$ outcomes each; such a measurement need not be projective. The statement follows from the parents of Proposition 3 and Naimark's dilation; it improves the bound $\tfrac12\bigl(1+1/(\sqrt{n_An_B}+1)\bigr)$ that follows from [DFK] (35) and (68).

**Proposition 5 ($d=3$).** $\chi^{\rm jm}(3)\ \ge\ \dfrac{1+\sqrt{13}}6=0.76759\ldots$, which exceeds $\eta^*_3$.

**Proposition 6 (flat noise).** Let $d\ge3$. Call a positive operator $X$ *flat* if $X\le{\rm tr}(X)\,I/(d-1)$. Any two POVMs whose elements are all flat are compatible (Lemma 4, Section 9). Consequently, for a rank-one POVM $A_a=\alpha_aP_a$ with $\Phi_A(X)=\sum_a\alpha_aP_aXP_a$ and any POVM $B$:
(a) if $u\ge0$ and $u^2\Phi_A(B_b)\le{\rm tr}(B_b)I+(u^2-d+1)B_b$ for all $b$, then $\eta^{\rm jm}(A,B)\ge\dfrac{(1+u)^2}{d+2u+u^2}$; for $u=\sqrt d$ the value is $\eta_0(d)$ and the condition is $d\,\Phi_A(B_b)\le{\rm tr}(B_b)I+B_b$;
(b) if $A$ is a weighted 2-design, $\sum_a\alpha_aP_a\otimes P_a=(I+F)/(d+1)$ with $F$ the swap (for example a SIC-POVM), then for **every** POVM $B$
$$\eta^{\rm jm}(A,B)\ \ge\ \frac{(1+\sqrt{d+1})^2}{2d+1+2\sqrt{d+1}}\ >\ \eta_0(d)\qquad(9/11\ \text{for}\ d=3).$$
A SIC-POVM is not a mixture of measurements with at most $d$ outcomes, so (b) settles a part of the open case. (A complete set of $d+1$ mutually unbiased bases with equal weights is also a 2-design; there Proposition 3 already gives $\eta_0(d)$ and (b) improves the value.) The condition of (a) asks that the vectors of $A$ be spread out as in a 2-design: numerically it fails for random POVMs with few outcomes and holds for most random POVMs with many outcomes (Section 9).

**Corollary.** For every $d\ge3$: $\ \eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}\ \le\ \chi^{\rm jm}(d)\ \le\ \eta_0(d)$, so $\chi^{\rm jm}(d)=\tfrac12+\tfrac1{2\sqrt d}+O(1/d)$. The lower bound $\eta^*_d$ exceeds the bound (50) of [DFK] for every $d\ge3$ (that bound is $\tfrac12+O(1/d)$).

| $d$ | [DFK] (50) | best lower bound here | $\eta_0(d)$ |
|---|---|---|---|
| 3 | 0.74136 | 0.76759 (Proposition 5) | 0.78868 |
| 4 | 0.69208 | 0.72391 ($\eta^*_4$) | 0.75000 |
| 9 | 0.59669 | 0.65009 ($\eta^*_9$) | 0.66667 |

For a pair with $n_A,n_B>d$ outcomes the bound is $\max\{\eta^*_d,\ \eta_0(\min(n_A,n_B))\}$ (and Proposition 5 for $d=3$); the second term is the larger one when $\min(n_A,n_B)-d$ is small compared with $\sqrt d$, for example $n=d+1$ and $d\ge5$.

**Not proved here:** $\chi^{\rm jm}(d)=\eta_0(d)$. By Propositions 3, 4 and 6 the open case is a pair in which both measurements need more than $d$ outcomes and condition (a) of Proposition 6 fails for every $u\ge\sqrt d$, in both orders, for example two generic rank-one POVMs with $d+1$ outcomes each; for such pairs only the bounds above are proved. Section 6 gives a sufficient condition, an equivalent form of the statement and the numerical evidence.

## Earlier work

- [DFK] define $\eta^{\rm jm}$, prove the bound (50) for all pairs, compute $\eta^{\rm jm}=\eta_0(d)$ for mutually unbiased bases, and conjecture that no pair of bases does worse. For a mutually unbiased pair they give the parent (71) at the visibility (73) and the parent (74) of the inverted noise pair, for $d\ge3$. The parent (60)–(61) of [DFK] and their inequality (63) are used below.
- [KMP], Theorem 1. Fix a basis. Let $C$ be a coherence matrix (positive semidefinite, unit diagonal), $C*X$ the entrywise product in that basis, and $P$ an observable that is diagonal in that basis. If $P$ is jointly measurable with $C*Q_0$ for one maximally coherent observable $Q_0$, then $P$ is jointly measurable with $C*Q$ for every observable $Q$. A basis mutually unbiased to the fixed one is maximally coherent. With the mutually unbiased case of [DFK] this gives Proposition 3 (Section 4). The reviewers of Physics Commons issue 12037 pointed this out; versions 1 and 2 of this note presented the statement as new.
- [P111] proves that conjecture: $\eta^{\rm jm}\ge\eta_0(d)$ for every pair of orthonormal bases, $d\ge3$. Its noise parent is the average of two halves, and each half needs one of the two measurements to be a basis. It states that it has no general-POVM extension. The explicit parents of Section 4 use one half alone, with a one-sided mixture parent.
- [TFRBK], Appendix B. For two projective measurements with $d$ outcomes that are mutually unbiased (on any Hilbert space), $\eta^{\rm jm}=\eta_0(d)$ for $d\ge3$, with the parents (B70) and (B78); these are the parents of Section 3 for projectors. Proposition B.12 there bounds $\eta^{\rm g}$ of any pair by the numbers of outcomes, through Naimark's dilation; Proposition 4 is the corresponding statement for $\eta^{\rm jm}$, with a one-sided parent.
- Bounds for $\eta^{\rm jm}$ that depend on the numbers of outcomes: [DFK] (35) with (68) gives $\eta^{\rm jm}\ge\eta^{\rm r}\ge\tfrac12\bigl(1+1/(\sqrt{n_An_B}+1)\bigr)$; [D25] states the value $2(\sqrt2-1)$ for two two-outcome measurements (larger than the bound of Proposition 4 for $n=2$) and treats $\eta^{\rm r}$ and $\eta^{\rm g}$ at fixed numbers of outcomes.
- The review of Physics Commons issue 6944 names a bound for general measurements as open. What is new here is a bound for all pairs (Theorem 1, and Proposition 5 for $d=3$); it is not sharp. When one of the two measurements is projective the bound $\eta_0(d)$ is known (Proposition 3); Proposition 4 extends it to a measurement with at most $d$ outcomes and sharpens it to $\eta_0$ of the number of outcomes.
- Search of 31 December 2026: the works that cite [DFK] (about 127, from OpenAlex, INSPIRE and Semantic Scholar) and [KMP] (21) were screened by title and abstract, with searches by property on arXiv; none gives a bound for $\eta^{\rm jm}$ of all pairs in dimension $d$ beyond [DFK] (50), and none settles the case of two POVMs with more than $d$ outcomes each. Google Scholar was not queried.

## 1. Notation and building blocks

By refining each POVM element into rank-one pieces and summing the parents over the pieces, a lower bound on $\eta^{\rm jm}$ for rank-one pairs holds for all pairs (this is the monotonicity under post-processing of [DFK]). So let $A_a=\alpha_aP_a$, $B_b=\beta_bQ_b$ with rank-one projectors $P_a=|\varphi_a\rangle\langle\varphi_a|$, $Q_b=|\psi_b\rangle\langle\psi_b|$; then $\sum_a\alpha_aP_a=\sum_b\beta_bQ_b=I$ and $\sum_a\alpha_a=\sum_b\beta_b=d$. Write $c_{ab}^2={\rm tr}(P_aQ_b)$, $\{X,Y\}=XY+YX$, $\Phi_A(X)=\sum_a\alpha_aP_aXP_a$, $\Phi_B(X)=\sum_b\beta_bQ_bXQ_b$. Both maps are unital.

For real $r$ define, for each pair $(a,b)$,
- $U_{ab}=(P_a+rP_aQ_b)^\dagger(P_a+rP_aQ_b)=P_a+r\{P_a,Q_b\}+r^2c_{ab}^2Q_b$ and $V_{ab}=Q_b+r\{P_a,Q_b\}+r^2c_{ab}^2P_a$ (the squares of [DFK] (61) with $r$ in place of $\sqrt d$);
- $C^B_a=d\,\Phi_B(P_a)-P_a$ and $C^A_b=d\,\Phi_A(Q_b)-Q_b$;
- $D_{ab}=(1-c_{ab}^2)I-P_a-Q_b+\{P_a,Q_b\}$.

**Lemma 1.** All five operators are positive semidefinite.
*Proof.* $U,V$ are squares. For any vector $\xi$, by Cauchy–Schwarz applied to $\varphi_a=\sum_b\beta_b\langle\psi_b|\varphi_a\rangle\psi_b$: $|\langle\xi|\varphi_a\rangle|^2\le(\sum_b\beta_b)\sum_b\beta_b|\langle\xi|\psi_b\rangle|^2c_{ab}^2=d\,\langle\xi|\Phi_B(P_a)|\xi\rangle$, so $C^B_a\ge0$ ([DFK] (63)); same for $C^A_b$. If $c_{ab}<1$, $(P_a+Q_b-\{P_a,Q_b\})/(1-c_{ab}^2)$ fixes $\varphi_a$ and $\psi_b$ and kills their orthogonal complement, so it is the projector onto their span and $D_{ab}=(1-c_{ab}^2)\,(I-\text{that projector})\ge0$. If $c_{ab}=1$, $D_{ab}=0$. ∎

**Lemma 2 (weighted sums).** For every $a$:
$\sum_b\beta_bU_{ab}=(d+2r)P_a+r^2\Phi_B(P_a)$, $\ \sum_b\beta_bV_{ab}=I+(2r+r^2)P_a$, $\ \sum_b\beta_bC^B_a=d\,(d\Phi_B(P_a)-P_a)$, $\ \sum_b\beta_bC^A_b=(d-1)I$, $\ \sum_b\beta_bD_{ab}=(d-2)(I-P_a)$.
The sums over $a$ with weights $\alpha_a$ are the mirror images.
*Proof.* Use $\sum_b\beta_bQ_b=I$, $\sum_b\beta_b=d$, $\sum_b\beta_bc_{ab}^2=1$, $\sum_b\beta_bc_{ab}^2Q_b=\Phi_B(P_a)$ and $\Phi_A(I)=I$. ∎

In particular the pair $\alpha_a(I-P_a)/(d-1)$, $\beta_b(I-Q_b)/(d-1)$ is compatible for every pair of rank-one POVMs when $d\ge3$, with parent $\alpha_a\beta_bD_{ab}/((d-1)(d-2))$.

## 2. Proof of Theorem 1

Fix $r$ with $0\le r\le d/\sqrt{d-1}$ and put
$$g=\frac1{2d+4r+2r^2},\qquad y_1=\frac{g\,r^2}{d^2},\qquad y_2=\frac{g}{d-2}\Bigl(1-\frac{(d-1)r^2}{d^2}\Bigr)\ \ge0 ,$$
$$G_{ab}=g\,\alpha_a\beta_b\,(U_{ab}+V_{ab}),\qquad H_{ab}=\alpha_a\beta_b\bigl[y_1(C^A_b+C^B_a)+y_2D_{ab}\bigr].$$
Both families are positive (Lemma 1). By Lemma 2,
$$\sum_bG_{ab}=g\alpha_a\bigl[I+(d+4r+r^2)P_a+r^2\Phi_B(P_a)\bigr],\qquad \sum_bH_{ab}=\alpha_a\bigl[(y_1(d-1)+y_2(d-2))I-(y_1d+y_2(d-2))P_a+y_1d^2\Phi_B(P_a)\bigr].$$
The choice of $y_1,y_2$ cancels the terms in $I$ and in $\Phi_B(P_a)$, and
$$\sum_bG_{ab}-\sum_bH_{ab}=\eta(r)\,A_a,\qquad \eta(r)=\frac{d+1+4r+(1+d^{-2})r^2}{2d+4r+2r^2}.$$
The same holds for the sums over $a$, with $B_b$. Summing over $a$: $\sum_{ab}G_{ab}=I$ and $\sum_{ab}H_{ab}=(1-\eta(r))I$. Hence $M_a=\sum_bH_{ab}/(1-\eta)$, $N_b=\sum_aH_{ab}/(1-\eta)$ is a compatible noise pair with parent $H/(1-\eta)$, and $G$ is a parent of $\eta A+(1-\eta)M$, $\eta B+(1-\eta)N$. So $\eta^{\rm jm}(A,B)\ge\eta(r)$.

The derivative of $\eta$ has the sign of $d^2-dr-(d+1)r^2$, so on $r\ge0$ it is positive before the root $r_d$ of $(d+1)r^2+dr-d^2=0$ and negative after it; at a stationary point of a quotient the value equals the quotient of the derivatives, so $\eta(r_d)=(4+2(1+d^{-2})r_d)/(4+4r_d)=\eta^*_d$, and $r_d<\sqrt d\le d/\sqrt{d-1}$. Since $r_d$ is the maximiser, $\eta^*_d\ge\eta(\sqrt d)=\dfrac{2d+4\sqrt d+1+1/d}{4\sqrt d(\sqrt d+1)}=\eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}$. ∎

## 3. Proof of Theorem 2

*Lower bound.* With all $c_{ab}^2=1/d$: $\Phi_B(P_a)=\sum_b\beta_bc_{ab}^2Q_b=I/d$. Take $r=\sqrt d$ in Section 1: $U_{ab}+V_{ab}=2\,(P_a+Q_b+\sqrt d\{P_a,Q_b\})$. Let $G_{ab}=\gamma\alpha_a\beta_b(P_a+Q_b+\sqrt d\{P_a,Q_b\})$, $\gamma=1/(2\sqrt d(\sqrt d+1))$, and $H_{ab}=\frac{\gamma}{d-2}\alpha_a\beta_bD_{ab}$. Then $\sum_bG_{ab}=\gamma\alpha_a[I+(d+2\sqrt d)P_a]$, $\sum_bH_{ab}=\gamma\alpha_a(I-P_a)$, and the difference is $\gamma(\sqrt d+1)^2A_a=\eta_0(d)A_a$; the sums over $a$ are symmetric. So $\eta^{\rm jm}\ge\eta_0(d)$.

*Upper bound* (as in [DFK], [P111] for bases). Let $G'$ be a parent of $tA+(1-t)M$, $tB+(1-t)N$ with any POVMs $M,N$. Since $M_a,N_b\ge0$: $\sum_a{\rm tr}(P_a\sum_bG'_{ab})\ge t\sum_a\alpha_a=td$, and the same for $B$. Adding, $2td\le\sum_{ab}{\rm tr}((P_a+Q_b)G'_{ab})\le\max_{ab}\lambda_{\max}(P_a+Q_b)\cdot{\rm tr}\,I=(1+\max_{ab}c_{ab})\,d$. With $c_{ab}=1/\sqrt d$ this gives $t\le\eta_0(d)$.

*Example.* $\sum_b\frac dn|f_b\rangle\langle f_b|$ has entries $\frac1n\sum_b\omega^{(j-k)b}=\delta_{jk}$ because $|j-k|<n$; every $|\langle e_j|f_b\rangle|^2=1/d$. ∎

## 4. Proposition 3: derivation from [KMP] and [DFK], and explicit parents

Let $A$ be a basis and $\Phi_A(X)=\sum_aP_aXP_a$ the diagonal part in that basis.

*Derivation.* For real $c$ let $C_c$ be the matrix with ones on the diagonal and $c$ elsewhere. It is a coherence matrix for $-1/(d-1)\le c\le1$, and $C_c*X=cX+(1-c)\Phi_A(X)$. Put
$$M_a=\frac{I-P_a}{d-1},\qquad N_b=\frac{d\,\Phi_A(B_b)-B_b}{d-1}=C_{-1/(d-1)}*B_b .$$
Then $\eta_0A+(1-\eta_0)M$ is diagonal and $\eta_0B_b+(1-\eta_0)N_b=C_\kappa*B_b$ with $\kappa=(\eta_0d-1)/(d-1)\in(0,1)$. If $B$ is a basis mutually unbiased to $A$, then $\Phi_A(B_b)=I/d$ and $N_b=(I-B_b)/(d-1)$; for $d\ge3$ the pair $(M,N)$ is jointly measurable by [DFK] (74), and the pair $\eta_0A+(1-\eta_0)M$, $\eta_0B+(1-\eta_0)N$ is jointly measurable by [DFK] (71) and (73). Such a basis is maximally coherent: $\sum_b|\langle n|B_b|m\rangle|=1$ for $n\ne m$. By [KMP], Theorem 1, applied to $C_{-1/(d-1)}$ and to $C_\kappa$, both pairs are jointly measurable for every POVM $B$. Hence $\eta^{\rm jm}(A,B)\ge\eta_0(d)$. ∎

*Explicit parents.* The following direct proof does not use [KMP] and gives both parents in closed form. Let $r=\sqrt d$ and $\gamma=1/(2\sqrt d(\sqrt d+1))$, so that $\gamma(\sqrt d+1)^2=\eta_0(d)$ and $\gamma(d-1)=1-\eta_0(d)$. Put
$$G_{ab}=\gamma\,(I+rP_a)\,B_b\,(I+rP_a),\qquad H_{ab}=\frac{\gamma}{d-2}\sum_{\substack{k<l\\ k,l\ne a}}(P_k-P_l)\,B_b\,(P_k-P_l).$$
Both are positive. $H$ is the map (4) of [P111] applied to $B_b$; for rank-one $B_b$, $G_{ab}$ is a multiple of $V_{ab}$ of Section 1.

*Sums over $b$.* Since $\sum_bB_b=I$: $\sum_bG_{ab}=\gamma(I+rP_a)^2=\gamma[I+(d+2\sqrt d)P_a]$. Since $(P_k-P_l)^2=P_k+P_l$ and each $k\ne a$ lies in $d-2$ of the pairs: $\sum_bH_{ab}=\gamma(I-P_a)$. So $\sum_bG_{ab}-\sum_bH_{ab}=\gamma(\sqrt d+1)^2P_a=\eta_0(d)P_a$.

*Sums over $a$.* Since $\sum_aP_a=I$: $\sum_aG_{ab}=\gamma[(d+2\sqrt d)B_b+d\,\Phi_A(B_b)]$. Each pair $k<l$ is admitted by $d-2$ values of $a$, and $\sum_{k<l}(P_k-P_l)X(P_k-P_l)=d\,\Phi_A(X)-X$, so $\sum_aH_{ab}=\gamma[d\,\Phi_A(B_b)-B_b]$. So $\sum_aG_{ab}-\sum_aH_{ab}=\gamma(\sqrt d+1)^2B_b=\eta_0(d)B_b$.

*Total.* $\sum_{ab}H_{ab}=\gamma(d-1)I=(1-\eta_0(d))I$. Hence $M_a=(I-P_a)/(d-1)$, $N_b=(d\,\Phi_A(B_b)-B_b)/(d-1)$ is a compatible noise pair with parent $H/(1-\eta_0)$, and $G$ is a parent of $\eta_0A+(1-\eta_0)M$, $\eta_0B+(1-\eta_0)N$.

*General $A$.* Let $(G^k,H^k)$ be the two families above for the pair $(P^k,B)$ and put $G_{ab}=\sum_kp_k\sum_i\pi_k(a|i)G^k_{ib}$, and the same for $H$. The identities above are linear: $\sum_bG_{ab}-\sum_bH_{ab}=\eta_0A_a$, $\sum_aG_{ab}-\sum_aH_{ab}=\eta_0B_b$ (because $\sum_a\pi_k(a|i)=1$) and $\sum_{ab}H_{ab}=(1-\eta_0)I$. A projective measurement is the case of one basis and a deterministic $\pi$. ∎

The noise pair is not symmetric in $A$ and $B$: the measurement $A$ receives the inverted noise only. The definition of $\eta^{\rm jm}$ allows this.

## 5. Proof of the Corollary

The two bounds are Theorem 1 and the value $\eta_0(d)$ of a mutually unbiased pair of bases ([DFK] (75)), which exists in every dimension. For the comparison with [DFK] (50), $\beta_d=2s/(3d-2+s)$ with $s=\sqrt{d^2+4d-4}$: from $d+1<s<d+2$, $\beta_d-\tfrac12<4/(4d-1)$, while $\eta(\sqrt d)-\tfrac12>1/(2(\sqrt d+1))$; the second exceeds the first when $4d-8\sqrt d-9\ge0$, that is $d\ge8$. For $3\le d\le7$ the inequality $\eta^*_d>\beta_d$ is checked by the verifier. ∎

## 6. The remaining case: a sufficient condition and evidence (not a proof)

Let $A$, $B$ be rank-one and $\gamma$ as in Section 4.

**One-sided condition.** $\eta^{\rm jm}(A,B)\ge\eta_0(d)$ if there are positive operators $g_{ab}$, $z_{ab}$ with
$$\sum_b\beta_bz_{ab}=\gamma(I-P_a),\qquad\sum_b\beta_bg_{ab}=\eta_0P_a+\gamma(I-P_a),\qquad\sum_a\alpha_a(g_{ab}-z_{ab})=\eta_0Q_b :$$
then $G_{ab}=\alpha_a\beta_bg_{ab}$ and $H_{ab}=\alpha_a\beta_bz_{ab}$ are the two parents, and $A$ receives the inverted noise only. The explicit parents of Section 4 are the case in which $g_{ab}$ and $z_{ab}$ are linear images of $Q_b$. Facts found numerically (semidefinite programs). The first, the fourth and the fifth item, and the sample of twelve POVMs in the second, were rerun on 31 December 2026 with `numerics/rerun_section6.py`: every line of the new logs is identical to the saved one.

- The one-sided condition held, in both orders, in every pair tested: $d=3$, 80 pairs with 3 to 9 outcomes; $d=4$, 34 pairs with 4 to 8 outcomes (105 distinct pairs: nine repeat fixed unbiased pairs). In 70 of these pairs neither POVM is a basis; there the largest visibility allowed by the condition exceeded $\eta_0(d)$ by at least $4\cdot10^{-3}$. It also held for a four-outcome flat POVM against a four-outcome POVM close to the computational basis ($d=3$), where the excess tends to zero.
- Parents that are linear in $B$: $G_{ab}=\mathcal G_a(B_b)$, $H_{ab}=\mathcal H_a(B_b)$ with completely positive maps fixed by $A$ alone (a joint implementation of $A$ and of a noisy identity channel). They never give more than $\eta_0(d)$: such parents extend to $A\otimes I$ against a basis of maximally entangled vectors $\Psi$ of $\mathbb C^d\otimes\mathbb C^d$, and ${\rm tr}[(P_a\otimes I)|\Psi\rangle\langle\Psi|]=1/d$, so the upper bound of Section 3 applies. The best such visibility was computed for rank-one $A$. It equals $\eta_0(d)$ for a SIC-POVM, for the five-outcome flat POVM in $d=3$ and for 11 of 15 random nine-outcome POVMs in $d=3$. It is below $\eta_0(d)$ for all 45 random POVMs with 4, 5 and 6 outcomes in $d=3$ (by $1.5\cdot10^{-4}$ to $6.5\cdot10^{-3}$) and for all 24 with 5, 6 and 8 outcomes in $d=4$; its local minimisation in $d=3$ ended at 0.78120, at the regular simplex (four vectors with overlaps 1/9). So linear parents settle measurements with many well-spread outcomes and fail for few outcomes above $d$; for twelve random four-outcome POVMs in $d=3$ they also failed with completely copositive terms added, in the one-sided scheme (0.780 to 0.786). Proposition 6 (b) is a case with a proof; its noise map $X\mapsto\mathcal T(P_a,X)$ is positive but not completely positive, which is why it can exceed $\eta_0(d)$. Version 3 of this note said that linear maps do not suffice whenever $A$ is not projective; that had been tested for four outcomes only and is not true in general.
- Flat noise only (Lemma 4). The largest visibility with flat noise on both sides, a semidefinite program in the mixture parent alone, was above $\eta_0(d)$ in all 68 random pairs in which at least one POVM is not a basis ($d=3$: 56 pairs with 3 to 9 outcomes, excess at least $1.5\cdot10^{-3}$; $d=4$: 12 pairs with 5 to 8 outcomes, excess at least $1.2\cdot10^{-3}$), and below it in 2 of 8 random pairs of bases in $d=3$ and in 4 of 4 in $d=4$. By continuity it is also below $\eta_0(d)$ for POVMs close to such bases. So flat noise seems to suffice away from bases, the noise of Proposition 3 is needed near them, and a proof of the conjecture has to combine the two.
- The symmetric noise left by the parent (60) of [DFK], $M_a=\frac{\alpha_a}{2(d-1)}[I-2P_a+d\,\Phi_B(P_a)]$ and its mirror image, was compatible in all 210 pairs tested ($d=3,4$); its compatibility also implies $\eta^{\rm jm}\ge\eta_0(d)$.
- Direct computation of $\eta^{\rm jm}$ for 3,600 random pairs of rank-one POVMs ($d=3$: 3 to 9 outcomes; $d=4$: 4 to 8 outcomes) found no value below $\eta_0(d)$; local minimisation by L-BFGS for $d=3$ (24 to 32 starting points for each of five shapes) always ended within $5\cdot10^{-8}$ of $\eta_0(3)$, at pairs with all $c_{ab}^2$ close to $1/3$ (within $5\cdot10^{-5}$ in the best pair of each shape).

**Conjecture.** $\chi^{\rm jm}(d)=\eta_0(d)$ for every $d\ge3$, and a rank-one pair attains it exactly when it is mutually unbiased.

**Equivalent form.** By semidefinite duality, $\eta^{\rm jm}(A,B)$ is the minimum of ${\rm tr}Z$ over Hermitian $X_a,Y_b,Z$ with $0\le X_a+Y_b\le Z$ for all $a,b$ and $\sum_a{\rm tr}X_aA_a+\sum_b{\rm tr}Y_bB_b=1$. The maximum of $\sum_a{\rm tr}X_aA_a$ over POVMs $A$ is the minimum of ${\rm tr}K$ over $K\ge X_a$ for all $a$; with a minimax step over the weight $Z$ this gives: $\chi^{\rm jm}(d)\ge\eta$ if and only if, for all finite families of Hermitian $d\times d$ matrices with $0\le X_a+Y_b\le I$ for all $a,b$, there are $K\ge X_a$ (all $a$) and $L\ge Y_b$ (all $b$) with $K+L\le I/\eta$. In this form Theorem 1 gives the constant $1/\eta^*_d$ (Proposition 5: $(\sqrt{13}-1)/2$ for $d=3$); Proposition 4 gives $1/\eta_0(k)$ when one of the two families has at most $k\ge3$ members, in every dimension; when all $X_a$ and $Y_b$ are positive the constant $1/\eta_0(d)$ is the bound $\chi^{\rm g}(d)=\eta_0(d)$ of [DFK] (85). The conjecture is that $1/\eta_0(d)$ suffices without that positivity. For $d=2$ it does not: $X_{1,2}=\pm\sigma_x/(2\sqrt2)$, $Y_{1,2}=\tfrac12I\pm\sigma_z/(2\sqrt2)$ need $1/(2(\sqrt2-1))$.

## 7. Proof of Proposition 4

**Lemma 3 (projective measurement with $k$ outcomes).** Let $k\ge3$, let $E_1,\dots,E_k$ be mutually orthogonal projectors on $\mathbb C^N$ with sum $I$ (any ranks; some may be zero) and let $F$ be any POVM on $\mathbb C^N$. Put $r=\sqrt k$, $\gamma_k=1/(2\sqrt k(\sqrt k+1))$ and
$$\tilde G_{ab}=\gamma_k\,(I+rE_a)\,F_b\,(I+rE_a),\qquad \tilde H_{ab}=\frac{\gamma_k}{k-2}\sum_{\substack{c<c'\\ c,c'\ne a}}(E_c-E_{c'})\,F_b\,(E_c-E_{c'}).$$
Then $\tilde G_{ab},\tilde H_{ab}\ge0$, $\sum_b(\tilde G_{ab}-\tilde H_{ab})=\eta_0(k)E_a$, $\sum_a(\tilde G_{ab}-\tilde H_{ab})=\eta_0(k)F_b$ and $\sum_{ab}\tilde G_{ab}=I$. So $\eta^{\rm jm}(E,F)\ge\eta_0(k)$, whatever $N$ is.
*Proof.* The computation of Section 4 uses only $\sum_cE_c=I$ and $E_cE_{c'}=\delta_{cc'}E_c$: $(I+rE_a)^2=I+(k+2\sqrt k)E_a$, $(E_c-E_{c'})^2=E_c+E_{c'}$, $\sum_{c<c'}(E_c-E_{c'})X(E_c-E_{c'})=k\sum_cE_cXE_c-X$; each $c\ne a$ lies in $k-2$ of the pairs that avoid $a$, and each pair is avoided by $k-2$ values of $a$. Hence $\sum_b\tilde H_{ab}=\gamma_k(I-E_a)$, $\sum_a\tilde H_{ab}=\gamma_k(k\sum_cE_cF_bE_c-F_b)$, $\sum_b\tilde G_{ab}=\gamma_k(I+(k+2\sqrt k)E_a)$, $\sum_a\tilde G_{ab}=\gamma_k((k+2\sqrt k)F_b+k\sum_cE_cF_bE_c)$, and $\gamma_k(\sqrt k+1)^2=\eta_0(k)$, $\gamma_k(2k+2\sqrt k)=1$. ∎

*Proof of Proposition 4.* If $n<3$ add zero elements to $A$; merging them back into another outcome turns parents of the enlarged pair into parents of $(A,B)$. So let $A$ have $k\ge3$ elements. By Naimark's theorem there are an isometry $V:\mathbb C^d\to\mathbb C^N$ and a projective measurement $E$ with $k$ outcomes on $\mathbb C^N$ such that $A_a=V^\dagger E_aV$ (for example $N=dk$, $V=\sum_aA_a^{1/2}\otimes|a\rangle$, $E_a=I\otimes|a\rangle\langle a|$). Let $\mu_b={\rm tr}B_b/d$ and $F_b=VB_bV^\dagger+\mu_b(I-VV^\dagger)$, a POVM on $\mathbb C^N$ with $V^\dagger F_bV=B_b$. Take $\tilde G,\tilde H$ of Lemma 3 and put $G_{ab}=V^\dagger\tilde G_{ab}V$, $H_{ab}=V^\dagger\tilde H_{ab}V$. They are positive, and the three identities of Lemma 3 give $\sum_b(G_{ab}-H_{ab})=\eta_0(k)A_a$, $\sum_a(G_{ab}-H_{ab})=\eta_0(k)B_b$, $\sum_{ab}G_{ab}=I$. On $\mathbb C^d$ they read
$$G_{ab}=\gamma_k\bigl[(I+\sqrt k\,A_a)B_b(I+\sqrt k\,A_a)+k\,\mu_b\,(A_a-A_a^2)\bigr],$$
$$H_{ab}=\frac{\gamma_k}{k-2}\sum_{\substack{c<c'\\ c,c'\ne a}}\bigl[(A_c-A_{c'})B_b(A_c-A_{c'})+\mu_b\bigl(A_c+A_{c'}-(A_c-A_{c'})^2\bigr)\bigr].$$
*Attained for $3\le k\le d$.* Let $(P,Q)$ be a pair of mutually unbiased bases of a subspace $\mathbb C^k\subseteq\mathbb C^d$, $R$ the projector onto its orthogonal complement, $A_a=P_a+\delta_{a1}R$, $B_b=Q_b+\delta_{b1}R$. Parents of $(A,B)$ at visibility $t$, compressed to $\mathbb C^k$, are parents of $(P,Q)$ at visibility $t$, so $t\le\eta_0(k)$ by [DFK] (75).
*Mixtures.* Parents $(G,H)$ at visibility $\eta'$ give parents at any $\eta\le\eta'$: with $\lambda=\eta/\eta'$ and $T=H/(1-\eta')$ (or $T=G$ if $\eta'=1$) take $(\lambda G+(1-\lambda)T,\ \lambda H+(1-\lambda)T)$. So for $A_a=\sum_jp_j\sum_i\pi_j(a|i)A^j_i$, with POVMs $A^j$ of at most $d$ outcomes, take parents at $\eta_0(d)$ for each pair $(A^j,B)$ and combine them as in Section 4. ∎

For a projective $A$ with $d$ outcomes Proposition 4 is Proposition 3; for large $n$ it gives less than Theorem 1. Its content is that a measurement with at most $d$ outcomes behaves like a projective one, so the open case needs more than $d$ outcomes on both sides.

## 8. Proof of Proposition 5

Let $d\ge3$ and $\chi=\chi^{\rm jm}(d)$; $\chi\ge\tfrac12$ by Theorem 1. Let $(A,B)$ be rank-one, fix $r\ge0$ and let $G_{ab}=g\,\alpha_a\beta_b(U_{ab}+V_{ab})$, $g=1/(2d+4r+2r^2)$, as in Section 2. By Lemma 2,
$$\sum_bG_{ab}=g\alpha_a\bigl[I+(d+4r+r^2)P_a+r^2\Phi_B(P_a)\bigr]=\eta_rA_a+g\,\alpha_a(I-P_a)+\rho_r\,\mathcal C^A_a ,$$
$$\eta_r=g\bigl(d+1+4r+(1+\tfrac1d)r^2\bigr),\qquad\rho_r=g\,r^2\,\frac{d-1}d,\qquad\mathcal C^A_a=\frac{\alpha_aC^B_a}{d-1},\quad\mathcal C^B_b=\frac{\beta_bC^A_b}{d-1},$$
and the same for the sums over $a$. By Lemmas 1 and 2, $\mathcal C^A$ and $\mathcal C^B$ are POVMs on $\mathbb C^d$, and $H^0_{ab}=\frac g{d-2}\alpha_a\beta_bD_{ab}$ is positive with sums $g\alpha_a(I-P_a)$ and $g\beta_b(I-Q_b)$. Since $\eta^{\rm jm}(\mathcal C^A,\mathcal C^B)\ge\chi$, there are (lowering the visibility as in Section 7) positive $G',H'$ with $\sum_b(G'_{ab}-H'_{ab})=\chi\,\mathcal C^A_a$, $\sum_a(G'_{ab}-H'_{ab})=\chi\,\mathcal C^B_b$, $\sum_{ab}G'_{ab}=I$. Put
$$\mathbb G=G+\frac{\rho_r}\chi H',\qquad\mathbb H=H^0+\frac{\rho_r}\chi G' .$$
Then $\sum_b(\mathbb G_{ab}-\mathbb H_{ab})=\eta_rA_a$, $\sum_a(\mathbb G_{ab}-\mathbb H_{ab})=\eta_rB_b$ and $\sum_{ab}\mathbb G_{ab}=sI$ with $s=1+\rho_r(1-\chi)/\chi$. So $\mathbb G/s$, $\mathbb H/s$ are parents at visibility $\eta_r/s$, for every rank-one pair and hence (Section 1) for every pair. Taking the infimum, $\chi\ge\eta_r\chi/(\chi+\rho_r(1-\chi))$, that is
$$\chi^{\rm jm}(d)\ \ge\ \frac{\eta_r-\rho_r}{1-\rho_r}=\frac{d(d+1)+4dr+2r^2}{2d^2+4dr+(d+1)r^2}\qquad\text{for every }r\ge0 .$$
For $d=3$ and $r=(\sqrt{13}-1)/2$, the root of $r^2+r-3=0$, the right side is $(9+5r)/(15+4r)=(1+\sqrt{13})/6$. ∎

The argument uses the bound it proves, applied to the residual pair $(\mathcal C^A,\mathcal C^B)$. For $d\ge4$ the maximum over $r$ of the right side is below $\eta^*_d$ (checked for $4\le d\le200$), so it adds nothing to Theorem 1 there.

## 9. Flat noise: proof of Proposition 6

For Hermitian $X,Y$ put $\mathcal T(X,Y)=({\rm tr}X\,{\rm tr}Y-{\rm tr}XY)\,I-{\rm tr}(Y)\,X-{\rm tr}(X)\,Y+\{X,Y\}$. It is bilinear, and $\mathcal T(P,Q)=D$ of Section 1 for rank-one projectors, so $\mathcal T(X,Y)\ge0$ whenever $X,Y\ge0$ (Lemma 1). If $\sum_bN_b=I$ then $\sum_b\mathcal T(X,N_b)=(d-2)\,({\rm tr}(X)I-X)$.

**Lemma 4.** Let $d\ge3$ and let $M,N$ be POVMs on $\mathbb C^d$ with all elements flat. Then $M'_a={\rm tr}(M_a)I-(d-1)M_a$ and $N'_b={\rm tr}(N_b)I-(d-1)N_b$ are POVMs, and $H_{ab}=\mathcal T(M'_a,N'_b)/((d-1)(d-2))$ is a parent of $(M,N)$.
*Proof.* $M'_a\ge0$ is the flatness of $M_a$; $\sum_aM'_a=dI-(d-1)I=I$ and ${\rm tr}M'_a={\rm tr}M_a$. By the sum rule, $\sum_bH_{ab}=({\rm tr}(M'_a)I-M'_a)/(d-1)=M_a$, and the same for the sums over $a$. ∎

The flat operators are exactly the operators $({\rm tr}(X)I-X)/(d-1)$ with $X\ge0$; the inverted pair of Section 1 is the case of rank-one $X$.

*Proof of (a).* Let $x^2=1/(d+2u+u^2)$ and
$$G_{ab}=x^2\alpha_a\,(I+uP_a)\,B_b\,(I+uP_a),\qquad N'_b={\rm tr}(B_b)I+(u^2-d+1)B_b-u^2\Phi_A(B_b),\qquad H_{ab}=\frac{x^2\alpha_a}{d-2}\,\mathcal T(P_a,N'_b).$$
$N'_b\ge0$ is the hypothesis, $\sum_bN'_b=I$, so $G,H\ge0$. Then $\sum_bG_{ab}=x^2\alpha_a(I+(2u+u^2)P_a)$, $\sum_bH_{ab}=x^2\alpha_a(I-P_a)$, $\sum_aG_{ab}=x^2[(d+2u)B_b+u^2\Phi_A(B_b)]$ and, since $\sum_a\alpha_a\mathcal T(P_a,X)=(d-2)({\rm tr}(X)I-X)$ and ${\rm tr}N'_b={\rm tr}B_b$, $\sum_aH_{ab}=x^2[u^2\Phi_A(B_b)-(u^2-d+1)B_b]$. Hence $\sum_b(G_{ab}-H_{ab})=x^2(1+u)^2A_a$, $\sum_a(G_{ab}-H_{ab})=x^2(1+u)^2B_b$, $\sum_{ab}G_{ab}=I$. The noise pair is flat on both sides.

*Proof of (b).* $\Phi_A(X)={\rm tr}_2[(I\otimes X)\sum_a\alpha_aP_a\otimes P_a]=(X+{\rm tr}(X)I)/(d+1)$. With $u^2=d+1$ the hypothesis of (a) holds with $N'_b=B_b$, and $(1+u)^2/(d+2u+u^2)$ is the stated value. With $s=\sqrt{d+1}$ it exceeds $\eta_0(d)$ because $2\sqrt d(1+s)^2-(\sqrt d+1)(2s^2+2s-1)=3\sqrt d+2s(\sqrt d-1)-2d-1>\sqrt d-1>0$. ∎

The condition of (a) with $u=\sqrt d$ fails, for example, for two bases that share a vector (there Proposition 3 applies instead). For random rank-one POVMs it depends on the number of outcomes (40 pairs for each shape, condition tested in both orders): in $d=3$ it held in no pair with 4 or 9 outcomes against 4, in 7 pairs with 16 against 4, in 24 with 25 against 4 and in 39 with 50 against 4; in $d=4$ in no pair with 40 outcomes against 5 and in 31 pairs with 100 against 5. Random POVMs with many outcomes are close to 2-designs. With $u<\sqrt d$ the condition can hold and give less than $\eta_0(d)$.

The symmetric noise of Section 6, left by the parent (60) of [DFK], is flat exactly when $d\,\Phi_B(P_a)\le I+2P_a$ and $d\,\Phi_A(Q_b)\le I+2Q_b$ for all $a,b$. In $d=3$ this held in no random pair with up to 9 outcomes on each side, in 13 of 40 pairs with 25 outcomes each and in 39 of 40 with 50 each. So for few outcomes the compatibility of that noise, found numerically, has another origin.

## References

- [DFK] S. Designolle, M. Farkas, J. Kaniewski, *Incompatibility robustness of quantum measurements: a unified framework*, New J. Phys. 21, 113053 (2019), arXiv:1906.00448. Sections II D, III D–G and IV; Eqs. (44)–(50), (58)–(64), (70)–(75).
- [KMP] J. Kiukas, D. McNulty, J.-P. Pellonpää, *Amount of quantum coherence needed for measurement incompatibility*, Phys. Rev. A 105, 012205 (2022), arXiv:2011.07239. Sections II and III: coherence matrices, incoherent and maximally coherent observables, Definition 1, Theorem 1. The proof of Theorem 1 (their Appendix C) was not read.
- [TFRBK] A. Tavakoli, M. Farkas, D. Rosset, J.-D. Bancal, J. Kaniewski, *Mutually unbiased bases and symmetric informationally complete measurements in Bell experiments*, Sci. Adv. 7, eabc3847 (2021), arXiv:1912.03225. Appendix B: Definition B.1, Eqs. (B68)–(B85), Proposition B.12.
- [D25] S. Designolle, *Most incompatible measurements and sum-of-squares optimisation*, arXiv:2509.10381 (version dated 17 June 2026). Section IV B, the remark after Eq. (21).
- [P111] *Mutually unbiased bases minimize visibility under jointly measurable noise*, repository `mxym/math`, pull request 111 (18 November 2026), file `research/jointly-measurable-noise-basis-pairs/PROOF.md`.
