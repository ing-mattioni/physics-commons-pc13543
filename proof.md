# Jointly measurable noise: bounds for general measurements (PC-13543, partial result)

## Result

Notation of Designolle, Farkas and Kaniewski [DFK]. A pair of POVMs is *compatible* if both are marginals of one POVM (the parent). For a pair $(A,B)$ on $\mathbb C^d$, $\eta^{\rm jm}(A,B)$ is the largest $\eta\in[0,1]$ such that $\eta A+(1-\eta)M$ and $\eta B+(1-\eta)N$ are compatible for some compatible noise pair $(M,N)$. Put $\eta_0(d)=\tfrac12(1+1/\sqrt d)$ and $\chi^{\rm jm}(d)=\inf_{A,B}\eta^{\rm jm}(A,B)$, the infimum over all pairs of POVMs on $\mathbb C^d$ with any numbers of outcomes.

**Theorem 1.** Let $d\ge 3$. For every pair of POVMs on $\mathbb C^d$,
$$\eta^{\rm jm}(A,B)\ \ge\ \eta^*_d:=\frac{2d^2+(d^2+1)\,r_d}{2d^2(1+r_d)},\qquad r_d=\frac{d\,(\sqrt{4d+5}-1)}{2(d+1)} .$$
Moreover $\eta^*_d\ \ge\ \eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}$.

**Theorem 2.** Let $d\ge3$ and let $A_a=\alpha_a|\varphi_a\rangle\langle\varphi_a|$, $B_b=\beta_b|\psi_b\rangle\langle\psi_b|$ be rank-one POVMs with $|\langle\varphi_a|\psi_b\rangle|^2=1/d$ for all $a,b$. Then $\eta^{\rm jm}(A,B)=\eta_0(d)$. Example with $B$ not projective: $A$ the computational basis and $B_b=\frac dn|f_b\rangle\langle f_b|$, $f_b=d^{-1/2}(1,\omega^b,\dots,\omega^{(d-1)b})$, $\omega=e^{2\pi i/n}$, $b=0,\dots,n-1$, for any $n>d$. When one of the two POVMs is a basis, as in this example, the lower bound is a case of Proposition 3.

**Proposition 3 (known: it follows from [KMP] and [DFK]; Section 4 adds explicit parents).** Let $d\ge3$, let $A=(P_a)_{a=1}^d$ be a rank-one projective measurement (an orthonormal basis) and let $B$ be any POVM on $\mathbb C^d$, with any number of outcomes and elements of any rank. Then $\eta^{\rm jm}(A,B)\ge\eta_0(d)$. The same holds when $A$ is any projective measurement and, more generally, when $A_a=\sum_kp_k\sum_i\pi_k(a|i)P^k_i$ with rank-one projective measurements $P^k$, probabilities $p_k$ and stochastic matrices $\pi_k$. By Theorem 2 the bound is attained in this class also when $B$ is not projective.

**Corollary.** For every $d\ge3$: $\ \eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}\ \le\ \chi^{\rm jm}(d)\ \le\ \eta_0(d)$, so $\chi^{\rm jm}(d)=\tfrac12+\tfrac1{2\sqrt d}+O(1/d)$. The lower bound $\eta^*_d$ exceeds the bound (50) of [DFK] for every $d\ge3$ (that bound is $\tfrac12+O(1/d)$).

| $d$ | [DFK] (50) | $\eta^*_d$ | $\eta_0(d)$ |
|---|---|---|---|
| 3 | 0.74136 | 0.76026 | 0.78868 |
| 4 | 0.69208 | 0.72391 | 0.75000 |
| 9 | 0.59669 | 0.65009 | 0.66667 |

**Not proved here:** $\chi^{\rm jm}(d)=\eta_0(d)$. By Proposition 3 the open case is a pair in which neither measurement has the form of Proposition 3, for example two extremal rank-one POVMs that are not bases; for such pairs only Theorem 1 is proved. Section 6 gives a sufficient condition and the numerical evidence.

## Earlier work

- [DFK] define $\eta^{\rm jm}$, prove the bound (50) for all pairs, compute $\eta^{\rm jm}=\eta_0(d)$ for mutually unbiased bases, and conjecture that no pair of bases does worse. For a mutually unbiased pair they give the parent (71) at the visibility (73) and the parent (74) of the inverted noise pair, for $d\ge3$. The parent (60)–(61) of [DFK] and their inequality (63) are used below.
- [KMP], Theorem 1. Fix a basis. Let $C$ be a coherence matrix (positive semidefinite, unit diagonal), $C*X$ the entrywise product in that basis, and $P$ an observable that is diagonal in that basis. If $P$ is jointly measurable with $C*Q_0$ for one maximally coherent observable $Q_0$, then $P$ is jointly measurable with $C*Q$ for every observable $Q$. A basis mutually unbiased to the fixed one is maximally coherent. With the mutually unbiased case of [DFK] this gives Proposition 3 (Section 4). The reviewers of Physics Commons issue 12037 pointed this out; versions 1 and 2 of this note presented the statement as new.
- [P111] proves that conjecture: $\eta^{\rm jm}\ge\eta_0(d)$ for every pair of orthonormal bases, $d\ge3$. Its noise parent is the average of two halves, and each half needs one of the two measurements to be a basis. It states that it has no general-POVM extension. The explicit parents of Section 4 use one half alone, with a one-sided mixture parent.
- The review of Physics Commons issue 6944 names a bound for general measurements as open. What is new here is a bound for all pairs (Theorem 1); it is not sharp. When one of the two measurements is projective the sharp bound is known (Proposition 3).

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
then $G_{ab}=\alpha_a\beta_bg_{ab}$ and $H_{ab}=\alpha_a\beta_bz_{ab}$ are the two parents, and $A$ receives the inverted noise only. The explicit parents of Section 4 are the case in which $g_{ab}$ and $z_{ab}$ are linear images of $Q_b$. Facts found numerically (semidefinite programs):

- The one-sided condition held, in both orders, in every pair tested: $d=3$, 80 pairs with 3 to 9 outcomes; $d=4$, 34 pairs with 4 to 8 outcomes. In 70 of these pairs neither POVM is a basis; there the largest visibility allowed by the condition exceeded $\eta_0(d)$ by at least $4\cdot10^{-3}$. It also held for a four-outcome flat POVM against a four-outcome POVM close to the computational basis ($d=3$), where the excess tends to zero.
- If $A$ is not projective, linear maps that depend on $A$ only do not suffice: with $g_{ab}=\mathcal G_a(Q_b)$, $z_{ab}=\mathcal Z_a(Q_b)$, each map a sum of a completely positive and a completely copositive map, the best visibility for twelve random four-outcome POVMs in $d=3$ was between 0.780 and 0.786, below $\eta_0(3)=0.78868$. This indicates that in the open case the two parents cannot be linear in $Q_b$ with coefficients fixed by $A$ alone.
- The symmetric noise left by the parent (60) of [DFK], $M_a=\frac{\alpha_a}{2(d-1)}[I-2P_a+d\,\Phi_B(P_a)]$ and its mirror image, was compatible in all 210 pairs tested ($d=3,4$); its compatibility also implies $\eta^{\rm jm}\ge\eta_0(d)$.
- Direct computation of $\eta^{\rm jm}$ for 3,600 random pairs of rank-one POVMs ($d=3$: 3 to 9 outcomes; $d=4$: 4 to 8 outcomes) found no value below $\eta_0(d)$; local minimisation for $d=3$ (24 to 32 starting points for each of five shapes) always ended within $5\cdot10^{-8}$ of $\eta_0(3)$, at pairs with all $c_{ab}^2$ close to $1/3$ (within $10^{-5}$ in the best ones).

**Conjecture.** $\chi^{\rm jm}(d)=\eta_0(d)$ for every $d\ge3$, and a rank-one pair attains it exactly when it is mutually unbiased.

## References

- [DFK] S. Designolle, M. Farkas, J. Kaniewski, *Incompatibility robustness of quantum measurements: a unified framework*, New J. Phys. 21, 113053 (2019), arXiv:1906.00448. Sections II D, III D–G and IV; Eqs. (44)–(50), (58)–(64), (70)–(75).
- [KMP] J. Kiukas, D. McNulty, J.-P. Pellonpää, *Amount of quantum coherence needed for measurement incompatibility*, Phys. Rev. A 105, 012205 (2022), arXiv:2011.07239. Sections II and III: coherence matrices, incoherent and maximally coherent observables, Definition 1, Theorem 1. The proof of Theorem 1 (their Appendix C) was not read.
- [P111] *Mutually unbiased bases minimize visibility under jointly measurable noise*, repository `mxym/math`, pull request 111 (18 November 2026), file `research/jointly-measurable-noise-basis-pairs/PROOF.md`.
