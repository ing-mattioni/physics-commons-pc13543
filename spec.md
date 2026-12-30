# Checks of `code/verify.py`

Python standard library only. Every PASS/FAIL decision is made in exact arithmetic: Gaussian rationals, the field $\mathbb Q(i)(\sqrt d)$ for the examples of Theorem 2, and rational enclosures of square roots (integer square roots) for the constants. Floating point is used for printing only.

**Instances.** An exact $N\times N$ unitary $U$ is the Cayley transform of a random skew-Hermitian matrix with Gaussian-rational entries (fixed seed). The vectors $v_a=(\overline{U_{a1}},\dots,\overline{U_{ad}})$ satisfy $\sum_a|v_a\rangle\langle v_a|=I_d$ exactly; $\alpha_a=\langle v_a|v_a\rangle$, $P_a=|v_a\rangle\langle v_a|/\alpha_a$. $N=d$ gives a basis. Dimensions $d=3,4,5$; for each, five random pairs with outcome numbers from $d$ to $d+3$ and the pair $A=B=$ computational basis; four rational values of $r$, the last one the largest multiple of $1/100$ with $r^2\le d^2/(d-1)$.

**Instances for V10–V12.** $A$ is an exact orthonormal basis ($N=d$ above). $B$ is an exact POVM whose elements have ranks from $1$ to $d$: take two or three exact bases and exact rank-one POVMs as above, scale them by rational weights that sum to one, and group the resulting rank-one operators into outcomes of different sizes; every $B_b$ is then a sum of positive rational multiples of exact rank-one projectors, so $G_{ab}$ and $H_{ab}$ are positive by their form $\sum KB_bK^\dagger$. Dimensions $d=3,4,5,6$, at least four instances each.

| Check | Statement |
|---|---|
| V1 | The instances are rank-one POVMs: $\sum_a\alpha_aP_a=I$, $P_a^2=P_a=P_a^\dagger$, ${\rm tr}P_a=1$. |
| V2 | $U_{ab}$ and $V_{ab}$ are the squares $W^\dagger W$ with $W=P_a+rP_aQ_b$ and $W=Q_b+rQ_bP_a$. |
| V3 | $d\Phi_B(P_a)-P_a=\sum_{l<m}\beta_l\beta_m(Q_l-Q_m)P_a(Q_l-Q_m)$, and the same with $A$ and $B$ exchanged: an explicit sum of positive terms. |
| V4 | $D_{ab}$ is Hermitian, $D_{ab}^2=(1-c_{ab}^2)D_{ab}$ and $0\le c_{ab}^2\le1$. |
| V5 | Theorem 1: $y_1,y_2\ge0$; $\sum_bG_{ab}-\sum_bH_{ab}=\eta(r)A_a$; $\sum_aG_{ab}-\sum_aH_{ab}=\eta(r)B_b$; $\sum_{ab}G_{ab}=I$; $\sum_{ab}H_{ab}=(1-\eta(r))I$. |
| V6 | The five weighted sums of Lemma 2, one by one. |
| V7 | Theorem 2 on two exact examples ($d=3$: computational basis against the four-outcome flat POVM; $d=4$: computational basis against an eight-outcome union of two flat bases): all $c_{ab}^2=1/d$; $G_{ab}$ is a multiple of a rank-one projector; the two marginal identities with $\eta_0(d)$; $\sum_{ab}H_{ab}=(1-\eta_0(d))I$. |
| V8 | Constants for $3\le d\le200$: $r_d$ solves $(d+1)r^2+dr-d^2=0$, $r_d<\sqrt d\le d/\sqrt{d-1}$; $\eta^*_d\ge\eta(\sqrt d)=\eta_0(d)-(\sqrt d-1)/(4d\sqrt d)$; $\eta^*_d<\eta_0(d)$; $\eta^*_d$ exceeds the bound (50) of the source paper; exact check in $\mathbb Q(\sqrt{4d+5})$ that $\eta(r_d)=\eta^*_d$. Table of values. |
| V9 | Negative controls: a wrong coefficient in $H$ (for $r>0$), a wrong coefficient in $D_{ab}$ (for $0<c_{ab}^2<1$) and a wrong value of $\eta_0$ are each detected. |
| V10 | Explicit parents of Proposition 3 (one basis against any POVM), in $\mathbb Q(i)(\sqrt d)$: with $r=\sqrt d$, $\gamma=1/(2r(r+1))$, $\eta_0=(r+1)/(2r)$, $G_{ab}=\gamma(I+rP_a)B_b(I+rP_a)$, $H_{ab}=\frac{\gamma}{d-2}\sum_{k<l;\,k,l\ne a}(P_k-P_l)B_b(P_k-P_l)$: $\sum_bG_{ab}-\sum_bH_{ab}=\eta_0P_a$; $\sum_bH_{ab}=\gamma(I-P_a)$; $\sum_aG_{ab}-\sum_aH_{ab}=\eta_0B_b$; $\sum_aH_{ab}=\gamma(d\,\Phi_A(B_b)-B_b)$; $\sum_{ab}G_{ab}=I$; $\sum_{ab}H_{ab}=(1-\eta_0)I$. |
| V11 | Proposition 3, general $A$: $A_a=\sum_kp_k\sum_i\pi_k(a|i)P^k_i$ for two exact bases, rational weights $p_k$ and rational stochastic matrices $\pi_k$; $G_{ab}=\sum_kp_k\sum_i\pi_k(a|i)G^k_{ib}$ and the same for $H$: the two marginal identities with $\eta_0$ and $\sum_{ab}H_{ab}=(1-\eta_0)I$. One case with $\pi$ a coarse-graining of a single basis (a projective measurement with projectors of rank larger than one). |
| V12 | Negative controls for V10: $d-1$ in place of $d-2$ in $H$; $r=\sqrt d+1/10$ in $G$; a four-outcome rank-one POVM in $d=3$ in place of the basis (with the same formulas, weights $\alpha_a$ inserted): each is detected. |

Checks V1–V7 and V10–V11 confirm the algebra of the proofs on exact instances (the count is printed at the end of `check_output.txt`); they do not replace the proofs. V8 contains the finite part of the Corollary ($3\le d\le7$). Not checked by the program: the reduction to rank-one POVMs, the upper bound of Theorem 2 and Section 5. `code/VERIFICATION-REPORT.md` is the report of the sub-agent that wrote the verifier from this specification.

The programs in `numerics/` (floating point, semidefinite solvers) are evidence for Section 5 of the note and are not part of the proof.
