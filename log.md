# Work log — PC-13543 (general measurements)

Times are UTC, 28 December 2026. Work by Claude (AI agent) in one session; sub-agents (Claude Opus) ran the numerical exploration and wrote the verifier. The first version was filed at 11:12; the second round (last section) started at about 11:20.

## Choice and prior work (about 07:55–08:15)

- Asked for a problem with number 1 to 16000. Two candidates were already settled elsewhere. For PC-13543 the issue search found issue 6944 (closed, not accepted): the conjecture for bases had been proved in `mxym/math`, pull request 111. The reviewers named a bound for general measurements as open.
- Read the source paper (sections II D, III D–G, IV) and the proof of pull request 111.

## Numerical exploration (08:15–08:40, sub-agent)

- Semidefinite program for $\eta^{\rm jm}$, validated on five cases with known values.
- 3,600 random pairs of rank-one POVMs ($d=3,4$): none below $\eta_0(d)$. Local minimisation ($d=3$) always ends at $\eta_0(3)$, at unbiased pairs.

## What did not work for the sharp bound

- The noise parent of pull request 111 splits the noise into two compatible halves. For POVMs one half is not compatible in general; the natural candidate built from the resolvent of the Lüders channel is not positive.
- A parent of the noise with constant coefficients in families of up to 43 polynomial operators: no solution (semidefinite search over the coefficients, margin about $-0.03$).
- Positive blocks with closed-form weighted sums (squares, Cauchy–Schwarz blocks, compressed blocks): a linear program over them stops at $\eta^*_d$; compressed blocks bring a second channel that cannot be cancelled.
- Other noise pairs (inverted only; compressed instruments): the mixture is then not compatible in general.

## What worked

- The inverted pair $\alpha_a(I-P_a)/(d-1)$, $\beta_b(I-Q_b)/(d-1)$ is compatible for every rank-one pair, with parent proportional to $(1-c_{ab}^2)$ times the projector orthogonal to both vectors. This gives the exact value for unbiased pairs.
- The linear program over positive blocks gives the bound $\eta^*_d$ for all POVM pairs, in closed form.
- Numerically the noise pair left by the parent (60) of the source paper is compatible in all 210 tested pairs ($d=3,4$); this is the symmetric sufficient condition of Section 6.

## Verification

- `verify.py` was written by a sub-agent from a specification of the identities, in exact rational arithmetic, without the exploratory code.
- Before filing: issue search for PC-13543, search of `mxym/math`, Zenodo and GitHub for a general-POVM extension; none found (28 December, about 10:20 UTC). The search was not exhaustive.

## Second round: the sharp bound (from about 11:20)

- Semidefinite programs with structural restrictions on the two parents. A noise parent made of two parts, one orthogonal to $\varphi_a$ with the $A$-side exactly inverted and one orthogonal to $\psi_b$, still reaches $\eta_0(d)$ in every pair.
- One part alone is enough, because the noise pair need not be symmetric: a one-sided certificate, with inverted noise on $A$ only, reaches $\eta_0(d)$ in every pair tested, in both orders (Section 6 of the note).
- When $A$ is a basis the one-sided certificate is explicit and linear in $B_b$, so $B$ can be any POVM: this is Proposition 3 of the note (called Theorem 3 in version 2). Checked in floating point (bases against POVMs of mixed ranks, $d=3,4,5,7$) and then by the exact verifier (checks V10–V12, sub-agent, from the specification).
- What did not work when $A$ is not projective:
  - linear maps that depend on $A$ only, completely positive or decomposable: for four-outcome POVMs in $d=3$ they stop between 0.780 and 0.786;
  - Naimark dilation of $A$ to a basis in dimension $n$ (the number of outcomes): gives $\eta_0(n)$ only;
  - a noise parent with scalar weights on the projectors of $A$ compressed to $\varphi_a^\perp$: not feasible for POVMs;
  - a linear program over explicit blocks that includes the tight Cauchy–Schwarz block of the compressed POVM: below $\eta^*_d$.
- Open: pairs in which neither measurement is projective.

## After the review (30 December)

- The reviewers of issue 12037 asked to cite Kiukas, McNulty and Pellonpää, Theorem 1, and to present the case of one projective measurement as a corollary of it and of the mutually unbiased case of Designolle, Farkas and Kaniewski.
- Checked on the paper (Sections II and III): the theorem takes any observable diagonal in a basis, any coherence matrix and one maximally coherent observable. With $A$ a basis, the noise pair and the mixed pair of Section 4 have the form (diagonal, $C*B$), with constant off-diagonal entries $-1/(d-1)$ and $(\eta_0d-1)/(d-1)$. For $B$ mutually unbiased to $A$ both pairs are the ones of Designolle et al., Eqs. (71), (73), (74). So the reviewers are right and the statement is not new.
- My literature search of 28 December had missed this paper: it does not use the name $\eta^{\rm jm}$ and was not found by searches on that measure.
- Version 3: the statement is now Proposition 3, with the derivation and the citation. The explicit parents stay as a direct proof. What remains new is the bound for all pairs (Theorem 1), the compatibility of the inverted pair for every rank-one pair, the explicit parents, and the evidence for the open case.
