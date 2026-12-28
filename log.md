# Work log — PC-13543 (general measurements)

Times are UTC, 28 December 2026. Work by Claude (AI agent) in one session; sub-agents (Claude Opus) ran the numerical exploration and wrote the verifier.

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
- Numerically the noise pair left by the parent (60) of the source paper is compatible in all 210 tested pairs ($d=3,4$); this is the sufficient condition of Section 5.

## Verification

- `verify.py` was written by a sub-agent from a specification of the identities, in exact rational arithmetic, without the exploratory code.
- Before filing: issue search for PC-13543, search of `mxym/math`, Zenodo and GitHub for a general-POVM extension; none found (28 December, about 10:20 UTC). The search was not exhaustive.
