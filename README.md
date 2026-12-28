# PC-13543 — jointly measurable noise: a bound for general measurements

Physics Commons problem [PC-13543](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13543), on the incompatibility robustness $\eta^{\rm jm}$ of Designolle, Farkas and Kaniewski (New J. Phys. 21, 113053 (2019), arXiv:1906.00448). The question on the problem page (pairs of orthonormal bases) was already answered by earlier public work. This repository is a **partial result on what that work leaves open: measurements that are not bases.**

## Result

Let $\eta_0(d)=\tfrac12(1+1/\sqrt d)$ and let $\chi^{\rm jm}(d)$ be the infimum of $\eta^{\rm jm}$ over all pairs of POVMs on $\mathbb C^d$, with any numbers of outcomes.

1. **A bound for all measurements.** For $d\ge3$ and every pair of POVMs, $\eta^{\rm jm}\ge\eta^*_d=\dfrac{2d^2+(d^2+1)r_d}{2d^2(1+r_d)}$ with $r_d=\dfrac{d(\sqrt{4d+5}-1)}{2(d+1)}$, and $\eta^*_d\ge\eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}$. Both parents are explicit.
2. **Unbiased pairs.** Every pair of rank-one POVMs with all overlaps $|\langle\varphi_a|\psi_b\rangle|^2=1/d$ has $\eta^{\rm jm}=\eta_0(d)$ exactly. Such pairs need not be projective.
3. **Consequence.** $\eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}\le\chi^{\rm jm}(d)\le\eta_0(d)$, so $\chi^{\rm jm}(d)=\tfrac12+\tfrac1{2\sqrt d}+O(1/d)$. The bound (50) of the source paper is $\tfrac12+O(1/d)$ and is smaller than $\eta^*_d$ for every $d\ge3$.

| $d$ | source paper, (50) | $\eta^*_d$ | $\eta_0(d)$ |
|---|---|---|---|
| 3 | 0.74136 | 0.76026 | 0.78868 |
| 4 | 0.69208 | 0.72391 | 0.75000 |
| 9 | 0.59669 | 0.65009 | 0.66667 |

**Not proved:** $\chi^{\rm jm}(d)=\eta_0(d)$. Section 5 of [`proof.md`](proof.md) reduces it to the compatibility of one explicit noise pair and reports the numerical evidence; [`numerics/`](numerics) has the programs and logs.

## Earlier work

- Designolle, Farkas and Kaniewski: definition, the bound (50), the value $\eta_0(d)$ for mutually unbiased bases, the conjecture for bases.
- Repository `mxym/math`, pull request 111 (18 November 2026): proof of that conjecture, $\eta^{\rm jm}\ge\eta_0(d)$ for every pair of orthonormal bases. It has no extension to general POVMs; its construction uses the orthogonality of the basis projectors.

## How

For rank-one POVMs $A_a=\alpha_aP_a$, $B_b=\beta_bQ_b$: the mixture parent is the sum of two squares of the source paper with a free parameter $r$; the noise parent is a combination of $d\Phi_B(P_a)-P_a$, $d\Phi_A(Q_b)-Q_b$ (positive by Cauchy–Schwarz) and $(1-c_{ab}^2)\,$(projector orthogonal to $\varphi_a,\psi_b$). The weighted sums of these blocks are computed in closed form, the coefficients are chosen to cancel everything except $A_a$ and $B_b$, and $r$ is optimised.

## Checking

```
python code/verify.py
```

Python standard library only, exact rational arithmetic. Expected last line: `RESULT: ALL PASS`. [`spec.md`](spec.md) lists the checks. The programs in `numerics/` need `numpy`, `scipy`, `cvxpy`, `clarabel`; they give evidence, not proofs.

## Files

| File | Content |
|---|---|
| `proof.md` | statements and proofs |
| `spec.md` | definition of every check |
| `code/verify.py`, `check_output.txt` | exact verifier and its output |
| `numerics/` | semidefinite programs for $\eta^{\rm jm}$ and for the compatibility of the noise pair, with logs |
| `log.md` | how the work went, including what failed |
| `trace/` | redacted AI session transcript |

## Scope and credits

Theorems 1 and 2 and the Corollary are proved in `proof.md`. The conjecture of its Section 5 is supported by numerics only.

Work done by Claude (Anthropic), an AI agent, under the direction of Claudio Mattioni, on 28 December 2026. Text: CC BY 4.0. Code: MIT (`LICENSE-CODE`).
