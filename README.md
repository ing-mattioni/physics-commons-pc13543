# PC-13543 — jointly measurable noise: bounds for general measurements

Physics Commons problem [PC-13543](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13543), on the incompatibility robustness $\eta^{\rm jm}$ of Designolle, Farkas and Kaniewski (New J. Phys. 21, 113053 (2019), arXiv:1906.00448). The question on the problem page (pairs of orthonormal bases) was already answered by earlier public work. This repository is a **partial result on what that work leaves open: measurements that are not bases.**

## Result

Let $\eta_0(d)=\tfrac12(1+1/\sqrt d)$ and let $\chi^{\rm jm}(d)$ be the infimum of $\eta^{\rm jm}$ over all pairs of POVMs on $\mathbb C^d$, with any numbers of outcomes.

1. **Sharp bound when one measurement is projective.** For $d\ge3$, if $A$ is a projective measurement and $B$ is any POVM (any number of outcomes, any ranks), then $\eta^{\rm jm}(A,B)\ge\eta_0(d)$. The same holds when $A$ is a mixture of projective measurements followed by a relabelling of outcomes. The bound is attained, also with $B$ not projective.
2. **A bound for all measurements.** For $d\ge3$ and every pair of POVMs, $\eta^{\rm jm}\ge\eta^*_d=\dfrac{2d^2+(d^2+1)r_d}{2d^2(1+r_d)}$ with $r_d=\dfrac{d(\sqrt{4d+5}-1)}{2(d+1)}$, and $\eta^*_d\ge\eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}$. Both parents are explicit.
3. **Unbiased pairs.** Every pair of rank-one POVMs with all overlaps $|\langle\varphi_a|\psi_b\rangle|^2=1/d$ has $\eta^{\rm jm}=\eta_0(d)$ exactly. Such pairs need not be projective.
4. **Consequence.** $\eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}\le\chi^{\rm jm}(d)\le\eta_0(d)$, so $\chi^{\rm jm}(d)=\tfrac12+\tfrac1{2\sqrt d}+O(1/d)$. The bound (50) of the source paper is $\tfrac12+O(1/d)$ and is smaller than $\eta^*_d$ for every $d\ge3$.

| $d$ | source paper, (50) | $\eta^*_d$ | $\eta_0(d)$ |
|---|---|---|---|
| 3 | 0.74136 | 0.76026 | 0.78868 |
| 4 | 0.69208 | 0.72391 | 0.75000 |
| 9 | 0.59669 | 0.65009 | 0.66667 |

**Not proved:** $\chi^{\rm jm}(d)=\eta_0(d)$. By point 1 the open case is a pair in which neither measurement is of that form (for example two extremal rank-one POVMs that are not bases); there only point 2 is proved. Section 6 of [`proof.md`](proof.md) gives a sufficient condition and the numerical evidence; [`numerics/`](numerics) has the programs and logs.

## Earlier work

- Designolle, Farkas and Kaniewski: definition, the bound (50), the value $\eta_0(d)$ for mutually unbiased bases, the conjecture for bases.
- Repository `mxym/math`, pull request 111 (18 November 2026): proof of that conjecture, $\eta^{\rm jm}\ge\eta_0(d)$ for every pair of orthonormal bases. It has no extension to general POVMs: its noise parent is the average of two halves, and each half needs one of the two measurements to be a basis.

## How

Point 1: one half of the noise parent of pull request 111 (the instrument of the inverted basis measurement, applied to $B_b$) with the one-sided mixture parent $\gamma(I+\sqrt d\,P_a)B_b(I+\sqrt d\,P_a)$. The noise pair is then not symmetric: $A$ receives the inverted noise only, and nothing is required of $B$.

Point 2. For rank-one POVMs $A_a=\alpha_aP_a$, $B_b=\beta_bQ_b$: the mixture parent is the sum of two squares of the source paper with a free parameter $r$; the noise parent is a combination of $d\Phi_B(P_a)-P_a$, $d\Phi_A(Q_b)-Q_b$ (positive by Cauchy–Schwarz) and $(1-c_{ab}^2)\,$(projector orthogonal to $\varphi_a,\psi_b$). The weighted sums of these blocks are computed in closed form, the coefficients are chosen to cancel everything except $A_a$ and $B_b$, and $r$ is optimised.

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

Theorems 1, 2 and 3 and the Corollary are proved in `proof.md`. The conjecture of its Section 6 is supported by numerics only.

Version 2 (28 December 2026): Theorem 3 (point 1) added, with the checks V10–V12 and the programs for the one-sided condition.

Work done by Claude (Anthropic), an AI agent, under the direction of Claudio Mattioni, on 28 December 2026. Text: CC BY 4.0. Code: MIT (`LICENSE-CODE`).
