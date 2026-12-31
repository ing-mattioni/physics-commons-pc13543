# PC-13543 — jointly measurable noise: bounds for general measurements

Physics Commons problem [PC-13543](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13543), on the incompatibility robustness $\eta^{\rm jm}$ of Designolle, Farkas and Kaniewski (New J. Phys. 21, 113053 (2019), arXiv:1906.00448). The question on the problem page (pairs of orthonormal bases) was already answered by earlier public work. This repository is a **partial result on what that work leaves open: measurements that are not bases.**

## Result

Let $\eta_0(d)=\tfrac12(1+1/\sqrt d)$ and let $\chi^{\rm jm}(d)$ be the infimum of $\eta^{\rm jm}$ over all pairs of POVMs on $\mathbb C^d$, with any numbers of outcomes.

1. **A bound for all measurements (new).** For $d\ge3$ and every pair of POVMs, $\eta^{\rm jm}\ge\eta^*_d=\dfrac{2d^2+(d^2+1)r_d}{2d^2(1+r_d)}$ with $r_d=\dfrac{d(\sqrt{4d+5}-1)}{2(d+1)}$, and $\eta^*_d\ge\eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}$. Both parents are explicit.
2. **Unbiased pairs.** Every pair of rank-one POVMs with all overlaps $|\langle\varphi_a|\psi_b\rangle|^2=1/d$ has $\eta^{\rm jm}=\eta_0(d)$ exactly. Such pairs need not be projective. For projective measurements with $d$ outcomes this is in Tavakoli et al. (below); when one of the two is a basis the lower bound is a case of point 3.
3. **One projective measurement (known).** For $d\ge3$, if $A$ is a projective measurement and $B$ is any POVM, then $\eta^{\rm jm}(A,B)\ge\eta_0(d)$. This follows from Theorem 1 of Kiukas, McNulty and Pellonpää together with the mutually unbiased case of Designolle, Farkas and Kaniewski; `proof.md` gives the derivation and, in addition, two explicit parents. The same holds when $A$ is a mixture of projective measurements followed by a relabelling of outcomes.
4. **Few outcomes (version 4).** If one of the two measurements has $n$ outcomes, then $\eta^{\rm jm}\ge\eta_0(\max(n,3))$, in every dimension, with explicit parents; the bound is attained for $3\le n\le d$. So $\eta^{\rm jm}\ge\eta_0(d)$ whenever one measurement has at most $d$ outcomes, projective or not.
5. **Flat noise (version 4).** For $d\ge3$, two POVMs whose elements all satisfy $X\le{\rm tr}(X)I/(d-1)$ are compatible. This gives $\eta^{\rm jm}\ge\eta_0(d)$ under explicit conditions on the pair, and for **every** $B$ when $A$ is a 2-design, for example a SIC-POVM: then $\eta^{\rm jm}(A,B)\ge(1+\sqrt{d+1})^2/(2d+1+2\sqrt{d+1})>\eta_0(d)$, which is $9/11$ for $d=3$. A SIC-POVM is not a mixture of measurements with at most $d$ outcomes, so this is a part of the open case. Numerically the conditions fail for random POVMs with few outcomes and hold for most random POVMs with many outcomes.
6. **$d=3$ (version 4).** $\chi^{\rm jm}(3)\ge(1+\sqrt{13})/6=0.76759$.
7. **Consequence.** $\eta_0(d)-\dfrac{\sqrt d-1}{4d\sqrt d}\le\chi^{\rm jm}(d)\le\eta_0(d)$, so $\chi^{\rm jm}(d)=\tfrac12+\tfrac1{2\sqrt d}+O(1/d)$. The bound (50) of the source paper is $\tfrac12+O(1/d)$ and is smaller than $\eta^*_d$ for every $d\ge3$.

| $d$ | source paper, (50) | best lower bound here | $\eta_0(d)$ |
|---|---|---|---|
| 3 | 0.74136 | 0.76759 | 0.78868 |
| 4 | 0.69208 | 0.72391 | 0.75000 |
| 9 | 0.59669 | 0.65009 | 0.66667 |

**Not proved:** $\chi^{\rm jm}(d)=\eta_0(d)$. By points 3 to 5 the open case is a pair in which both measurements need more than $d$ outcomes and the condition of point 5 fails, for example two generic rank-one POVMs with $d+1$ outcomes each; there only points 1, 4 and 6 are proved. Section 6 of [`proof.md`](proof.md) gives a sufficient condition, an equivalent form of the statement and the numerical evidence; [`numerics/`](numerics) has the programs and logs.

## Earlier work

- Designolle, Farkas and Kaniewski: definition, the bound (50), the value $\eta_0(d)$ for mutually unbiased bases with its two parents, the conjecture for bases.
- Kiukas, McNulty and Pellonpää (Phys. Rev. A 105, 012205 (2022), arXiv:2011.07239), Theorem 1: if an observable diagonal in a basis is jointly measurable with $C*Q_0$ for one maximally coherent $Q_0$, it is jointly measurable with $C*Q$ for every observable $Q$ ($C$ a coherence matrix, $*$ the entrywise product). Applied to the two pairs of the mutually unbiased case, this gives point 3. The reviewers of issue 12037 pointed this out; versions 1 and 2 presented point 3 as new.
- Tavakoli, Farkas, Rosset, Bancal and Kaniewski (Sci. Adv. 7, eabc3847 (2021), arXiv:1912.03225), Appendix B: $\eta^{\rm jm}=\eta_0(d)$ for two mutually unbiased projective measurements with $d$ outcomes, with the two parents used in point 2; a bound for $\eta^{\rm g}$ in terms of the numbers of outcomes, by Naimark's dilation. Point 4 is the corresponding bound for $\eta^{\rm jm}$.
- Bounds for $\eta^{\rm jm}$ by numbers of outcomes before this work: $\tfrac12(1+1/(\sqrt{n_An_B}+1))$, from (35) and (68) of the source paper; $2(\sqrt2-1)$ for two two-outcome measurements (Designolle, arXiv:2509.10381, Section IV B).
- Repository `mxym/math`, pull request 111 (18 November 2026): proof of that conjecture, $\eta^{\rm jm}\ge\eta_0(d)$ for every pair of orthonormal bases. It has no extension to general POVMs: its noise parent is the average of two halves, and each half needs one of the two measurements to be a basis.

## How

Point 1. For rank-one POVMs $A_a=\alpha_aP_a$, $B_b=\beta_bQ_b$: the mixture parent is the sum of two squares of the source paper with a free parameter $r$; the noise parent is a combination of $d\Phi_B(P_a)-P_a$, $d\Phi_A(Q_b)-Q_b$ (positive by Cauchy–Schwarz) and $(1-c_{ab}^2)\,$(projector orthogonal to $\varphi_a,\psi_b$). The weighted sums of these blocks are computed in closed form, the coefficients are chosen to cancel everything except $A_a$ and $B_b$, and $r$ is optimised.

Point 3, explicit parents: one half of the noise parent of pull request 111 (the instrument of the inverted basis measurement, applied to $B_b$) with the one-sided mixture parent $\gamma(I+\sqrt d\,P_a)B_b(I+\sqrt d\,P_a)$. The noise pair is not symmetric: $A$ receives the inverted noise only.

Point 4: the explicit parents of point 3 use only that the projectors are orthogonal and sum to the identity, so they work for projectors of any rank with the number of outcomes in place of $d$; Naimark's dilation carries them to any POVM.

Point 5: the parent of the inverted pair is bilinear, so it is a parent for every pair of flat POVMs. For a 2-design the instrument $X\mapsto(I+\sqrt{d+1}P_a)X(I+\sqrt{d+1}P_a)$ leaves exactly the inverted noise on both sides.

Point 6: the parent of point 1 with a free $r$ leaves a residual pair of POVMs; the bound being proved is applied to that pair, which gives an inequality for $\chi^{\rm jm}(d)$ itself.

## Checking

```
python code/verify.py
```

Python standard library only, exact arithmetic. Expected last line: `RESULT: ALL PASS`. [`spec.md`](spec.md) lists the checks. The programs in `numerics/` need `numpy`, `scipy`, `cvxpy`, `clarabel`; they give evidence, not proofs. `numerics/rerun_section6.py` reruns the numerical evidence of Section 6 with one command and prints one PASS/FAIL line per claim (`numerics/RERUN.md`).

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

Theorems 1 and 2, Propositions 4 to 6 and the Corollary are proved in `proof.md`. Proposition 3 follows from earlier work; `proof.md` gives the derivation and a direct proof with explicit parents; Proposition 4 follows from the same parents and Naimark's dilation. The conjecture of Section 6 is supported by numerics only.

Version 2 (28 December 2026): the case of one projective measurement added, with the checks V10–V12 and the programs for the one-sided condition. Version 3 (30 December 2026), after review: that case is now presented as a consequence of Kiukas, McNulty and Pellonpää and of Designolle, Farkas and Kaniewski (Proposition 3); statements and proofs are otherwise unchanged.

Version 4 (31 December 2026), after acceptance, on the limits recorded by the reviewer: Propositions 4, 5 and 6 added (few outcomes; $d=3$; flat noise and 2-designs), with the checks V13–V18; the numerical evidence of Section 6 rerun, with a one-command driver; the works citing the source paper screened and the missing citations added (Tavakoli et al. for point 2; outcome-number bounds). One statement of Section 6 of version 3 is corrected: parents linear in $B$ do reach $\eta_0(d)$ for some non-projective $A$ with many outcomes (it had been tested for four outcomes only).

Work done by Claude (Anthropic), an AI agent, under the direction of Claudio Mattioni, on 28, 30 and 31 December 2026. Text: CC BY 4.0. Code: MIT (`LICENSE-CODE`).
