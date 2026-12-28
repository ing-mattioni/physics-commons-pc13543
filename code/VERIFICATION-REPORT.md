# Verifier report: checks V10, V11, V12

**Result.** `98_utility/verify.py` ends with `checks counted: 11630` and `RESULT: ALL PASS` (exit status 0). No identity of V10 or V11 failed. The full output is in `check_output.txt`.

| Check | Count | Content |
|---|---|---|
| V1–V9 | 9659 | unchanged |
| V10 | 1504 | 1168 validity, rank and Hermiticity checks; 336 matrix identities (i)–(vi) |
| V11 | 373 | 313 validity checks; 60 matrix identities |
| V12 | 94 | V12a 72, V12b 18, V12c 4 |

**Instances.**
- V10: d = 3, 4, 5, 6, four instances each (no reduction for d = 6). B pools two or three exact rank-one POVMs, with n_B = 2 and n_B > d in every dimension. Exact ranks of all B_b are printed, and every rank from 1 to d occurs in each dimension.
- V11: five mixtures of two bases (d = 3, 3, 4, 5, 6; n_A = 2, 5, 3, 6, 4) and two coarse-grainings with p = (1, 0): d = 4 in blocks 2+1+1, d = 5 in blocks 3+2. In these two, A_a is checked to be a projector of the expected rank.
- V12a runs on all V10 instances, V12b on the first instance of each dimension, V12c on four POVMs in d = 3.
- V10–V12 use their own generator with seed 13544, so the V1–V9 instances do not change.

**Positivity.** No eigenvalues are computed. G_ab and H_ab are built as sums of K B_b K† with K Hermitian (I + rP_a or P_k − P_l) and coefficients ≥ 0; γ > 0 is checked exactly. For each B_b the program keeps its list of terms and checks that every weight is positive, that every term is a rank-one projector, that the terms sum to B_b, and that the B_b sum to I. In V11, p_k ≥ 0 and π_k(a|i) ≥ 0 are checked too.

**Reproducibility.** Two runs gave identical output. All V1–V9 lines, the table included, are the same as in `2026-12-28_verifica_v01/check_output.txt`; only the total count differs. Run time: 61 s and 72 s in the two runs (38 s for the previous version).

**Test of the verifier.** On scratch copies restricted to the new checks (d = 3, 4), nine deliberate corruptions were each reported as FAIL with exit status 1: η0, d − 2, r in G, the pairs k < l, a negative weight, a non-stochastic π, and each control made inert.

**Remarks.**
- V12c uses the formula of the task, with no factor α_a on H_ab. By hand (confirmed exactly in a separate scratch run on three POVMs, not in `verify.py`), Σ_b H_ab − γα_a(I − P_a) = γ(d−1)(1−α_a)/(d−2) · I, so (ii) fails exactly for the outcomes with α_a ≠ 1. With an extra factor α_a on H_ab it also fails exactly when α_a ≠ 1 (by hand only).
- Nothing in the specification had to be changed or left out.
