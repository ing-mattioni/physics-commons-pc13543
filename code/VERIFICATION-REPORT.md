# Verifier report: checks V13–V18

**Result.** `98_utility/verify.py` ends with `checks counted: 19294` and `RESULT: ALL PASS`. No identity of the note failed. The full output is in `check_output.txt`. The V1–V12 lines are the same as in the previous output.

| Check | Count | Content |
|---|---|---|
| V1–V12 | 11630 | unchanged |
| V13 | 749 | Lemma 3 |
| V14 | 1336 | Proposition 4 on C^d |
| V15 | 1823 | Proposition 5: (a) 936, (b) 93, (c) 794 |
| V16 | 667 | negative controls: V16a 63, V16b 64, V16c 540 |
| V17 | 915 | map T and Lemma 4 |
| V18 | 2174 | Proposition 6, with its negative control (12) |

**Instances.**
- V13: three for each k = 3, 4, 5, 6, N from 3 to 7; at least one per k has an empty group (E_a = 0).
- V14: fifteen cases, d = 2–5, k = 3–6, with k < d, k = d and k > d; A is never projective. One case is a two-outcome POVM with a zero element added.
- V15(a), the first line of V17 and V18(iv) run on the 18 pairs of V1–V6.
- V17, V18(i): two instances for each d = 3, 4, 5. V18(ii): Hesse SIC-POVM and four mutually unbiased bases, two POVMs B each.
- V13–V14 use a generator with seed 13545, V17–V18 one with seed 13546.

**Positivity.** By form, as in V10. In V14, G and H are checked to be compressions of the positive operators of Lemma 3. In V17, T(M'_a, N'_b) is checked to be a positive sum of operators D with D² = (1−c²)D. In V18(i) the positivity of N'_b is a hypothesis of the proposition and is not checked.

**Controls.** Without the μ-term the row identity of V14 fails exactly for the A_a that are not projectors. A change of r is invisible for A_a = 0, so V16a skips that element.

**Test of the verifier.** On scratch copies restricted to small instances, fourteen deliberate corruptions of V13–V18 (η₀(k), k−2, μ_b, the μ-terms, a non-projector E_a, a sign in T, the constant of Lemma 4, N'_b, a wrong SIC phase, a wrong weight, f_d, ρ_r) were each reported as FAIL.

**Run time.** 308 s of processor time in one run; 10 to 16 minutes elapsed, on a computer busy with other calculations. Three complete runs gave the same output, apart from the wording of one label changed before the last.

**Wording of the note.** While implementing the checks the checker raised wording points in a draft of the note, none affecting an identity: the open case must refer to condition (a) of Proposition 6 with u ≥ √d (with a smaller u the condition can hold and give less than η₀(d)); whether (a) holds for random POVMs depends on the number of outcomes; for a projective measurement with fewer than d outcomes the sharp bound is the one of Proposition 4; a complete set of mutually unbiased bases is already covered by Proposition 3 at η₀(d); one sentence of Section 6 of version 3 on parents linear in B was not true in general. All were corrected in the note before publication.
