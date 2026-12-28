# Exact verification of the note (2026-12-28, v01)

**Result: ALL PASS**, 36 PASS lines, 0 FAIL, 9659 individual checks, about 35 s. Python 3.12 standard library, fixed seed, no floating point. Output: `check_output.txt`.

| Check | Content | Count |
|---|---|---|
| V1 | POVM validity | 216 |
| V2 | squares U_ab, V_ab | 3744 |
| V3 | C^B_a, C^A_b as explicit sums of squares | 180 |
| V4 | D_ab Hermitian, D^2 = (1-c2) D, 0 <= c2 <= 1 | 468 |
| V5 | Theorem 1: signs, row and column identities, total sums | 936 |
| V6 | Lemma 2: five sums and their five mirror images | 1980 |
| V7 | Theorem 2 examples, d = 3 (4 outcomes) and d = 4 (8 outcomes) | 229 |
| V8 | constants, d = 3..200 | 1199 |
| V9 | negative controls (a) 270, (b) 418, (c) 19, all detected | 707 |

Instances for V1-V6: d = 3, 4, 5; five random pairs each, (d,d), (d,d+1), (d+1,d+2), (d+2,d+3), (d+3,d), plus A = B = computational basis (c2 = 0 or 1); four values of r each.

## Problem found in the note

The [DFK] (50) column of the table has two wrong last digits. From the formula 2s/(3d-2+s):
- d = 4: the note has "0.69210"; the value is 0.692084, so 0.69208.
- d = 9: the note has "0.59670"; the value is 0.596694, so 0.59669.

The other seven table entries are correct. No theorem or proof step depends on these two digits. The verifier prints the values but has no PASS/FAIL line for this comparison.

## Deviations from the specification

- V7 (ii): the second family is an orthonormal basis and unbiased to A, so no replacement was needed.
- The fourth r is the largest multiple of 1/100 allowed. For d = 5 it is 5/2, exactly the limit, where y2 = 0.
- V9a is applied only for r > 0 (y1 = 0 at r = 0), V9b only for 0 < c2 < 1 (the corruption is invisible at c2 = 0).
- Added: exact check in Q(sqrt(4d+5)) that r_d is a root and eta(r_d) = eta_star(d), d = 3..200.
- Results are grouped, one line per check and dimension.

## Not covered

- V1-V7 test the identities on finitely many exact instances; they do not prove them for all POVMs or all d.
- Not tested: reduction to rank-one POVMs, upper bound of Theorem 2, eta_star > beta_d for d > 200 (the note argues it for d >= 8), and everything in Section 5.
