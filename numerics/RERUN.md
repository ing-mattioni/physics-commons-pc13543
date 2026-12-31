# Rerun of the numerical evidence of Section 6

Rerun on 31 December 2026 with the original arguments and seeds. All four claims are reproduced. Every line of the ten logs is identical to the saved one, elapsed times aside. Six points need care: see "Differences from the wording".

## Command

```
uv run --no-project --python 3.12 --with cvxpy --with clarabel --with numpy --with scipy python -I -X utf8 rerun_section6.py
```

- `--quick`: the first pairs of each batch, same seeds.
- `--evaluate`: runs nothing, reads the logs of the last full run again. It needs the two pickle files that a full run writes next to the logs; they are not in this repository, so use it after a run of your own.

The scripts run in a temporary copy; the saved logs in `logs/` are only read. New logs go to `logs_rerun/full` or `logs_rerun/quick`. `rerun_output.txt` is the output of the full run; its PASS/FAIL lines were written again with `--evaluate`, after the count of repeated pairs was added to the program.

## Environment and runtimes

Windows, 12 logical processors, Python 3.12.16, cvxpy 1.10.0, clarabel 0.11.1, numpy 2.6.0, scipy 1.18.1, scs 3.4.0. The original versions were not recorded; the same command resolved to numpy 2.5.5 on 28 December, the other packages being the same.

| Part | Rerun, processor shared with other heavy jobs |
|---|---|
| Claims 1–3 (four scripts at a time) | 43 min |
| Claim 4 | 58 min (the saved logs give about 17 min) |
| Full run | 101 min |
| Quick run | 5 min 20 s |

## Results

| Claim of Section 6 | Rerun | |
|---|---|---|
| 1. One-sided condition, both orders: 80 pairs (d=3, 3–9 outcomes), 34 pairs (d=4, 4–8) | 80 and 34 pairs, same ranges; smallest excess over η₀ +1.8·10⁻¹⁰ | agrees |
| 1. 70 pairs with no basis, excess at least 4·10⁻³ | 70 pairs, smallest excess 4.274·10⁻³ | agrees |
| 1. POVM close to the basis, excess tending to zero | six angles, excess from 6.5·10⁻³ down to 8.8·10⁻⁶ | agrees |
| 2. Linear maps, twelve POVMs: 0.780 to 0.786, below 0.78868 | 0.779622 to 0.786040 | agrees after rounding |
| 3. Symmetric noise pair compatible in 210 pairs | 210 pairs, none negative, smallest margin 6.6·10⁻⁵ | agrees |
| 4. 3,600 random pairs, none below η₀ | 3,600 pairs, none below; smallest excess 5.8·10⁻³ | agrees |
| 4. Local minimisation, 24–32 starting points for each of five shapes, within 5·10⁻⁸ | 24/32/32/32/32 L-BFGS starting points, largest excess 4.6·10⁻⁸ | agrees for L-BFGS only |

## Differences from the wording

1. **Repeated pairs.** The 114 pairs of claim 1 contain nine repetitions of fixed unbiased pairs: 105 are distinct (74 for d=3, 31 for d=4). The 70 pairs with no basis are all distinct. The script also left out ten generated pairs with n_A·n_B > 40.
2. **Equality cases.** In 16 of the 114 pairs (unbiased pairs) the excess is below 10⁻⁶: there the condition holds as an equality, within solver accuracy.
3. **Derivative-free runs.** "Always ended within 5·10⁻⁸" is true of the L-BFGS runs. The eight derivative-free runs from scratch per shape, stopped at a fixed number of evaluations, ended up to 4.2·10⁻⁷ (4,4), 8.9·10⁻⁷ (4,5) and 1.8·10⁻³ (5,5) above η₀(3). None went below.
4. **Overlaps.** "Within 10⁻⁵ in the best ones" holds for two of the five saved pairs. The largest |c²−1/3| is 1.3·10⁻⁶ (3,3), 1.4·10⁻⁵ (3,4), 2.9·10⁻⁶ (4,4), 4.1·10⁻⁵ (4,5), 1.4·10⁻⁵ (5,5). Over all L-BFGS end points it is 2.3·10⁻³.
5. **Range of claim 2.** The smallest value is 0.7796, not 0.780.
6. **Solver.** Clarabel failed on 14 of the 228 programs of claim 1; the scripts then used SCS without saying so in the logs (see below).

## Arguments and seeds

They are in `rerun_section6.py`. Those of claims 1–3 come from the published trace. The resumed (5,5) run of `step3_e3_e4.py` was not recorded: its limits (450 and 100 evaluations) were recovered by replaying the search until it met the stored end points. With them the end points of the full rerun are byte for byte the original ones.

## Solver quality

`solver_check.py` recomputes the constraint violations from the returned matrices (`solver_check_output.txt`).

- Claim 1 (batches of 80 and 34 pairs): at most 6.7·10⁻⁶, against an excess of at least 4·10⁻³ in the pairs with no basis. 35 of 228 programs end as `optimal_inaccurate`.
- Claim 3: at most 4.3·10⁻¹⁰; 2 of 210 programs are `optimal_inaccurate`. The script does not print the status.
- Claim 2: this batch was stopped before the end. A separate one-off check, not included here, gave a duality gap of at most 8.4·10⁻⁷ and residuals of at most 4.3·10⁻⁶ on the twelve programs, all `optimal_inaccurate`; the distance from η₀(3) is at least 2.6·10⁻³.

## What remains floating-point evidence only

All of Section 6. The rerun shows that the numbers are reproducible, not that they are certified: same programs and same solvers, no exact or interval certificate; agreement to the last digit on a different computer was not tested. "Below η₀" means below η₀ − 10⁻⁶. The case of two non-projective POVMs is still open.
