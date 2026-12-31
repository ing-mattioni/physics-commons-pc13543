# Numerical evidence (not part of the proof)

Floating-point semidefinite programs. They need `numpy`, `scipy`, `cvxpy` and `clarabel`. Comments and log labels are in Italian: *prove* = trials, *forma* = numbers of outcomes, *margine* = margin, *negativi* = negative cases, *crociata* / *diretta* = the two ways of splitting the noise into halves, *lato* = side, *coppia* = pair, *scarto* = excess over $\eta_0(d)$, *un lato* / *un_lato* = one-sided, *seme* = seed, *istanze* = instances, *discesa* = descent, *soglia* = threshold, *violazione* = violation, *autov.* = eigenvalue, *residuo* = residual, *saturazione* = the pairs that attain the bound.

| File | What it does | Log |
|---|---|---|
| `jm_core.py` | $\eta^{\rm jm}(A,B)$ as a semidefinite program (primal with cvxpy, reduced dual with Clarabel) | |
| `step1_validazione.py` | five cases with known values, 20 random pairs of bases | `logs/step1_validazione.log` |
| `step2_e1_e2_e5.py` | basis against flat POVMs with $n$ outcomes; 3,600 random pairs of rank-one POVMs, $d=3,4$ | `logs/step2_e1_e2_e5.log` |
| `step3_e3_e4.py`, `step4_finale.py` | local minimisation of $\eta^{\rm jm}$, $d=3$; best pairs saved | `logs/step3_e3_e4.log`, `logs/step4_finale.log`, `logs/best_d3_*.json` |
| `test_rumore_DFK.py` | is the symmetric noise pair $(M,N)$ of Section 6 of the note compatible? 210 random pairs, $d=3,4$ | `logs/step5_rumore_DFK.log` |
| `test_coppie_incrociate.py` | the two halves of the noise taken separately | `logs/step6_coppie_incrociate.log` |
| `mezzo_schema.py`, `mezzo_schema_nonproiettive.py` | the one-sided condition of Section 6 as a semidefinite program, in both orders; the second program takes pairs in which neither POVM is a basis | `logs/step7_mezzo_schema_d3.log`, `logs/step7_mezzo_schema_d4.log`, `logs/step9_non_proiettive_d3.log`, `logs/step9_non_proiettive_d4.log` |
| `mezzo_mappe_positive.py` | the same condition with linear maps that depend on one POVM only (completely positive plus completely copositive) | `logs/step8_mappe_lineari_d3.log` |
| `vicino_imparziale.py` | the one-sided condition and $\eta^{\rm jm}$ for two four-outcome POVMs close to an unbiased pair, $d=3$ | `logs/step10_vicino_imparziale.log` |
| `controllo_teorema3.py` | floating-point check of the two explicit parents of Proposition 3 (the exact check is V10 of `code/verify.py`) | `logs/step11_controllo_teorema3.log` |
| `canale_identita.py` | parents linear in $B$: the best visibility with completely positive maps fixed by $A$ alone (modes `test`, `run`, `min`, `simula`) | `logs/exp1_test.log`, `logs/exp1_run.log`, `logs/exp1_min.log`, `logs/exp1_min_d4.log`, `logs/exp1_simula.log` |
| `rumore_piatto.py` | the best visibility with flat noise only (Lemma 4), and the quantity $\kappa(A)$ | `logs/rumore_piatto.log` |
| `controllo_prop4.py` | floating-point check of the parents of Proposition 4 on 360 instances; semidefinite values for pairs with few outcomes and for the pairs that attain the bound | `logs/exp3.log` |
| `controllo_prop5.py` | the construction of Section 8 with the residual pair solved numerically | `logs/controllo_prop5.log` |
| `controllo_prop6.py` | Proposition 6 (b) for a SIC-POVM and for complete sets of mutually unbiased bases against random POVMs; how often condition (a) holds for random pairs | `logs/controllo_prop6.log` |
| `copertura_prop6.py` | how often condition (a) of Proposition 6 and the flatness of the symmetric noise hold for random pairs, up to 100 outcomes (no solver needed) | `logs/copertura_prop6.log` |
| `controllo_forma_duale.py` | the dual program and the equivalent form of Section 6 on random pairs and on mutually unbiased bases | `logs/controllo_forma_duale.log` |
| `rerun_section6.py` | reruns the evidence of Section 6 with one command (`--quick` for a few minutes) and prints PASS/FAIL per claim; see `RERUN.md` | `logs_rerun/` |
| `cerca_genitore.py` | helper functions (random POVMs, Lüders map) used by the three programs above; its own search is described in `log.md` | |

Findings: no pair below $\eta_0(d)$; minimisers are unbiased pairs; $(M,N)$ compatible in every case (margin $\ge0$, zero only at unbiased pairs); the half-noise pairs are not always compatible when a POVM is not a basis; the one-sided condition holds in every pair tested, in both orders; parents linear in $B$ stay below $\eta_0(d)$ for POVMs with few outcomes above $d$ and reach it for a SIC-POVM and for most random nine-outcome POVMs in $d=3$; with flat noise only the visibility exceeds $\eta_0(d)$ in every random pair tested in which at least one POVM is not a basis.

The scripts write their logs into `logs/`.
