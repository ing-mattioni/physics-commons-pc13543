# Numerical evidence (not part of the proof)

Floating-point semidefinite programs. They need `numpy`, `scipy`, `cvxpy` and `clarabel`. Comments and log labels are in Italian: *prove* = trials, *forma* = numbers of outcomes, *margine* = margin, *negativi* = negative cases, *crociata* / *diretta* = the two ways of splitting the noise into halves.

| File | What it does | Log |
|---|---|---|
| `jm_core.py` | $\eta^{\rm jm}(A,B)$ as a semidefinite program (primal with cvxpy, reduced dual with Clarabel) | |
| `step1_validazione.py` | five cases with known values, 20 random pairs of bases | `logs/step1_validazione.log` |
| `step2_e1_e2_e5.py` | basis against flat POVMs with $n$ outcomes; 3,600 random pairs of rank-one POVMs, $d=3,4$ | `logs/step2_e1_e2_e5.log` |
| `step3_e3_e4.py`, `step4_finale.py` | local minimisation of $\eta^{\rm jm}$, $d=3$; best pairs saved | `logs/step3_e3_e4.log`, `logs/step4_finale.log`, `logs/best_d3_*.json` |
| `test_rumore_DFK.py` | is the noise pair $(M,N)$ of Section 5 of the note compatible? 210 random pairs, $d=3,4$ | `logs/step5_rumore_DFK.log` |
| `test_coppie_incrociate.py` | the two halves of the noise taken separately | `logs/step6_coppie_incrociate.log` |

Findings: no pair below $\eta_0(d)$; minimisers are unbiased pairs; $(M,N)$ compatible in every case (margin $\ge0$, zero only at unbiased pairs); the half-noise pairs are not always compatible when a POVM is not a basis.

The scripts write their logs into `logs/`.
