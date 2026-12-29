# generic_tangles

Tests suggested by C. Zibrowius: more "generic" tangles. Numerical evidence only.
Needs ../lemma_d_hunt/ and ../case3b_round2/.

## Scripts
- common.py: kht++ tangle word -> PD code, plus the D(t) checks. validate.py: converter check against the kht++
  documentation example (rational tangle of slope 2, up to global mirroring, so T_CKMC may be mirrored here).
- run_generic.py ckmc|captrivial 1200
- ckmc_slopes.py -> ckmc_slopes.json: curve slopes of T_CKMC (0/1, 1/2, 1/0 in rotation 0).
- run_targeted.py 0|1 1500; summ.py. T1 built by rotating/twisting tangles to target those slopes.
- check_distinct.py -> distinct_check.json.
Searches are time-limited, so reruns will not give the same counts.

## Results
| run | mutant pairs | D != 0 | distinct knot pairs among hits |
|---|---:|---:|---:|
| ckmc | 786 | 8 | 3 |
| captrivial | 35,067 | 14 | 7 |
| targeted (515 tangle pairs) | 1,545 | 34 | 14 |

"Distinct" is counted by total Alexander ranks and hyperbolic volume of the two knots (a lower bound).
The three runs are not deduplicated against each other.

All 56 cases: multiplicity of (t+1) in D is exactly 4, no delta slice below 4, Q = D/((t-1)^2 (t+1)^4) of one sign
(total and per slice), delta-graded totals invariant. All 56 D(t) reproduced on rebuild.

## Are the two knots different?
D != 0 already implies it: total Alexander-graded ranks are a knot invariant, unchanged by mirroring.
As a sanity check, SnapPy reports 54 cases not isometric. 2 cap-trivial cases are undecided (degenerate
triangulations; volumes agree only to about 5e-6).

Cap-trivial here means: 1 or 2 unknot fillings among 14 test slopes. Non-rationality and non-algebraicity
are not proved.
