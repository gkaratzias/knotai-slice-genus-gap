# Scripts that exit with an error (7 of the 45 run; repo at 234d8dc, all 7 rerun)

Paths relative to v9_deep_structure/.

| script | error |
|---|---|
| proof_attack_final4/sub1_single_d2_vanishing/07_find_p2_bijection.py | IndexError: list index out of range |
| proof_attack_final6/exclude_odd_ab/02_exact_in_im_and_M_odd_invariants.py | AssertionError: Delta(1)=17 |
| proof_attack_final6/h3b_halfwidth_proof/04_discover_hw_r_formula.py | AssertionError (no message) |
| proof_attack_final6/h3b_halfwidth_proof/05_verify_hw_r_exact.py | AssertionError: r(11/4): actual=2, pred=4 |
| proof_attack_final6/h3b_halfwidth_proof/07_verify_true_h3b.py | AssertionError: b1 for -9/5: hw_b1=5, hw_r=5 |
| proof_attack_final6/h3b_halfwidth_proof/08_inspect_minus9_5_and_run_all.py | ValueError: not enough values to unpack (expected 4, got 3) |
| proof_attack_final6/missing_lemma_a/02_check_Dtau_midpoint_and_tangles.py | AssertionError: r(tau(b1)) != tau(d1) for w_H |

Notes
- exclude_odd_ab/REPORT.md says the Delta(1) assert in 02 used a wrong convention, corrected in 03 (which passes).
- missing_lemma_a/REPORT.md section 4 attributes the last failure to incomplete cancellation in the script
  (10 generators for tau(b1), 8 for tau(d1)). That explanation has not been independently verified,
  and it concerns the open Lemma A.1.
