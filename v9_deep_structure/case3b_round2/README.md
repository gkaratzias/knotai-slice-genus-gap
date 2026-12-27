# case3b_round2

Numerical evidence only. No proof. Needs ../lemma_d_hunt/.

1. mirror_normalized_slices.py: on the 541 pairs, per-delta mults are {4: 826, 6: 256} after mirror-normalizing 43 pairs.
   The {0: 34, 2: 48} in proof_blueprint.md come from not normalizing mirrors.
2. falsify_sum.py -> mixed_sign_Q_composite.json: fixed sign of Q fails for mutation-equivalent COMPOSITE knots
   (two mutations): Q = [2,4,2,-4,-4,-4,2,4,2]. Checked by direct HFK of the connected sums.
3. falsify_single.py, verify_mixed_slice.py -> mixed_slice_single_mutation.json: one mutation, 29-crossing diagrams.
   CORRECTION: the delta=2 slice is NOT a sign counterexample. [-1,1,-4,1,-1] is D/((t-1)^2 (t+1)^6);
   the quotient by (t+1)^4 is [-1,-1,-3,-6,-3,-1,-1], of one sign. Fixed sign per slice and in total
   remains open for a single mutation. (The json file name is historical.)
4. pure3b_general.py -> pure3b_general.json: V x D pairs whose only parallel slopes are H-class:
   1114 tangle pairs, 3342 mutant pairs, D = 0 (bigraded) in all. About 1/3 of a sample are distinct knots.
   Conjecture (unproven): parallel H-class curves do not contribute to the difference.

## On Theorem 0.9 (arXiv:1909.04267)
It relates i_n(0/1;2,3) and i_n(0/1;4,1) to each other; it does not make either one symmetric, so by itself it does
not give the vanishing in (4). (An earlier README suggested otherwise.) Since N(T1+T2) is unchanged when a
homeomorphism of the Conway sphere is applied to T1 and its inverse to T2, any single slope can be moved to 0/1
and the theorem applied to the new tangles (its "different components" case for slopes outside the matching
class, the "same component" case otherwise). Open: the theorem's Alexander lift is fixed per slope, and no
statement here aligns the lifts of different slopes with each other. Not checked against the paper's proof.
