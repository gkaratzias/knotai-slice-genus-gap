# generic_tangles

Tests suggested by C. Zibrowius: more "generic" tangles. Numerical evidence only.
Needs ../lemma_d_hunt/ and ../case3b_round2/.

- common.py: kht++ tangle word -> PD code, plus the D(t) checks. validate.py: the kht++ documentation example
  comes out as a rational tangle of slope 2, up to global mirroring (so T_CKMC may be mirrored here).
- run_generic.py ckmc 1200: N(T1+T2) vs N(mu T1+T2), T2 = T_CKMC (4 boundary rotations),
  T1 rational / pretzel / small random. 786 mutant pairs, 8 with D != 0 (only 3 tangle pairs, 44-49 crossings).
- run_generic.py captrivial 1200: T2 = random braid-type tangles with 1 or 2 unknot fillings among 14 test slopes
  (so quotients of strongly invertible knots; rationality excluded only heuristically).
  35,067 mutant pairs, 14 with D != 0 (7 tangle pairs, 16-22 crossings).
- All 22 nonzero cases: (t+1)-multiplicity exactly 4 (total), no delta slice below 4,
  Q = D/((t-1)^2 (t+1)^4) of one sign (total and per slice), delta-graded totals invariant.
- Not checked: whether the nonzero pairs are distinct knots up to isotopy. Runs are time-limited and
  117 cap-trivial attempts raised ValueError and were skipped.
