# Reproducibility Results (`run_reproduce.py`)

- **Generated (UTC):** 2026-12-30 13:40:07
- **Repo HEAD:** `unknown`
- **Python:** `3.12.2`

> Note: These are **machine-checked computational cross-checks** (not formal proofs for all slopes or all `n`).

| Check | Script | Exit | Time (s) | Script SHA-256 (prefix) | Tail Output |
|---|---|---:|---:|---|---|
| sub1: H_0 = 0 (86/86 coprime slopes) | `v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/03_prove_H0_vanishing.py` | `0` | 0.50 | `ed406d320a29a42f` | p_4+q_4: C_k -> C_{k+4} is a bijection of dim 6(/p/+/q/) for k>=4; / 4. ker(d_0: C_0 -> C_2) == 0  (H_0 == 0). |
| sub1: Beatty & Piece1/2 identities (249/249) | `v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/12_verify_all_proof_identities.py` | `0` | 2.55 | `eb0fff62f89702af` | ASSERTED: 249/249 EXACT matches for ALL Target 2 lemmas L2.1 - L2.7! |
| h3b: Gamma0(2) rank & hw checks (530/530) | `v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/09_verify_all_h3b_proof.py` | `0` | 19.44 | `a81ae4f2e02b8b3d` | FUTED i_n(s) (v==) hw == /q/+2n: r(3/4) vs i_1(0/1) has /q/+2n=6, hw=4! / ALL 6 TEST SUITES PASSED (EXIT = 0)! |
| odd-ab: real hits & mult parity audit | `v9_deep_structure/proof_attack_final6/exclude_odd_ab/06_audit_real_hits_and_mult_table.py` | `0` | 2.28 | `602241ce1a019add` |  4, '-2': 6} / [sub3_02] 8 hits / TOTAL: 22 hits, 82 slices, slice_mults={4: 62, 6: 20}, Q_fixed_values={True} |
| 3-weightings: exact Mor orthogonality | `v9_deep_structure/proof_attack_final6/three_weightings_and_2comp/01_three_weightings_mor.py` | `0` | 4.87 | `ea45690f7743f391` | weightings = ['w_H'] / C_T=V, closure class=V: compatible weightings = ['w_H', 'w_D'] / ALL ASSERTIONS PASSED. |
| generic_tangles: cross-run deduplication | `v9_deep_structure/generic_tangles/deduplicate_all.py` | `0` | 0.25 | `b106eba3d43009be` | be merged conservatively (lower bound)." / } / PASS: raw sum = 56, dedup union (all 3) = 15, ckmc∩targeted = 2 |

**Overall status:** ALL CHECKS PASSED (`0` failures)
