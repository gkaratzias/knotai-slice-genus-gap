# Limitations and Known Non-Passing Scripts

This file records the exact boundaries, open blockers, heuristic assumptions, and non-passing scripts in `gkaratzias/knotai-slice-genus-gap`. It applies to both **Paper A** (`paper_a_peculiar_modules/`) and the frozen **Preprint v4.1** (`paper_mutation_divisibility/`, DOI `10.5281/zenodo.25770101`).

## 1. No Independent Human Expert Verification Yet
- Finite Python scripts (`86/86`, `249/249`, `530/530`, `144/144`) are **computational cross-checks**, not formal proofs for all slopes `(p, q)` or all `n`.
- The written mathematical proofs in both Paper A and Preprint v4.1 have **not** yet been independently checked by a human expert in Heegaard Floer homology.

## 2. Open Blocker for Conditional Results (Paper B Only)
- **Superseded check:** `v9_deep_structure/proof_attack_final6/missing_lemma_a/02_check_Dtau_midpoint_and_tangles.py` still exits `1` (`CHECK C: FAIL: r(tau(b1)) != tau(d1) for w_H!`). The failure was **diagnosed** in `v9_deep_structure/proof_attack_final7/lemma_a1/`:
  - the old script fed the already-quotiented Figure 6.1 modules `F_31(b_n)` / `F_13(d_n)` into `F_43` (wrong ideal, lost arrows), and compared `r_X(0/1)` under the inadmissible `w_H` (`v_{0/1}=H=v_{w_H}`);
  - the corrected scripts `01_full_reduction_midpoint.py`, `02_n2_and_set_symmetry.py`, `03_hf_pairing_obstruction.py` all exit `0`: correct `A_4` lifts reproduce Fig. 6.1; `F_43 → D(τ)` with full cancellation gives `d²=0` and `8` generators for both `τ(b_1)` and `τ(d_1)`; for `n=1,2,3` the reference **block** `{τ(r_1), τ(b_n), τ(d_n)}` is symmetric about `0` under all weightings (`τ(d_n) = -τ(b_n)`; the `w_D` individual offsets `∓1/2` cancel in the pair).
  - **Inverse `F_34` for the `τ` generator — done** (`04`–`06`): `H_*(Mor_{A_34})` invariants identify `τ(b_n) = i_n(-1/1; {2,4})` (pair 0) and `τ(d_n) = i_n(-1/1; {1,3})` (pair 1) for `n=1,2` (all weights; `w_D` separates the pairs); the full `A_4` modules are `build_in_pq(-1,1,n,0/1)`. The HF-level check (`06`) confirms the conjugate pair is symmetric and the `w_D` individual `±m` shifts cancel.
  - **Words `τ^m` and functoriality — done** (`07`–`09`): `τ^m(b_n)=i_n(-m/1; pair 0)`, `τ^m(d_n)=i_n(-m/1; pair 1)` for `m=1,2,3`; the `A_34` Mor invariant identifies `m=1,3` uniquely and the geometric pair map `σ^m` resolves `m=2`. The HF-level pair symmetry holds for all probes and is probe-independent in the pair centre (`w_V,w_D`: 0; `w_H`: 1 for `m=1`, 0 for `m=2,3`). The general `(M,σ)` action on slopes/pairs and `r∘ρ = ρ∘r` on the reference set were verified for 300 random words (`09`), with the structural argument written in `REPORT.md` §7.
  - **Arbitrary-`n` cocycle (H3b-2 Part (2)) — refinement (`proof_attack_final8/cocycle_h3b2/`):** the single-curve identity `HF(r(p/q), i_n(s;P)) = n(u+u^{-1}) HF(r(p/q), r(s))` (same for `Q`) is verified **232/232** for `n=1..4` (7 slopes × 9 probes, `w_H`), so both `P` and `Q` contribute *both* shifts and the pair identity `2n(u+u^{-1})u_r` follows immediately; the earlier sketch (`P→+1`, `Q→−1`) is superseded. `02_long_legs_and_period.py` (`EXIT=0`) verifies the long-leg `aw` periodicity **42/42** (supporting (B)) and the `s=1/0` `aw` table (long legs `{-1,+1}`, `r(1/0)` `0`). (B) (the `n`-fold traversal lemma) is formalised in `REPORT.md` §5.1 modulo the standard `Mor = HF =` graded-intersections identification; (A) is reduced to `s=1/0` and to a local grading lemma (L) in §5.2, still open for general `p/q`. Note: the naive "sum of puncture weights" argument does **not** give (L) (for `w_H` the pairs at slope `1/0` have weight sum `0`); the `±1` comes from the algebra labels/`aw` cocycle along the segment sequence.
  - **Still open (Paper B):** (i) explicit bimodules `D(τ_k)` for the other three half-twists — `10_explicit_generators.py` is **exploratory**: `k=0,2` and `τ_2∘τ_0` match the predictions, but the naive cyclic relabeling gives a mismatch for `k=1,3` (one of `b_1,d_1` per `k`); the red-idempotent/new-parametrization naming or the slope lift under the cyclic symmetry needs fixing, and the identification of the `09` `k=1,3` generators with the geometric half-twists is therefore unverified (the general `r∘ρ=ρ∘r` functoriality argument is independent of this); (ii) finalize the Paper B draft (`paper_b/paper_b.tex`; a draft exists, needs review and an Overleaf/LaTeX compile — no local TeX toolchain) including the full formal write-up of the matching naturality `(F)` and the remaining open problems (arbitrary-`n` cocycle, odd-`(a,b)` exclusion, full 2-component `HFL`); (iii) independent human verification. The draft labels Lemma A.1 / Prop. 3.5 as **PROVEN from (F), VERIFIED**, not unconditional.
  - Note: `_inv_proto.py` in the same folder was the initial exploratory probe (shape match to `i_1(1/1; pair)` at 8 gens / 4 vs 8 arrows); the correct identification is `-1/1`, established by the `A_34` Mor invariants in `04`–`05`.
  - Because `Proposition 3.5` (and indirectly `Theorem 3.6` via `H3`) depends on **Lemma A.1**, neither is included in **Paper A**; the published Paper A (`10.5281/zenodo.25798068`) and frozen preprint v4.1 (`10.5281/zenodo.25770101`) are unaffected.

## 3. Non-Passing / Exploratory Scripts (`v9_deep_structure/proof_attack_final4`–`final6`)
Out of **36** non-sweep scripts audited locally: **29 passed**, **7 exited non-zero** (plus **1** long sweep):

| Script | Exit error | Status |
|---|---|---|
| `proof_attack_final6/missing_lemma_a/02_check_Dtau_midpoint_and_tangles.py` | `AssertionError: FAIL: r(tau(b1)) != tau(d1) for w_H!` | **Superseded** by `proof_attack_final7/lemma_a1/01`–`03` (all exit `0`); wrong `F_31`/`F_13` input + inadmissible `w_H` (see §2) |
| `proof_attack_final4/sub1_single_d2_vanishing/07_find_p2_bijection.py` | `IndexError: list index out of range` | Exploratory; superseded by `12_verify_all_proof_identities.py` (PASS) |
| `proof_attack_final6/exclude_odd_ab/02_exact_in_im_and_M_odd_invariants.py` | `AssertionError: Delta(1)=17` | Sign bug; superseded by `03_check_delta1_and_real_M_odd.py` (PASS) |
| `proof_attack_final6/h3b_halfwidth_proof/04_discover_hw_r_formula.py` | `AssertionError` | Exploratory; superseded by `09_verify_all_h3b_proof.py` (PASS) |
| `proof_attack_final6/h3b_halfwidth_proof/05_verify_hw_r_exact.py` | `AssertionError: FAIL r(11/4): actual=2, pred=4` | Refuted naive formula; superseded by `09_verify_all_h3b_proof.py` (PASS) |
| `proof_attack_final6/h3b_halfwidth_proof/07_verify_true_h3b.py` | `AssertionError: FAIL b1 for -9/5: hw_b1=5, hw_r=5` | Early draft; superseded by `09_verify_all_h3b_proof.py` (PASS) |
| `proof_attack_final6/h3b_halfwidth_proof/08_inspect_minus9_5_and_run_all.py` | `ValueError: not enough values to unpack` | Debug helper; superseded by `09_verify_all_h3b_proof.py` (PASS) |
| `proof_attack_final4/sub3_deep_odd_ab_hunt/03_targeted_vxd_hxv_31_40c.py` | `assert total_hits >= 1` (long sweep) | `8` completed `30c` `VxD` checks all returned `D = 0` |

## 4. `generic_tangles` Limits
- **Two undecided isometry checks in `cap-trivial`:** rows `[2]` and `[3]` (`B3P[1,-2,-2,-2,-1,-2] | B3[2,2,2,1,-2,-2,1]`, `16c`, `vol ≈ 10.8879`, degenerate tetrahedra in SnapPy). Both still have `D(t) ≠ 0`, so the two knots are mathematically distinct because `HFK-hat` is a knot invariant.
- **Heuristic rationality filter in `cap-trivial`:** non-rationality of random `cap-trivial` tangles is checked heuristically over 14 test slopes, not certified algebraically.
- **Cross-run deduplication:** see `v9_deep_structure/generic_tangles/dedup_summary.json` (generated by `deduplicate_all.py`) for exact deduplicated counts across `ckmc`, `captrivial`, and `targeted`.

## 5. Missing Local Tooling
- No local SageMath, `kht++`, `PQM.m` (Mathematica), or multi-component `HFL-hat` solver is installed in `.venv` (`knot_floer_homology==1.2.3` rejects multi-component links).
- Therefore, all 2-component link closures (`52/52`) verify Euler characteristics (`Δ_L(t)` and Fox-calculus `Δ_L(t_1, t_2)` Torres symmetry) **only**, not full `HFL-hat`.
