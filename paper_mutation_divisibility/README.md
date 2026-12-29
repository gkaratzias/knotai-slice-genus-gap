# `paper_mutation_divisibility`

LaTeX preprint and compiled PDF for the Conway mutation `(t+1)^4`-divisibility investigation (**v4.1**, Dec 29, 2026; data commit `cf21763`; supersedes v4.0 `10.5281/zenodo.25730365`).

**Zenodo (Version 4.1):** https://doi.org/10.5281/zenodo.25770101 (supersedes v4.0: https://doi.org/10.5281/zenodo.25730365)

## Files

- `KnotAI_Mutant_HFK_Preprint_v4.pdf` — Compiled 3-page PDF preprint (built via `build_pdf_v4.py` using ReportLab).
- `build_pdf_v4.py` — Pure-Python PDF builder for `KnotAI_Mutant_HFK_Preprint_v4.pdf`.
- `paper.tex` — arXiv-ready `amsart` LaTeX manuscript clearly separating `PROVEN`, `VERIFIED`, `REFUTED`, and `OPEN` statements.

## Known Non-Passing / Exploratory Scripts in `proof_attack_final4`–`final6`

Local audit of 36 non-sweep scripts under `v9_deep_structure/proof_attack_final4`–`final6`: **29 passed**, **7 exited non-zero**:
- `proof_attack_final6/missing_lemma_a/02_check_Dtau_midpoint_and_tangles.py` — `AssertionError: FAIL: r(tau(b1)) != tau(d1) for w_H!` (open diagnostic related to Lemma A.1).
- `proof_attack_final4/sub1_single_d2_vanishing/07_find_p2_bijection.py` — `IndexError` (exploratory probe; superseded by `12_verify_all_proof_identities.py`, which passes).
- `proof_attack_final6/exclude_odd_ab/02_exact_in_im_and_M_odd_invariants.py` — `AssertionError: Delta(1)=17` (sign bug; superseded by `03_check_delta1_and_real_M_odd.py`, which passes).
- `proof_attack_final6/h3b_halfwidth_proof/04_discover_hw_r_formula.py` — `AssertionError` (exploratory probe; superseded by `09_verify_all_h3b_proof.py`, which passes).
- `proof_attack_final6/h3b_halfwidth_proof/05_verify_hw_r_exact.py` — `AssertionError: FAIL r(11/4): actual=2, pred=4` (refuted naive formula; superseded by `09_verify_all_h3b_proof.py`).
- `proof_attack_final6/h3b_halfwidth_proof/07_verify_true_h3b.py` — `AssertionError: FAIL b1 for -9/5` (early draft; superseded by `09_verify_all_h3b_proof.py`).
- `proof_attack_final6/h3b_halfwidth_proof/08_inspect_minus9_5_and_run_all.py` — `ValueError: not enough values to unpack` (debug helper; superseded by `09_verify_all_h3b_proof.py`).

Additionally, `proof_attack_final4/sub3_deep_odd_ab_hunt/03_targeted_vxd_hxv_31_40c.py` (long sweep) exits `1` only on `assert total_hits >= 1` (`8` completed `30c` `VxD` checks all returned `D = 0`).

## Source Verification Folders in This Repo

- `v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/` — Single-`d₂` vanishing & Beatty/Euler proofs
- `v9_deep_structure/proof_attack_final4/sub2_arxiv_1909_04267_audit/` — Primary-source audit of `arXiv:1909.04267v2`
- `v9_deep_structure/proof_attack_final4/sub3_deep_odd_ab_hunt/` — Deep `30c` `HxD`/`VxD` non-algebraic sweep
- `v9_deep_structure/proof_attack_final4/sub4_arxiv_1712_05050_audit/` — Primary-source audit of `arXiv:1712.05050v3`
- `v9_deep_structure/proof_attack_final5/c0_lit_audit/` — Literature audit (Zibrowius, KWZ, PV, OS, HRW)
- `v9_deep_structure/proof_attack_final5/c0_direct_proof/` — Slope-independence reduction for `c₀(p/q)`
- `v9_deep_structure/proof_attack_final6/missing_lemma_a/` — MCG pullback via Theorems 0.2 & 0.9/6.1
- `v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/` — `Γ₀(2)`-equivariant rank & half-width laws
- `v9_deep_structure/proof_attack_final6/exclude_odd_ab/` — `n`-by-`n` parity theorem & odd-`(a,b)` audit
- `v9_deep_structure/proof_attack_final6/three_weightings_and_2comp/` — Orthogonal 3-weightings & 52 real 2-comp link closures
