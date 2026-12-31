# Paper B — Reviewer / Independent-Verification Checklist

**Manuscript:** `paper_b/paper_b.tex` (compiled `paper_b/paper_b.pdf`, 9 pp).
**Frozen references:** Paper A `10.5281/zenodo.25798068`; v4.1 preprint `10.5281/zenodo.25770101`.
**State reviewed:** Paper B integration commit `84b2bea` (`paper_b/`), plus the current revision (§3.3 wording fixes and the `w_V`/`w_D` weighting check); evidence in the same repository under `v9_deep_structure/proof_attack_final7/lemma_a1/` and `v9_deep_structure/proof_attack_final8/cocycle_h3b2/`.
This checklist is for the independent human check requested before any Paper B upload.

## 0. Reviewer quick start

- Paper: `paper_b/paper_b.pdf` (9 pp), `paper_b/paper_b.tex`, Overleaf package
  `paper_b/paper_b_overleaf.zip` (contains only `paper_b.tex` + `README.md`;
  no e-print files).
- Environment: Python 3.10+; the evidence scripts use only the standard library
  plus modules in `v9_deep_structure/counterexamples_and_audit/` (no pip
  installs).  On Windows use `.venv\Scripts\python.exe`, elsewhere `python`.
- Fast reproduction (~30 s total; each script ends with `EXIT = 0`):
  ```
  python v9_deep_structure/proof_attack_final8/cocycle_h3b2/01_single_curve_identity.py   # 232/232, ~23 s
  python v9_deep_structure/proof_attack_final8/cocycle_h3b2/08_half_split_large.py       # 1052/1052, ~7 s
  python v9_deep_structure/proof_attack_final8/cocycle_h3b2/09_pq12_matching.py          # pq=1/2 example
  python v9_deep_structure/proof_attack_final8/cocycle_h3b2/10_weightings_check.py       # 273/273, w_H,w_V,w_D, ~14 s
  python v9_deep_structure/proof_attack_final7/lemma_a1/01_full_reduction_midpoint.py     # A_4 lifts, F_43 -> D(tau)
  python v9_deep_structure/proof_attack_final7/lemma_a1/09_general_word_functoriality.py # 300 random words
  ```
  Supporting checks: `02`–`07` in `cocycle_h3b2` and `02`–`08` in `lemma_a1`;
  `10_explicit_generators.py` is exploratory and is not used in any claim.
- Compile: `paper_b.tex` is self-contained; `pdflatex paper_b.tex` twice (or
  Tectonic 0.17.0, as used for `paper_b.pdf`).  Expected: 9 pp, 0 unresolved
  references, no overfull boxes.
- Reference sources: `arXiv:1712.05050v3` (`[PQMod]`, cited as `[7]`) and
  `arXiv:1909.04267v2` (`[Zib23]`, cited as `[9]`) are not in the repo; the
  paper cites them by theorem/definition labels.  The e-print file:line
  references used during preparation are recorded in the evidence `REPORT.md`
  files; they are not needed to read the paper.

## 1. What is new relative to v4.1

| New item | Where | Status label in draft | Evidence / caveat |
|---|---|---|---|
| Cocycle: single-curve refinement, reductions (A),(B), half-space graded dimensions, weighting checks | §3.3, eqs. (1)–(4) | **VERIFIED** `232/232` ($w_H$), `273/273` ($w_H,w_V,w_D$), `42/42`, `1052/1052` | `01`–`10` in `proof_attack_final8/cocycle_h3b2/`; uniform resolution matching (L) open |
| Resolution-level examples `pq=1/1`, `pq=1/2` | §3.3, final paragraph | verified | `pq=1/1` termwise; `pq=1/2` graded-dimension/class matching only (middle blocks mix the halves); general `p/q` open |
| Corrected Lemma A.1 (block form), naturality input (F) | §3.6, Lemma 3.5, proof | **PROVEN from (F), VERIFIED** | matching argument + `01`–`09`; (F) verified for 300 random words |
| Replacement per-slope symmetry Proposition | §3.6, Prop. 3.7 | **PROVEN from (F)** | reduces to Lemma 3.5; case analysis unchanged from v4.1 |
| Remark on old individual-midpoint formulation | §3.6, Remark 3.6; §4 item (5) | refuted | `τ` + `w_D`: `(-1/2,+1/2)`; old `02` script diagnosis |
| Table 1 (`τ^m` on reference curves) + `w_D` midpoints | §3.6, Table 1 + paragraph | verified | `04`–`08`; `n=1,2`, `m=1,2,3` |
| 300-word `(M,σ)` functoriality | §3.6, computational verification | verified | `09`; **not** used as a proof of (F) |
| Exploratory `D(τ_k)`, `k=1,3` | §6 Open Problem item 1 | exploratory only | `10`; `k=0,2` and `τ₂∘τ₀` match; `k=1,3` mismatch |

## 2. Claims to check (in order of importance)

1. **Lemma 3.5 / (F):** Does a homeomorphism of `S²∖4` really send "the other pair"
   to "the other pair" for *arbitrary* words (not only the reference matching at
   `0/1`)? Is the pullback `L_ρ` well defined and independent of choices? Does the
   Case-2 `(t_b+t_b⁻¹)=(t_d+t_d⁻¹)` cancellation hold in the stated domain?
   - Our argument: `ρ` maps the matching at `0/1` to the matching at `M_ρ(0/1)`;
     `r` swaps the two members of each matching fiber and `X ↦ X⁻¹`. The subtle
     point is the statement `r∘ρ = ρ∘r` on the *reference set* for general words;
     it is checked at the pair level for 300 words in `09`, not proved line by
     line in the text.
2. **Proposition 3.7:** the implication Lemma 3.5 ⇒ per-slope symmetric lift, and
   the Case-2 factor cancellation; compare with v4.1's Case-2 proof (unchanged).
3. **Theorem 3.8 (`c0`):** statement still conditional on `(H1)–(H3)`. Check that
   the replacement Proposition 3.7 is exactly the per-slope symmetry input used by
   `(H3)`, and that the rank/half-width asymptotics are still listed as open.
4. **Theorem 3.2 (`H3b`) and the §3.3 cocycle:** the exact `Γ₀(2)`-equivariant
   half-width law and the `v_s ≠ v_w` `i_n` identity. The pair identity is
   verified `110/110` for `n∈{1,2,3,4}`; the refined single-curve identity (2)
   is verified `232/232` in `w_H` and `273/273` across `w_H,w_V,w_D` for
   admissible slopes/probes (`10_weightings_check.py`, `n∈{1,2,3}`); the
   long-leg periodicity is `42/42`, and the half-space graded dimensions (3)
   `1052/1052` over `62` probes × both pairs. The resolution matching is
   verified termwise at `pq=1/1`; at `pq=1/2` only the graded dimensions and
   class matching are verified (the middle blocks mix the halves). Only these
   identities and the two worked examples are claimed; no stronger
   decomposition is asserted.
5. **Rank/`±1` shift mechanism in H3b-2 (Lemma (L)):** both `i_n(s;P)` and
   `i_n(s;Q)` contribute both shifts (the earlier `P→+1, Q→−1` sketch is
   superseded). At `s=1/0`, the two long legs `x=±ε` project to the same
   rational circle (a two-fold cover), with the two sheets carrying `Aw=∓1`;
   the half-space dimensions verify `dim H_A(aw)=u_r(aw+1)` and
   `dim H_B(aw)=u_r(aw−1)` (`1052/1052`). The open point is the uniform
   resolution matching `A(x_+)−A(x_-)=2` for arbitrary `p/q`; checked at the
   resolution level for `pq=1/1, 1/2`.
6. **Theorem 3.4 (`three weightings`):** orthogonal basis and unique shift.
7. **Refuted list (§4):** verify the old `missing_lemma_a/02` diagnosis and that
   the corrected scripts really do what is claimed.
8. **Bookkeeping:** all `\ref`s resolve; all scripts named exist and exit `0`;
   `10` is not used in any proof.

### Questions particularly welcome

- **Q1 (Lemma 3.5 / (F)).** Is the matching argument for `r∘ρ = ρ∘r` on the
  reference set complete for arbitrary half-twist words, or does it need the
  explicit `(M_ρ,σ_ρ)` action of `09`?  Is the pullback lift `L_ρ` independent of
  the choices made?
- **Q2 (Cocycle §3.3, Lemma (L)).** Is the two-fold-cover picture (two long legs
  `x=±ε` projecting to the same rational circle, sheets `Aw=∓1`, no bigons) a
  sufficient framework to finish the proof, or is an additional admissibility
  condition on `w` or on the slope needed?  Can the resolution matching
  `A(x_+)−A(x_-)=2` be proved uniformly from
  `[Zib20, Definition 5.1 and §4.5]`?
- **Q3 (Scope of §3.3).** Are the hypotheses `v_{p/q}≠v_w`, `v_s≠v_w` the
  correct scope for the single-curve identity (2)?  The identities (1),(2) are
  now checked directly in all three balanced weightings (`w_H,w_V,w_D`;
  `10_weightings_check.py`, `273/273`, admissible slopes/probes only,
  `n∈{1,2,3}`); is the `SL_2(ZZ)`-conjugation argument still needed, and are
  the half-space identities (3) (verified for `w_H` only) expected in the
  other weightings with an analogous `A/B` splitting?
- **Q4 (Theorem 3.2(2)).** Given (2), does the pair identity (1) follow
  formally by additivity of `HF`, and is the half-width consequence
  `hw_r+1` (independent of `n`) then immediate?
- **Q5 (Lemma A.1 / (F)).** Are the Case-2 factors `(t_b+t_b^{-1})=(t_d+t_d^{-1})`
  and their cancellation in `ZZ[δ^{±1/2},t^{±1}]` valid in the stated domain?
- **Q6 (Reproducibility).** Do the scripts in the quick start reproduce the
  stated counts on an independent machine, and does `paper_b.tex` compile
  cleanly under pdfLaTeX/Overleaf?

## 3. Evidence map

- `v9_deep_structure/proof_attack_final7/lemma_a1/` — `01`–`09` verified, `10`
  exploratory; details in `REPORT.md`.
- `v9_deep_structure/proof_attack_final8/cocycle_h3b2/` — `01`–`09` verified
  (`EXIT=0`); details in `REPORT.md` (§5.5–§5.7, §6).
- `v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/` — `09_verify_all_h3b_proof.py`
  (Tests 1–6), `06_hw_r_full_table.py`; details in `REPORT.md`.
- `v9_deep_structure/proof_attack_final5/c0_direct_proof/` — conditional `(H1)–(H3)` proof.
- `v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/`, `sub4_arxiv_1712_05050_audit/` — single-`d₂`
  vanishing and `[PQMod]` relative-grading audit.
- `v9_deep_structure/counterexamples_and_audit/` — `verify_all_8m_cocycles.py`,
  `verify_universal_factorization.py`, `verify_exact_dichotomy.py`, etc.

## 4. Open items (not claimed proven)

1. Arbitrary-`n` cocycle / `±1` shift (H3b-2 Part (2)): graded dimensions
   verified `1052/1052`; remaining is the uniform resolution matching (L)
   `A(x_+)−A(x_-)=2` for general `p/q`, checked at the resolution level for
   `pq=1/1, 1/2`.
2. Odd-`(a,b)` exclusion in real `HFT(T)`.
3. Full 2-component `HFL`.
4. Explicit `D(τ_k)` for `k=1,3` (optional).
5. Closed-form `hw_r(p/q)` without the Beatty walk.
6. Independent human verification of Paper A + Paper B.
7. 4D extension (`CFK⁻`, `τ`, `g₄`).

## 5. Compile check

- `paper_b.tex` is self-contained: `amsmath, amssymb, amsthm, booktabs, hyperref,
  geometry, array`; no external files; `\end{document}` present.
- Local compile: Tectonic 0.17.0 → 9 pp; 0 `??`, 0 out-of-margin spans, no
  overfull boxes.  Overleaf: pdfLaTeX (default) should work; report any warnings.
