# `paper_b` — Paper B (in preparation)

Draft integration of the corrected **Lemma A.1** (block midpoint alignment and
functoriality) and of the **cocycle refinements** (single-curve identity,
half-space graded dimensions at `s=1/0`) into the companion paper to Paper A
and the frozen v4.1 preprint.

**Not a published version.** The published records are:

- Paper A — `10.5281/zenodo.25798068` (`paper_a_peculiar_modules/paper_a_full.tex`)
- Preprint v4.1 — `10.5281/zenodo.25770101` (`paper_mutation_divisibility/paper.tex`)

Neither is modified here.

## Files

- `paper_b.tex` — the manuscript (single self-contained file); `paper_b.pdf` —
  local build; `paper_b_overleaf.zip` — `paper_b.tex` + `OVERLEAF_README.md`.
- `INTEGRATION_PLAN.md` — what changes relative to v4.1 (abstract, Prop. 3.5,
  Thm 3.6, refuted formulation, open problems, suggested structure).
- `lemma_a1_section.tex` — draft LaTeX section (Lemma A.1 in corrected block
  form, proof, replacement Proposition, verification summary and table) to be
  merged into the Paper B manuscript.
- `OVERLEAF_README.md` — upload/compile/visual-check notes for the Overleaf
  package.
- `REVIEW_CHECKLIST.md` — reviewer checklist (claims, evidence map, open items).

## Review packet

For the independent human check: `paper_b.pdf` (9 pp),
`paper_b_overleaf.zip` (self-contained `paper_b.tex` + `README.md`), and
`REVIEW_CHECKLIST.md` (reviewer quick start, claim-to-evidence map, specific
questions, open items).  State reviewed: commit `84b2bea`, plus the current
revision (§3.3 wording fixes and the `w_V`/`w_D` weighting check); evidence
scripts in `v9_deep_structure/proof_attack_final7/lemma_a1/` and
`v9_deep_structure/proof_attack_final8/cocycle_h3b2/`.  No e-print files are in
the repo or the zip.

## Evidence

- `v9_deep_structure/proof_attack_final7/lemma_a1/` — scripts `01`–`09` verified
  (`EXIT=0`), `10` exploratory; details in `REPORT.md` there.
- `v9_deep_structure/proof_attack_final8/cocycle_h3b2/` — cocycle scripts
  `01`–`10` verified (`EXIT=0`; `10` is the `w_H/w_V/w_D` weighting check);
  details in `REPORT.md` there.

## Compilation (local check)

Compiled with **Tectonic 0.17.0** (temp install, not part of the repo):

- `paper_b.pdf` — **9 pages**, 0 unresolved references (`??` count 0), **0
  out-of-margin spans** (left/right text limits); §3.3 (cocycle) is on p. 4 and
  §3.6 (Lemma A.1) is on pp. 5–6.
- Cocycle integration: the half-space display `eq:halfspace` was split into a
  `gather` environment to remove an overfull box; the 9-page build has 0
  overfull boxes.
- Fixes applied after the first compile: split the Lemma A.1 display
  (`gather*`), converted the computational-evidence table to `p{}` columns and
  tuned the column widths (`array`), shortened the `thm:h3b` heading (moved the
  script path into the body), moved the Open Problems `enumerate` outside the
  `openproblem` environment (label placement), added `array` and
  `\emergencystretch=3em`, and added `\allowbreak` in long `\texttt` strings.
- No LaTeX errors and **no overfull boxes** remain; the log retains only
  underfull-box notes and harmless `hyperref` bookmark warnings from math in
  section headings.
- Overleaf upload/compile is still recommended for the final visual pass
  (the local renderer was used only for text/margin checks; images were not
  visually inspected by the agent).
- Latest recompile (after the visual review): the author address is
  `KnotAI Visuals` only (no "Katerini"), and Table 1 is now a 4-column table
  (`\label{tab:tau-m}`).  The old `∓m` column was removed; the homological
  `w_D` midpoints are stated precisely in the paragraph following the
  verification paragraph (at probe `r(1/0)`: `(+1,-1)`/`(+3,-3)` for `m=1`,
  `(0,0)` for `m=2`, `(+2,-2)`/`(+4,-4)` for `m=3` for `n=1,2`), and the
  module-level `(-1/2,+1/2)` is flagged as a different normalization.

## Status

- Corrected Lemma A.1 (block form), the matching-naturality input (F) for
  `r∘ρ = ρ∘r` on the reference set, the `A_34` identification of
  `τ(b_n), τ(d_n)`, the HF-level pair symmetry for `τ^m` (`m=1,2,3`) and the
  random-word `(M,σ)` check are in place.  Lemma 3.5 / Prop. 3.7 are labelled
  **PROVEN from (F), VERIFIED** (not unconditional).
- Cocycle integrated as §3.3: single-curve refinement (verified `232/232` in
  `w_H`, `273/273` across `w_H,w_V,w_D`), `n`-fold traversal (verified
  `42/42`), reduction to `s=1/0`, and the graded half-space dimensions
  (verified `1052/1052` over `62` probes × both pairs); the resolution-level
  check is termwise at `pq=1/1` and graded-dimension/class-matching at
  `pq=1/2`.  The paper claims only these verified identities; the pointwise
  uniform resolution matching (L) for arbitrary `p/q` is stated as open
  (Open Problem 2).
- `paper_b.tex` replaces the external `\ref{rmk:RelativeGradings}` with
  `\cite[Remark \texttt{rmk:RelativeGradings}]{Zib20}`; all `\ref`s resolve.
- Still open for an unconditional proof of the main conjecture: arbitrary-`n`
  cocycle (uniform resolution matching (L)), odd-`(a,b)` exclusion in real
  `HFT(T)`, full 2-component `HFL`, explicit `D(τ_k)` for the other three
  half-twists (optional technical check), and the 4D extension.
