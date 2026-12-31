# `paper_b` — Paper B (in preparation)

Draft integration of the corrected **Lemma A.1** (block midpoint alignment and
functoriality) into the companion paper to Paper A and the frozen v4.1 preprint.

**Not a published version.** The published records are:

- Paper A — `10.5281/zenodo.25798068` (`paper_a_peculiar_modules/paper_a_full.tex`)
- Preprint v4.1 — `10.5281/zenodo.25770101` (`paper_mutation_divisibility/paper.tex`)

Neither is modified here.

## Files

- `INTEGRATION_PLAN.md` — what changes relative to v4.1 (abstract, Prop. 3.5,
  Thm 3.6, refuted formulation, open problems, suggested structure).
- `lemma_a1_section.tex` — draft LaTeX section (Lemma A.1 in corrected block
  form, proof, replacement Proposition, verification summary and table) to be
  merged into the Paper B manuscript.

## Evidence

`v9_deep_structure/proof_attack_final7/lemma_a1/` — scripts `01`–`09` verified
(`EXIT=0`), `10` exploratory; details in `REPORT.md` there.

## Compilation (local check)

Compiled with **Tectonic 0.17.0** (temp install, not part of the repo):

- `paper_b.pdf` — **8 pages**, 0 unresolved references (`??` count 0), **0
  out-of-margin spans** (left/right text limits); §3.5 is on pp. 4–5.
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
  random-word `(M,σ)` check are in place.  Lemma A.1 / Prop. 3.5 are labelled
  **PROVEN from (F), VERIFIED** (not unconditional).
- `paper_b.tex` replaces the external `\ref{rmk:RelativeGradings}` with
  `\cite[Remark \texttt{rmk:RelativeGradings}]{Zib20}`; all `\ref`s resolve.
- Still open for an unconditional proof of the main conjecture: arbitrary-`n`
  cocycle, odd-`(a,b)` exclusion in real `HFT(T)`, full 2-component `HFL`,
  explicit `D(τ_k)` for the other three half-twists (optional technical check),
  and the 4D extension.
