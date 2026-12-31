# Overleaf upload — Paper B draft

This archive contains the single self-contained manuscript `paper_b.tex` and this
README.

## How to compile

1. On Overleaf: **New Project → Upload Project** and upload `paper_b_overleaf.zip`
   (or create a blank project and upload `paper_b.tex`).
2. Main document: `paper_b.tex`.  Compiler: **pdfLaTeX** (default is fine).
3. Packages used (all standard in TeX Live / Overleaf):
   `amsmath, amssymb, amsthm, booktabs, hyperref, geometry, array`.
4. No external files, figures, or bibliography databases are needed; the
   bibliography is inline (`thebibliography`).

## Expected result

- 9 pages (A4/letter with 1 in margins; letter in the local Tectonic build).
- 9 bibliography entries, all `\ref`s resolved, no `??`.
- Known harmless messages: `hyperref` "Token not allowed in a PDF string" for
  math in section headings (PDF bookmarks only); a few underfull-box notes.
- Local reference build: Tectonic 0.17.0 → `paper_b.pdf`, 9 pp, 0 `??`,
  0 out-of-margin spans, 0 overfull boxes.

## What to check visually

- Title page/abstract: "Paper B draft" subtitle; author block reads
  `KnotAI Visuals` and `georgekaragr@gmail.com` (no city).
- §3.3 (pp. 3–4): the cocycle subsection — equations (1)–(4), the single-curve
  refinement (232/232), the reductions (A),(B), the half-space graded dimensions
  (1052/1052) and the resolution-level paragraph.  The paper claims only the
  verified graded-dimension identities; the uniform resolution matching is
  stated as open.
- §3.6 (pp. 5–6): the `(F)` box, Lemma 3.5 and its proof, Remark 3.6,
  Proposition 3.7.
- Table 1 (p. 7): 4 columns (`m`, slope, `τ^m(b_n)`, `τ^m(d_n)`); the paragraph on
  p. 7 states the `w_D` homology-level midpoints at `r(1/0)`.
- §6 (pp. 8–9): the updated Open Problem list; Table of computational evidence.

## Provenance

Source of truth: the repository `paper_b/paper_b.tex` (latest commit containing
this file).  If you edit on Overleaf, copy the final `paper_b.tex` back into the
repository and recompile there so the PDF and the `.tex` stay in sync.
