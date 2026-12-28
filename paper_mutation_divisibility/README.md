# `paper_mutation_divisibility`

Clean, strictly honest LaTeX preprint and publication drafts for the Conway mutation $(t+1)^4$-divisibility investigation (based on repository commit `76c705a`).

## Files
- `KnotAI_Mutant_HFK_Preprint_v4.pdf` — Compiled 3-page PDF preprint ready for Zenodo **Version 4.0** (built via `build_pdf_v4.py` using ReportLab).
- `build_pdf_v4.py` — Pure-Python PDF builder for `KnotAI_Mutant_HFK_Preprint_v4.pdf`.
- `paper.tex` — arXiv-ready `amsart` LaTeX manuscript clearly separating `PROVEN`, `VERIFIED`, `REFUTED`, and `OPEN` statements.

## Compiling `paper.tex` to PDF
No local LaTeX compiler (`pdflatex` / `xelatex` / `tectonic`) was detected in this Windows environment. You can compile `paper.tex` cleanly on:
1. **Overleaf** (upload `paper.tex` and click *Recompile*), or
2. **Local TeX Live / MiKTeX / Tectonic**:
   ```bash
   pdflatex paper.tex && pdflatex paper.tex
   ```

## Source Verification Folders in This Repo
- `v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/` — Single-$d_2$ vanishing & Beatty/Euler proofs
- `v9_deep_structure/proof_attack_final4/sub2_arxiv_1909_04267_audit/` — Primary-source audit of `arXiv:1909.04267v2`
- `v9_deep_structure/proof_attack_final4/sub3_deep_odd_ab_hunt/` — Deep `30c` `HxD`/`VxD` non-algebraic sweep
- `v9_deep_structure/proof_attack_final4/sub4_arxiv_1712_05050_audit/` — Primary-source audit of `arXiv:1712.05050v3`
- `v9_deep_structure/proof_attack_final5/c0_lit_audit/` — Literature audit (Zibrowius, KWZ, PV, OS, HRW)
- `v9_deep_structure/proof_attack_final5/c0_direct_proof/` — Slope-independence reduction for $c_0(p/q)$
- `v9_deep_structure/proof_attack_final6/missing_lemma_a/` — MCG pullback via Theorems 0.2 & 0.9/6.1
- `v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/` — $\Gamma_0(2)$-equivariant rank & half-width laws
- `v9_deep_structure/proof_attack_final6/exclude_odd_ab/` — $n$-by-$n$ parity theorem & odd-$(a,b)$ audit
- `v9_deep_structure/proof_attack_final6/three_weightings_and_2comp/` — Orthogonal 3-weightings & 52 real 2-comp link closures
