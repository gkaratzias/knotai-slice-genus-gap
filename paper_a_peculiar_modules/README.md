# `paper_a_peculiar_modules` (Paper A)

**Title:** *Parity, Rank, and Half-Width Laws for Peculiar Modules over `F₂`: Single-`d₂` Vanishing and `Γ₀(2)`-Equivariant Structure*

**Zenodo Preprint (24 pages):** [https://zenodo.org/records/25798068](https://zenodo.org/records/25798068) (DOI: `10.5281/zenodo.25798068` | Direct PDF: [`Paper_A_Peculiar_Modules_v1.pdf`](https://zenodo.org/records/25798068/files/Paper_A_Peculiar_Modules_v1.pdf))

This folder contains the clean, **self-contained algebraic theorems** split out from the frozen Conway mutation preprint (`paper_mutation_divisibility/`, Zenodo v4.1: `10.5281/zenodo.25770101`).

**Scope:** Paper A contains **no claim about Conway mutation or `(t+1)^4`-divisibility**, and does **not** use Lemma A.1, `Proposition 3.5`, `Theorem 3.6`, or the arbitrary-`n` `v_s ≠ v_w` irrational polynomial identity.

## Files
- `paper_a_full.tex` — Complete 24-page `amsart` LaTeX source published on Zenodo (`10.5281/zenodo.25798068`; no internal filenames in theorem headers, all script paths in Appendix A). Compile via Overleaf, TeX Live, MiKTeX, or Tectonic.
- `Paper_A_Peculiar_Modules.pdf` — Earlier 2-page executive summary PDF (`build_pdf_a.py`, ReportLab).
- `paper_a.tex` — Earlier 2-page summary LaTeX source.
- `build_pdf_a.py` — Pure-Python PDF builder for the 2-page summary.

## Reproducibility
Run the single command from the repository root:
```powershell
.venv\Scripts\python.exe run_reproduce.py
```
Outputs and SHA-256 checksums are written to `../RESULTS.md`. Known non-passing/exploratory scripts are listed in `../LIMITATIONS.md`.
