# Paper B — Reviewer / Independent-Verification Checklist

**Manuscript:** `paper_b/paper_b.tex` (compiled `paper_b/paper_b.pdf`, 8 pp).
**Frozen references:** Paper A `10.5281/zenodo.25798068`; v4.1 preprint `10.5281/zenodo.25770101`.
This checklist is for the independent human check requested before any Paper B upload.

## 1. What is new relative to v4.1

| New item | Where | Status label in draft | Evidence / caveat |
|---|---|---|---|
| Corrected Lemma A.1 (block form), naturality input (F) | §3.5, Lemma 3.5, proof | **PROVEN from (F), VERIFIED** | matching argument + `01`–`09`; (F) verified for 300 random words |
| Replacement per-slope symmetry Proposition | §3.5, Prop. 3.7 | **PROVEN from (F)** | reduces to Lemma 3.5; case analysis unchanged from v4.1 |
| Remark on old individual-midpoint formulation | §3.5, Remark 3.6; §4 item (5) | refuted | `τ` + `w_D`: `(-1/2,+1/2)`; old `02` script diagnosis |
| Table 1 (`τ^m` on reference curves) + `w_D` midpoints | §3.5, Table 1 + paragraph | verified | `04`–`08`; `n=1,2`, `m=1,2,3` |
| 300-word `(M,σ)` functoriality | §3.5, computational verification | verified | `09`; **not** used as a proof of (F) |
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
4. **Theorem 3.2 (`H3b`):** the exact `Γ₀(2)`-equivariant half-width law and the
   `v_s ≠ v_w` `i_n` identity. This is the **arbitrary-`n` cocycle** item
   (`09_verify_all_h3b_proof.py`, Tests 1–6, `EXIT=0`; `n ∈ {1,2,3,4}`, 110/110
   for Test 4). Part (2) is verified, not yet proved for general `n`.
5. **Rank/`±1` shift mechanism in H3b-2:** `i_n(s;P)` wraps `2n` times along the
   `±ε` parallel copies of `Λ_s`, each contributing `u^{±1}`. A line-by-line
   cocycle check for general `s` is the open item.
6. **Theorem 3.4 (`three weightings`):** orthogonal basis and unique shift.
7. **Refuted list (§4):** verify the old `missing_lemma_a/02` diagnosis and that
   the corrected scripts really do what is claimed.
8. **Bookkeeping:** all `\ref`s resolve; all scripts named exist and exit `0`;
   `10` is not used in any proof.

## 3. Evidence map

- `v9_deep_structure/proof_attack_final7/lemma_a1/` — `01`–`09` verified, `10`
  exploratory; details in `REPORT.md`.
- `v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/` — `09_verify_all_h3b_proof.py`
  (Tests 1–6), `06_hw_r_full_table.py`; details in `REPORT.md`.
- `v9_deep_structure/proof_attack_final5/c0_direct_proof/` — conditional `(H1)–(H3)` proof.
- `v9_deep_structure/proof_attack_final4/sub1_single_d2_vanishing/`, `sub4_arxiv_1712_05050_audit/` — single-`d₂`
  vanishing and `[PQMod]` relative-grading audit.
- `v9_deep_structure/counterexamples_and_audit/` — `verify_all_8m_cocycles.py`,
  `verify_universal_factorization.py`, `verify_exact_dichotomy.py`, etc.

## 4. Open items (not claimed proven)

1. Arbitrary-`n` cocycle / `±1` shift (H3b-2 Part (2)).
2. Odd-`(a,b)` exclusion in real `HFT(T)`.
3. Full 2-component `HFL`.
4. Explicit `D(τ_k)` for `k=1,3` (optional).
5. Closed-form `hw_r(p/q)` without the Beatty walk.
6. Independent human verification of Paper A + Paper B.
7. 4D extension (`CFK⁻`, `τ`, `g₄`).

## 5. Compile check

- `paper_b.tex` is self-contained: `amsmath, amssymb, amsthm, booktabs, hyperref,
  geometry, array`; no external files; `\end{document}` present.
- Local compile: Tectonic 0.17.0 → 8 pp; 0 `??`, 0 out-of-margin spans, no
  overfull boxes.  Overleaf: pdfLaTeX (default) should work; report any warnings.
