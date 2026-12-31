# Paper B — Integration Plan for the Corrected Lemma A.1

**Status:** planning / draft (not a published version). The frozen **v4.1** preprint is
`paper_mutation_divisibility/paper.tex` (DOI `10.5281/zenodo.25770101`); Paper A is
`paper_a_peculiar_modules/paper_a_full.tex` (DOI `10.5281/zenodo.25798068`). Neither is modified.

**Source of the new material:** `v9_deep_structure/proof_attack_final7/lemma_a1/`
(scripts `01`–`09` verified `EXIT=0`; `10` exploratory) and `REPORT.md` there.

---

## 1. What v4.1 currently says (to be updated)

| v4.1 location | Current text | Change for Paper B |
|---|---|---|
| Abstract (line 45) | "(v) a slope-independence reduction ... under relative additivity, closed-link conjugation symmetry, and per-slope univariate symmetry" | add: the per-slope univariate symmetry input (**Lemma A.1**) is now established in its corrected **block** form and the cycle closes (Prop. 3.5 / Thm 3.6 no longer conditional on the old Lemma A.1). |
| §3.5 Prop. (label `prop:lemma-a`, lines 140–142) | "OPEN / conditional on Lemma A.1" | restate with the corrected block form; status **PROVEN from the matching naturality (F)** (Zibrowius Thm 0.2 + 0.9/6.1 + the matching argument), **VERIFIED** by `01`–`09`. |
| Theorem `thm:c0` (lines 144–146) | "PROVEN conditional on (H1)–(H3)" | unchanged; the **Lemma A.1** part of (H3) is now supplied; (H3) still needs the true Γ₀(2) half-width asymptotics and the arbitrary-`n` cocycle. |
| §6 Open Problem 1 (line 194) | "Lemma A.1: Prove inductively ... the diagnostic script ... currently exits 1 ... not yet resolved" | remove the old diagnostic note; state the corrected lemma and replace the remaining gap by: (a) explicit `D(τ_k)` for the other three half-twists (optional technical check), (b) formal write-up of the functoriality `r∘ρ = ρ∘r`, (c) the other open problems unchanged. |
| §5 Refuted / §3.5 | — | add a short "Refuted intermediate formulation" remark: individual `b_n,d_n` midpoints need **not** be equal; under `w_D` they are `∓1/2` (`τ`) / `∓m` (`τ^m`), the pair cancels. The old formulation (all individual midpoints equal) and the old script's `w_H` comparison (inadmissible for slope `0/1`) are wrong. |

## 2. Corrected Lemma A.1 (statement to insert)

**Lemma A.1 (corrected, block form).** Let `T` be a 4-ended tangle with a slope-`0/1`
component, `ρ` a half-twist word in `Mod(S²∖4)`, and `w` a balanced weighting
compatible with the target tangle. Fix the unique lift `L'` of the Alexander grading
on `HFT(T')` from Theorem 0.9/6.1, and pull it back along `ρ⁻¹` to a lift `L_ρ` on
`HFT(T)`. Then the pulled-back reference set
`{ρ⁻¹(r_X(0/1))}_X ∪ {ρ⁻¹(b_n), ρ⁻¹(d_n)}_n`
is invariant under the conjugation involution `r` (`r_X ↔ r_{X⁻¹}`, `b_n ↔ d_n`);
hence it is symmetric about a single centre `c(ρ,w)`, independent of `X` and `n`.
In particular the individual `b_n`, `d_n` midpoints are `c(ρ,w) ± m(ρ,w,n)` and
need not coincide.

**Proof ingredients.**
1. `r(r_X) = r_{X⁻¹}` and `r(b_n) = d_n` (or the Case-2 factor
   `(t_b+t_b⁻¹)=(t_d+t_d⁻¹)`), Theorem 0.9/6.1 of Zibrowius (arXiv:1909.04267v2).
2. `ρ` maps the two parallel pairs at a fixed slope to the two parallel pairs at the
   image slope: it maps the matching `{{2,3},{1,4}}` to the matching at the new
   slope, so it sends "the other pair" to "the other pair". Hence `r` commutes with
   `ρ⁻¹` on the reference set.  *(structural; verified for 300 random words in `09`)*
3. A single lift `L'` pulls back to a single lift `L_ρ`; an `r`-invariant set of
   curves has a single centre `c(ρ,w)`.
4. In Case 2 the factors `t_b+t_b⁻¹` and `t_d+t_d⁻¹` both collapse to `t+t⁻¹`
   under `Φ_w` and cancel; they are symmetric and do not move the centre.

**Naturality input (F)** (isolated in `paper_b.tex`): for every half-twist word
`ρ`, `r(ρ⁻¹(b_n)) = ρ⁻¹(d_n)` and `r(ρ⁻¹(r_X)) = ρ⁻¹(r_{X⁻¹})`; i.e. `ρ⁻¹` maps
the reference matching at slope `0/1` to the matching of the two parallel pairs at
the image slope.  Proved by the matching argument (a homeomorphism maps a matching
to a matching, hence "the other pair" to "the other pair") and verified for 300
random words in `09`.  Lemma A.1 and Prop. 3.5 are labelled **PROVEN from (F),
VERIFIED** rather than unconditional "PROVEN".

**Computational verification** (`v9_deep_structure/proof_attack_final7/lemma_a1/`):
`01`–`02` (corrected `A_4` lifts, full cancellation, block symmetry for `n=1,2,3`),
`04`–`05` (`A_34` Mor invariants: `τ(b_n)=i_n(-1/1;{2,4})`, `τ(d_n)=i_n(-1/1;{1,3})`),
`06` (HF-level pair symmetry for `τ`), `07`–`08` (`τ^m`, `m=1,2,3`: slopes `-m/1`,
pair symmetry for all probes, probe-independent pair centre), `09` (300 random
words: `(M,σ)` action, matching compatibility, `r∘ρ=ρ∘r`).

## 3. Consequence for Proposition `prop:lemma-a` / Theorem `thm:c0`

With the corrected Lemma A.1, the per-slope symmetric lift `L_s` of Proposition
`prop:lemma-a` is obtained from Zibrowius Thm 0.2 + 0.9/6.1 and the single-variable
collapse `Φ_w`; the "single shift `a_s`" is the block centre of Lemma A.1, not equal
midpoints of `b_n,d_n`.  The Case-2 cancellation is unchanged.  Therefore:
- `prop:lemma-a`: restate with the block form and mark **PROVEN from the matching
  naturality (F)** + **VERIFIED** (computations).  (F) is proved by the matching
  argument and verified for 300 random words; the full formal write-up of (F) for
  arbitrary words is still desirable.
- `thm:c0`: remains **PROVEN conditional on (H1)–(H3)**; the Lemma A.1 input to (H3)
  is supplied, while (H3)'s rank/half-width asymptotics and the arbitrary-`n` cocycle
  are still needed.
- Main conjecture: **open** (H1–H3 ingredients, odd-`(a,b)` exclusion, full 2-component
  `HFL`, 4D extension).

## 4. Open problems list for Paper B

1. **Arbitrary-`n` cocycle** for `HF(r(p/q), i_n(s;P)⊕i_n(s;Q)) = 2n(u+u⁻¹)HF(r(p/q),r(s))`
   (verified at `110/110`, `n≤4`).
2. **Odd-`(a,b)` exclusion in real `HFT(T)`** (parity theorem only forces even index).
3. **Full `HFL` for 2-component closures** (currently Euler-characteristic checks only).
4. **Explicit `D(τ_k)`** for the other three half-twists: `10_explicit_generators.py` is
   exploratory — `k=0,2` and `τ₂∘τ₀` match; `k=1,3` fail for one of `b₁,d₁` (cyclic
   relabeling / slope lift needs care).  Optional: the general `(M,σ)` action and
   `r∘ρ=ρ∘r` are verified without it.
5. **4D extension** (`CFK⁻`, `τ`, `g₄`).
6. **Independent human verification** of Paper A and Paper B.

## 5. Suggested Paper B structure (delta from v4.1)

- Abstract + §1: update Lemma A.1 status, add the corrected block statement.
- §2 Literature audit: unchanged (add the two arXiv primary sources already cited).
- §3.5: replace Proposition `prop:lemma-a` with the corrected proven/verified version;
  add a subsection "Corrected midpoint alignment and functoriality" with the
  statement, proof ingredients and the `A_34`/HF evidence.
- §3.6 `thm:c0`: unchanged statement; note the Lemma A.1 input is now supplied.
- §5: add the refuted individual-midpoint formulation and the diagnosis of the old
  `02` script.
- §6: updated open problems (as above); remove the old Lemma A.1 note.
- Appendix: script index for the new evidence (`proof_attack_final7/lemma_a1/`).

## 6. Update: cocycle integration (§3.3)

The cocycle refinements from `v9_deep_structure/proof_attack_final8/cocycle_h3b2/`
are now integrated into `paper_b.tex` as Section 3.3:
- refined single-curve identity (2): `HF(r(p/q),i_n(s;P)) = HF(r(p/q),i_n(s;Q)) = n(u+u^{-1})HF(r(p/q),r(s))`, verified `232/232` in `w_H` and `273/273` across `w_H,w_V,w_D` (`10_weightings_check.py`);
- reductions (B) (n-fold traversal, verified `42/42`) and (A) (reduction to `s=1/0`, two-fold cover picture);
- half-space graded dimensions (3): `dim H_A(aw)=u_r(aw+1)`, `dim H_B(aw)=u_r(aw-1)`, verified `1052/1052` over `62` probes × both pairs;
- resolution-level form (4): `A(x_+)-A(x_-)=2`, verified termwise for `pq=1/1` and only at the level of graded dimensions/class matching for `pq=1/2` (the middle blocks mix the halves);
- the leg-only obstruction `04` (2 of 16 classes) is recorded as a negative result.
Only the verified graded-dimension identities are claimed; the pointwise uniform resolution matching (L) for arbitrary `p/q` remains open (Open Problem 2). The data-commit reference in §1 is updated to `84b2bea`/`9dc5bd4` (was `cf21763`).
