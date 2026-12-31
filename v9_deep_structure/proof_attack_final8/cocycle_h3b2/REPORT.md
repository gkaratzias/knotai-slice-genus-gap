# H3b-2 arbitrary-`n` cocycle: single-curve refinement

**Status:** new refinement found and verified; the formal proof for general `n`
is still open.

**Scope:** `w_H = (1,-1,-1,1)`, `v_s ≠ v_w`, `p/q ≠ s` with `v_{p/q} ≠ v_w`,
`HF` in the same centered normalization as `proof_attack_final6/h3b_halfwidth_proof/09_verify_all_h3b_proof.py`.

## 1. Finding

The proof sketch in `proof_attack_final6/h3b_halfwidth_proof/REPORT.md` (H3b-2)
suggests that `i_n(s;P)` contributes `u^{+1}` and `i_n(s;Q)` contributes
`u^{-1}`.  The exact computation shows the stronger, symmetric statement:

\[
  \mathrm{HF}\bigl(\mathfrak{r}(p/q),\mathfrak{i}_n(s;P)\bigr)
  \;=\; \mathrm{HF}\bigl(\mathfrak{r}(p/q),\mathfrak{i}_n(s;Q)\bigr)
  \;=\; n\,(u+u^{-1})\,\mathrm{HF}\bigl(\mathfrak{r}(p/q),\mathfrak{r}(s)\bigr),
\]
for **both** `P` and `Q` and every `n ≥ 1`.  Consequently

\[
  \mathrm{HF}\bigl(\mathfrak{r}(p/q),\mathfrak{i}_n(s;P)\oplus\mathfrak{i}_n(s;Q)\bigr)
  \;=\; 2n\,(u+u^{-1})\,\mathrm{HF}\bigl(\mathfrak{r}(p/q),\mathfrak{r}(s)\bigr)
\]
is immediate.  The `P`/`Q` split is not needed.  The two shifts `u^{+1}` and
`u^{-1}` are the two `±ε`-parallel loops of a *single* puncture line, and they
repeat `n` times.

## 2. Evidence

`01_single_curve_identity.py` (runs in ≈ 23 s, **EXIT = 0**):

- slopes `s ∈ {1/0, 1/1, 1/2, -1/2, 3/2, 1/3, 3/1}`;
- probes `p/q ∈ {1/0, 1/1, -1/1, 1/2, 3/2, 1/3, 3/4, -1/3, 5/2}`, `p/q ≠ s`;
- `n = 1, 2, 3, 4`; total `232` cases.

| check | result |
|---|---|
| `u_P == n (u + u^-1) u_r` | **232/232** |
| `u_Q == n (u + u^-1) u_r` | **232/232** |
| `u_P == u_Q` | **232/232** |
| `u_P + u_Q == 2n (u + u^-1) u_r` | **232/232** |

Example (`s = 1/0`, `n = 1`, `p/q = 1/1`):
`u_r = u + u^{-1}`; `u_P = u_Q = u^2 + 2 + u^{-2} = (u+u^{-1})^2`;
indeed `u_P + u_Q = 2(u+u^{-1})^2 = 2(u+u^{-1})u_r`.

(This is consistent with Test 4 of `09_verify_all_h3b_proof.py`, which checked
the pair identity `2n(u+u^{-1})u_r`; the new script checks each single curve
separately, which is strictly stronger.)

## 3. Proposed proof structure

**(B) `n`-fold traversal.**  `i_n(s;P)` is the same immersed curve image as
`i_1(s;P)` traversed `n` times: the top loop is repeated `n` times and the
bottom loop is repeated `n` times; the turning points differ by
`(2nq, 2np) ≡ (0,0) (mod (2Z)^2)`, so they coincide on the torus.  For
`v_s ≠ v_w` there are no bigons between `r(p/q)` and `i_n(s;P)` (or `i_n(s;Q)`),
so the Mor differential vanishes and the graded chain group is the graded set
of intersections.  Every intersection of `r(p/q)` with `i_1(s;P)` repeats `n`
times with the same local Alexander grading, hence

\[
  \mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{i}_n(s;P)) = n\,\mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{i}_1(s;P)).
\]

(Generator counts match: `gen(i_n) = 2n·gen(r(s))` for generic slopes
`s = 1/1, 1/2, 3/2`, and `4n+2` for the coordinate slopes `0/1, 1/0`; the two
extra generators at coordinate slopes are a contractible summand and do not
affect `HF`.)

**(A) Base case `n = 1`.**  `i_1(s;P)` consists of the two `±ε`-parallel loops
around the puncture line through `P`; each loop contributes one shift
(`u^{+1}`, resp. `u^{-1}`) of the centered rational pairing:

\[
  \mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{i}_1(s;P)) = (u+u^{-1})\,\mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{r}(s)),
\]
and the same for `Q`.  Verified `232/232` (via (B)+data); the remaining task is
a line-by-line cocycle/grading check for general `s`.

Then (A) + (B) give the single-curve identity and the pair identity for all
`n ≥ 1` (H3b-2 Part (2)).

## 4. What is still open

1. **Formal (A) for general `s`:** show that for every intersection point of
   `r(p/q)` with the `±ε` loops of `i_1(s;P)` the Alexander grading equals the
   grading of the corresponding `r(s)` intersection plus `±1`, independent of
   the point; this is the "line-by-line cocycle" check.
2. **Formal (B):** write the `n`-fold traversal and the locality of the
   Alexander grading as a lemma in the curve/`Mor` category (no bigons ⇒
   `∂ = 0 ⇒ HF =` graded intersections).
3. Extend the computational check to larger `n` and more slopes (e.g. `n = 5,6`,
   larger `|p|+|q|`), and try to extract the chain-level graded intersections
   (not only homology) to match the `n = 1` points explicitly.
4. Weightings: all checks here are for `w_H`; the other two balanced weightings
   are obtained by `SL_2(Z)` conjugation as in the H3b report.  (Directly
   feeding `i_n` into `check_curved_undirected` with `w_V` fails admissibility,
   as the `i_n` modules are built for `w_H`; this is expected, not a
   counterexample.)

## 5. Files

- `01_single_curve_identity.py` — reproduces the table above (`EXIT = 0`,
  ≈ 23 s).
- Related: `v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/09_verify_all_h3b_proof.py`
  (Test 4, pair identity), `REPORT.md` there (H3b-2 sketch).
