# H3b-2 arbitrary-`n` cocycle: single-curve refinement

**Status:** refined single-curve identity verified (232/232); (B) formalised in
§5.1; (A) reduced to `s = 1/0` and a local grading lemma in §5.2; §5.3 gives
the exact p/q half-leg module data; §5.4 shows the chain-level "connector
block cancels" splitting is false (2/16 classes); §5.5 gives the geometric
2-fold-cover reformulation and rules out the module-isomorphism route
(`HF(M_P,M_Q)=0 ≠ V_t^2 HF(R0,R0)`); §5.6 gives the explicit half-complex
splitting `H = H_A ⊕ H_B` with `H_A = u^{-1}u_r`, `H_B = u^{+1}u_r`, verified
for 7 probes and both pairs at `s=1/0`; the general-`p/q` proof of this
splitting remains open.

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

1. **Formal (A) for general `s`:** reduced in §5.2 to the local lemma (L) at
   `s = 1/0`: the two long legs of the `P`-stadium carry `aw = ∓1` while
   `r(1/0)` carries `aw = 0`; the line-by-line cocycle check must show that
   the two long-leg intersection sets are graded copies of the `r(1/0)` set
   shifted by `±1`.  (The naive puncture-weight count does *not* give this:
   for `w_H` the pairs at slope `1/0` have weight sums `0`.)  §5.3 identifies
   the p/q half-leg structure; §5.4 shows the naive chain-level "connector
   block cancels" splitting is **false** (leg-only cycles span only 2/16 stable
   classes) — the remaining proof must use the geometric curve/Floer model or
   a non-obvious chain homotopy equivalence.  §5.6 supplies the positive
   algebraic splitting (two half-complexes sharing the connectors, `H_A=u^{-1}u_r`,
   `H_B=u^{+1}u_r`), verified for 7 probes and both pairs at `s=1/0`; the
   general-`p/q` proof of that splitting is the remaining step.
2. **Formal (B):** §5.1 gives the `n`-fold traversal proof modulo the standard
   `H_*(Mor) = HF =` graded-intersections identification and the locality of
   the Alexander grading; the periodic `aw` input is verified (42/42).  A
   fully formal curve-category write-up of those two standard inputs is
   desirable.
3. Extend the computational check to larger `n` and more slopes (e.g. `n = 5,6`,
   larger `|p|+|q|`), and try to extract the chain-level graded intersections
   (not only homology) to match the `n = 1` points explicitly.
4. Weightings: all checks here are for `w_H`; the other two balanced weightings
   are obtained by `SL_2(Z)` conjugation as in the H3b report.  (Directly
   feeding `i_n` into `check_curved_undirected` with `w_V` fails admissibility,
   as the `i_n` modules are built for `w_H`; this is expected, not a
   counterexample.)

## 5. Attack on (A) and formalisation of (B)

### 5.1 (B): the `n`-fold traversal lemma (formal proof sketch)

**Setup (double cover).** `π: T² = R²/(2Z)² → S²∖4`, with `ι(x,y)=(-x,-y)` and
the four punctures at the 2-torsion points. For distinct slopes:
`π⁻¹(r(p/q)) = L ⊔ ιL` and `π⁻¹(r(s)) = L_s ⊔ ιL_s` are pairs of disjoint
embedded circles; `π⁻¹(i_n(s;P)) = γ̃_n ⊔ ιγ̃_n`, where `γ̃_n` is the stadium
around the puncture line `Λ_s`:
top long leg `t ∈ [s₀, 2n+s₀]` on the `+ε` side, connector at `2n+s₀`,
bottom long leg `t ∈ [2n+s₀, 4n+s₀]` on the `-ε` side, connector at
`4n+s₀ ≡ s₀`.

**Lemma (B).** For `v_s ≠ v_w`, `v_{p/q} ≠ v_w`, `p/q ≠ s`, and every `n ≥ 1`:
`HF(r(p/q), i_n(s;P)) = n · HF(r(p/q), i_1(s;P))` as bigraded vector spaces,
and likewise for `Q`.

*Proof.*
1. **Same image, `n` traversals.** The long legs of `γ̃_n` cover the long legs
   of `γ̃_1` exactly `n` times: the lattice line is closed modulo
   `(2q_s, 2p_s) ∈ (2Z)²`, and the two connectors lie at the same two torus
   points for every `n`. Hence `γ̃_n` and `γ̃_1` have the same image; `γ̃_n`
   traverses each point of the long legs `n` times.
2. **Intersections lie on the long legs.** As in `proof_attack_final3/lemma3_c0_and_rk_4n`
   (proof of (2b)), a generic representative of `r(p/q)` avoids the two short
   connectors; all intersections of `r(p/q)` with `γ̃_n` (and with `ιγ̃_n`) lie
   on the long legs, where the intersection points are exactly `n` copies
   (one per period) of those with `γ̃_1`, with identical local configuration.
3. **Local grading repeats.** The Alexander grading of an intersection is the
   grading of its resolution (dots on the two arcs + algebra element; `[PQMod]`),
   hence a local invariant of the two crossing segments. In the lattice model
   the relative grading `aw` is a function of the local segment data, and the
   long-leg crossing `aw` values of `i_n` are `n` copies of those of `i_1`.
   Verified: `02_long_legs_and_period.py`, L1: **42/42** cases
   (`n=2,3,4`, both pairs, 7 slopes). The `aw` values of the two connectors are
   the only non-periodic data, and they do not meet `r(p/q)`.
4. **No bigons ⇒ `∂ = 0`.** For `v_s ≠ v_w`, `r(p/q)` and `i_n(s;P)` (or `Q`)
   form no bigons (`lemma3` (2b), same bigon-free argument). Hence the Floer
   differential vanishes and `HF` is the graded set of intersections; by
   (2)–(3) this is `n` copies of the `n=1` graded intersection set. ∎

*Consistency checks:* generator counts `gen(i_n) = 2n·gen(r(s))` for generic
slopes (`s=1/1`: `4→8,16,24,32`; `s=1/2`: `6→12,24,36,48`) and `4n+2` for
coordinate slopes (`s=1/0`: `2→6,10,14,18`; the two extra generators are a
contractible summand); `02_long_legs_and_period.py` L3. The `n`-fold claim is
also exactly the `u(i_n) = n·u(i_1)` part of `01_single_curve_identity.py`
(232/232).

### 5.2 (A), `n = 1`: reduction and the remaining local lemma

**Reduction to `s = 1/0`.** By the mapping-class action (`[Zib23]`, Theorem 0.2)
and `Γ₀(2)`-equivariance (as in `h3b_halfwidth_proof`), choose
`g ∈ Γ₀(2)` with `g(s) = 1/0`. Then `(r(p/q), i_1(s;P))` maps to
`(r(p'/q'), i_1(1/0; g(P)))` with `p'` odd, and `w_H` is preserved up to
orientation, so the graded pairing is unchanged. Thus it suffices to prove:

\[
  \mathrm{HF}\bigl(\mathfrak{r}(p/q), \mathfrak{i}_1(1/0;P)\bigr)
  = (u+u^{-1})\,\mathrm{HF}\bigl(\mathfrak{r}(p/q), \mathfrak{r}(1/0)\bigr),
\]
for both puncture pairs of slope `1/0`.

**Geometry for `s = 1/0`.** The puncture lines are `x = 0` (`P` or `Q`) and
`x = 1`; the centered rational curve is `x = 1/2` (its lift `ιL_s` is
`x = -1/2`). `i_1(1/0;P)` is the stadium around `x = 0`: long legs `x = ±ε`
and connectors at `y = s₀` and `y = 2+s₀`. The probe `r(p/q)` meets the stadium
only on the long legs. The exact `aw` data (`02_long_legs_and_period.py`, L2):

| curve | generators | `aw` |
|---|---|---|
| `r(1/0)` | `2` | `0, 0` |
| `i_1(1/0;P)`, `i_1(1/0;Q)` | `6` | long-leg crossings `{-1,-1,+1,+1}`, connectors `{0,0}` |

So the two long legs carry `aw = -1` and `aw = +1` respectively, while the
centered rational curve carries `aw = 0`: the `±1` shift of the two sides is
exactly this difference. The two legs are exchanged by `ι` (which flips the
sign of the Alexander grading), which is why the pair of shifts is symmetric
`{+1,-1}` rather than `{0,2}`.

**The remaining local lemma (call it (L)).** Prove that for every intersection
point of `r(p/q)` with the `-ε` leg (resp. `+ε` leg) of the `P`-stadium, the
Alexander grading equals the grading of the corresponding `r(1/0)` intersection
shifted by `-1` (resp. `+1`), uniformly over the intersection; equivalently,
that the two long-leg intersection sets are graded copies of the `r(1/0)`
intersection set shifted by `±1`.

*What is already clear and what is not.* The naive "crossing a puncture
contributes its weight `w_i`" rule does **not** by itself give (L): for `w_H`,
the pairs at slope `1/0` are `{1,2}` and `{3,4}`, whose weight sums are
`w_1+w_2 = 0` and `w_3+w_4 = 0`. The `±1` must come from the algebra labels of
the segment/connector path (the `aw` cocycle along the segment sequence), not
from the weights of the punctures enclosed between the two legs.  A
line-by-line check of this cocycle for general `p/q` is the remaining step;
the `aw` data above identifies precisely which local inputs it must use.

**Status.**
- (B) is proved modulo the standard identification `H_*(Mor) = HF = graded
  intersections` and the locality of the Alexander grading; the periodic
  `aw` input is verified (42/42).
- (A) is reduced to `s = 1/0` and to the local lemma (L); verified
  `232/232` at the level of the pairing identity, but (L) itself is not yet
  written out for general `p/q`.
- Combined: (A) + (B) ⇒ `HF(r(p/q), i_n(s;P)) = n(u+u^{-1})HF(r(p/q), r(s))`
  for both `P,Q`, hence H3b-2 Part (2) for all `n`.

### 5.3 Line-by-line local data at `s = 1/0`: the p/q half-legs

`03_leg_halves.py` (`EXIT = 0`) extracts the exact type D modules:

```
r(1/0):       idems [3,1]  aw [0,0]
              arrows 3->1: p^2, q^2;  1->3: p^2, q^2

i_1(1/0;P):   idems [0,3,1,0,3,1]  aw [0,-1,-1,0,1,1]
  connectors: gens 0,3 (idem 0, aw 0)
  leg A:      gens 1,2 (idems 3,1, aw -1) with p^2-arrows both ways
  leg B:      gens 4,5 (idems 3,1, aw +1) with q^2-arrows both ways
  connectors supply: q^1/q^3 from leg A, p^1/p^3 from leg B

i_1(1/0;Q):   idems [2,3,1,2,3,1]  aw [0,-1,-1,0,1,1]
  connectors: gens 0,3 (idem 2, aw 0)
  leg A:      gens 1,2 (idems 3,1, aw -1) with q^2-arrows both ways
  leg B:      gens 4,5 (idems 3,1, aw +1) with p^2-arrows both ways
  connectors supply the complementary arrows
```

So, in both cases (with the p/q halves exchanged for `Q`):

- the two long legs carry the same idempotents `[3,1]` as `r(1/0)`;
- one leg is the **p-half** of `r(1/0)` (`p^2` arrows both ways), the other is
  the **q-half** (`q^2` arrows both ways);
- the legs are shifted by `aw = -1` and `aw = +1` relative to `r(1/0)`
  (`aw = 0`);
- the missing `q`-arrows of the p-half and the missing `p`-arrows of the
  q-half are supplied by the two connectors (idem `0` for `P`, idem `2` for
  `Q`), with odd-length labels `q^1/q^3`, `p^1/p^3`.

This is exactly the local input the proof of (L) needs: the `±1` shifts are the
`aw` values of the p/q half-legs, not the weights of the punctures enclosed
between the legs (those weights sum to `0` for the pairs `{1,2}` and `{3,4}`
under `w_H`).

### 5.4 Test of the proposed "connector block cancels" splitting: negative at the chain level

`04_connector_block_test.py` (`EXIT = 0`) tests the natural chain-level route:
does `Mor(r(p/q), i_1(1/0;P))` split in homology into the p-half (`u^{-1}u_r`)
and q-half (`u^{+1}u_r`) with every class represented by a cycle supported only
on the leg generators `y ∈ {1,2,4,5}`?

**Answer: no.**  For `pq = 1/1, 1/2, 3/1` the stable classes are:

| `pq` | stable `(d2, aw)` | hom dim | leg-only cycles span |
|---|---|---|---|
| `1/1` | `(1,-3)`, `(1,-1)`×2, `(1,1)` | 1, 2, 1 | 0/1, 0/2, 0/1 |
| `1/2` | `(1,-5)`, `(1,-3)`×3, `(1,-1)`×3, `(1,1)` | 1, 3, 3, 1 | 0/1, 1/3, 1/3, 0/1 |
| `3/1` | `(1,-3)`, `(1,-1)`×2, `(1,1)` | 1, 2, 1 | 0/1, 0/2, 0/1 |

Total: leg-only cycles represent **2 of 16** stable classes.  Every stable
class in the listed representatives involves a connector generator `y = 0`
or `3`; e.g. for `pq = 1/1`:
`(x=1,y=0,2q2) + (x=2,y=1,3e0) + (x=3,y=2,0p1)`.

**Interpretation.**  The connector generators are essential for the algebraic
cycles of the Mor complex; there is no chain-level direct-sum splitting along
legs/connectors.  So the `(u^{-1}+u^{+1})u_r` decomposition is a statement
about the **geometric Floer homology** (the intersections of `r(p/q)` with the
two long legs; the connectors are avoided by a generic representative of
`r(p/q)` and contribute no geometric generators), not about a naive
leg/connector split of the algebraic Mor complex.  The remaining proof of (L)
should therefore be carried out in the curve model (graded intersections on the
two long legs, local resolutions), or via a chain homotopy equivalence that is
*not* the leg/connector projection.

Raw stable gradings (before centering): `r(1/0)` classes at raw `aw ∈ {-2,0}`;
`i_1(1/0;P)` classes at raw `aw ∈ {-3 (×1), -1 (×2), +1 (×1)}`, i.e. centered
`{-2,0,0,2} = (u+u^{-1})u_r` (the centering shift is `+1`).

### 5.5 Geometric reformulation of (L): `i_1(1/0;P)` as a 2-fold cover of `r(1/0)`

In `S²∖4`, the two long legs `x = ±ε` of `i_1(1/0;P)` are exchanged by `ι`, so
they project under `π` to the *same* rational circle `C_ε`; the annulus between
`C_ε` and `r(1/0) = π({x=1/2})` contains no punctures, so `C_ε` is isotopic to
`r(1/0)`.  Thus `i_1(1/0;P)` is a **2-fold cover of the rational curve `r(1/0)`**
(the two sheets are the two long legs; the connectors are the switch arcs),
and the two sheets carry `aw = -1` and `aw = +1` (`03_leg_halves.py`).

Consequently (L) becomes the geometric statement:

> each intersection `x` of `r(p/q)` with `r(1/0)` has two lifts to the two
> sheets of `i_1(1/0;P)`; their Alexander gradings differ by `2` (so the
> centered shifts are `±1`); the connectors are avoided and contribute no
> geometric generators.

Same-slope pairings (`05_same_slope_pairings.py`, `EXIT = 0`) show that this
2-fold-cover structure is **not** an algebraic module isomorphism, ruling out
the "module direct sum" route:

| pairing | result |
|---|---|
| `HF(R0, R0)` | `{(0,0):1, (2,0):1}` |
| `HF(R0, M_P)`, `HF(R0, M_Q)` | `0` |
| `HF(M_P, M_P)`, `HF(M_Q, M_Q)` | `(1+d)(u^{-2}+2+u^2) = (1+d)V_t^2` |
| `HF(M_P, M_Q)` | `0` |

`M_P` has the same rational shadow as `R0 ⊗ V_t` and matches it in the
self-pairing, but already `HF(R0,M_P)=0` whereas
`HF(R0, R0⊗V_t) = V_t HF(R0,R0) ≠ 0`; also `HF(M_P,M_Q) = 0` whereas
`HF(R0⊗V_t, R0⊗V_t) = V_t^2 HF(R0,R0) ≠ 0`.  So `P` and `Q` are two distinct
lifts with the same rational shadow, orthogonal to each other; `M_P` is not
isomorphic to `R0 ⊗ V_t` as an algebraic object.

### 5.6 Explicit half-complex splitting at `s = 1/0` (the algebraic form of (L))

After the negative leg-only test (04), the correct algebraic splitting is
**not** a leg/connector direct sum, but a **sum of two half-complexes that
share the connectors**:

\[
  H_*\bigl(\mathrm{Mor}(r(p/q), M_P)\bigr)
  \;=\; H_A \oplus H_B,
\]
where
- `H_A` is spanned by classes having a cycle representative supported on
  `y ∈ {0,1,2,3}` = `{connectors 0,3} ∪ {leg A (aw = -1)}`;
- `H_B` is spanned by classes having a cycle representative supported on
  `y ∈ {0,3,4,5}` = `{connectors 0,3} ∪ {leg B (aw = +1)}`.

`06_half_complex_split.py` (`EXIT = 0`) verifies, for `pq ∈ {1/1, 1/2, 3/1, 1/3, 3/2, 5/2, 1/4}`
and **both** puncture pairs `P, Q`:

\[
  \dim H_A(\mathrm{aw}) = u_r(\mathrm{aw} + 1),\qquad
  \dim H_B(\mathrm{aw}) = u_r(\mathrm{aw} - 1),
\]
and `H = H_A ⊕ H_B` (the two half-spaces meet only in `0`; `A+B = H` in every
`aw` block).  Example `pq = 1/1`:

| raw `aw` | `u_r` | `H_A = u^{-1}u_r` | `H_B = u^{+1}u_r` | `H = (u+u^{-1})u_r` |
|---|---|---|---|---|
| `-3` | 0 | 1 | 0 | 1 |
| `-2` | 1 | 0 | 0 | 0 |
| `-1` | 0 | 1 | 1 | 2 |
| `0` | 1 | 0 | 0 | 0 |
| `+1` | 0 | 0 | 1 | 1 |

So `H_A = u^{-1} u_r`, `H_B = u^{+1} u_r`, and `H = (u+u^{-1}) u_r`.  This is
the explicit algebraic splitting underlying (L) at `s = 1/0`: the connectors are
*shared* by the two halves (they do not cancel), which reconciles the negative
result of 04 with the positive splitting.  The remaining general proof is to
show that the same half-complex splitting holds for arbitrary `p/q` (the
pattern is uniform in all tested probes, with the raw-`aw` profile of `H_A` and
`H_B` equal to shifted copies of `u_r`).

## 6. Files

- `01_single_curve_identity.py` — reproduces the table above (`EXIT = 0`,
  ≈ 23 s).
- `02_long_legs_and_period.py` — long-leg `aw` periodicity L1 (42/42),
  `s=1/0` `aw` table L2, generator counts L3 (`EXIT = 0`).
- `03_leg_halves.py` — p/q half-leg module structure at `s=1/0` (`EXIT = 0`).
- `04_connector_block_test.py` — negative test of the chain-level
  "connector block cancels" splitting (`EXIT = 0`): leg-only cycles span
  2/16 stable classes.
- `05_same_slope_pairings.py` — same-slope pairings at `s=1/0` (`EXIT = 0`):
  `HF(R0,R0)={(0,0):1,(2,0):1}`, `HF(R0,M_P)=HF(R0,M_Q)=0`,
  `HF(M_P,M_P)=HF(M_Q,M_Q)=(1+d)V_t^2`, `HF(M_P,M_Q)=0`; shows `M_P` is not
  isomorphic to `R0⊗V_t`.
- `06_half_complex_split.py` — explicit half-complex splitting at `s=1/0`
  (`EXIT = 0`): `H(Mor(r(p/q),M_P)) = H_A ⊕ H_B`, `H_A = u^{-1}u_r`,
  `H_B = u^{+1}u_r`, for 7 probes and both pairs; `H_A` supported on
  `{connectors + leg A}`, `H_B` on `{connectors + leg B}`.
- Related: `v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/09_verify_all_h3b_proof.py`
  (Test 4, pair identity), `REPORT.md` there (H3b-2 sketch);
  `proof_attack_final3/lemma3_c0_and_rk_4n/REPORT.md` (bigon-free proof and
  double-cover counts).
