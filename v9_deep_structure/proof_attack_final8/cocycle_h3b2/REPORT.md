# H3b-2 arbitrary-`n` cocycle: single-curve refinement

**Status:** refined single-curve identity verified (232/232); (B) formalised in
§5.1; (A) reduced to `s = 1/0` and a local grading lemma in §5.2; §5.3 gives
the exact p/q half-leg module data; §5.4 shows the chain-level "connector
block cancels" splitting is false (2/16 classes); §5.5 gives the geometric
2-fold-cover reformulation and rules out the module-isomorphism route
(`HF(M_P,M_Q)=0 ≠ V_t^2 HF(R0,R0)`); §5.6 gives the graded half-space
dimensions `dim H_A(aw)=u_r(aw+1)`, `dim H_B(aw)=u_r(aw-1)`, `dim H(aw)=sum`
(1052/1052 blocks over 62 probes × 2 pairs, `08`) and **retracts** the earlier
direct-sum claim `H = H_A ⊕ H_B` (`A+B=H` only 712/1052; overlap/codim
(1,1)/(2,2)/(3,3)); §5.7 states (L) precisely via the resolution definition from
`[PQMod]` and gives two worked examples of the resolution matching (`pq=1/1`,
`pq=1/2`, `09`): extreme resolutions are termwise lifts, middle blocks have an
`A∩B` overlap class and a `mixed` cokernel class; §5.8 verifies the
single-curve and pair identities in the other two balanced weightings
(`w_V, w_D`): 273/273 across `w_H, w_V, w_D` (`10_weightings_check.py`); the
general-`p/q` proof remains open.

**Scope:** `v_s ≠ v_w`, `p/q ≠ s` with `v_{p/q} ≠ v_w`, `HF` in the same
centered normalization as `proof_attack_final6/h3b_halfwidth_proof/09_verify_all_h3b_proof.py`.
The single-curve/pair identities (1),(2) are checked in all three balanced
weightings (`10_weightings_check.py`); the half-space graded dimensions (3) and
the resolution-level worked examples are for `w_H = (1,-1,-1,1)`.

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
   a non-obvious chain homotopy equivalence.  §5.6 gives the graded half-space
   dimensions `dim H_A(aw)=u_r(aw+1)`, `dim H_B(aw)=u_r(aw-1)`, `dim H(aw)=sum`
   (1052/1052 blocks over 62 probes), but the direct-sum claim `H=H_A⊕H_B` is
   **retracted** (overlap/codim (1,1)/(2,2)/(3,3) in 340/1052 blocks); the
   general-`p/q` proof and the structure of the overlap remain open.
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

### 5.6 Half-space graded dimensions at `s = 1/0` (CORRECTED; direct-sum claim retracted)

Let `M_P` be the type D module of `i_1(1/0;P)` (connectors 0,3; leg A 1,2 with
`aw=-1`; leg B 4,5 with `aw=+1`), and let

- `H_A` = span of homology classes having a cycle representative supported on
  `y ∈ {0,1,2,3}` = `{connectors 0,3} ∪ {leg A (aw=-1)}`;
- `H_B` = span of homology classes having a cycle representative supported on
  `y ∈ {0,3,4,5}` = `{connectors 0,3} ∪ {leg B (aw=+1)}`.

**Verified** (`06_half_complex_split.py`, 7 probes; `07_half_split_broad.py`,
30 probes × 2 pairs = 444 `aw`-blocks; `08_half_split_large.py`, 62 probes × 2
pairs = 1052 `aw`-blocks; all `EXIT = 0`):

\[
  \dim H_A(\mathrm{aw}) = u_r(\mathrm{aw} + 1),\qquad
  \dim H_B(\mathrm{aw}) = u_r(\mathrm{aw} - 1),
\]
\[
  \dim H(\mathrm{aw}) = u_r(\mathrm{aw}+1) + u_r(\mathrm{aw}-1)
  = (u+u^{-1})\,u_r(\mathrm{aw}),
\]
in **444/444** tested blocks (`07`) and **1052/1052** tested blocks (`08`:
`p ∈ {±1,±3,±5,±7,±9,±11}`, `q ∈ {1,...,6}`, `gcd(|p|,q)=1`, 62 probes, both
pairs).  So the two shifted copies of `u_r` exist as graded subspaces of the
right dimensions, with no exceptions in the tested range.

**Correction.**  An earlier version of `06` (commit `2b36080`) claimed the
stronger direct-sum statement `H = H_A ⊕ H_B` (with `A+B=H` in every block).
That was an artifact of a coordinate-mapping bug: cycles were mapped to global
generator indices instead of `ids` positions.  After the fix the direct sum
fails: `A+B = H` only in **312/444** blocks (`07`; `08`: **712/1052**); the
distribution of
`(overlap, codim) = (dim(H_A∩H_B), dim H - dim(H_A+H_B))` is
`(0,0): 312`, `(1,1): 116`, `(2,2): 16` (`07`), and
`(0,0): 712`, `(1,1): 292`, `(2,2): 24`, `(3,3): 24` (`08`).  Hence
**`H = H_A ⊕ H_B` is retracted**: the two half-spaces overlap and their sum is
not all of `H` (note `overlap = codim` automatically because
`dim H_A + dim H_B = dim H`).

**Interpretation.**  The shifted copies `u^{-1}u_r` and `u^{+1}u_r` are present
as *graded subspaces* of the homology, but they are not independent direct
summands; the shared connectors produce a nontrivial overlap/mixing.  This is
consistent with the geometric picture (§5.5): the two sheets of the 2-fold
cover carry the two shifts, while the connectors (switch arcs) are exactly the
mixing mechanism.  The general-`p/q` proof of the graded-dimension statement
(1052/1052 finite evidence over 62 probes) and the identification of the
overlap/cokernel remain open.

### 5.7 Precise form of the local grading lemma (L) from the resolution definition

The full source of the companion paper `[PQMod]` (`arXiv:1712.05050v3`) and of
`[Zib23]` (`arXiv:1909.04267v2`) were extracted to a temporary directory for
this check (not committed).  **Source references verified** against the
e-print extractions (labels are authoritative; line numbers are from these
versions):

| reference | e-print file:line | exact line |
|---|---|---|
| Definition 5.1 (`def:ImmersedCurveInvariantspqMod`) | `sections/PeculiarModulesAsCurves.tex:5` | `\begin{definition}\label{def:ImmersedCurveInvariantspqMod}` |
| `def:resolution` | `sections/Classification.tex:1762` | `\begin{definition}\label{def:resolution}` |
| `def:gradingVIAresolution` | `sections/Classification.tex:1811` | `\begin{definition}\label{def:gradingVIAresolution}` |
| `def:intro:curves` (`[Zib23]`) | `sections/Intro.tex:74` | `\begin{definition}\label{def:intro:curves}` |

**Reproduce independently** (no e-print files are committed to the repo):

```bash
# [PQMod] arXiv:1712.05050v3
curl -L -o 1712.05050v3.tar.gz https://arxiv.org/e-print/1712.05050v3
# sha256: C6673F3FEF0A6EF6C4C3779488FD93F6D3D3ABFE2D014D3932D81692C6678CC5
tar -xzf 1712.05050v3.tar.gz
grep -n 'label{def:ImmersedCurveInvariantspqMod}' sections/PeculiarModulesAsCurves.tex   # -> 5
grep -n 'label{def:resolution}' sections/Classification.tex                              # -> 1762
grep -n 'label{def:gradingVIAresolution}' sections/Classification.tex                    # -> 1811

# [Zib23] arXiv:1909.04267v2
curl -L -o 1909.04267v2.tar.gz https://arxiv.org/e-print/1909.04267v2
# sha256: B1EB0EE673AECA33E8297D6844B8AC76200EEAB827793B944A91302981186EBA
tar -xzf 1909.04267v2.tar.gz
grep -n 'label{def:intro:curves}' sections/Intro.tex                                     # -> 74
```

Quoted anchors (from the extractions):
- `PeculiarModulesAsCurves.tex` (line 5 and line 8): Definition
  `def:ImmersedCurveInvariantspqMod`; line 8 contains "the **Alexander grading
  of a curve** is an Alexander grading $A$ of intersection points of the curve
  with the four arcs ... such that if $x$ and $y$ are joined by a curve segment
  corresponding to an algebra element $p^s_t\in\Ad$ from $x$ to $y$,
  $A(y)-A(x)+A(p^s_t)=0$. The Alexander grading on the Lagrangian intersection
  Floer homology of two bigraded curves is defined ... via the Alexander
  grading of resolutions of intersection points, see Definitions
  `def:resolution` and `def:gradingVIAresolution`."
- `Classification.tex` lines 1762–1768: Definition `def:resolution`; condition
  (1) "the restriction of $\gamma$ to $[0,\frac{1}{2}]$ is a path on $C$ from a
  dot $\bullet(s,i)$ to $x$ ..."; condition (2) "the restriction of $\gamma$
  to $[\frac{1}{2},1]$ is a path on $C'$ from $x$ to a dot $\bullet(s',i')$ ...";
  condition (3) "$\gamma$ turns left at the intersection point $x$".
- `Classification.tex` lines 1811–1813: Definition `def:gradingVIAresolution`;
  "We endow $\LagrangianFC(C,C')$ with a **$\delta$-grading** by defining the
  $\delta$-grading of any intersection point to be the $\delta$-grading of its
  resolution."

The definitions are:

- **Definition 5.1** (`def:ImmersedCurveInvariantspqMod`): the Alexander grading
  on a curve assigns to intersection points with the four parametrizing arcs
  values such that `A(y) - A(x) + A(p^s_t) = 0` for a curve segment labelled
  `p^s_t` from `x` to `y`; the Alexander grading on `HF` is defined via
  **resolutions of intersection points**.
- **`def:resolution`** (`Classification.tex` §4.5): for an intersection point
  `x` of two curves `C, C'` in pairing position, the resolution `φ(x)` is the
  sum (mod 2) of paths from a dot on `C` to `x` and from `x` to a dot on `C'`
  that turn left at `x` and follow the orientations; each path is labelled
  `p^s_{s'}`.
- **`def:gradingVIAresolution`** (`Classification.tex` §4.5): the (δ-, and
  similarly Alexander) grading of an intersection point is the grading of its
  resolution.
- **`def:intro:curves`** (`[Zib23]`, Introduction): a rational curve
  `Rat(s)` lifts to a straight line of slope `s` avoiding the lattice points;
  an irrational curve `Irr_n(s; i_1, i_2)` lifts to a small push-off of the
  line through the two punctures which intersects the line only in the marked
  intervals (every `2n`-th one), each exactly once.  For `n=1` this is the
  stadium of §5.5: the two long legs are the two sides of the push-off, and
  the connectors are the crossings of the marked intervals.

Hence for an intersection `x` of `C = r(p/q)` with `C'`:

\[
  A(x) \;=\; A(\varphi(x))
  \;=\; \sum_{\text{components } \alpha}
     \Bigl( A(\mathrm{dot}'_\alpha) - A(\mathrm{dot}_\alpha)
            + A\bigl(p^{s_\alpha}_{t_\alpha}\bigr) \Bigr),
\]
where the sum runs over the (at most two) components of the resolution and
`A(p^s_t)` is the sum of the weights `w_i` of the punctures enclosed by the
path (the `alg_alex`·w term used in all computations).

**Precise local lemma (L).**  Let `x` be an intersection of `r(p/q)` with
`r(1/0)`, and let `x_+`, `x_-` be its two lifts to the two sheets of
`i_1(1/0;P)` (equivalently the two intersections of `r(p/q)` with the
`+ε` and `-ε` long legs).  Then

\[
  A(x_+) - A(x_-) \;=\; 2 .
\]

**What must be checked line by line.**  Insert the resolutions `φ(x_±)` into
the formula above and compare term by term:
1. the target dots on the two sheets carry the two `aw` values `∓1`
   (`03_leg_halves.py`), contributing the constant `2`;
2. the source dots on the probe and the path labels `p^s_t` must be matched
   under the deck transformation `ι` (the two lifts lie on `L` and `ιL`, on
   opposite sides of the grid line `x=0`); the path contributions around the
   shared connectors are the weights of the punctures along the connector
   labels (`q^3`, `p^1`, ...; cf. §5.3), which is where the earlier naive
   "sum of puncture weights of the pair" failed;
3. the at-most-two components of each resolution must be paired consistently.

**Worked example `pq = 1/1` (resolution-level matching).**  The stable
resolutions of `(r(1/1), r(1/0))` and `(r(1/1), M_P)` are (raw `aw`; the
`s`-support is the set of probe generators `x` used):

| resolution | raw `aw` | support (x's) |
|---|---|---|
| `ρ_A` (for `r(1/0)`) | `-2` | `x ∈ {1,2,3}` |
| `ρ_B` (for `r(1/0)`) | `0` | `x ∈ {0,1,3}` |
| `σ_1` (A-half) | `-3` | `x ∈ {1,2,3}` |
| `σ_2` (A-half) | `-1` | `x ∈ {0,3}` |
| `σ_3` (B-half) | `-1` | `x ∈ {0,1,2,3}` |
| `σ_4` (B-half) | `+1` | `x ∈ {0,1,3}` |

Here `H_A = span{σ_1, σ_2}` (classes with representatives supported on
`{connectors 0,3} ∪ {leg A}`), `H_B = span{σ_3, σ_4}` (representatives on
`{connectors 0,3} ∪ {leg B}`), and `u_r = span{ρ_A, ρ_B}`.  The shift
assignment is:

- lifts of `ρ_A` (`raw -2`): `σ_1` (`raw -3`, shift `-1`, A-sheet) and
  `σ_3` (`raw -1`, shift `+1`, B-sheet) — `A(σ_3) - A(σ_1) = 2`;
- lifts of `ρ_B` (`raw 0`): `σ_2` (`raw -1`, shift `-1`, A-sheet) and
  `σ_4` (`raw +1`, shift `+1`, B-sheet) — `A(σ_4) - A(σ_2) = 2`.

This is the first explicit instance of the term-by-term statement
`A(x_+) - A(x_-) = 2`.  Note that `h_σ` supports need not contain the
`ρ`-support (`σ_2` uses `x ∈ {0,3}` while `ρ_B` uses `{0,1,3}`), so the
matching is by the half (A/B) and the graded shift, not term by term in the
same `x`; the general proof has to explain this.

**Second worked example `pq = 1/2` (`09_pq12_matching.py`, `EXIT = 0`).**
Here `u_r = HF(r(1/2), r(1/0))` has raw classes `-4:1, -2:2, 0:1`, and
`u_i = HF(r(1/2), M_P)` has `-5:1, -3:3, -1:3, +1:1`.  The stable classes are
canonically reduced mod boundaries and classified by half membership:

| raw `aw` | `H` | `A` | `B` | `A+B` | overlap | codim | class types (`P`) |
|---|---|---|---|---|---|---|---|
| `-5` | 1 | 1 | 0 | 1 | 0 | 0 | `A-only` |
| `-3` | 3 | 2 | 1 | 2 | 1 | 1 | `A&B`, `mixed`, `A-only` |
| `-1` | 3 | 1 | 2 | 2 | 1 | 1 | `B-only`, `A&B`, `mixed` |
| `+1` | 1 | 0 | 1 | 1 | 0 | 0 | `B-only` |

The shift matching is again by half and graded shift:
- `A`-classes at `aw` are the lifts of `u_r` classes at `aw+1`
  (`-5 ← -4`, `-3 ← -2` (2 classes), `-1 ← 0`);
- `B`-classes at `aw` are the lifts of `u_r` classes at `aw-1`
  (`-3 ← -4`, `-1 ← -2` (2 classes), `+1 ← 0`).

Concretely, the extreme classes are **termwise parallel** to the `u_r`
classes:
- `A-only` at `-5`: `(x=2,y=2,0p1)+(x=3,y=1,3e0)+(x=4,y=0,2q2)`, a lift of
  `u_r(-4) = (x=2,y=1,0p1)+(x=3,y=0,3e0)+(x=4,y=1,2q1)` with the same probe
  generators `x ∈ {2,3,4}`;
- `B-only` at `+1`: `(x=0,y=5,1e0)+(x=1,y=0,2p2)+(x=5,y=4,0q1)`, a lift of
  `u_r(0) = (x=0,y=1,1e0)+(x=1,y=0,2p1)+(x=5,y=0,0q1)` with the same
  `x ∈ {0,1,5}`.

In the middle blocks (`aw = -3`, `-1`) the resolutions mix: there is one
class in `A ∩ B` (e.g. at `-3`: `(x=2,y=5,0p1)+(x=3,y=0,3p1)`), one `mixed`
class outside `A+B` (e.g. `(x=1,y=2,2q1)+(x=2,y=3,0e0)+(x=3,y=4,3e0)+(x=4,y=5,2q1)`),
and one class in only one of `A`, `B`.  This is the explicit mechanism behind
`overlap = codim = 1` at `pq = 1/2`: the `A`- and `B`-lifts of the two
`u_r(-2)` classes are not four independent classes — one pair collides in
`A ∩ B` and one `mixed` class appears outside `A + B`.  For pair `Q` the same
dimension table holds, with the class types permuted (e.g. at `-3`:
`A-only`, `A&B`, `mixed`; at `-1`: `A&B`, `mixed`, `B-only`).

The aggregate consequence is verified (`07_half_split_broad.py`: graded
dimensions `444/444`; `08_half_split_large.py`: `1052/1052`; `01`:
single-curve identity `232/232`); the term-by-term
resolution matching for general `p/q` is the remaining open step.  The two
worked examples show what a general proof must explain: the extreme
resolutions are termwise lifts, while the middle blocks have the `A∩B`
overlap and the `mixed` cokernel class.  It is a
finite combinatorial statement about the explicit curves, but it requires a
uniform description of the resolution components (source/target dots and path
labels) for arbitrary slope, which is not yet written.

### 5.8 Other balanced weightings: `w_V` and `w_D` (sanity check)

`01`, `06`–`09` were run in `w_H`.  `10_weightings_check.py` (`EXIT = 0`,
~14 s) repeats the single-curve/pair check of `01` in
`w_V = (1,1,-1,-1)` and `w_D = (1,-1,1,-1)` (and re-runs `w_H`), for
admissible slopes/probes: the admissibility condition is
`vec2(p,q) = (q mod 2, p mod 2) ≠ VW[w]`; inadmissible pairs fail
`check_curved_undirected` (the known out-of-scope grading mismatch) and are
excluded.  Per weighting: 5 admissible slopes, 7 admissible probes (parallel
pairs excluded), `n ∈ {1,2,3}`.

| weighting | cases | `u_P = n(u+u^{-1})u_r` | `u_Q = n(u+u^{-1})u_r` | `u_P = u_Q` | pair identity |
|---|---|---|---|---|---|
| `w_H` | 90 | 90/90 | 90/90 | 90/90 | 90/90 |
| `w_V` | 90 | 90/90 | 90/90 | 90/90 | 90/90 |
| `w_D` | 93 | 93/93 | 93/93 | 93/93 | 93/93 |
| total | 273 | 273/273 | 273/273 | 273/273 | 273/273 |

So the single-curve and pair identities are not `w_H`-specific; the
half-space graded dimensions (3) and the worked examples remain `w_H`-only.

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
- `06_half_complex_split.py` — half-space graded dimensions at `s=1/0`
  (`EXIT = 0`; corrected): `dim H_A(aw)=u_r(aw+1)`, `dim H_B(aw)=u_r(aw-1)`,
  `dim H(aw)=sum`, 7 probes × 2 pairs; **retracts** the direct-sum claim
  `H=H_A⊕H_B` (coordinate-mapping bug in the first version; `A+B=H` only in
  72/102 blocks).
- `07_half_split_broad.py` — same corrected check on 30 probes × 2 pairs
  (444 `aw`-blocks, `EXIT = 0`): graded dimensions 444/444; `A+B=H` in
  312/444; `(overlap,codim)` = `(0,0):312, (1,1):116, (2,2):16`.
- `08_half_split_large.py` — large-sample check: 62 probes × 2 pairs
  (`p ∈ {±1,±3,±5,±7,±9,±11}`, `q ∈ {1,...,6}`, `gcd=1`; 1052 `aw`-blocks,
  `EXIT = 0`): graded dimensions 1052/1052, no exceptions; `A+B=H` in
  712/1052; `(overlap,codim)` = `(0,0):712, (1,1):292, (2,2):24, (3,3):24`.
- `09_pq12_matching.py` — second worked example `pq = 1/2`: prints canonical
  stable resolutions of `u_r` and `u_i` for both pairs, classifies each `u_i`
  class as `A-only`, `B-only`, `A&B` or `mixed`, and checks the shifted
  dimensions (`EXIT = 0`).
- `10_weightings_check.py` — single-curve/pair identity check in all three
  balanced weightings (`w_H, w_V, w_D`): 273/273 cases (`EXIT = 0`, ~14 s),
  admissible slopes/probes only (`vec2 ≠ VW[w]`).
- `[PQMod]` source (`arXiv:1712.05050v3`) — extracted to a temporary directory
  for §5.7 (`def:ImmersedCurveInvariantspqMod` = Definition 5.1;
  `def:resolution`, `def:gradingVIAresolution` in `Classification.tex` §4.5);
  not committed.
- Related: `v9_deep_structure/proof_attack_final6/h3b_halfwidth_proof/09_verify_all_h3b_proof.py`
  (Test 4, pair identity), `REPORT.md` there (H3b-2 sketch);
  `proof_attack_final3/lemma3_c0_and_rk_4n/REPORT.md` (bigon-free proof and
  double-cover counts).
