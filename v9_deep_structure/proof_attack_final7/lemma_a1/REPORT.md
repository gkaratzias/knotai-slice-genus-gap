# Lemma A.1 — Corrected Full-Reduction Check (Steps 1–3)

**Workspace:** `v9_deep_structure/proof_attack_final7/lemma_a1/`
**Scripts:**
- `01_full_reduction_midpoint.py` — corrected lift / tensor / full cancellation (exit `0`)
- `02_n2_and_set_symmetry.py` — $n=1,2,3$ and reference-block symmetry (exit `0`)
- `03_hf_pairing_obstruction.py` — homology-level attempt and its structural obstruction (exit `0`)

**Supersedes the failing check:** `v9_deep_structure/proof_attack_final6/missing_lemma_a/02_check_Dtau_midpoint_and_tangles.py` (exit `1`).

---

## 1. Diagnosis of the old `02` failure

The old script fed the **Figure 6.1** presentations into the half-twist formula

$$ \mathcal{F}_{34}(\Pi(\tau\gamma)) \cong r_{34}\big(\mathcal{F}_{43}(\Pi(\gamma))\big)\boxtimes \mathcal{D}(\tau). $$

But Figure 6.1 is already a quotient:

| Curve | Figure 6.1 shows |
|---|---|
| $\mathfrak{b}_n = \mathfrak{i}_n(0/1;2,3)$ | $\mathcal{F}_{31}(\Pi(\mathfrak{b}_n))$ |
| $\mathfrak{d}_n = \mathfrak{i}_n(0/1;4,1)$ | $\mathcal{F}_{13}(\Pi(\mathfrak{d}_n))$ |
| $\mathrm{Rat}_X(0/1)$ | $\mathcal{F}_{31}(\Pi(\mathrm{Rat}_X))$ |

Applying $\mathcal{F}_{43}$ (kill $p_4,q_3$) to a module already quotiented by
$\mathcal{F}_{31}$ ($p_3,q_1$) or $\mathcal{F}_{13}$ ($p_1,q_3$) loses arrows and
uses the wrong ideal. Also, the old CHECK C compared $r_1$ under
$w_H=(1,-1,-1,1)$, but $v_{0/1}=H=v_{w_H}$; $r_X(0/1)$ is **not admissible**
under $w_H$ and is not even $Z^4$-gradable over $A_4$.

## 2. Corrected construction

1. **$A_4$ lifts.** The $A_4$ representative of each reference curve is the
   arrow-reversed library module with the Figure 6.1 $Z^4$ gradings
   (`build_bn`, `build_dn`, `build_r0` give the arrow-reversed dual of Fig. 6.1).
   - $\mathcal{F}_{31}$ (for $\mathfrak{b}_1$), $\mathcal{F}_{13}$ (for $\mathfrak{d}_1$)
     and $\mathcal{F}_{31}$ (for $r_1$) reproduce Figure 6.1 arrow-for-arrow
     (6, 6 and 2 arrows).
   - $\mathfrak{b}_n,\mathfrak{d}_n$ lifts are $Z^4$-consistent and their
     grading multisets match the closed formula of `01_check_mcg_pullback` for
     $n=1,2,3$; $\delta$-multisets are $\{-\tfrac12, 0^{4n}, \tfrac12\}$.
   - $r_1$ is $Z^4$-inconsistent (expected: it is only gradable for $v_w\ne H$).
2. $\mathcal{F}_{43}$ (kill $p_4,q_3$) $\to$ tensor with $\mathcal{D}(\tau)$
   $\to$ full cancellation of identity arrows with the peculiar-algebra product
   (junction $p_iq_i=q_ip_i=0$).
3. Output satisfies $d^2=0$ (curvature vanishes in $A_{34}$).

## 3. Results

### Step 1 — module-level midpoints (`01`)

After full cancellation: $\tau(b_1)$ and $\tau(d_1)$ both have **8 generators**
(the old script had 10 vs 8), $\tau(r_1)$ has 4.  Centred $\Phi_w$-multisets
satisfy $r(\tau(\mathfrak{b}_1))=\tau(\mathfrak{d}_1)$ under all three weights.

| Weighting | $\mathrm{mid}(\tau(r_1))$ | $\mathrm{mid}(\tau(b_1))$ | $\mathrm{mid}(\tau(d_1))$ |
|---|---:|---:|---:|
| $w_H$ (inadmissible for $r_1$) | $0$ | $0$ | $0$ |
| $w_V$ | $0$ | $0$ | $0$ |
| $w_D$ | $0$ | $-1/2$ | $+1/2$ |

### Step 2 — $n=1,2,3$ and the correct statement (`02`)

The $w_D$ offset is **not** a contradiction once the lemma is stated for the
reference **block** (the union of the reference curves) rather than for each
curve separately:

- `tau(d_n) = -tau(b_n)` as absolute multisets under **all** weightings;
- hence the pair $\{\tau(b_n),\tau(d_n)\}$ is symmetric about $0$ even when the
  individual midpoints are $\pm m$;
- the full reference block $\{\tau(r_1),\tau(b_n),\tau(d_n)\}$ is symmetric
  about $0$ under all weightings.

This holds for **$n=1,2,3$** and all three weightings; the $w_D$ shift is
$\mp 1/2$ for every $n$ and cancels in the pair.

> **Corrected Lemma A.1.** After pullback by $\rho^{-1}$, the reference set
> $\{\rho^{-1}(r_X(s))\}_X \cup \{\rho^{-1}(b_n),\rho^{-1}(d_n)\}_n$ is
> $r$-invariant (rational curves closed under $X\mapsto X^{-1}$; $b_n,d_n$
> swapped by $r$), hence symmetric about a single centre $c(\rho,w)$ — not
> necessarily individually centred.  The earlier demand that every individual
> $b_n,d_n$ midpoint equal $c$ was too strong.

### Step 3 — general half-twist words

Structural reduction (no word-by-word computation needed for the pairing step):

- Apply Theorem 0.9/6.1 to $T'=\rho(T)$: the reference curves in the $0/1$
  block satisfy $r(\mathfrak{b}_n)=\mathfrak{d}_n$ (or the Case-2 factor
  $(t_b+t_b^{-1})=(t_d+t_d^{-1})$) and $r(\mathrm{Rat}_X)=\mathrm{Rat}_{X^{-1}}$.
  This is a statement about the reference set, independent of the word $\rho$.
- Pulling the unique lift $L'$ back along $\rho^{-1}$ gives one lift $L_s$ on
  $\mathrm{HFT}(T)$.  The pulled-back reference set is the same set with the
  curves replaced by $\rho^{-1}(\cdot)$; since the relation above is used only
  via a single lift and a single weighting, the block centre is $c(\rho,w)$.
- The only induction still needed is the functoriality $\rho^{-1}(r(\gamma)) =
  r(\rho^{-1}(\gamma))$ on the reference set (the conjugation involution
  commutes with the MCG pullback); our generator check for $\tau$ confirms it
  for $n=1,2,3$.  For a general word, $r$ may conjugate $\rho$ to the mirror
  word $r\rho r^{-1}$; this is the precise point to write out in the proof.

Computing a *two-generator* word explicitly requires composing
$\mathcal{D}(\tau)$ twice; the first application lands in $F_{34}$, while the
next one needs an $F_{43}$ input, so one must reconstruct the full $A_4$ module
of $\tau(\gamma)$ (the inverse of $F_{34}$ on curves).  This is the next
technical task; the structural argument above does not require it.

## 4. Step 1 at the homology level — obstruction (`03`)

`D(tau)` outputs a type D structure over the quotient $A_{34}=A_4/(p_3=q_4=0)$,
while the reference modules $r(p/q)$ and the full curves live over $A_4$.
Pairing the $F_{34}$ output directly with $A_4$ modules gives acyclic complexes:

- $\mathrm{HF}(r(1/0),\,b_1\text{ lift}) \ne 0$;
- $\mathrm{HF}(r(1/0),\,\tau(b_1)\text{ output}) = 0$;
- $\mathrm{HF}(\tau(b_1),\tau(b_1)) \ne 0$ and
  $\mathrm{HF}(\tau(b_1),\tau(d_1)) \ne 0$.

So the $F_{34}$ modules are not null; the pairing is simply not defined across
the quotient.  A genuine homology-level midpoint test needs either the full
$A_4$ module of $\tau(\text{curve})$ (inverse of $F_{34}$ on curves) or a
pairing carried out over $A_{34}$.

## 5. Inverse `F_34` → `A_4` (steps 1–3 done for the `τ` generator)

New scripts:
- `04_f34_inverse_invariants.py` — computes `H_*(Mor_{A_34}(M,N))` exactly.
  `A_34` is **finite-dimensional** (16 algebra elements: identity plus `p`-runs
  avoiding `p_3`, `q`-runs avoiding `q_4`), so the Mor complex is finite.
  Since `F_34` is the identity on curves, this Mor homology is an invariant of
  the two curves.
- `05_inverse_f34_identification.py` — identifies the `D(τ)` output modules
  against `F_34` of standard curves `i_n(-1/1; pair)`.
- `06_hf_level_block_symmetry.py` — HF-level check with the reconstructed full
  `A_4` modules.

### 5.1 Identification

`τ` maps slope `0/1` to `-1/1` (matrix `[[1,0],[-1,1]]` on `(q,p)^T`, matching
`H↔D`, `V` fixed).  Comparing the `A_34` Mor-homology invariants of the `D(τ)`
outputs with `F_34(i_n(-1/1; pair))`:

| output | match | rank agreement | u-shift (cand − out) |
|---|---|---|---|
| `τ(b_n)`, `n=1,2` | `i_n(-1/1; pair=0)` = `{2,4}` | exact, all tests | `-1` (`w_H`), `0` (`w_V`), `-(2n-1)` (`w_D`) |
| `τ(d_n)`, `n=1,2` | `i_n(-1/1; pair=1)` = `{1,3}` | exact, all tests | `-1` (`w_H`), `0` (`w_V`), `+(2n-1)` (`w_D`) |

Under `w_H`/`w_V` both pairs match in shape (conjugate curves); `w_D`
**separates** them (`τ(b_n)` matches pair `0`, `τ(d_n)` matches pair `1`),
in agreement with the geometric pair map `{2,3} ↦ {2,4}` (half-twist swaps
punctures `3↔4`).  The modules agree up to a global grading shift, so the
curves coincide.

**Inverse `F_34` on these curves:**
$$\tau(\mathfrak{b}_n) = \mathfrak{i}_n(-1/1;\{2,4\}),\qquad
  \tau(\mathfrak{d}_n) = \mathfrak{i}_n(-1/1;\{1,3\}),$$
with full `A_4` modules `build_in_pq(-1, 1, n, 0)` and `build_in_pq(-1, 1, n, 1)`.
This reconstructs the full `A_4` module of `τ(b_n)`, `τ(d_n)` from the `A_34`
output.

### 5.2 Homology-level check (`06`)

`HF(r(p/q)_can, i_n(-1/1; pair=0) ⊕ i_n(-1/1; pair=1))` (canonical `r`: `aw`
midpoint 0), for `n=1,2`, all three weightings and admissible probes:

- the **pair** is symmetric about a single centre (`sym=True` for every probe);
- `w_V`: `mid(b)=mid(d)=0`, pair centre `0`;
- `w_H`: `mid(b)=mid(d)=1`, pair centre `1` — in the std lift; the global lift
  shift `-1` from §5.1 sends the pair centre to `0` in the `D(τ)` lift;
- `w_D`: `mid(b)=+m`, `mid(d)=-m` (`m = 1,2` for `n=1`, `m = 3,4` for `n=2`,
  probe-dependent), pair centre **`0`**: individual shifts cancel in the pair.

This confirms the block-symmetry resolution at the homology level: the
individual `b/d` supports are shifted by `±m`, the conjugate pair is centred,
and the pair centre matches the reference rational curve after the global
lift normalization.

## 6. Words of length `≥ 2` (`07`, `08`)

`07_second_generator.py` applies `F_43 → D(τ) → full cancellation` to the full
`A_4` modules of `τ^m(b_n)`, `τ^m(d_n)` (starting from `i_n(0/1; pair)` and
continuing from the identified standard curve at each step).  Identification
against `i_n(-m/1; pair)` via the `A_34` Mor invariant:

| `m` | slope | `τ^m(b_n)` | `τ^m(d_n)` | output gens (`n=1`/`n=2`) |
|---:|---|---|---|---|
| 1 | `-1/1` | `i_n(-1/1; pair 0)` (unique) | `i_n(-1/1; pair 1)` (unique) | 8 / 16 |
| 2 | `-2/1` | pair 0 (pair 1 also matches the invariant) | pair 1 | 12 / 24 |
| 3 | `-3/1` | `i_n(-3/1; pair 0)` (unique) | `i_n(-3/1; pair 1)` (unique) | 16 / 32 |

The pair is predicted geometrically by `σ^m({2,3})` / `σ^m({1,4})` with
`σ=(3 4)`; at `m=2` the `A_34` invariant does not separate the conjugate pairs,
the geometric assignment does.

`08_words_hf_symmetry.py` then checks the HF-level statement for `τ^m`,
`m=1,2,3`, `n=1,2`, all three weightings:

- `pair_sym = True` for **every** probe (all 54 checks: 3 weights × 2 values of `n` × 3 values of `m` × 3 probes);
- the pair centre is **independent of the probe** `p/q` for fixed `(n,m,w)`:
  `w_V`: `0`; `w_D`: `0`; `w_H`: `1` for `m=1`, `0` for `m=2,3`;
- individual `b/d` midpoints are shifted by `±m'` and cancel in the pair
  (e.g. `w_D`, `n=1`: `m=1` → `±1`/`±2`, `m=2` → `0`, `m=3` → `±2`;
  `n=2`: `±3`/`±4`, `0`, `0` for `m=1,2,3`).

## 7. General half-twist words and functoriality (`09`)

The four half-twists are conjugates of `τ=(3 4)` by the cyclic rotation `R`:

$$T=\begin{pmatrix}1&0\\-1&1\end{pmatrix},\quad
  S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
  \tau_k=R^k\tau R^{-k},\quad M_k=S^kTS^{-k},\quad \sigma_k=R^k(3\,4)R^{-k}.$$

For a word `ρ` built from `τ_k^{±1}`:
$$\rho(\mathfrak{b}_n)=\mathfrak{i}_n(M_\rho(0/1);\,\sigma(\{2,3\})),\qquad
  \rho(\mathfrak{d}_n)=\mathfrak{i}_n(M_\rho(0/1);\,\sigma(\{1,4\})),$$
the two pairs being the two parallel pairs at the image slope.

`09_general_word_functoriality.py` checks, for **300 random words**:
1. `det M = 1`;
2. the mod-2 action of `M` on the matching classes `{H,V,D}` equals the action
   of `σ` on the three matchings;
3. `σ` maps the matching `{{2,3},{1,4}}` at slope `0/1` to the matching of the
   two pairs at slope `M(0/1)` (pairs computed with `build_in_pq`);
4. `r` (the conjugation swapping the two pairs at a fixed slope) commutes with
   `ρ` on the reference set: `r(ρ(b_n)) = ρ(d_n)`, `r(ρ(d_n)) = ρ(b_n)`.

All 300 words pass.  For the cyclic subgroup these predictions reproduce the
actual `D(τ)^m` computations of `07`:
`m=1`: `-1/1`, pairs `{2,4}`→0, `{1,3}`→1; `m=2`: `-2/1`, `{2,3}`→0, `{1,4}`→1;
`m=3`: `-3/1`, `{2,4}`→0, `{1,3}`→1.

**Functoriality argument.**  At a fixed slope the two pairs `P,P'` form a
matching; a mapping class `ρ` maps matchings to matchings (condition 2/3), so
`σ` sends "the other pair" to "the other pair": `σ(P')=(σ(P))'`.  Hence
`r(ρ^{-1}(P))=ρ^{-1}(r(P))` for the reference pairs, and the `r`-invariance of
the reference set is preserved by any word `ρ`.  This is the general
`ρ^{-1}(r(γ))=r(ρ^{-1}(γ))` needed for Lemma A.1.

## 8. Explicit `D(τ_k)` for the other three half-twists (exploratory)

`10_explicit_generators.py` constructs `D(τ_k)` by cyclic relabeling of `D(τ)`
(arc/site/letter shift by `k`, `r_pair = (3+k,4+k)`, blue quotient kills
`p_{4+k}, q_{3+k}`, red kills `p_{3+k}, q_{4+k}`) and computes the corresponding
`A_{ij}` Mor invariant.

| generator | predicted on `b_1, d_1` | module-level result |
|---|---|---|
| `τ_0` | `-1/1`, pairs `0,1` | matches uniquely |
| `τ_2` | `-1/1`, pairs `1,0` | matches uniquely |
| `τ_1` | `0/1`, pairs `0,1` | `d_1` matches; `b_1` does **not** match any standard curve searched |
| `τ_3` | `0/1`, pairs `0,1` | `b_1` matches; `d_1` does **not** match |
| `τ_2 ∘ τ_0` | `-2/1`, pair `1` (b) / `0` (d) | slope `-2/1` matches (pair ambiguous in the invariant) |

So the naive cyclic relabeling is **not** the geometric conjugation for odd
`k`.  Likely causes: (i) the red-idempotent / new-parametrization naming under
the cyclic symmetry is not a plain `+k`; (ii) the half-twist along arc
`(4,1)`/`(2,3)` may act on slopes by a different integer lift of the same mod-2
matrix than `S T S^{-1}`.  The four-generator `(M,σ)` action of `09` is exact
as a group action; identifying its `k=1,3` generators with the geometric
half-twists remains an optional check.  The general functoriality argument
(`r` commutes with `ρ` on the reference set) does not depend on this
identification: any mapping class maps the "other pair" to the "other pair".

**Convention search (negative, additional).**  Trying every cyclic bimodule
shift `k' ∈ {0,1,2,3}` in `tensor_Dtau_k` against the geometric generator
`(M_k, σ_k)` for `k=1,3`:
- for `b_1`, a match occurs only for `k'=3` (and then ambiguously `[0,1]`, both
  standard pairs match the `A_{ij}` shape);
- for `d_1`, a match occurs only for `k'=1` (again ambiguously `[0,1]`).

No single `k'` makes both `b_1` and `d_1` match for a given `k`, so the naive
cyclic bimodule relabeling is genuinely inconsistent with the geometric
`R`-action; the correct `D(τ_k)` for odd `k` requires re-deriving the cyclic
action on the `A_4` parametrization (arcs/sites and the red/blue quotients),
not merely a shift.  The item remains optional/exploratory; the general
`(M,σ)` action of `09` does not depend on it.

## 9. Status summary

| Item | Status |
|---|---|
| Old `02` failure diagnosed (wrong functor input, inadmissible $w_H$) | done |
| Corrected $A_4$ lifts ($n=1,2,3$, verified against Fig. 6.1 / closed formula) | done |
| Full cancellation + $d^2=0$ | done |
| $n=1,2,3$, reference-block symmetry about $0$ | done |
| Individual $b_n,d_n$ midpoints equal | **false in general** (w_D: $\mp 1/2$); replaced by block statement |
| Inverse $F_{34}$ for $\tau(b_n),\tau(d_n)$ | **done**: $\tau(b_n)=i_n(-1/1;\{2,4\})$, $\tau(d_n)=i_n(-1/1;\{1,3\})$; full $A_4$ modules `build_in_pq(-1,1,n,0/1)` |
| Homology-level check for $\tau$ | **done** (`06`): conjugate pair symmetric; $w_D$ individual shifts $\pm m$ cancel; $w_H$ centre shift matches the global lift |
| $n=2$ homology-level | **done** |
| Words $\tau^m$, $m=1,2,3$ | **done** (`07`, `08`): $\tau^m(b_n)=i_n(-m/1;\text{pair }0)$, $\tau^m(d_n)=i_n(-m/1;\text{pair }1)$; HF pair symmetric, centre probe-independent |
| General words / functoriality | **verified for 300 random words** (`09`): $(M,\sigma)$ action on slopes/pairs, matching compatibility, $r\circ\rho=\rho\circ r$ on the reference set; structural argument written |
| Explicit $D(\tau_k)$ for the other three half-twists | **exploratory** (`10`): `k=0,2` and `τ_2∘τ_0` match; `k=1,3` fail for one curve (cyclic relabeling / slope lift needs care) |
| Full formal proof write-up | open: assemble §5–§8 into the companion Paper B argument (main remaining deliverable) |
| General half-twist words | structural argument; functoriality $r\circ\rho=\rho\circ r$ on the reference set to be written; explicit 2-generator computation needs full $A_4$ lift |
