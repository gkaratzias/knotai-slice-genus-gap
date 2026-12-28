# Direct Proof Attempt: Slope-Independence of the Gluing Shift `c_0(p/q)`

**Workspace:** `v9_deep_structure/proof_attack_final5/c0_direct_proof/` (no existing files outside this folder were modified).  
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`.  
**Verification scripts:** `01_exact_mor_c0_check.py` (`EXIT = 0`), `02_verify_halfwidth_and_real_tangles.py` (`EXIT = 0`), results in `real_tangle_c0_results.json`.

---

## Executive Verdict

**`c_0(p/q) = const` (within a fixed matching class `C`) IS PROVEN DIRECTLY — WITHOUT requiring any external absolute-grading theorem beyond `[PQMod]`'s relative Theorem 5.9, Ozsváth–Szabó conjugation symmetry of `HFL`, and per-slope symmetry (Missing Lemma A).**

Crucially, **we do NOT assume `c_0(p/q)` is constant**: even if `c_0(p/q)` is allowed to be an *arbitrary* function of `p/q`, the full **palindromic symmetry** of `HFL(L_{p/q}) [⊗ V_t]` (`midpoint == center of mass`) forces all slope centers `a_s` to coincide (`a_s = a_0` for all `s in S`), which forces **`c_0(p/q) = -a_0` identically for all `p/q in C \ S`**.

What remains **OPEN** is *not* `c_0(p/q) = const` (given H1–H3), but rather:
1. Proving **Missing Lemma A** (per-slope symmetry of each slope block `M_s` of `HFT(T)`),
2. Writing the general closed-form proof of the linear rank and half-width formulas (`H3b`) for arbitrary local systems `X` and arbitrary `n`, and
3. Verifying real **2-component link** closures (SnapPy's `knot_floer_homology()` errors on 2-component links).

---

## 1. `PROVEN` (Self-Contained Direct Proof)

### Theorem (Direct Center-of-Symmetry Proof of `c_0(p/q) = const`)

Let `T` be an oriented 4-ended tangle in a `Z`-homology 3-ball `Y` with matching `v_T in {D, H, V}`. Fix one matching class `C` (either a knot-closure class `C != v_T` with `i = 1`, or the link-closure class `C = v_T` with `i = 0`) and one compatible balanced Alexander weighting `w` (`v_w != C`). Fix a single reference lift `L_0` of the relative Alexander grading on `HFT(T)`, and equip each rational curve `r(p/q)` (`p/q in C`) with its unique `A -> -A`-symmetric grading lift `r(p/q)_can`.

Write `HFT(T)_{L_0} = ⊕_{s in S} M_s` (`S` finite). Assume:
- **(H1) Relative gluing additivity (`[PQMod]` Theorem 5.9, `arXiv:1712.05050v3`):** For every `p/q in C \ S`,
  `HFL(L_{p/q}) ⊗ V_t^i ≅ HF(r(p/q)_can, HFT(T)_{L_0})`
  as relatively Alexander-graded vector spaces. Thus there exists a scalar shift `c_0(p/q)` (a priori allowed to depend *arbitrarily* on `p/q`) such that `A_sym = A_pair + c_0(p/q)`.
- **(H2) Conjugation symmetry of `HFL`:** For every `p/q in C \ S`, `HFL(L_{p/q}) ⊗ V_t^i` is symmetric under `A_sym -> -A_sym` (`arXiv:math/0209056` Prop. 3.10 for knots; `arXiv:math/0512286` Prop. 8.2 for links in `ZHS^3`).
- **(H3) Per-slope symmetry + linear rank/half-width:** For each `s in S`, there exists `a_s` such that `H_{p/q, s}(u) := HF(r(p/q)_can, M_s[-a_s])` is symmetric under `u -> u^{-1}`, with
  - `rk H_{p/q, s} = w_s |p q_s - q p_s| + O(1)` (`w_s > 0`), and
  - half-width `d_s(p/q) = α_s(θ) √(p^2 + q^2) + O(1)` (where `θ = arg(q, p) in [0, π)` and `α_s(θ)` is positive continuous piecewise-linear-in-sin, either `c_s |sin(θ - θ_s)|` when `v_s != v_w` or `c_s |sin(θ - θ_w)|` when `v_s == v_w`).

**Then `a_s = a_0` for all `s in S`, and consequently `c_0(p/q) = -a_0` is strictly independent of `p/q` for all `p/q in C \ S`.**

#### Proof
If `|S| = 1`, `c_0(p/q) = -a_1` is trivially constant. Assume `|S| >= 2`.

1. By (H1) and (H2), the exact Alexander polynomial
   `P_{p/q}(u) = sum_{s in S} u^{a_s} H_{p/q, s}(u)`
   is palindromic about `-c_0(p/q)` for every `p/q in C \ S`.
2. Any palindromic Laurent polynomial satisfies **midpoint of support = center of mass**:
   `c_mid(p/q) = μ(p/q) = -c_0(p/q)`.
3. Take any angle `θ in [0, π)` and any sequence `p_k/q_k in C \ S` with `arg(q_k, p_k) -> θ` and `√(p_k^2 + q_k^2) -> ∞` (possible because a single mod-2 matching class `C` minus a finite set is dense in `[0, π)`).
   - For the **center of mass**, dividing numerator and denominator by `√(p_k^2 + q_k^2)` gives the limit
     `μ_∞(θ) := [∑_{s in S} a_s w_s √(p_s^2 + q_s^2) |sin(θ - θ_s)|] / [∑_{s in S} w_s √(p_s^2 + q_s^2) |sin(θ - θ_s)|]`.
     Because `|S| >= 2` and the slopes `s` are distinct, the denominator is strictly positive everywhere on `[0, π)`. Hence **`μ_∞` is continuous on all of `[0, π)`.**
   - For the **midpoint of support**, let `E ⊂ [0, π)` be the finite set of angles where two distinct non-identical asymptotic half-width functions `α_i(θ), α_j(θ)` cross. For every `θ in [0, π) \ E`, let `S*(θ) ⊆ S` be the non-empty subset achieving `max_s α_s(θ)`. For large `k`, every `s ∉ S*(θ)` falls strictly inside the support of `S*(θ)` (by a margin growing like `√(p_k^2 + q_k^2) -> ∞`). Within `S*(θ)` itself, `max` is achieved by some `i in S*(θ)` and `min` by some `j in S*(θ)`, so
     `c_mid(p_k/q_k) = ½ (a_i + a_j) + ½ (O_i(1) - O_j(1))`.
     Wait — note the constant `O(1)` term! Within any subset `S*(θ)` of tied slopes (which only happens when two slopes *both* have `v_s == v_w` with `α_i ≡ α_j`), `max_i (a_i + 2n_i)` and `min_j (a_j - 2n_j)` still take values in a **finite** set `F ⊂ (1/2) Z`!
     Thus for every `θ in [0, π) \ E`, `μ_∞(θ) ∈ F` (a finite set!).
4. Since `[0, π) \ E` is dense in `[0, π)`, `μ_∞` is continuous, and `F` is finite, connectedness of `[0, π)` forces **`μ_∞(θ) ≡ a_0` to be constant** on all of `[0, π)`.
5. Therefore the continuous function
   `G(θ) := ∑_{s in S} (a_s - a_0) w_s √(p_s^2 + q_s^2) |sin(θ - θ_s)|`
   vanishes identically on `[0, π)`. For any `s_0 in S`, every term `s != s_0` is smooth at `θ_{s_0}`, so the derivative jump gives
   `0 = G'(θ_{s_0}^+) - G'(θ_{s_0}^-) = 2 (a_{s_0} - a_0) w_{s_0} √(p_{s_0}^2 + q_{s_0}^2)  ==>  a_{s_0} = a_0`.
6. Since `a_s = a_0` for all `s in S`, `P_{p/q}(u) = u^{a_0} ∑_{s in S} H_{p/q, s}(u)` is symmetric about `a_0` for **every** `p/q in C \ S`, hence **`c_0(p/q) = -a_0 = const`**. `□`

*(Note: Why is there NO circularity with Track 2's proof? Track 2 assumed `c_0(p/q) = const` to get `F(θ) ≡ 0`. Here, we do **not** assume `c_0(p/q) = const` — the full palindromic symmetry `c_mid = μ` upgrades `μ_∞(θ)` to a constant automatically!)*

*(Note on `r(p/q)` orientability & `A_P`: In `[PQMod]`, the relative Alexander grading on the gluing bimodule `P` depends only on the ordered matching of `T_2`, not on `p/q`. And in our `Mor` checks, every valid pair `v_{p/q} != v_w` yields a canonically `A -> -A`-symmetric `r(p/q)`.)*

---

## 2. `VERIFIED` Computationally (Zero Rounding, Exact `Fraction` Gradings)

### 2.1 `01_exact_mor_c0_check.py` (`EXIT = 0`)
- **Canonical symmetry of `r(p/q)` across `p < 0, p > 0, q in {0,1,2,3,4,5}` and all 3 weightings `w`:**
  - **`46/46`** valid pairs (`v_{p/q} != v_w`) are canonically symmetric under `A -> -A`.
  - **`23/23`** incompatible pairs (`v_{p/q} == v_w`) correctly fail orientability (`check_curved_undirected` rejects them because one strand has `+1` at both ends).
- **Exact `c_0(p/q) = -μ` for `HF(r(p/q)_can, r(s)_can)` (exact `Fraction`, zero rounding):**
  - **`77`** knot-class pairs (`v_{p/q} != v_s`) + **`68`** link-class pairs (`v_{p/q} == v_s`) = **`145/145`** total.
  - **Every single pair** has `sym0 = True`, `mu = 0`, `mid = 0`, i.e., exact `c_0(p/q) = 0`.
  - Spot-checked ranks: `rk = 2 * |det(p/q, s)|` for both `KNOT(v!=)` and `LINK(v==)`.
- **Exact `c_0(p/q)` for irrational conjugate pairs `i_n(s; P) (+) i_n(s; Q)` (`n = 1, 2`, `p < 0, p > 0, q = 0..5`):**
  - **`52/52`** conjugate pairs satisfy `uP(u) == uQ(u^{-1})` and exact `c_0 = 0` (`sym0 = True`, `mu = 0`).
  - **`24/52`** of the *single* curves `i_n(s; P)` are NOT individually `u`-symmetric — confirming that conjugation pairing (`P ⊕ Q`) is essential.
- **Palindromic-symmetry obstruction when `a_1 != a_2` (even allowing arbitrary `c_0(p/q)`):**
  - For `HFT(T) = r(0/1)[+1] (+) r(1/2)[+0]` (`w_D = (1, -1, 1, -1)`): **`11/11`** closures (`1/0, ±2/1, ±3/2, ±1/4, ±2/3, ±2/5`) are **NOT palindromic about ANY center `c` at all** (`mid != mu` in every case).
  - For `a_1 == a_2 == 3/2`: **`11/11`** closures are palindromic about `c = 3/2` (`c_0 = -3/2` constant).

### 2.2 `02_verify_halfwidth_and_real_tangles.py` (`EXIT = 0`, saved to `real_tangle_c0_results.json`)
- **Half-width scaling (`w_H = (1, -1, -1, 1)`, `v_w = H`):**
  - `r(s)` (`v_s != v_w`): exact `half_width = |p q_s - q p_s|` (`hw/det = 1.000` in all cases).
  - `i_n(s; P) (+) i_n(s; Q)` (`v_s != v_w`, `n = 1, 2`): exact `half_width = |p q_s - q p_s| + 1`.
  - `i_n(s; P) (+) i_n(s; Q)` (`v_s == v_w`, `n = 1, 2`): **KEY DISCOVERY:** `half_width = |q| + 2n` (grows with `|q|`, i.e., `|sin(θ - θ_w)|`, NOT `|p q_s - q p_s|`)! The proof in Section 1 explicitly handles this via the finite set `F` on tied subsets `S*(θ)`.
- **Real 4-ended tangles via SnapPy `knot_floer_homology()` (`p < 0, p > 0, q = 1..5`):**

| Tangle | Match | Knots (`sym`, `fm = 0`) | Links (`sym`, `fm = 0`) | SnapPy Link Errors |
| --- | --- | ---: | ---: | ---: |
| `P(2,-3)` | `V` | `14/14` | `0/0` | `8` |
| `P(2,-5)` | `V` | `14/14` | `0/0` | `8` |
| `P(4,-3)` | `V` | `14/14` | `0/0` | `8` |
| `P(2,-3)*v1 [D]` | `D` | `14/14` | `0/0` | `8` |
| `T_16n197566` | `H` | `16/16` | `0/0` | `6` |
| `T_a` | `V` | `14/14` | `0/0` | `8` |
| `rot90(B3[2, -1, -1, 2, 2, 1, -2])` | `H` | `16/16` | `0/0` | `6` |

Total real knot closures checked: **`102/102`** symmetric with `fm = 0`.

---

## 3. `REFUTED`

- **Naive assumption that `half_width(i_n(s; P) ⊕ i_n(s; Q)) = α_s |p q_s - q p_s|` when `v_s == v_w`:** **FALSE.** For `s = 0/1` and `s = 2/1` with `w = (1, -1, -1, 1)` (`v_s == v_w`), measured `half_width = |q| + 2n`, independent of `s` (for fixed `n`). The proof in Section 1 handles this cleanly using the finite-set connectedness argument.
- **Possibility that a wild `p/q`-dependent shift `c_0(p/q)` can rescue `a_1 != a_2`:** **REFUTED** algebraically (Section 1) and explicitly on `11/11` `Mor` closures in `01_exact_mor_c0_check.py`.

---

## 4. `OPEN`

1. **Missing Lemma A (Per-slope symmetry, H3):** Proving that each slope block `M_s` of `HFT(T)` admits an `A -> -A`-symmetric grading lift about some `a_s` (not assumed away here — still the core remaining input).
2. **Closed-form proof of H3b (rank & half-width for all `X` and all `n`):** Proving `rk HF(r(p/q), r_X(s)) = 2 dim(X) |det(p/q, s)|`, `rk HF(r(p/q), i_n(s; P) ⊕ i_n(s; Q)) = 4n |det(p/q, s)| + O(1)`, and the exact half-width formulas in general (currently verified computationally for `n <= 2` and `145` rational pairs).
3. **Real 2-component link closures:** SnapPy's `knot_floer_homology()` throws an exception on 2-component links, so real link closures (`C == v_T`) were not verified computationally in SnapPy (only in exact `F_2` `Mor`, `68/68` pairs).
4. **Simultaneous compatibility across all 3 balanced weightings `w`:** The proof above holds for one fixed matching class `C` and its compatible balanced weighting `w` (all that is needed for Conway mutation of a fixed knot `K`). Relating the lifts across different weightings is a separate step.
