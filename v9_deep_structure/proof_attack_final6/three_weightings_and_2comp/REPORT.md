# Simultaneous Compatibility Across All 3 Balanced Weightings & Real 2-Component Link Closures

**Workspace:** `v9_deep_structure/proof_attack_final6/three_weightings_and_2comp/` (no files outside this folder were modified).  
**Python venv:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`.  
**Scripts executed (`EXIT = 0`, explicit `assert`s):**
- `00_probe_2comp_tools.py` — tool/package probe for 2-component links
- `01_three_weightings_mor.py` — exact `Fraction`-graded `F_2` `Mor` checks across all 3 balanced weightings
- `02_real_tangles_3classes_and_2comp.py` — 7 real tangles across all 3 matching classes (`102` knots via exact `HFK`, `52` 2-component links via exact Seifert `Δ_L(t)` and Fox `Δ_L(t_1, t_2)`), saved to `real_tangles_3classes_results.json`
- `03_verify_2var_specializations.py` — exact palindromicity check of all `Δ_L(t^a, t^b)` specializations and antisymmetry of Seifert `Δ_L(t)`

---

## Executive Verdict

1. **Simultaneous compatibility across `{w_H, w_V, w_D}` IS RESOLVED algebraically (given `c_0`-constancy from `final5`):**
   For any 4-ended tangle `T` of matching class `C_T` (no closed components), the 3 balanced weightings `{w_H, w_V, w_D}` form an **orthogonal basis** of the 3D balanced-weight space `W_bal = {a ∈ Z^4 : ∑ a_i = 0}` (`w_i · w_j = 4 δ_{ij}`).
   - **Exactly 2** of them (`w_1, w_2`, those with `v_w ≠ C_T`) are compatible with orienting `T`'s two open strands, and they form an **orthogonal basis** of the 2D physical Alexander lattice `w_{C_T}^⊥ ⊂ W_bal`.
   - The two knot-closure matching classes `C_1, C_2` (`≠ C_T`) independently determine the two orthogonal components `a_0^{(w_1)}` and `a_0^{(w_2)}` of **one unique** 2-variable absolute shift `a_0 = (a_0^{(w_1)} / 4) w_1 + (a_0^{(w_2)} / 4) w_2 ∈ w_{C_T}^⊥`. No extra cross-weighting constraint is needed.
   - The **3rd** weighting `w_3 = w_{C_T}` is orthogonal to `span{w_1, w_2}` (`A · w_{C_T} = 0` identically on the 2-strand lattice of `T`) and **cannot** orient any strand of `T` or any rational closure `r(p/q)` with `p/q ∈ C_T`.
2. **Real 2-component link closures (`C == C_T`):**
   - `knot_floer_homology==1.2.3` in `.venv` strictly rejects 2-component links (`ValueError: Only works for knots, this has more components`), and **no Sage, `kht++`, or grid-homology package** is installed.
   - Using **SnapPy `L.seifert_matrix()`** and **exact Fox free calculus on `L.exterior().fundamental_group()`** (with `sympy`, zero Sage), we verified **52/52** real 2-component link closures across all 7 real tangles: **52/52** antisymmetric 1-variable `Δ_L(t)` (`sign = -1`) and **52/52** 2-variable `Δ_L(t_1, t_2)` satisfying Torres symmetry (`Δ(t_1, t_2) = ± t_1^a t_2^b Δ(t_1^{-1}, t_2^{-1})`) with all four tested 1-variable specializations `(t, t)`, `(t, t^{-1})`, `(t, 1)`, `(1, t)` palindromic.
   - **Honesty note:** `Δ_L(t)` and `Δ_L(t_1, t_2)` verify the **Euler characteristic / Alexander polynomial** only — they are **NOT** a substitute for full link Floer homology `HFL`.

---

## 1. `PROVEN` (Algebraic Structure of the 3 Balanced Weightings)

Define in `Z^4`:
- `w_H = (1, -1, -1, 1)` (`v_w = (1, 0)`)
- `w_V = (1, 1, -1, -1)` (`v_w = (0, 1)`)
- `w_D = (1, -1, 1, -1)` (`v_w = (1, 1)`)

1. **Orthogonal basis:** Each `w ∈ {w_H, w_V, w_D}` satisfies `∑ w_i = 0`, `w · w = 4`, and `w_i · w_j = 0` for `i ≠ j`. Hence `{w_H, w_V, w_D}` is an orthogonal basis of `W_bal ⊗ Q`.
2. **2-strand physical Alexander lattice:** Let `T` be a 4-ended tangle with 2 open strands inducing matching `C_T`. Any assignment of weights `(x, y)` to the two oriented open strands assigns `(+x, -x)` to the endpoints of strand 1 and `(+y, -y)` to the endpoints of strand 2, so the endpoint weight vector `A = (A_1, A_2, A_3, A_4)` satisfies `A · w_{C_T} = x + (-x) - (y + (-y)) = 0`. Thus the physical 2-strand Alexander lattice lies strictly in `w_{C_T}^⊥ = span_Q{w_1, w_2}`, where `{w_1, w_2} = {w_H, w_V, w_D} \ {w_{C_T}}`.
3. **Automatic simultaneous compatibility of `{w_1, w_2}`:**
   - The knot-closure class `C_1` (`C_1 ∉ {C_T, v_{w_2}}`) uses unique compatible weighting `w_2` (`v_{w_2} ∉ {C_T, C_1}`). By the `final5` direct center-of-symmetry theorem (assuming H1–H3), `a_s · w_2 = a_0^{(w_2)}` for all `s ∈ S`.
   - The knot-closure class `C_2` (`C_2 ∉ {C_T, v_{w_1}}`) uses unique compatible weighting `w_1`. By the same theorem, `a_s · w_1 = a_0^{(w_1)}` for all `s ∈ S`.
   - Since `{w_1, w_2}` is an orthogonal basis of `w_{C_T}^⊥`, all slope centers coincide in the **full 2-variable Alexander lattice**:
     `a_s = (a_0^{(w_1)} / 4) w_1 + (a_0^{(w_2)} / 4) w_2 = a_0` for all `s ∈ S`.
   - In the 2-component link-closure class `C_T`, both orientations of the 2-component link correspond to `w_1` (`t_1 = t_2`) and `w_2` (`t_1 = t_2^{-1}`), which are projections of this **same** single shift `a_0`.

---

## 2. `VERIFIED` Computationally

### 2.1 Tool Probe (`00_probe_2comp_tools.py`, `EXIT = 0`)
- Installed in `.venv`: `snappy==3.3.2`, `spherogram==2.4.1`, `knot_floer_homology==1.2.3`, `sympy==1.14.0`, `cypari==2.5.7`, `database_knotinfo==2026.12.16` (no Sage, no `kht++`, no grid-homology package).
- On `L2a1` (2-component Hopf link):
  - `[FAIL]` `L.knot_floer_homology()` → `ValueError: Only works for knots, this has more components`
  - `[FAIL]` `L.alexander_polynomial(multivar=True/False)`, `L.exterior().alexander_polynomial()`, `L.signature()`, `L.jones_polynomial()` → `SageNotAvailable`
  - `[OK]` `L.seifert_matrix()` → `[[-1]]` (exact 1-var `Δ_L(t) = det(t V - V^T)` computable via `sympy`)
  - `[OK]` `L.exterior().fundamental_group()` → deficiency-1 presentation with `H_1 = Z^2` (exact 2-var `Δ_L(t_1, t_2)` computable via Fox calculus in `sympy`)
  - `[OK]` `L.linking_matrix()`, `L.linking_number()`

### 2.2 Exact `F_2` `Mor` Three-Weightings Check (`01_three_weightings_mor.py`, `EXIT = 0`)
- **Orthogonality:** `{w_H, w_V, w_D}` verified `dot = 4 * delta_ij`, `sum = 0`.
- **Compatibility table** (exact `check_curved_undirected`, matching `vec2(p, q) = (q % 2, p % 2)`):
  - `rep 1/0 [v=(0,1)]`: `w_H: OK`, `w_V: NO`, `w_D: OK`
  - `rep 0/1 [v=(1,0)]`: `w_H: NO`, `w_V: OK`, `w_D: OK`
  - `rep 1/1 [v=(1,1)]`: `w_H: OK`, `w_V: OK`, `w_D: NO`
- **Irrational conjugate pairs `i_1(s; P) ⊕ i_1(s; Q)` across all 3 weightings:** **`132/132`** pairings exact `c_0 = 0`, `sym0 = True`.
- **2-slope tangle `M_{s_1}[+a_1] ⊕ M_{s_2}[+a_2]` (`s_1 = 1/0`, `s_2 = 1/1`):**
  - `w_H`: equal shift `a_1 = a_2 = 1/2` → `5/5` palindromic (`c = 1/2`); unequal `1 ≠ 0` → `5/5` FAIL palindromicity.
  - `w_D`: equal shift `1/2` → `8/8` palindromic (`c = 1/2`); unequal `1 ≠ 0` → `8/8` FAIL palindromicity.
  - `w_V`: equal shift `1/2` → `7/7` palindromic (`c = 1/2`); unequal `1 ≠ 0` → `6/7` FAIL palindromicity.
- **Closure-class weighting rule (`C_T = (0, 1)`):** knot classes `(1, 0)` and `(1, 1)` select `['w_D']` and `['w_H']` uniquely; link class `(0, 1)` allows `['w_H', 'w_D']`.

### 2.3 Real 4-Ended Tangles Across ALL 3 Matching Classes (`02_real_tangles_3classes_and_2comp.py` & `03_verify_2var_specializations.py`, `EXIT = 0`)

| Tangle | Match `C_T` | Knot closures (`HFK`, sym & `fm=0`) | Knot class split | Link `Δ_L(t)` Seifert (antisym, `sgn=-1`) | Link `Δ_L(t_1, t_2)` Fox (Torres sym) |
| --- | :---: | ---: | --- | ---: | ---: |
| `P(2,-3)` | `V` | `14/14` | `(1,0):6, (1,1):8` | `8/8` | `8/8` |
| `P(2,-5)` | `V` | `14/14` | `(1,0):6, (1,1):8` | `8/8` | `8/8` |
| `P(4,-3)` | `V` | `14/14` | `(1,0):6, (1,1):8` | `8/8` | `8/8` |
| `P(2,-3)*v1 [D]` | `D` | `14/14` | `(0,1):8, (1,0):6` | `8/8` | `8/8` |
| `T_16n197566` | `H` | `16/16` | `(0,1):8, (1,1):8` | `6/6` | `6/6` |
| `T_a` | `V` | `14/14` | `(1,0):6, (1,1):8` | `8/8` | `8/8` |
| `rot90(B3[2,-1,-1,2,2,1,-2])` | `H` | `16/16` | `(0,1):8, (1,1):8` | `6/6` | `6/6` |
| **Total** | — | **`102/102`** | — | **`52/52`** | **`52/52`** |

Post-check `03_verify_2var_specializations.py` (`EXIT = 0`):
- `1-var Seifert Δ_L(t)` antisymmetric (`sign = -1`): **`52/52`** nonzero (`0` zero).
- `2-var Fox Δ_L(t^a, t^b)` palindromic for all 4 directions: `(1, 1): 52/52`, `(1, -1): 52/52`, `(1, 0): 52/52`, `(0, 1): 52/52`.

*(Note: `link_fox_2var` uses a primitive `Z`-basis of `H_1(S^3 \ L) ≅ Z^2`, not necessarily the canonical meridian basis. Torres symmetry and palindromicity of every specialization `(t^a, t^b)` are `GL(2, Z)`-invariant.)*

---

## 3. `REFUTED` / Clarified

- **Idea that a single tangle `T` needs 3 independent balanced weightings simultaneously:** Clarified/Refuted for 2-strand tangles. The 3rd weighting `w_{C_T}` violates strand orientability on `T` and vanishes identically (`A · w_{C_T} = 0`) on the physical 2-strand Alexander lattice. Only the 2 orthogonal weightings in `w_{C_T}^⊥` are physical, and they are independently pinned by the 2 knot-closure matching classes.
- **Label convention note:** In `verify_exact_dichotomy.py`, `vec2(p, q) = (q % 2, p % 2)` assigns `(0, 1)` to `1/0` and `(1, 0)` to `0/1`, while `VW[w_H] = (1, 0)` and `VW[w_V] = (0, 1)`. Compatibility is strictly governed by `v_s ≠ v_w` in that vector convention.

---

## 4. `OPEN`

1. **Full `HFL` (not just `Δ_L`) on real 2-component link closures:** Not computable in the current `.venv` (`knot_floer_homology==1.2.3` rejects multi-component links; no Sage/`kht++`/grid-homology solver installed). Only Euler-characteristic / Alexander-polynomial verification (`52/52` links) was performed.
2. **Closed-component tangles:** The 2-strand orthogonality proof `A · w_{C_T} = 0` holds when `T` has only its 2 open strands (no extra closed components contributing independent meridian variables). Extending to tangles with closed link components requires tracking those extra Alexander variables separately.
3. **Inherited open items from `final5/c0_direct_proof/REPORT.md`:** Proving Missing Lemma A (per-slope symmetry of each `M_s` in `HFT(T)`) and writing the general closed-form proof of linear rank and half-width scaling (`H3b`) for arbitrary local systems `X` and arbitrary `n`.
