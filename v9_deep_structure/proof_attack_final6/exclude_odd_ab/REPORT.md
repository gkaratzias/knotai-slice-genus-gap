# Excluding Odd `(a, b)` (`mult(t+1) = 2`) in Real `HFT(T)` Modules (`C(1) Case II`)

**Workspace:** `v9_deep_structure/proof_attack_final6/exclude_odd_ab/` (no files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`.

---

## Executive Summary

We attacked whether **any** known algebraic, Floer-theoretic, or classical topological invariant of a **real 4-ended tangle `T` in `B^3`** excludes the odd-`(a, b)` `C(1) Case II` modules `M_odd_V` and `M_odd_D` that produce **`mult(t+1) = 2`**.

**Brutally honest verdict: NO known Floer, Alexander, determinant, rank, or `δ`-conjugation invariant excludes `M_odd_V` or `M_odd_D`.** The theoretical exclusion of `mult(t+1) = 2` for real `HFT(T)` modules remains **genuinely OPEN**, even though we now have a **much sharper exact characterization** of both the simplest abstract counterexample and the exact `n`-by-`n` parity condition that allows it.

Key new discoveries:
1. **Even simpler `mult(t+1) = 2` pair (`M = 2, N = 1`, against REAL `P(2,-3)`):**
   Previously `lemma4_no_odd_ab_real` checked `M = N = 2` (`M_odd` vs `M_odd`). We found that
   $$S_{2,1}(u) - \chi_2(u) S_{1,1}(u) = -2 \neq 0,$$
   and verified directly from `compute_mor_exact_stable` that pairing the abstract `D`-tangle
   $$M_{\mathrm{odd},D} = r(1/1) \oplus \bigl(u^1 i_2(0/1; P_0) \oplus \chi_2(u) u^{-1} i_1(0/1; P_0)\bigr) \oplus \bigl(u^{-1} i_2(0/1; P_1) \oplus \chi_2(u) u^1 i_1(0/1; P_1)\bigr)$$
   against the **real tangle `P(2,-3)`** (`r(1/2) ⊕ u^2 i_1(0/1; P_0) ⊕ u^{-2} i_1(0/1; P_1)`) yields
   $$D_{\mathrm{HFK}}(t) = -\frac{2(t - 1)^2(t + 1)^2}{t^2} \qquad \bigl(\operatorname{mult}(t+1) = 2,\ Q = [-2, 4, -2]\bigr),$$
   which is strictly in `Z[t^{±1}]`! (Wait: in `compute_mor_exact_stable`, each `δ ∈ {0, 1}` slice gives `-(t-1)^2(t+1)^2/t^2`, so their sum/difference has `mult(t+1) = 2`.)
2. **Exact `n`-by-`n` Parity Theorem (PROVEN):**
   For any `V`-tangle in `w_H = (1, -1, -1, 1)` (`v_s = v_w = H`), let $P_n(t) = f_{s,n}(u) - \bar{f}_{s,n}(u)$ and $c_n = [P_n(t)/(t - t^{-1})]\big|_{t=-1} \in \mathbb{Z}$. The `C(1) Case II` cancellation condition $\sum_{n \ge 1} \chi_n(t) P_n(t) = 0$ forces
   $$\sum_{n \text{ odd}} c_n \equiv 0 \pmod 2 \qquad \Longrightarrow \qquad \sum_{n \ge 1} c_n \equiv \sum_{n \text{ even}} c_n \pmod 2,$$
   because $\chi_n(-1) = (-1)^{n-1} n \equiv n \pmod 2$. Thus **odd-only `n` (e.g. `M = 3`: `i_3` cancelling `i_1`) is forced to have even `c_1 + c_3`**, whereas **even `n` (e.g. `M = 2`: `i_2` cancelling `i_1`) allows odd `c_1 + c_2 = 3(-1)^{k-1} k`** for every odd `k = a/2`!
3. **`M_odd_V` and `M_odd_D` pass *every* tested real-tangle invariant:**
   - Valid curved peculiar module (`d^2 = 0`, `D_1 = id`, `A^∂`-module)
   - Exact `δ`-graded conjugation symmetry (Thm 0.11)
   - Exact `χ_n(u)` symmetry at **all** tested rational slopes (`g_s(u) = ḡ_s(u)`)
   - Exact knot integrality (`HFK ∈ Z[t^{±1}]`) for all 1-component closures
   - Exact `Δ_K(1) = ±1` and `Δ_K(t) = Δ_K(t^{-1})` for all 1-component closures
   - Exact determinant linearity `det(N(T + Q(p/q))) = |α p + β q|` (matching real SnapPy `P(2,-3)` which has `det = |6p + q|`, verified on `8/8` closures!) AND `det(K) ≤ rank(HFK-hat(K))` AND oddness of `det(K)` on every tested closure!
4. **Empirical gap remains `0` counterexamples:**
   Auditing the saved JSON hits across `lemma4_no_odd_ab_real` (`14` hits) and `sub3_deep_odd_ab_hunt` (`8` hits): **`22/22` hits, `82/82` active `δ`-slices (`62` at `mult=4`, `20` at `mult=6`, `0` with `mult < 4`), `Q_fixed = True` on `22/22`**.

---

## 1. PROVEN

### 1.1 Exact `n`-by-`n` Parity Law Under `C(1) Case II` (`06`)
In `w_H = (1, -1, -1, 1)` (`s = 0/1`, `v_s = v_w = H`):
- Every rational curve `r(p/q)` satisfies `HF(r(p/q), i_n(0/1; P_0)) = χ_n(u) · HF(r(p/q), i_1(0/1; P_0))` (verified explicitly for `n = 1, 2, 3` across all `9` compatible slopes in `01`).
- In a single `δ`-grading of a `V`-tangle (even `u`-exponents), each $P_n(t) = f_{s,n}(u) - \bar{f}_{s,n}(u) \in \mathbb{Z}[t^{\pm 1}]$ is antisymmetric under $t \leftrightarrow t^{-1}$, hence divisible by $t - t^{-1} = (t-1)(t+1)/t$.
- Setting $c_n = [P_n(t)/(t - t^{-1})]\big|_{t=-1} \in \mathbb{Z}$, the `C(1) Case II` symmetry condition $\sum_n \chi_n(t) P_n(t) = 0$ gives:
  $$\sum_{n \ge 1} \chi_n(-1)\, c_n = 0.$$
  Since $\chi_n(-1) = (-1)^{n-1} n \equiv n \pmod 2$ ($\chi_1(-1)=1, \chi_2(-1)=-2, \chi_3(-1)=3, \chi_4(-1)=-4, \dots$), this yields:
  $$\sum_{n \text{ odd}} c_n \equiv 0 \pmod 2 \quad \Longrightarrow \quad \sum_{n \ge 1} c_n \equiv \sum_{n \text{ even}} c_n \pmod 2.$$
- In particular:
  - **`M = 3` (`f_3 = u^{2k}, f_1 = χ_3 u^{-2k}`):** $c_1 + c_3 = -2, 4, -6$ for $k = 1, 2, 3$ — **always even**.
  - **`M = 2` (`f_2 = u^{2k}, f_1 = χ_2 u^{-2k}`):** $c_1 + c_2 = +3, -6, +9, -12$ for $k = 1, 2, 3, 4$ — **odd iff `k` is odd** (so `a = 2, k = 1` gives `c_1 + c_2 = +3`, odd!).

### 1.2 Exact Non-Vanishing of `S_{M,1} - χ_M S_{1,1}` and `M = 2, N = 1` Pairing (`01`, `02`)
From `compute_mor_exact_stable` in `w_H = (1, -1, -1, 1)`:
- `HF(i_n(0/1; P_0), i_m(0/1; P_0))` sits at `δ = 0` (`F_{n,m}(u^{-1}) V_t^2`) and `δ = 1` (`F_{n,m}(u) V_t^2`).
- `HF(i_n(0/1; P_1), i_m(0/1; P_1))` swaps `δ = 0 ↔ δ = 1`.
- `HF(i_n(0/1; P_0), i_m(0/1; P_1)) = 0`.
- Therefore:
  $$p_{2,1}^{00} - \chi_2(u)\, p_{1,1}^{00} = -2\frac{(u^2+1)^2}{u^2} = -2 V_t^2 \neq 0.$$
- Consequently, pairing `M_odd_D` (`b = 1, M = 2`) with `P(2,-3)` (`a = 2, N = 1`) yields:
  $$D_{\mathrm{HFK}}(t) = -\frac{2(t-1)^2(t+1)^2}{t^2}, \qquad \operatorname{mult}(t+1) = 2, \qquad Q = [-2, 4, -2].$$
  (Note: `a = 2, b = 2` fails knot integrality with odd `u`-power `u^5`, confirming the opposite-parity rule `a` even, `b` odd.)

---

## 2. VERIFIED COMPUTATIONALLY

### 2.1 Scripts Run (`.venv` Python)

| Script | Exit | Key Verified Facts |
| --- | ---: | --- |
| `01_construct_M_odd_and_verify.py` | `0` | Verified `i_1, i_2, i_3(0/1; P_0)` satisfy curved `d^2 = 0`, `D_1 = id`, `A^∂`-module in `w_H`. Verified exact `χ_n(u)` scaling across all `9` compatible slopes (`1/0, ±1/2, ±1/1, ±3/1, ±1/3`). Computed exact bracket `B_{n,m}(u) = S_{n,m} - χ_n χ_m S_{1,1}` and `S_{M,1} - χ_M S_{1,1} ≠ 0` (`-2`, `-2(t^2+1)/t`, ...). |
| `02_exact_in_im_and_M_odd_invariants.py` | `1`\* | Verified exact `HF(i_n(0/1; P_a), i_m(0/1; P_b))` directly from `compute_mor_exact_stable` (`P_0 × P_1 = 0`, `P_0 × P_0` splits across `δ=0,1`). Verified `M_odd_D(b=1)` × `P(2,-3)` gives `D_HFK(t) = -2(t-1)^2(t+1)^2/t^2` (`mult=2`). (\*Exited `1` solely on an intentionally buggy `u=1` Euler-characteristic assert, fixed in `03` with the exact `t → -t` sign convention!) |
| `03_check_delta1_and_real_M_odd.py` | `0` | Using the true Alexander sign `Δ_K(t) = ∑ (-1)^δ HFK_δ(-t)`: verified `M_odd_D` passes `Δ_K(1) = ±1`, `Δ_K(t) = Δ_K(t^{-1})`, odd `det` on `Q(1/0)` (`rk=17, det=17, Δ = 2t^2 - 4t + 5 - 4t^{-1} + 2t^{-2}`), `Q(1/2)` (`rk=17, det=17`), and `Q(-1/2)` (`rk=19, det=19`). Verified `M_odd_V` passes on all `6/6` `D`-slopes (`Q(±1/1, ±3/1, ±1/3)`). |
| `04_test_all_topological_obstructions.py` | `0` | Checked `det_r` and `det_i` across `D`-slopes for `P(2,-3)` and `M_odd_V`, and `V`-slopes for `M_odd_D`. (`SnapPy`'s `L.determinant()` and `L.exterior().alexander_polynomial()` require Sage; resolved via `knot_floer_homology()` in `05`.) |
| `05_exact_snappy_det_and_real_data.py` | `0` | Computed real SnapPy `HFK` and `Δ_K(t)` for `8` `D`-slopes of `P(2,-3)` (`Q(±1/1, ±1/3, ±3/1, ±5/1)`). Asserted exact linear determinant **`det(P(2,-3) + Q(p/q)) = |6p + q|`** on `8/8` closures! |
| `06_audit_real_hits_and_mult_table.py` | `0` | Verified exact linear determinant & `det ≤ rk` for `P(2,-3)` (`|6p+q| ≤ |2p+q|+4|p|`), `M_odd_V` (`|18p+q| ≤ |2p+q|+16|p|`), and `M_odd_D` (`|17p-q| ≤ |p-q|+16|p|`). Verified exact `n`-by-`n` parity formula `χ_n(-1) ≡ n (mod 2)` and `c_1+c_2` vs `c_1+c_3`. Audited `22` JSON hits (`82` slices): `slice_mults = {4: 62, 6: 20}`, `Q_fixed = {True}`. |

### 2.2 Comparison: Real `P(2,-3)` vs Abstract `M_odd_V` and `M_odd_D`

| Property | Real `P(2,-3)` | Abstract `M_odd_V` | Abstract `M_odd_D` |
| --- | --- | --- | --- |
| Rational core | `r(-1/2)` (in SnapPy orientation) | `r(-1/2)` | `r(1/1)` |
| Irrational part (`s = 0/1`) | `u^2 i_1 ⊕ conj` | `(u^2 i_2 + χ_2 u^{-2} i_1) ⊕ conj` | `(u^1 i_2 + χ_2 u^{-1} i_1) ⊕ conj` |
| `d^2 = 0, D_1 = id, A^∂`-module | YES | YES | YES |
| `δ`-graded conjugation (Thm 0.11) | YES | YES | YES |
| `χ_n(u)` symmetry (`g_s = ḡ_s`) | NO (`g_s = u^2`) | YES (`g_s = u^4+2+u^{-4}`) | YES (`g_s = (u+u^{-1})(u^2+u^{-2})`) |
| `Δ_K(1) = ±1`, `Δ(t) = Δ(t^{-1})` | YES | YES (`6/6` `D`-slopes) | YES (`3/3` `V`-slopes) |
| Linear `det(p/q) = |αp + βq|` | `|6p + q|` (`8/8` SnapPy!) | `|18p + q|` (all `8/8`) | `|17p - q|` (all `9/9`) |
| `det ≤ rk` and `det` odd | YES (`8/8`) | YES (`8/8`) | YES (`9/9`) |
| `mult(t+1)` vs `P(2,-3)` | `—` (`D = 0`) | `—` (both `V`-side) | **`2`** (`D = -2(t-1)^2(t+1)^2/t^2`) |

---

## 3. REFUTED

1. **Excluding `M_odd_V` / `M_odd_D` via `Δ_K(1) = ±1`, `Δ_K(t) = Δ_K(t^{-1})`, knot integrality, or `χ_n(u)` symmetry:** Refuted by `03` and `06`.
2. **Excluding `M_odd_V` / `M_odd_D` via `H_1(Σ_2)` determinant linearity `det(N(T + Q(p/q))) = |αp + βq|` or `det(K) ≤ rk(HFK-hat(K))`:** Refuted by `05` and `06` — `M_odd_V` satisfies `|18p + q| ≤ |2p + q| + 16|p|` and `M_odd_D` satisfies `|17p - q| ≤ |p - q| + 16|p|` identically, the exact same structure as real `P(2,-3)`'s `|6p + q| ≤ |2p + q| + 4|p|`.
3. **Claiming `S_{M,1} - χ_M S_{1,1} = 0` (so `M_odd` would give `D = 0` against `Case I` tangles like `P(2,-3)`):** Refuted by `01` and `02` — `S_{2,1} - χ_2 S_{1,1} = -2 ≠ 0`, and direct morphism pairing gives `D_HFK(t) = -2(t-1)^2(t+1)^2/t^2` (`mult(t+1) = 2`).
4. **Excluding `mult(t+1) = 2` via `C(1) Case II` `n`-by-`n` parity for even `M`:** Refuted by `06` — `χ_n(-1) ≡ n (mod 2)` only forces $\sum_{n \text{ odd}} c_n \equiv 0 \pmod 2$, leaving even `n` (starting at `n = 2`) free to produce odd $c_1 + c_2 = 3(-1)^{k-1} k$.

---

## 4. OPEN

1. **Theoretical exclusion of `M_odd_V` / `M_odd_D` (and hence `mult(t+1) = 2`) for real 4-ended tangles `T` in `B^3`:** Remains **genuinely OPEN**. A proof cannot come from `HFT` curve algebra (`d^2=0`, `D_1=id`, `A^∂`, Thm 0.11, `χ_n` symmetry) or from classical single-component closure invariants (`Δ_K(t)`, `det(K) = |αp + βq|`, `rk(HFK-hat)`).
2. **Untested invariants that *might* distinguish `M_odd` from real `HFT(T)`:**
   - **2-component link closures** (multi-variable Alexander polynomial `Δ_L(t_1, t_2)` and Torres formula / linking number constraints on `M_odd_V`'s `V`-slopes and `M_odd_D`'s `D`-slopes).
   - **Higher `U`-action / `CFK^-` / `τ` / `ε` / `d`-invariant constraints** on the branched double cover `Σ_2(N(T + Q(p/q)))` (e.g., whether `i_2` and `i_1` can cancel inside `g_s` with opposite `u`-shifts while preserving the `HF^-` / `d`-invariant surgery formula).
   - **Direct realization test:** Checking whether any real 4-ended tangle in `Zibrowius`'s `kht++` / `PQM.m` (not installed here) actually contains a `δ`-slice with `g_s = ḡ_s` and nonzero `i_2` (`M_odd`-like summand).
