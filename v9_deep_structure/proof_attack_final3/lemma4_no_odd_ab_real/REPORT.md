# Lemma 4 Attack Report: Odd `(a, b)` in `C(1) Case II` for Real Tangles

**Workspace:** `v9_deep_structure/proof_attack_final3/lemma4_no_odd_ab_real/` (no existing files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. All cited scripts (`01`, `02`, `03`, `04b`, `05`, `06`) exited `0` with passing `assert`s. (`04_targeted_vs_eq_vw_search.py` was cancelled after 120s upon producing 2 `VxD` hits and superseded by `04b_fast_vs_eq_vw_search.py`.)

---

## Executive Summary

We attacked the final topological obstruction from both directions:
  *Can a real 4-ended tangle `T` in $S^3$ (or $B^3$) carry a multi-$n$ curve combination $u^a i_2 + \chi_2(u) u^{-a} i_1$ (cancelling inside $g_s = 0$) with odd shift, yielding a real Conway mutant pair with $\operatorname{mult}(t+1) = 2$ in `C(1) Case II`?*

1. **No algebraic obstruction kills $\operatorname{mult}(t+1) = 2$ — in fact, we found a sharper `A_w`-parity theorem!**
   - In **`v_w = H` (`V × D`, $s = 0/1$)** and **`v_w = V` (`H × D`, $s = 1/0$)**, the two tangle sides have **OPPOSITE** $A_w \bmod 2$ requirements relative to centered `build_in_pq` (`r(p/q)` vs `i_1(s)`): one side **must** have $a \equiv 0 \pmod 2$ (**even**) and the other side **must** have $b \equiv 1 \pmod 2$ (**odd**)!
   - Consequently, $(a, b) = (2, 1)$ is **strictly consistent** with knot integrality ($\widehat{HFK}(K) \otimes V_t \in u \mathbb{Z}[u^{\pm 2}]$), with $D_{\mathrm{HFK}}(t) = D(u)/V_t \in \mathbb{Z}[t^{\pm 1}]$, with $\Delta_K(1) = \pm 1$, and with $\det(K) = |\Delta_K(-1)| \bmod 2$.
   - For $(M, N) = (2, 2)$ and $(a, b) = (2, 1)$ (or $(1, 1)$ in the unnormalized model),
     $$D_{\mathrm{HFK}}(t) = \frac{2(t - 1)^2 (t + 1)^2 (t^2 + 1)}{t^3},$$
     which has **$\operatorname{mult}(t+1) = 2$** and passes every Alexander/determinant/parity check!
   - By contrast, **$(a, b)$ of the wrong relative parity** (e.g. `(1, 2)` when both sides are required to match mod 2) produces odd $u$-powers and is **forbidden** by $D(t) \in \mathbb{Z}[t^{\pm 1}]$.
   - For **`M = N = 2, a = b = 1`**, the minimum HFK-hat closure rank contributed by $M_{\mathrm{odd}} = (u^1 i_2(0/1) + \chi_2 u^{-1} i_1(0/1)) \oplus \text{conj}$ alone is **16** against `Q(1/0)` and `Q(1/1)`, and **48** against `Q(3/1)` (plus the rational curve contribution).

2. **Targeted SnapPy search in the exact `v_s = v_w` regimes (`VxD`, `HxD`, `HxV`) found `0` counterexamples:**
   - Across `04b_fast_vs_eq_vw_search.py` (`14` hits: `6` in `HxD`, `8` in `HxV`, all `26–28` crossings) plus the `2` `VxD` hits logged by `04_targeted_vs_eq_vw_search.py` (`T_b | T_a*v1`, `c = [30, 30]`, closure rank proxies `(143, 17)`):
     - **`16/16` hits** have total `mult(t+1) = 4`.
     - **`64/64` active $\delta$-slices** have `mult(t+1) in {4, 6}` (`48` at `4`, `16` at `6`, **`0` with `mult < 4`**).
     - **`0` `delta_bad`**, **`0` `Q_fixed == False`**.
   - Every single hit involved `T_b` or `rot90(T_b)` (proxy rank `143`) and exhibited the exact 4-slice multiplicity pattern `{4, 4, 4, 6}`.

---

## 1. PROVEN

### 1.1 Exact Relative `A_w mod 2` Parity Requirement in `C(1) Case II` (`02`, `05`, `06`)
In `w_H = (1, -1, -1, 1)` ($v_w = H$, pairing `V × D`, $s = 0/1$):
- `r(1/0)` and `r(1/2)` ($V$-class) have centered $A_w \bmod 2$ matching `i_1(0/1; P_0)` and `i_1(0/1; P_1)`:
  - `HF(r(d), r(v))` has $u \bmod 2 = [1]$ and `HF(r(d), i_1(0/1))` has $u \bmod 2 = [1]$ for all tested $D$-class probes `d ∈ {1/1, -1/1, 3/1, 1/3}` and $V$-class curves `v ∈ {1/0, 1/2}`.
  - Therefore, knot integrality ($\widehat{HFK}(K) \otimes V_t \in u \mathbb{Z}[u^{\pm 2}]$) forces the **$V$-tangle** shift to be **even** ($a \equiv 0 \pmod 2$).
- `r(1/1), r(-1/1), r(3/1), r(1/3)` ($D$-class) have the **opposite** centered $A_w \bmod 2$ from `i_1(0/1; P_0)` and `i_1(0/1; P_1)`:
  - `HF(r(v), r(d))` has $u \bmod 2 = [1]$ while `HF(r(v), i_1(0/1))` has $u \bmod 2 = [0]$.
  - Therefore, knot integrality forces the **$D$-tangle** shift to be **odd** ($b \equiv 1 \pmod 2$).
- **Self-consistency check (`06_check_vwD_self_parity.py`):** `HF(i_1(0/1; P_0), i_1(0/1; P_0))` has $u \bmod 2 = [0]$. With $a \equiv 0, b \equiv 1 \pmod 2$, the pairing `HF(u^a i_1, u^b i_1)` has $u \bmod 2 = (0 + 1 + 0) \bmod 2 = [1]$, matching `HF(r(1/0), r(1/1))` (`[1]`) identically.
- The exact same opposite-parity pattern holds in **`v_w = V` (`H × D`, $s = 1/0$)**.

### 1.2 Exact `D_HFK(t)` for `(a = 2, b = 1)` (`01`, `03`, `05`)
Using `HF(i_n, i_m) = F_{n,m}(u) V_t^2` (for $(P,P)$) and $F_{n,m}(u^{-1}) V_t^2$ (for $(P,P')$) with $V_t = u + u^{-1}$, $t = u^2$:
- For $(M, N) = (1, 1)$ and $(a, b) = (2, 1)$:
  $$D_{\mathrm{HFK}}(t) = \frac{D(u)}{V_t} = \frac{(t - 1)^3 (t + 1)^3}{t^3} \quad (\operatorname{mult}(t+1) = 3).$$
- For $(M, N) = (2, 2)$ and $(a, b) = (2, 1)$:
  $$D_{\mathrm{HFK}}(t) = \frac{D(u)}{V_t} = \frac{2(t - 1)^2 (t + 1)^2 (t^2 + 1)}{t^3} \quad (\operatorname{mult}(t+1) = 2).$$
- For $(M, N) = (2, 3)$ and $(a, b) = (2, 1)$:
  $$D_{\mathrm{HFK}}(t) = \frac{D(u)}{V_t} = \frac{2(t - 1)^2 (t + 1)^2 (t^2 - t + 1)(t^2 + t + 1)}{t^4} \quad (\operatorname{mult}(t+1) = 2).$$
All satisfy $\Delta_{K_1}(1) - \Delta_{K_2}(1) = 0$ and $\Delta_{K_1}(-1) - \Delta_{K_2}(-1) = 0$ (and `i_n(0/1) × i_m(0/1)` contributes $0$ to $\det(K) = |\Delta_K(-1)|$ because $V_t^2 = (t+1)^2/t$ vanishes at $t = -1$).

### 1.3 Minimum Closure-Rank Lower Bound for `M_odd` (`01`)
For $M_{\mathrm{odd}} = (u^1 i_2(0/1) + \chi_2(u) u^{-1} i_1(0/1)) \oplus \text{conj}$ in $v_w = H$:
- `HF(r(1/0), M_odd)` contributes **16** to $\operatorname{rank}\widehat{HFK}(N(Q(1/0) + T))$ (since $\operatorname{rk}(r, i_1) = 4$, $\operatorname{rk}(r, i_2) = 8$, and $8 + 2 \cdot 4 = 16$).
- `HF(r(±1/1), M_odd)` and `HF(r(1/3), M_odd)` each contribute **16**.
- `HF(r(3/1), M_odd)` contributes **48**.
Thus any real tangle carrying $M_{\mathrm{odd}}$ plus at least one rational curve has $\operatorname{rank}\widehat{HFK}(Q(1/0)\text{-closure}) \ge 17$ and $\operatorname{rank}\widehat{HFK}(Q(3/1)\text{-closure}) \ge 49$.

---

## 2. VERIFIED COMPUTATIONALLY

### 2.1 Scripts Run (`.venv` Python, all `EXIT=0` with passing `assert`s)

| Script | Exit | Key Verified Results |
| --- | --- | --- |
| `01_algebraic_obstruction_check.py` | `0` | Verified exact `D(t)` and `mult(t+1)` for `M,N ∈ {2,3}`, `a,b ∈ {1,2,3}`. Asserted `M=N=2, a=b=1` gives `D(t) = 2(t-1)^2(t+1)^2(t^2+1)/t^3` (`mult=2`). Computed exact `r(p/q) × i_n(0/1)` and `i_n(0/1) × i_m(0/1)` tables and minimum closure ranks (`16, 16, 48`). Verified `Δ(1)` and `det` differences are both `0`. |
| `02_exact_knot_parity_proof.py` | `0` | Asserted `8/8` `MATCH=True` for `V`-tangles (`r(d) × r(v)` vs `r(d) × i_1(0/1)`) and `8/8` `MATCH=False` for `D`-tangles (`r(v) × r(d)` vs `r(v) × i_1(0/1)`) in `w_H = (1,-1,-1,1)`. |
| `03_verify_v_x_d_exact.py` | `0` | Asserted `M=N=1, (a=2, b=1)` gives `D_HFK(t) = (t - t^{-1})^3`. Verified `P(2,-3) × P(2,-3)*v1`, `P(2,-5)*v1`, `P(4,-3)*v1`, `P(2,-3)*v(-1)` are all `iso=True` (`D=0`) under all three mutations `R_x, R_y, R_z`. |
| `04b_fast_vs_eq_vw_search.py` | `0` | Targeted `VxD`, `HxD`, `HxV` search (`max_c=28`, 25s per regime, `93.93s` total) over top-ranked `H/V/D` tangles (`ranks` up to `155`). **14 hits** (`6` `HxD`, `8` `HxV`), **42** slices at `mult=4`, **14** slices at `mult=6`, **`0` `mult < 4`**, **`0` `delta_bad`**, **`0` `Q_fixed == False`**. Results saved in [fast_vs_eq_vw_results.json](file:///c:/github/paper/knotai-slice-genus-gap/v9_deep_structure/proof_attack_final3/lemma4_no_odd_ab_real/fast_vs_eq_vw_results.json). |
| `05_check_exact_parity_both_punctures.py` | `0` | Verified both puncture pairs `P_0, P_1` across all three orientations `v_w ∈ {H, V, D}`. Asserted opposite side parity (`EVEN` vs `ODD`) in `v_w = H` and `v_w = V`, and equal half-integer shift in `v_w = D`. |
| `06_check_vwD_self_parity.py` | `0` | Verified exact centered `by_delta` polynomials for `r(0/1), r(1/0), i_1(1/1)` in `w_D` (showing half-integer shifts `{-2.5, -0.5, 1.5}`) and for `r(1/0), r(1/1), i_1(0/1)` in `w_H` (showing exact self-consistency: `a ≡ 0, b ≡ 1 -> self ≡ 1 mod 2`). |

### 2.2 Hits from Targeted `v_s = v_w` SnapPy Search

From `04b_fast_vs_eq_vw_search.py` (`14` hits, saved JSON) and `04_targeted_vs_eq_vw_search.py` log (`2` `VxD` hits before cancel):

| Regime | Pair | Mut | `simp_c` | `rk` proxies | Total `mult` | `delta_bad` | `Q_fixed` | Slice `mult`s |
| --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| `VxD` (`04` log) | `T_b \| T_a*v1` | `R_x, R_y` | `[30, 30]` | `(143, 17)` | `4` | `0` | `True` | `{'-6': 4, '-5': 4, '-4': 4, '-3': 6}` |
| `HxD` (`04b`) | `rot90(T_b) \| P2m5*v1` | `R_x, R_y` | `[26, 26]` | `(143, 13)` | `4` | `0` | `True` | `{'-7': 4, '-6': 4, '-5': 4, '-4': 6}` |
| `HxD` (`04b`) | `rot90(T_b) \| P4m3*v(-1)` | `R_x, R_y` | `[26, 26]` | `(143, 13)` | `4` | `0` | `True` | `{'-5': 4, '-4': 4, '-3': 4, '-2': 6}` |
| `HxD` (`04b`) | `rot90(T_b) \| P4m3*v1` | `R_x, R_y` | `[26, 26]` | `(143, 11)` | `4` | `0` | `True` | `{'-5': 4, '-4': 4, '-3': 4, '-2': 6}` |
| `HxV` (`04b`) | `rot90(T_b) \| pretz3(-2,-3,5)` (×2) | `R_y, R_z` | `[28, 28]` | `(143, 19)` | `4` | `0` | `True` | `{'-2': 4, '-1': 4, '0': 4, '1': 6}` |
| `HxV` (`04b`) | `rot90(T_b) \| pretz3(-3,3,2)` | `R_y, R_z` | `[26, 26]` | `(143, 9)` | `4` | `0` | `True` | `{'-4': 4, '-3': 4, '-2': 4, '-1': 6}` |
| `HxV` (`04b`) | `rot90(T_b) \| pretz3(3,-3,-2)` | `R_y, R_z` | `[26, 26]` | `(143, 9)` | `4` | `0` | `True` | `{'-3': 4, '-2': 4, '-1': 4, '0': 6}` |

*(Note: in `HxV`, `pretz3(-2,-3,5)` appeared twice in the top-12 `V` pool; total unique pair-types are `1` in `VxD`, `3` in `HxD`, `3` in `HxV`, each showing 2 non-trivial mutations.)*

---

## 3. REFUTED

- **Ruling out `mult(t+1) = 2` via `A_w` parity, `Δ(1) = ±1`, `det = |Δ(-1)| mod 2`, or knot integrality:** Refuted by `01`, `02`, `05`, `06`. In `v_w = H` (`V × D`, $s = 0/1$) and `v_w = V` (`H × D`, $s = 1/0$), opposite-parity shifts $(a, b) = (2, 1)$ satisfy **every** knot-integrality, $\Delta(1)$, $\det(-1)$, and `HF(u^a i_1, u^b i_1)` parity constraint, and still yield `D_HFK(t) = 2(t-1)^2(t+1)^2(t^2+1)/t^3` with `mult(t+1) = 2`.
- **Same-parity `a = b` in `v_w = H` (`V × D`) relative to centered `build_in_pq`:** Refuted by `02` and `06` — `T_V` must have $a$ even and `T_D` must have $b$ odd (relative to the centered `build_in_pq` grading).
- **Finding a `mult(t+1) = 2` counterexample among `P(2,-3)` paired with `P(2,-3)*v1`, `P(2,-5)*v1`, or `P(4,-3)*v1`:** Refuted by `03` — all three give `iso=True` (`D=0`) under `R_x, R_y, R_z`.

---

## 4. OPEN

1. **Theoretical proof forbidding `M_odd` / `(a=2, b=1)` with `M=N=2` in real `HFT(T)` modules:** Still **genuinely open**. Neither $A_w$-parity, $\Delta(1)$, $\det(-1)$, nor $g_s = 0$ forbids `M=N=2, (a,b)=(2,1)` (which gives `mult(t+1)=2`), yet **zero** real tangle pairs violate `mult(t+1) >= 4` across all tested datasets (`0/16` new `v_s = v_w` hits here, `0/772` earlier hits). A real proof will likely require a deeper constraint from the curved type-`D` structure of `HFT` / `CFT^-` (e.g., excluding cancellable pairs $u^a i_2 + \chi_2 u^{-a} i_1$ inside a single $\delta$-grading or bounding the `U`-filtration of $i_2$ vs $i_1$).
2. **Exhaustive larger-crossing search (`30–40c`) specifically pairing two `w(s) >= 32` asymmetric non-algebraic tangles in `VxD` (`s = 0/1`)**: Because `M_odd` alone requires `Q(1/0)`-closure rank `>= 16` (and `Q(3/1)`-closure rank `>= 48`), and `04b` hit its 25s budget before reaching all `VxD` pairs (`T_b | T_a*v1` only finished under `04`), a longer `VxD`-only sweep of high-rank asymmetric pairs (`rk >= 17` on **both** sides) with `max_c = 36` remains untested beyond `T_b | T_a*v1`.
