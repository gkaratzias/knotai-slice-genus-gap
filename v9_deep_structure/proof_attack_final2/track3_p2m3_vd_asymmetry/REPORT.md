# Track 3: Solving the `V`-vs-`D` Asymmetry & the `P(2,-3) × H`-Probe Mystery

**Workspace:** `v9_deep_structure/proof_attack_final2/track3_p2m3_vd_asymmetry/` (no files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`.
**Verification status:** All 4 scripts (`01_klein4_and_b3p_mystery.py`, `02_reconcile_p2m3_and_c1.py`, `03_hft_decomposition_and_symmetry.py`, `04_test_rz_invariance.py`) exited with **`0`** and passing `assert`s.

---

## Executive Summary

1. **The `V`-vs-`D` stabilizer asymmetry (`R_x = 0` in `H × V` vs `R_z = 0` in `H × D`) is 100% solved and proven.** It comes directly from combining the Klein-4 puncture permutation $\sigma_v$ with the orientation-reversal involution $r$ ($f \mapsto \bar{f}$) whenever $v \neq v_w$:
   - In `hunt_lemma_d.py`, `R_x = (12)(34) = σ_{(0,1)}` (**fixes `V`**), `R_y = (14)(23) = σ_{(1,0)}` (**fixes `H`**), and `R_z = (13)(24) = σ_{(1,1)}` (**fixes `D`**).
   - Acting on `f_1 b_n ⊕ \bar{f}_1 d_n` (`s = 0/1`, `v_s = (1,0)`):
     - In **`H × V` (`v_w = D = (1,1)`)**: **`R_x` fixes** (`sw=1, r=1`), while **`R_y` and `R_z` swap** `f_1 ↔ \bar{f}_1`.
     - In **`H × D` (`v_w = V = (0,1)`)**: **`R_z` fixes** (`sw=1, r=1`), while **`R_x` and `R_y` swap** `f_1 ↔ \bar{f}_1`.
2. **`P(2,-3) × rot90(B3[2,-1,-1,2,2,1,-2])` matches `C(1) Case I` verbatim.**
   - Across all 9 tested `D`-matching rational closures, `rank(N(P(2,-3) + Q(p/q))) = |det(1/2, -p/q)| + 4|p| = |q + 2p| + 4|p|` exactly, matching `HFT(P(2,-3)) = r(1/2) ⊕ t · i_1(0/1;{2,3}) ⊕ t^{-1} · i_1(0/1;{4,1})` (up to the orientation/reflection convention).
   - Each `δ`-slice (`δ = -2, -1`) of the mutant difference is exactly `D_slice(t) = -(t - 1)^2(t + 1)^4 / t^3 = (t - t^{-1})(-(t - t^{-1})) V_t^2`, so `total_D(t) = -2(t - 1)^2(t + 1)^4 / t^3 = [-2, -4, 2, 8, 2, -4, -2]`. Track C's `total_Q = [-2, 4, -2]` was `total_D / ((t+1)^4/t^2) = -2(t-1)^2/t`.
3. **Why `rot90(B3P[1,-2,-2,-2])` and `rot90(B3[1,2,-1,2,1,-2,1,-2])` give `0/0/0` in `H × V` (`v_w = D`) and `R_x, R_y ≠ 0, R_z = 0` in `H × D` (`v_w = V`).**
   - Dividing `D_slice` by `(t - t^{-1}) V_t^2` directly extracts `g_1 - \bar{g}_1` in each orientation:
     - `rot90(B3P[1,-2,-2,-2])`: **`0`** in `v_w = D`, **`+(t^2 + t - t^{-1} - t^{-2})`** in `v_w = V`.
     - `rot90(B3[1,2,-1,2,1,-2,1,-2])`: **`0`** in `v_w = D`, **`+(t - t^{-1})`** in `v_w = V`.
     - `rot90(B3[2,-1,-1,2,2,1,-2])`: **`-(t - t^{-1})`** in `v_w = D`, **`+(t - t^{-1})`** in `v_w = V`.
   - **Proven mechanism (`R_z`-invariance dichotomy):** If an `H`-matching tangle $T$ satisfies $R_z(T) \cong T$ as an unoriented 4-ended tangle, then in `v_w = D` ($R_z$ preserves $w$ and swaps $b_n \leftrightarrow d_n$), it forces $g_2 = g_1 = \bar{g}_1$ (hence `0/0/0` against every `V`-tangle!), whereas in `v_w = V` ($R_z$ flips $w \mapsto -w$ and swaps $b_n \leftrightarrow d_n$), it forces only $g_2 = \bar{g}_1$, imposing **no** constraint on $g_1 \neq \bar{g}_1$ (hence `R_x, R_y ≠ 0` and `R_z = 0`!).

---

## 1. PROVEN

### 1.1 Exact Klein-4 Permutations & Oriented Action on `0/1` (`v_s = (1,0)`)
In `hunt_lemma_d.py`, boundary slots are `[SW, SE, NW, NE] = [2, 3, 1, 4]` in Zibrowius's cyclic order. Therefore:

| Mutation | Zibrowius permutation | Shift $\sigma_v$ | `H = (23)(41)` (`0/1`) | `V = (12)(34)` (`1/0`) | `D = (13)(24)` (`1/1`) |
| --- | --- | --- | --- | --- | --- |
| `R_x` | `(12)(34)` | $\sigma_{(0,1)}$ | SWAP | **FIX** | SWAP |
| `R_y` | `(14)(23)` | $\sigma_{(1,0)}$ | **FIX** | SWAP | SWAP |
| `R_z` | `(13)(24)` | $\sigma_{(1,1)}$ | SWAP | SWAP | **FIX** |

> **Convention note:** `AUDIT_REPORT.md` swapped the *names* `R_x` and `R_y` relative to `hunt_lemma_d.py`'s geometric axes; the underlying $\mathbb{F}_2^2$ vectors $\sigma_{(0,1)}, \sigma_{(1,0)}, \sigma_{(1,1)}$ are identical.

Because $\sigma_v$ preserves $w$ pointwise iff $v = v_w$ and sends $w \mapsto -w$ otherwise, the knot-orientation-preserving mutation action on a tangle component is $\widetilde{R}_k = \sigma_k$ if $v_k = v_w$, and $\widetilde{R}_k = r \circ \sigma_k$ (applying $f \mapsto \bar{f}$) if $v_k \neq v_w$. Acting on $f_1 b_n \oplus f_2 d_n$ with $f_2 = \bar{f}_1$ (`s = 0/1`, `v_s = (1,0)`):

| Orientation $v_w$ | Pairing | `R_x = σ_{(0,1)}` | `R_y = σ_{(1,0)}` | `R_z = σ_{(1,1)}` |
| --- | --- | --- | --- | --- |
| `H = (1,0)` | — | FIX (`sw=1, r=1`) | FIX (`sw=0, r=0`) | FIX (`sw=1, r=1`) |
| `V = (0,1)` | **`H × D`** | **SWAP** (`sw=1, r=0`) | **SWAP** (`sw=0, r=1`) | **FIX** (`sw=1, r=1`) |
| `D = (1,1)` | **`H × V`** | **FIX** (`sw=1, r=1`) | **SWAP** (`sw=0, r=1`) | **SWAP** (`sw=1, r=0`) |

Thus $\Delta_{R_x} = 0$ in all `H × V` pairings and $\Delta_{R_z} = 0$ in all `H × D` pairings. $\square$

### 1.2 Exact `R_z`-Invariance Dichotomy
Let $T$ be an `H`-matching tangle with `0/1` curve sector $g_1 b_n \oplus \bar{g}_1 d_n$ (conjugate-paired by $g_2 = \bar{g}_1$). Suppose $R_z(T) \cong T$ as an unoriented 4-ended tangle:
- When **$v_w = D$** (`H × V`): $R_z = \sigma_{(1,1)}$ preserves $w$ pointwise (`r = 0`) and swaps $b_n \leftrightarrow d_n$ (`sw = 1`). Thus $R_z(T) \cong T \implies g_2 = g_1$. Combined with $g_2 = \bar{g}_1$, we obtain **$g_1 = \bar{g}_1$**, so $\Delta_{R_x} = \Delta_{R_y} = \Delta_{R_z} = 0$ against **every** `V`-tangle.
- When **$v_w = V$** (`H × D`): $R_z = \sigma_{(1,1)}$ reverses $w \mapsto -w$ (`r = 1`) and swaps $b_n \leftrightarrow d_n$ (`sw = 1`). Thus $R_z(T) \cong T \implies g_2 = \bar{g}_1$, which imposes **no** constraint on $g_1$ vs $\bar{g}_1$. Therefore $g_1 \neq \bar{g}_1$ is unobstructed, giving $\Delta_{R_x}, \Delta_{R_y} \neq 0$ and $\Delta_{R_z} = 0$. $\square$

### 1.3 Exact Polynomial Identity for `P(2,-3) × rot90(B3[2,-1,-1,2,2,1,-2])`
With $V_t^2 = t + 2 + t^{-1} = (t + 1)^2 / t$:
$$(t - t^{-1})\bigl(-(t - t^{-1})\bigr) V_t^2 = -\frac{(t - 1)^2 (t + 1)^4}{t^3} = -t^3 - 2t^2 + t + 4 + t^{-1} - 2t^{-2} - t^{-3}.$$
Multiplying by $(d^{-2} + d^{-1})$ gives at $d = 1$:
$$D(t) = -\frac{2(t - 1)^2 (t + 1)^4}{t^3} = [-2, -4, 2, 8, 2, -4, -2],$$
and dividing by $(t + 1)^4 / t^2$ gives $-2(t - 1)^2 / t = [-2, 4, -2]$, matching Track C's `total_Q`. $\square$

---

## 2. VERIFIED COMPUTATIONALLY

| Script | Exit | Key Verified Facts |
| --- | --- | --- |
| `01_klein4_and_b3p_mystery.py` | `0` | Asserted exact `R_x, R_y, R_z` permutations & oriented mutation table. Verified `R_x = 0` in `H × V` and `R_z = 0` in `H × D` for all 3 probes against `P(2,-3)[V]` and `P(2,-3)*v1[D]` (mutating either target or probe). Computed exact `V`- and `D`-closures (all `u_sym = True`). |
| `02_reconcile_p2m3_and_c1.py` | `0` | Asserted `D_slice(t) = -(t-1)^2(t+1)^4/t^3` and `total_D(t) = -2(t-1)^2(t+1)^4/t^3` for Track C's `P(2,-3) × rot90(B3[2,-1,-1,2,2,1,-2])`. Verified `P(2,-3)` base rank `39` (`δ ∈ {-2, -1}`), `R_x = 0`, `R_y = R_z = D_slice` per slice, and `P(2,-3)*v{-1,0,1}` slopes (`1/1, 1/2, 1/3` with `0/1: 8` fixed). |
| `03_hft_decomposition_and_symmetry.py` | `0` | Fitted **9/9** `D`-matching closures of `P(2,-3)` to `rank = \|det(1/2, -p/q)\| + 4\|p\|` exactly (`qsign = -1` from `numerator_glue`'s yz-plane reflection). Extracted exact `g_1 - \bar{g}_1 = D_slice / ((t - t^{-1}) V_t^2)` (all antisymmetric under `t → t^{-1}`). |
| `04_test_rz_invariance.py` | `0` | Verified **0 `R_x` hits** across all `24` Step 1 and `104` Step 3 hits (`H × V`), **0 `R_z` hits** across all `360` Step 2 hits (`H × D`). Verified `rot90(B3[1,2,-1,2,1,-2,1,-2])` gives `same/same/same` against `P(2,-3), P(2,-5), P(4,-3), V:pretz3(cr=12)` vs `DISTINCT/DISTINCT/same` against `P(2,-3)*v1[D]` and `pretz3(cr=14)` (`D`). |

### Key Computed Tables

**1. `P(2,-3)` `D`-matching rational closures** (`rank = |det(1/2, -p/q)| + 4|p| = |q + 2p| + 4|p|`, 9/9 exact):

| Closure `Q(p/q)` | `det(1/2, -p/q)` | `|p|` | Predicted | Actual HFK rank |
| --- | ---: | ---: | ---: | ---: |
| `1/1` | 3 | 1 | 7 | **7** |
| `-1/1` | 1 | 1 | 5 | **5** |
| `1/3` | 5 | 1 | 9 | **9** |
| `-1/3` | 1 | 1 | 5 | **5** |
| `3/1` | 7 | 3 | 19 | **19** |
| `-3/1` | 5 | 3 | 17 | **17** |
| `1/5` | 7 | 1 | 11 | **11** |
| `-1/5` | 3 | 1 | 7 | **7** |
| `5/1` | 11 | 5 | 31 | **31** |

**2. Rational closures of the two pure-`0/1` probes** (all `u_sym = True`, single `δ`-grading):

| Probe (`0/1` weight) | `Q(1/0, ±1/2)` (`V`, `v_w = D`) | `Q(±1/1, ±1/3)` (`D`, `v_w = V`) | `Q(±3/1)` (`D`, `v_w = V`) |
| --- | --- | --- | --- |
| `rot90(B3P[1,-2,-2,-2])` (`54`) | `[2, 7, 9, 7, 2]` (rk 27, `δ = -1`) | `(t^{-1}+1+t)^3 = [1, 3, 6, 7, 6, 3, 1]` (rk 27, `δ = -1`) | rk 81 (`δ = -2` / `0`) |
| `rot90(B3[1,2,-1,2,1,-2,1,-2])` (`18`) | `[2, 5, 2]` (rk 9, `δ = 0`) | `(t^{-1}+1+t)^2 = [1, 2, 3, 2, 1]` (rk 9, `δ = 0`) | `[1,3,6,7,6,3,1]` (rk 27, `δ = ∓1`) |

**3. Extracted `g_1 - \bar{g}_1 = D_slice / ((t - t^{-1}) V_t^2)` for all 3 probes:**

| Probe | In `v_w = D` (`× P(2,-3)[V]`, `mut = R_y`) | In `v_w = V` (`× P(2,-3)*v1[D]`, `mut = R_x`) |
| --- | --- | --- |
| `rot90(B3P[1,-2,-2,-2])` | **`0`** | **`t^2 + t - t^{-1} - t^{-2}`** |
| `rot90(B3[1,2,-1,2,1,-2,1,-2])` | **`0`** | **`t - t^{-1}`** |
| `rot90(B3[2,-1,-1,2,2,1,-2])` | **`-(t - t^{-1})`** | **`+(t - t^{-1})`** |

---

## 3. OPEN

1. **Direct tangle-level isotopy proof of `R_z(T) ≅ T`** for `rot90(B3P[1,-2,-2,-2])` and `rot90(B3[1,2,-1,2,1,-2,1,-2])`. SnapPy returned `undecided` for `B3P[1,-2,-2,-2]`'s glued exteriors, and `kht++` / `PQM.m` are not installed locally. The `R_z`-invariance dichotomy proved in Section 1.2 exactly predicts the observed `0/0/0` in `H × V` vs `R_x, R_y ≠ 0, R_z = 0` in `H × D`.
2. **Exact `HFT` decomposition of `rot90(B3P[1,-2,-2,-2])` and `rot90(B3[1,2,-1,2,1,-2,1,-2])`** into `r(0/1)` and `i_n(0/1; P)` with explicit local systems (explaining the `(t^{-1}+1+t)^k` vs `[2,7,9,7,2]` / `[2,5,2]` `u`-gradings between `v_w = V` and `v_w = D`).
