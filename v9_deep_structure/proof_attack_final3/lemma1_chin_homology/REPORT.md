# Lemma 1 Report: Exact Mapping Cone Proof of the $\chi_n(u)$ and $n$ Factorization

**Workspace:** `v9_deep_structure/proof_attack_final3/lemma1_chin_homology/` (no files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. All 7 scripts exited `0` with exact `assert` checks.

---

## Executive Summary

We reduce the homology-level factorization of $\mathrm{HF}(r(p/q), b_n)$ (for $b_n = i_n(0/1; \{2,3\})$) to a **single-line homological grading fact for $b_1$** via an **exact, explicit curved type D mapping cone homotopy equivalence** valid for all $n \ge 2$:

$$\mathrm{Cone}\bigl(\psi_n : b_1 \longrightarrow b_{n-1}\bigr) \;\simeq\; b_n,$$

where $\psi_n$ is an explicit **3-term** closed morphism of homological degree $\Delta d = +1$ ($\Delta d_2 = +2$) and Alexander degree $\Delta a_H = +4(n-1)$ ($w_H$, $v_s = v_w$) or $\Delta a_D = 0$ ($w_D$, $v_s \neq v_w$).

Applying $\mathrm{Mor}(R, -)$ gives an exact triangle for **every** curved type D structure $R$ over $\mathcal{A}^\partial$:
$$\cdots \longrightarrow \mathrm{HF}_d(R, b_1) \xrightarrow{\;(\psi_n)_*\;} \mathrm{HF}_{d+1}(R, b_{n-1}) \xrightarrow{\;(f_{\mathrm{bot}})_*\;} \mathrm{HF}_{d+1}(R, b_n) \xrightarrow{\;(g_{\mathrm{top}})_*\;} \mathrm{HF}_{d+1}(R, b_1) \longrightarrow \cdots.$$

Whenever $\mathrm{HF}(R, b_1)$ is concentrated in a **single** homological grading $d = d_0$, induction on $n$ forces $(\psi_n)_* : \mathrm{HF}_{d_0}(R, b_1) \to \mathrm{HF}_{d_0+1}(R, b_{n-1}) = 0$, splitting the triangle into a short exact sequence whose centered Alexander shifts yield:
- $\mathrm{HF}(R, b_n) \cong \bigl(u^{-2}\chi_{n-1}(u) + u^{2(n-1)}\bigr)\,\mathrm{HF}(R, b_1) = \chi_n(u)\,\mathrm{HF}(R, b_1)$ when $v_s = v_w$;
- $\mathrm{HF}(R, b_n) \cong \bigl((n-1) + 1\bigr)\,\mathrm{HF}(R, b_1) = n\,\mathrm{HF}(R, b_1)$ when $v_s \neq v_w$.

---

## 1. PROVEN (Formal, Zero-Gap for All $n \ge 2$)

Recall the indexing of $b_m = i_m(0/1; \{2,3\})$ ($4m+2$ generators over $\mathcal{A}^\partial$ with $p_i q_j = q_j p_i = 0$ and $\delta^2 = p_4 + q_4$):
- $0 = b_0^{(m)}$ (idempotent `b`),
- Arm 1: $1,\dots,2m = c_1^{(m)}, a_1^{(m)}, \dots, c_m^{(m)}, a_m^{(m)}$ (`c`, `a`),
- $2m+1 = b_{\mathrm{top}}^{(m)}$ (idempotent `b`),
- Arm 2: $2m+2,\dots,4m+1 = c_1'^{(m)}, a_1'^{(m)}, \dots, c_m'^{(m)}, a_m'^{(m)}$ (`c`, `a`),

with boundary arrows:
- $b_0^{(m)} \xleftrightarrow{p_1,\; p_3} c_1^{(m)}$, $a_m^{(m)} \xleftrightarrow{p_1,\; p_3} b_{\mathrm{top}}^{(m)}$,
- $b_{\mathrm{top}}^{(m)} \xleftrightarrow{q_3,\; q_1} c_1'^{(m)}$, $a_m'^{(m)} \xleftrightarrow{q_3,\; q_1} b_0^{(m)}$,
- along Arm 1: $c_k^{(m)} \xleftrightarrow{q_2,\; q_2} a_k^{(m)}$ and $a_k^{(m)} \xleftrightarrow{p_2,\; p_2} c_{k+1}^{(m)}$,
- along Arm 2: $c_k'^{(m)} \xleftrightarrow{p_2,\; p_2} a_k'^{(m)}$ and $a_k'^{(m)} \xleftrightarrow{q_2,\; q_2} c_{k+1}'^{(m)}$.

For every $n \ge 2$, write $m = n - 1$ and define $\psi_n \in \mathrm{Mor}(b_1, b_m)$ over $\mathbb{F}_2$ by:
$$\psi_n := \bigl(b_0^{(1)},\; b_{\mathrm{top}}^{(m)},\; e_b\bigr) + \bigl(c_1^{(1)},\; a_m^{(m)},\; p_2\bigr) + \bigl(a_1'^{(1)},\; c_1'^{(m)},\; q_2\bigr).$$

### Theorem 1.1 ($\psi_n$ is closed and homogeneous)
1. **$\partial \psi_n = 0$:** Directly expand $\partial \psi_n = \delta_{b_m} \circ \psi_n + \psi_n \circ \delta_{b_1}$ over $\mathbb{F}_2$:
   - From $(b_0^{(1)}, b_{\mathrm{top}}^{(m)}, e_b)$:
     - Out of $b_{\mathrm{top}}^{(m)}$: $(b_0^{(1)}, a_m^{(m)}, p_3) + (b_0^{(1)}, c_1'^{(m)}, q_3)$.
     - Into $b_0^{(1)}$: $(c_1^{(1)}, b_{\mathrm{top}}^{(m)}, p_3) + (a_1'^{(1)}, b_{\mathrm{top}}^{(m)}, q_3)$.
   - From $(c_1^{(1)}, a_m^{(m)}, p_2)$:
     - Out of $a_m^{(m)}$: $a_m^{(m)} \xrightarrow{p_1} b_{\mathrm{top}}^{(m)}$ gives $(c_1^{(1)}, b_{\mathrm{top}}^{(m)}, p_2 p_1 = p_3)$ (cancels); $a_m^{(m)} \xrightarrow{q_2} c_m^{(m)}$ gives $p_2 q_2 = 0$.
     - Into $c_1^{(1)}$: $b_0^{(1)} \xrightarrow{p_1} c_1^{(1)}$ gives $(b_0^{(1)}, a_m^{(m)}, p_1 p_2 = p_3)$ (cancels); $a_1^{(1)} \xrightarrow{q_2} c_1^{(1)}$ gives $q_2 p_2 = 0$.
   - From $(a_1'^{(1)}, c_1'^{(m)}, q_2)$:
     - Out of $c_1'^{(m)}$: $c_1'^{(m)} \xrightarrow{q_1} b_{\mathrm{top}}^{(m)}$ gives $(a_1'^{(1)}, b_{\mathrm{top}}^{(m)}, q_2 q_1 = q_3)$ (cancels); $c_1'^{(m)} \xrightarrow{p_2} a_1'^{(m)}$ gives $q_2 p_2 = 0$.
     - Into $a_1'^{(1)}$: $b_0^{(1)} \xrightarrow{q_1} a_1'^{(1)}$ gives $(b_0^{(1)}, c_1'^{(m)}, q_1 q_2 = q_3)$ (cancels); $c_1'^{(1)} \xrightarrow{p_2} a_1'^{(1)}$ gives $p_2 q_2 = 0$.
   All 8 nonzero terms cancel in 4 pairs mod $2$. $\square$

2. **Bigrading of $\psi_n$:**
   With uncentered grading normalized by $(d_2, a)(b_0^{(k)}) = (0, 0)$ for all $k$:
   - Every term has $\Delta d_2 = +2$ (i.e., homological degree $\Delta d = +1$).
   - Under $w_H = (1,-1,-1,1)$ ($v_s = v_w$), $a_H(b_{\mathrm{top}}^{(m)}) = 4m = 4(n-1)$, $a_H(a_m^{(m)}) = 4m-1$, $a_H(c_1^{(1)}) = 1$, $a_H(p_2) = 2$, so every term has $\Delta a_H = +4(n-1)$ (similarly $a_H(c_1'^{(m)}) = 4m-1$, $a_H(a_1'^{(1)}) = 1$, $a_H(q_2) = 2$).
   - Under $w_D = (1,-1,1,-1)$ ($v_s \neq v_w$), $a_D(b_{\mathrm{top}}^{(m)}) = 0$, $a_D(p_2) = 0$, $a_D(q_2) = 0$, so every term has $\Delta a_D = 0$. $\square$

### Theorem 1.2 (Exact mapping cone homotopy equivalence $\mathrm{Cone}(\psi_n) \simeq b_n$)
Form the curved type D mapping cone $C_n = \mathrm{Cone}(\psi_n) = b_m \oplus b_1$ with differential $\delta_{C_n} = \begin{pmatrix} \delta_{b_m} & \psi_n \\ 0 & \delta_{b_1} \end{pmatrix}$ ($4n+4$ generators).
Since $\psi_n$ contains the unique length-$0$ arrow $x_0 := b_0^{(1)} \xrightarrow{e_b} b_{\mathrm{top}}^{(m)} =: y_0$ (and there is no arrow $y_0 \to x_0$), Gaussian elimination of $(x_0, y_0)$ over $\mathbb{F}_2$:
- Removes $x_0$ and $y_0$ (leaving $4n+2$ generators);
- Adds the zigzag arrows $a_m^{(m)} \xrightarrow{p_1 \cdot p_1 = p_2} c_1^{(1)}$ and $c_1'^{(m)} \xrightarrow{q_1 \cdot q_1 = q_2} a_1'^{(1)}$ (all cross-terms vanish since $p_1 q_1 = q_1 p_1 = 0$);
- Retains the two $\psi_n$ arrows $c_1^{(1)} \xrightarrow{p_2} a_m^{(m)}$ and $a_1'^{(1)} \xrightarrow{q_2} c_1'^{(m)}$.

Relabeling $0,\dots,2m \mapsto 0,\dots,2m$, $(c_1^{(1)}, a_1^{(1)}, b_{\mathrm{top}}^{(1)}, c_1'^{(1)}, a_1'^{(1)}) \mapsto (2m+1,\dots,2m+5)$, and $2m+2,\dots,4m+1 \mapsto 2m+6,\dots,4m+5$ yields **$b_n$ identically** (same idempotents, same $8n+4$ arrows, zero extra or missing arrows).

The explicit Gaussian elimination morphisms $p : C_n \to b_n$, $i : b_n \to C_n$, and homotopy $h : C_n \to C_n$ given by
- $p(u) = u$ ($u \neq x_0, y_0$), $p(x_0) = 0$, $p(y_0) = (c_1^{(1)}, p_1) + (a_1'^{(1)}, q_1)$,
- $i(u) = u$ ($u \notin \{a_m^{(m)}, c_1'^{(m)}\}$), $i(a_m^{(m)}) = a_m^{(m)} + (x_0, p_1)$, $i(c_1'^{(m)}) = c_1'^{(m)} + (x_0, q_1)$,
- $h(y_0) = (x_0, e_b)$ and $h = 0$ elsewhere,

satisfy $\partial p = 0$, $\partial i = 0$, $p \circ i = \mathrm{id}_{b_n}$, and $i \circ p + \mathrm{id}_{C_n} = \partial h$. Moreover, $p \circ \mathrm{inc} = f_{\mathrm{bot}} : b_{n-1} \to b_n$ and $\mathrm{proj} \circ i = g_{\mathrm{top}} : b_n \to b_1$, where `inc` and `proj` are the canonical cone inclusion and projection. $\square$

### Corollary 1.3 (Exact triangle and conditional induction for $\chi_n(u)$ and $n$)
For every curved type D structure $R$ over $\mathcal{A}^\partial$, applying $\mathrm{Mor}(R, -)$ to $b_{n-1} \xrightarrow{\mathrm{inc}} C_n \xrightarrow{\mathrm{proj}} b_1$ and substituting $C_n \simeq b_n$ produces the long exact sequence:
$$\cdots \longrightarrow \mathrm{HF}_d(R, b_1) \xrightarrow{\;(\psi_n)_*\;} \mathrm{HF}_{d+1}(R, b_{n-1}) \xrightarrow{\;(f_{\mathrm{bot}})_*\;} \mathrm{HF}_{d+1}(R, b_n) \xrightarrow{\;(g_{\mathrm{top}})_*\;} \mathrm{HF}_{d+1}(R, b_1) \longrightarrow \cdots.$$

In **centered** Alexander grading ($\tilde a(b_k) = a(b_k) - 2k$ under $w_H$, and unchanged under $w_D$), the shifts are:
- Under $w_H$ ($v_s = v_w$): $u^{-2} b_{n-1}$ and $u^{+2(n-1)} b_1$;
- Under $w_D$ ($v_s \neq v_w$): $0$ and $0$.

**Induction:** Suppose $\mathrm{HF}(R, b_1)$ is concentrated in a single homological grading $d = d_0$. By induction on $n$, $\mathrm{HF}(R, b_{n-1})$ is also concentrated in grading $d_0$. Since $\psi_n$ has $\Delta d = +1$, the map $(\psi_n)_* : \mathrm{HF}_{d_0}(R, b_1) \to \mathrm{HF}_{d_0+1}(R, b_{n-1}) = 0$ vanishes identically. Therefore the exact sequence splits into a short exact sequence, giving:
- **($v_s = v_w$):** $\mathrm{HF}(R, b_n) \cong \bigl(u^{-2}\chi_{n-1}(u) + u^{2(n-1)}\bigr)\mathrm{HF}(R, b_1) = \chi_n(u)\,\mathrm{HF}(R, b_1)$, since $u^{-2}\sum_{k=0}^{n-2} u^{2(n-2-2k)} + u^{2(n-1)} = \sum_{j=0}^{n-1} u^{2(n-1-2j)} = \chi_n(u)$.
- **($v_s \neq v_w$):** $\mathrm{HF}(R, b_n) \cong \bigl((n-1) + 1\bigr)\mathrm{HF}(R, b_1) = n\,\mathrm{HF}(R, b_1)$. $\square$

*(Remark: by the idempotent swap $a \leftrightarrow c, b \leftrightarrow d$, the exact same proof applies verbatim to $d_n = i_n(0/1; \{1,4\})$.)*

---

## 2. VERIFIED COMPUTATIONALLY

All scripts run with `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`, all exited `0`:

| Script | Key Verified Assertions |
| --- | --- |
| `01_inspect_bn.py` | Verified `build_in_pq(0,1,n,0) == build_bn(n)` identically for `n = 1, 2`; printed exact `(d2, cent_aw)` tables for `b_1, b_2, b_3` under `w_H` and `w_D`. |
| `02_check_exact_triangles.py` | Computed `Mor(b_1, b_n)` (`n=1,2,3`), `Mor(b_2, b_1)`, `Mor(r(0/1), b_n) = 0` (`w_D`), and `Mor(b_1, d_1) = 0`. Located the unique `dim=1` generator $\psi_n$ at `(d=1, cent_aw=+4)` in `Mor(b_1, b_1)` and `(d=1, cent_aw=+6)` in `Mor(b_1, b_2)`. |
| `03_inspect_reps.py` | Printed exact cycle representatives for `Mor(b_1, b_2)`, `Mor(r(1/1), b_{1,2})` (`w_H`), and `Mor(r(1/2), b_{1,2})` (`w_D`). |
| `04_test_short_exact_seq.py` | Asserted `d(f_bot)=0`, `d(g_top)=0`, `g_top o f_bot = d(b_top, b_0, e_b)` for `n=2,3,4`. Asserted exact injectivity of `(f_bot)_*`, surjectivity of `(g_top)_*`, and `totN = totA + tot1` for `w_H` (`1/1, 1/2, 1/3, 3/4`) and `w_D` (`1/2, 2/1, 1/4`), `n=2,3`. |
| `05_prove_cone_iso.py` | Asserted `d(psi_n)=0`, `d^2 = p4 + q4` on `Cone(psi_n)`, `psi_d2 = {2}`, and Gaussian elimination produces `b_n` with `extra=0, missing=0` for `n = 2, 3, 4, 5, 6`. |
| `06_verify_he_and_single_d.py` | Asserted exact homotopy equivalence identities `d(p)=0, d(i)=0, p o i == id_bn, i o p + id_Cone == d(h)` for `n = 2, 3, 4, 5`. Asserted single-$d$ concentration of `HF(r(p/q), b_1)` across **27/27** slopes (`15` under `w_H`, `12` under `w_D`). |
| `07_verify_full_induction.py` | Asserted `p o inc == f_bot` and `proj o i == g_top` for `n = 2..6`. Asserted `rk(psi_n_*) = 0` (`n=2,3`) and exact $\chi_n(u)$ / $n$ factorization (`n=2,3,4`) on `w_H` (`1/1, 1/2, 1/3, 3/4`) and `w_D` (`1/2, 2/1, 1/4, 3/2`). |

---

## 3. REFUTED

- **Naive chain-level truncation $\Delta k = 0$ on $\mathrm{Mor}(r(p/q), b_n)$** (already refuted in Track 1; confirmed unnecessary here because the exact triangle $\mathrm{Cone}(\psi_n) \simeq b_n$ works directly on the full complex without deleting any differentials).

---

## 4. OPEN (Single Remaining Sub-Lemma)

1. **Single-$d$ concentration of $\mathrm{HF}(r(p/q), b_1)$ for all coprime $(p, q)$ with $v_{p/q} \neq v_w$:**
   Corollary 1.3 proves Lemma 1 with zero gaps **given** that $\mathrm{HF}(r(p/q), b_1)$ is concentrated in a single homological grading $d = d_0(p/q)$ (or equivalently, that $(\psi_n)_* = 0$ on $\mathrm{HF}(r(p/q), b_1)$ for all $n \ge 2$). This is verified on 27/27 slopes (`d = 1.0` or `1.5`, total dim `4|p|`), and should be proved universally for all coprime $(p, q)$ in tandem with Lemma 2 ($\mathrm{HF}(r(p/q), b_1) = V_t^2 D_{p/q}(u)$).
