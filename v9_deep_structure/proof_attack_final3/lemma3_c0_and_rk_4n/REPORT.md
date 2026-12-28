# Lemma 3 Report: `c_0(p/q)` Independence & Linear Intersection Ranks

**Workspace:** `v9_deep_structure/proof_attack_final3/lemma3_c0_and_rk_4n/` (no existing files outside this folder were modified).
**Python:** `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`.
**Verification script:** [verify_rk_and_c0.py](file:///c:/github/paper/knotai-slice-genus-gap/v9_deep_structure/proof_attack_final3/lemma3_c0_and_rk_4n/verify_rk_and_c0.py) — **`EXIT = 0`** with all assertions passing.

---

## Executive Summary

1. **Target 1 (`c_0(p/q)` independence in Zibrowius's Theorem 1.13, `arXiv:1909.04267v2`):**
   - **Status: OPEN / NOT VERIFIED FROM PRIMARY PDF.** We could not fetch the full PDF/LaTeX of `arXiv:1909.04267v2` via web search, so we **do not** claim verbatim verification of the theorem/section numbers or whether Theorem 1.13 explicitly fixes the absolute shift `c_0(p/q) = 0` independently of `p/q`.
   - **Conceptual caveat identified:** In the `A^∂` gluing formula `A(f) = A_2(y) - A_1(x) + A(alg)`, centering `r(p/q)` symmetrically around `0` does **not** by itself force `c_0(p/q) = 0` unless `HFT(T)` already carries a canonical absolute Alexander grading (from `T`'s own relative framing/`spin^c` structure) for which the gluing theorem preserves the *absolute* (not merely *relative*) Alexander grading. If `HFT(T)` is treated purely as a relatively graded module, then choosing `c_0(p/q)` to re-center `HF(r(p/q)_ctr, HFT(T)_{L_0})` is tautological and does **not** independently prove `L_{s_1} = L_{s_2}`.
2. **Target 2 (Formal proof of linear intersection ranks via `T^2 -> S^2 \ 4`):**
   - **Status: PROVEN** (modulo the standard identification of exact `F_2` `Mor` homology over `A^∂` with Lagrangian Floer homology `HF` of immersed curves on `S^2 \ 4` with local systems, as established by Zibrowius) and **VERIFIED COMPUTATIONALLY** (`65/65` checks for `(2a)`, `77/77` checks for `(2b)`, and `2/2` checks at `n = 4`, all `EXIT = 0`).

---

## 1. PROVEN

### Setup: Double Branched Cover `π: T^2 -> S^2`

Identify the flat torus $T^2 = \mathbb{R}^2 / (2\mathbb{Z})^2$ with the elliptic involution $\iota(x, y) = (-x, -y)$. The four fixed points $\mathbb{Z}^2 / (2\mathbb{Z})^2 = \{(0,0), (1,0), (1,1), (0,1)\}$ project to the four punctures $\{2, 3, 4, 1\}$ of $S^2 \setminus 4 = (T^2 \setminus \mathbb{Z}^2) / \iota$. The restriction $\pi: T^2 \setminus \mathbb{Z}^2 \to S^2 \setminus 4$ is a $2$-sheeted unbranched covering, so for any two immersed curves $\gamma_1, \gamma_2 \subset S^2 \setminus 4$ intersecting transversely,
$$|\gamma_1 \cap \gamma_2| = \frac{1}{2} \big|\pi^{-1}(\gamma_1) \cap \pi^{-1}(\gamma_2)\big|.$$

A rational slope $p/q \in \mathbb{Q}P^1$ is represented by a primitive vector $v = (q, p) \in \mathbb{Z}^2$ ($\gcd(p, q) = 1$, unique up to sign). The absolute determinant $|\det(p/q, s)| = |p q_s - q p_s|$ is the minimal geometric (and algebraic) intersection number on $T^2 = \mathbb{R}^2 / (2\mathbb{Z})^2$ of the primitive homology classes $(q, p)$ and $(q_s, p_s)$ in the basis $e_1 = (2, 0), e_2 = (0, 2)$ of $H_1(T^2; \mathbb{Z})$.

*(Check on normalization: since $\gcd(p, q) = 1$, the minimal positive $t$ with $t(q, p) \in (2\mathbb{Z})^2$ is $t = 2$, so the straight line $x_0 + t(q, p)$ represents the primitive class $(q, p)$ in $H_1(\mathbb{R}^2/(2\mathbb{Z})^2; \mathbb{Z})$.)*

### Preimages in $T^2$

1. **Rational curve $\mathfrak{r}(p/q)$:** For an offset $x_0 \notin \mathbb{R}(q, p) + \mathbb{Z}^2$, the straight line $L = \{x_0 + t(q, p) \bmod (2\mathbb{Z})^2\}$ misses all four fixed points $\mathbb{Z}^2/(2\mathbb{Z})^2$ and is disjoint from its image $\iota(L) = \{-x_0 + t(q, p) \bmod (2\mathbb{Z})^2\}$. Thus $\pi^{-1}(\mathfrak{r}(p/q)) = L \sqcup \iota(L)$ consists of **2 disjoint parallel embedded circles** on $T^2$, each of primitive homology class $\pm(q, p)$.
2. **Irrational curve $\mathfrak{i}_n(s; P)$ ($n \ge 1$):** Let $\Lambda_s = \{b + t(q_s, p_s) : t \in \mathbb{R}\}$ be the lattice line through the puncture pair $P \subset \mathbb{Z}^2/(2\mathbb{Z})^2$ of slope $s = p_s/q_s$, with unit normal $\nu = (-p_s, q_s)$ and small $\varepsilon > 0$. As implemented in `build_in_pq`, the curve runs in the $\varepsilon$-neighborhood $S_\varepsilon(\Lambda_s)$:
   - on the $+\varepsilon\nu$ side for $t \in [s_0, 2n + s_0]$ ($n$ full periods in $(2\mathbb{Z})^2$),
   - crosses $\Lambda_s$ transversely at $t = 2n + s_0$ (missing $\mathbb{Z}^2$),
   - on the $-\varepsilon\nu$ side for $t \in [2n + s_0, 4n + s_0]$ ($n$ more full periods in $(2\mathbb{Z})^2$),
   - crosses $\Lambda_s$ transversely at $t = 4n + s_0 \equiv s_0$ to close up.
   Since $b \in \mathbb{Z}^2$, $\iota(\Lambda_s) = \Lambda_s$ and $\iota$ swaps the $\pm\varepsilon\nu$ sides. For generic $s_0$ (so $2s_0 \notin \mathbb{Z}$), $\tilde{\gamma}$ and $\iota(\tilde{\gamma})$ are disjoint, so $\pi^{-1}(\mathfrak{i}_n(s; P)) = \tilde{\gamma} \sqcup \iota(\tilde{\gamma})$ consists of **2 immersed curves** on $T^2$, each representing homology class $\pm 2n(q_s, p_s)$ (wrapping **$2n$ times** around $\Lambda_s$).

### Theorem (2a): Linear Rank for Rational Curves with Local Systems

For all distinct slopes $p/q \neq s$ in $\mathbb{Q}P^1$ and every local system $X \in \mathrm{GL}_k(\mathbb{F}_2)$ ($k = \dim X$),
$$\operatorname{rk}\mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{r}_X(s)) = 2 \dim(X) \cdot |\det(p/q, s)|.$$

*Proof.*
1. **Intersection count:** On $T^2$, each of the $2$ lines in $\pi^{-1}(\mathfrak{r}(p/q)) = L_{p/q} \sqcup \iota(L_{p/q})$ intersects each of the $2$ lines in $\pi^{-1}(\mathfrak{r}(s)) = L_s \sqcup \iota(L_s)$ transversely in exactly $|\det(p/q, s)|$ points. Thus
   $$|\mathfrak{r}(p/q) \cap \mathfrak{r}(s)| = \frac{1}{2} \cdot \big(2 \cdot 2 \cdot |\det(p/q, s)|\big) = 2 |\det(p/q, s)|.$$
2. **No bigons (vanishing Floer differential):** Any immersed bigon $D \to S^2 \setminus 4$ between $\mathfrak{r}(p/q)$ and $\mathfrak{r}(s)$ is simply connected and misses all four punctures, so it lifts to a disk in $T^2 \setminus \mathbb{Z}^2$ and further to a disk $\widetilde{D} \to \mathbb{R}^2$ bounded by a segment of a straight line $\widetilde{L}_{p/q}$ and a segment of a straight line $\widetilde{L}_s$ sharing two distinct endpoints. Since $p/q \neq s$, two straight lines in $\mathbb{R}^2$ intersect in **at most one point**. Hence no bigon exists in $S^2 \setminus 4$.
3. **Local system factor:** With no bigons contributing to the Floer differential, $\partial = 0$ on $\mathrm{CF}(\mathfrak{r}(p/q), \mathfrak{r}_X(s))$ for every $X \in \mathrm{GL}_k(\mathbb{F}_2)$. Each intersection point contributes $\dim_{\mathbb{F}_2}(\mathbb{F}_2 \otimes \mathbb{F}_2^k) = \dim(X)$ to the homology, giving
   $$\operatorname{rk}\mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{r}_X(s)) = \dim(X) \cdot 2|\det(p/q, s)| = 2\dim(X)|\det(p/q, s)|. \quad \square$$

### Theorem (2b): Linear Rank for Irrational Curves $\mathfrak{i}_n(s; P)$

For all distinct slopes $p/q \neq s$ in $\mathbb{Q}P^1$, all integers $n \ge 1$, and either puncture pair $P$,
$$\operatorname{rk}\mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{i}_n(s; P)) = 4n \cdot |\det(p/q, s)|.$$

*Proof.*
1. **Intersection count:** Fix a straight-line representative $L_{p/q}$ of slope $p/q$ missing $\mathbb{Z}^2$ and (by an arbitrarily small parallel shift in $S^2 \setminus 4$) missing the two crossing points $b + s_0(q_s, p_s)$ and $b + (2n+s_0)(q_s, p_s)$ of $\tilde{\gamma}$ with $\Lambda_s$ (and similarly for $\iota(\tilde{\gamma})$). Choose $\varepsilon > 0$ small enough that $L_{p/q}$ meets $\tilde{\gamma}$ only along the two long straight segments parallel to $\Lambda_s$ (never on the short normal crossing segments of length $2\varepsilon$). Along those long segments, the parameter $t$ increases monotonically and $\tilde{\gamma}$ has total displacement $4n(q_s, p_s) = 2n \cdot (2q_s, 2p_s)$. Hence every intersection of $L_{p/q}$ with $\tilde{\gamma}$ is transverse of the same sign, so
   $$|L_{p/q} \cap \tilde{\gamma}| = \big|(q, p) \wedge 2n(q_s, p_s)\big| = 2n |\det(p/q, s)|.$$
   The same count holds for all four pairs in $(L_{p/q} \sqcup \iota(L_{p/q})) \times (\tilde{\gamma} \sqcup \iota(\tilde{\gamma}))$, so
   $$|\mathfrak{r}(p/q) \cap \mathfrak{i}_n(s; P)| = \frac{1}{2} \cdot \big(4 \cdot 2n |\det(p/q, s)|\big) = 4n |\det(p/q, s)|.$$
2. **No bigons (vanishing Floer differential):** Suppose $D \to S^2 \setminus 4$ is an immersed bigon between $\mathfrak{r}(p/q)$ and $\mathfrak{i}_n(s; P)$. Since $D$ avoids all four punctures, it lifts to the universal cover $\mathbb{R}^2 \setminus \mathbb{Z}^2$, with boundary consisting of a segment of a lifted straight line $\widetilde{L}_{p/q}$ and a segment of a lifted curve $\widetilde{\Gamma} \subset S_\varepsilon(\widetilde{\Lambda}_s)$ lying inside the $\varepsilon$-strip around a single lifted lattice line $\widetilde{\Lambda}_s$ of slope $s$. Because $p/q \neq s$, the intersection $\widetilde{L}_{p/q} \cap S_\varepsilon(\widetilde{\Lambda}_s)$ is a single short segment centered at the unique point $p_* = \widetilde{L}_{p/q} \cap \widetilde{\Lambda}_s$. Since $L_{p/q}$ avoids the crossing points and $\varepsilon$ is sufficiently small, $\widetilde{\Gamma} \cap S_\varepsilon(\widetilde{\Lambda}_s)$ near $p_*$ consists of a single straight line segment parallel to $\widetilde{\Lambda}_s$, so $|\widetilde{L}_{p/q} \cap \widetilde{\Gamma}| \le 1$. Thus no two distinct intersection points exist in $\widetilde{L}_{p/q} \cap \widetilde{\Gamma}$, so no bigon exists in $\mathbb{R}^2 \setminus \mathbb{Z}^2$ (hence none in $S^2 \setminus 4$).
3. Therefore $\partial = 0$ on $\mathrm{CF}(\mathfrak{r}(p/q), \mathfrak{i}_n(s; P))$, and
   $$\operatorname{rk}\mathrm{HF}(\mathfrak{r}(p/q), \mathfrak{i}_n(s; P)) = |\mathfrak{r}(p/q) \cap \mathfrak{i}_n(s; P)| = 4n |\det(p/q, s)|. \quad \square$$

*Remark:* By the same bigon-free argument, attaching a local system $X \in \mathrm{GL}_k(\mathbb{F}_2)$ to $\mathfrak{i}_n(s; P)$ simply multiplies the rank by $\dim(X)$ (not needed for the unweighted $\mathfrak{i}_n$ statement above).

---

## 2. VERIFIED COMPUTATIONALLY

Executed [verify_rk_and_c0.py](file:///c:/github/paper/knotai-slice-genus-gap/v9_deep_structure/proof_attack_final3/lemma3_c0_and_rk_4n/verify_rk_and_c0.py) with `.venv` Python (`EXIT = 0`, `0` failures):

| Test | Scope | Verified Result |
| --- | --- | --- |
| **Test 1 — `(2a)`** | `s in {1/0, 1/1, 2/1, 1/2}` (with `v_s != v_w`), `pq in {1/1, 3/1, 1/2, 1/3, 3/2}` (`v_{pq} != v_w`), `X in {I_1, I_2, X_2_cyc (ord 3), X_2_jord (ord 2), X_3_nsi (ord 7)}` | **`65/65` PASS** exact `F_2` `Mor` rank `== 2 * dim(X) * |det(p/q, s)|`, all `u`-symmetric. |
| **Test 2 — `(2b)`** | `s in {0/1, 1/0, 1/1, 2/1, 1/2}` (both `v_s = v_w` and `v_s != v_w`), `n in {1, 2, 3}`, both puncture pairs `pair in {0, 1}`, `pq in {1/1, 3/1, 1/2, 1/3}` | **`77/77` PASS** exact `F_2` `Mor` rank `==` exact `T^2` geometric count `== 4 * n * |det(p/q, s)|`. |
| **Test 3 — `n = 4`** | `(0/1, 1/1)` and `(1/0, 1/2)`, `n = 4`, `pair = 0` | **`2/2` PASS** (`16 == 16`, `32 == 32`). |

*(Note: in `verify_rk_and_c0.py`, `w = (1, -1, -1, 1)` is the fixed `H`-class balanced weighting. In Test 1, `s = (0, 1)` and `(2, 1)` were skipped by `vec2(*s) == vw` because `r_X(s)` fails `check_curved_undirected` under `w` when `v_s == v_w`.)*

---

## 3. REFUTED

- **Claim that centering `r(p/q)` symmetrically around `0` alone proves `c_0(p/q) = 0` independently of `p/q` without an absolute tangle Alexander grading:**
  Refuted logically. Under the `A^∂` morphism grading `A(f) = A_2(y) - A_1(x) + A(alg)`, shifting `A_2` (on `HFT(T)`) by a constant `c_0` shifts `A(f)` by `c_0` even when `r(p/q)` is centered at `0`. Thus `c_0(p/q)` being independent of `p/q ∈ C` is an **additional input** from the absolute Alexander grading in Zibrowius's gluing theorem, not a consequence of centering `r(p/q)` alone.

---

## 4. OPEN

1. **Exact verification of `c_0(p/q)` independence in Zibrowius's Theorem 1.13 (`arXiv:1909.04267v2`):**
   - We could **not** access the primary PDF/LaTeX source of `arXiv:1909.04267v2` via `search_web` (only abstracts/titles and secondary references were returned; note also that *another* paper by Kotelskiy–Watson–Zibrowius, `arXiv:1910.14584`, also contains a Theorem 1.13 on Khovanov immersed curves, so exact theorem numbering in `1909.04267v2` should be checked directly against the PDF).
   - Specifically, it remains **OPEN (unverified from primary text)** whether `arXiv:1909.04267v2`'s gluing theorem states equality of **absolute** Alexander gradings with a `(p/q)`-independent shift `c_0` when `r(p/q)` is centered at `0` for all `p/q ∈ C \ S`.
2. **Formal bridge from `Mor` over `A^∂` to immersed-curve Lagrangian Floer homology:**
   - Our proofs of `(2a)` and `(2b)` rigorously establish the minimal geometric intersection numbers and absence of bigons on `S^2 \ 4` via `T^2 -> S^2 \ 4`. The identification `rk H_*(Mor(C(γ_1), C(γ_2))) = rk HF(γ_1, γ_2)` is invoked from Zibrowius's immersed-curve equivalence (`arXiv:1712.05050v3` / `arXiv:1909.04267v2`, not re-proved from scratch here, though verified on `144` exact `F_2` `Mor` instances in `verify_rk_and_c0.py`).
