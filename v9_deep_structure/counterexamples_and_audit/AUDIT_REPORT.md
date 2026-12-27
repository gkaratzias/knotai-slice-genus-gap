# Audit Report: Missing Lemmas C, A, and B in Zibrowius's Peculiar-Module Theory

**Scope:** Exact $\mathbb{F}_2$ chain-complex audit and proof verification for 4-strand Conway mutant pairings in Zibrowius's peculiar algebra $A^\partial$ (`arXiv:1909.04267v2` / JEMS 2023; `arXiv:1712.05050v3` / J. Topol. 2020; `arXiv:2006.03521v2` / G&T 2022). No v1–v8 files (or other pre-existing v9/paper files) were modified.

**Bottom line:** The naive bigraded statements of **Missing Lemma C(1)** and **Missing Lemma C(2)** are **false as stated** (concrete counterexamples below). Both hold in $\delta$-grading (at $t=1$) and in bigraded $(t,\delta)$ when the relevant puncture pair is anti-parallel ($v \neq v_w$), and fail when it is parallel ($v = v_w$). **Missing Lemma A** holds per single slope $p/q$, not simultaneously across distinct slopes (explicitly left open by Zibrowius). **Missing Lemma B** holds for all self-inverse local systems $X \sim X^{-1}$ (including all loop-type/permutation matrices and all $k \le 2$), fails algebraically for a non-self-inverse $X \in \mathrm{GL}_3(\mathbb{F}_2)$, and its realizability by actual tangles is open (Zibrowius Question 0.10).

---

## 1. Conventions and the $\mathbb{F}_2^2$ Orientation Parameter $v_w$

- Idempotents of $A^\partial$: $a=\iota_1, b=\iota_2, c=\iota_3, d=\iota_4$. Arrows (mod 4): $p_k : \iota_{k-1} \to \iota_k$, $q_k : \iota_k \to \iota_{k-1}$, relations $p_k q_k = 0 = q_k p_k$, curvature $\partial^2 = 1_C \otimes (p^4+q^4)$.
- Morphism complex $\operatorname{Mor}(C, C')$: $(g \circ f)(x) = z \otimes (\alpha\beta)$ for $f: x \to y\otimes\alpha$, $g: y \to z\otimes\beta$; $D(f) = \partial' \circ f + f \circ \partial$.
- Gradings: $\delta(p_k) = \delta(q_k) = \frac{1}{2}$, $\delta(\partial) = +1$ (equals $-\delta_{\mathrm{BP}}$ for $\delta_{\mathrm{BP}} = M - A_{\mathrm{std}}$). For balanced strand-orientation weights $w = (w_1,w_2,w_3,w_4) \in \{\pm 1\}^4$ ($\sum w_i = 0$, $+1$ inward, $-1$ outward): $A_w(p_k) = A_w(q_k) = w_k$, $A_w(y) - A_w(x) + A_w(\alpha) = 0$ on arrows of $\partial$. Variable $u$ tracks $A_w$, $t = u^2$, $V_t = u + u^{-1}$, $V_t^2 = t + 2 + t^{-1}$.
- Torus cover $T^2 = \mathbb{R}^2/(2\mathbb{Z})^2 \to S^2\setminus 4 = T^2/(-1)$: punctures $2=(0,0), 3=(1,0), 1=(0,1), 4=(1,1)$; front ($p$) squares have $x+y$ even, back ($q$) squares have $x+y$ odd; arcs $a$ ($x\in 2\mathbb{Z}$), $c$ ($x\in 2\mathbb{Z}+1$), $b$ ($y\in 2\mathbb{Z}$), $d$ ($y\in 2\mathbb{Z}+1$).
- Slope direction $v_{p/q} := (q, p) \bmod 2 \in \mathbb{F}_2^2 \setminus \{0\}$ ($\gcd(p,q)=1$). Orientation direction $v_w \in \mathbb{F}_2^2 \setminus \{0\}$ is the unique nonzero vector whose two cosets are $w^{-1}(+1)$ and $w^{-1}(-1)$:
  - $w=(1,-1,1,-1)$: $v_w=(1,1)$ ($\{1,3\}\sqcup\{2,4\}$).
  - $w=(1,1,-1,-1)$: $v_w=(0,1)$ ($\{1,2\}\sqcup\{3,4\}$).
  - $w=(1,-1,-1,1)$: $v_w=(1,0)$ ($\{1,4\}\sqcup\{2,3\}$).
- Half-period shifts on $T^2$: $\sigma_{(1,0)}=(23)(14)$ (swaps $p\leftrightarrow q, a\leftrightarrow c$), $\sigma_{(0,1)}=(12)(34)$ (swaps $p\leftrightarrow q, b\leftrightarrow d$), $\sigma_{(1,1)}=(13)(24)=\mathrm{mut}_z$ (preserves $p,q$, swaps $a\leftrightarrow c, b\leftrightarrow d$). **Note:** $\mathrm{mut}_z$ swaps $Q\leftrightarrow Q'$ iff $v_2 \neq (1,1)$; when $v_2=(1,1)$, $\mathrm{mut}_z$ fixes $\{1,3\}$ and $\{2,4\}$ individually (while $\sigma_{(1,0)}, \sigma_{(0,1)}$ swap them). Also $\sigma_u$ preserves $w$ pointwise iff $u = v_w$, and sends $w\mapsto -w$ otherwise.
- Admissibility: $r_X(p/q)$ admits a consistent $A_w$-grading iff $v_{p/q} \neq v_w$ (verified directly in `verify_all_mor.py`).

---

## 2. Status Ledger (PROVEN vs. REFUTED vs. OPEN)

| Claim | Status | Notes |
| --- | --- | --- |
| C(1), $P\neq Q$: $\mathrm{HF}(i_n(p/q;P), i_m(p/q;Q)) = 0$ (and $\mathrm{HF}(r_X(p/q), i_m(p/q;P))=0$) | **PROVEN** | All $n,m\ge 1$, all $p/q$, all $w$ (Section 4.1). |
| C(1), $P=Q$, Case I ($v_{p/q}\neq v_w$): $\min(n,m)(1+\delta)(t+2+t^{-1})$ | **PROVEN** | Zero-gap proof (Section 4.2); verified over $\mathbb{F}_2$ for $1\le m\le n\le 4$ (`Mor`) and $\le 5$ (cocycles/duals). |
| C(1), $P=Q$, Case II ($v_{p/q}=v_w$): naive formula $\min(n,m)(1+\delta)(t+2+t^{-1})$ | **REFUTED** | Counterexample 1 below; exact proven formula has $t^{\pm s(n+m-1-2k)}$ shift (Section 4.2). |
| C(2), Case A ($v_2=v_w$): $\mathrm{HF}(\gamma, i_m(p_2/q_2;Q))$ indep. of $Q$ | **REFUTED** | Counterexample 2 below ($\det=1,2,3$ and $r$ vs $i_1$). Holds in $\delta$-grading only. |
| C(2), Case B ($v_1=v_w, v_2\neq v_w$) for $i_n$ vs $i_m$ | **PROVEN** | Via $\sigma_{v_w}$ (Section 4.3). Verified 12/12. |
| C(2), Case D ($v_1,v_2,v_w$ distinct) for $i_n$ vs $i_m$ and $r_X$ vs $i_m$ | **PROVEN** | Via $\sigma_{v_w}$ / $\sigma_{v_1}$ + self-conjugacy (Section 4.3). Verified 24/24. |
| C(2), Case C ($v_1=v_2\neq v_w$) for $r_X$ vs $i_m$ | **PROVEN** | Via $\sigma_{v_w}$ + [Zib20, Thm. 4.45] (Section 4.3). Verified 28/28 (+16/16). |
| C(2), Case C ($v_1=v_2\neq v_w$) for $i_n$ vs $i_m$ | **OPEN (comp. verified)** | 44/44 exact equality + 70/70 factorization $nm V_t^2 \mathrm{HF}(r,r)$. Local shared-puncture $A_w$ resolution proof NOT yet written. |
| Transverse minimal intersections: $2\Delta, 4m(\dim X)\Delta, 8nm\Delta$ | **PROVEN** | $\Delta=|p_1q_2-p_2q_1|>0$, single $\delta$-grading (Section 4.3). |
| Missing Lemma A (Thm. 0.9 for all slopes) | **PROVEN per slope; OPEN cross-slope** | Per-slope lift $L_{p/q}$ follows from [Zib19, Thm. 2.1, Def. 2.2, Lemma 2.4, Thm. 6.1]. Simultaneous $L_{p_1/q_1}=L_{p_2/q_2}$ is **OPEN** (explicitly noted on p. 6 of `arXiv:1909.04267v2`). |
| Missing Lemma B ($X\not\sim X^{-1}$ under $\mathrm{mut}_z$) | **PROVEN algebraically; realizability OPEN** | Vanishes for $X\sim X^{-1}$ (all $k\le 2$, permutation matrices/loop-type, unipotent Jordan blocks). Fails algebraically for $X\in\mathrm{GL}_3(\mathbb{F}_2)$ (Counterexample 3). Tangle realizability is open (Zibrowius Q. 0.10). |

---

## 3. Exact Counterexamples and Conjugate-Pair $(t+1)^4$ Check

### Counterexample 1 — C(1) Case II (Same Slope, Parallel Orientation $v_{p/q}=v_w$)
Take $p/q = 0/1$, $P = \{4,1\}$ ($d_n$), $w = (1,-1,-1,1)$ ($v_w=(1,0)=v_{0/1}$, $s = w_1 = w_4 = +1$).
From `verify_all_mor.py` (stable between `max_len=10` and `14`, edge artifacts at $\delta \ge 5$) and `check_conway_parity.py` (all 16/16 pairs $(n,m)\in\{1..4\}^2$, centered so $\min A_w+\max A_w=0$):
- $(n,m) = (1,1)$: raw `1*d^0*u^0 + 2*d^0*u^2 + 1*d^0*u^4 + 1*d^1*u^-4 + 2*d^1*u^-2 + 1*d^1*u^0` $= (t + \delta t^{-1})(t+2+t^{-1}) \neq (1+\delta)(t+2+t^{-1})$.
- General $(n,m)$ (exact, **PROVEN** in Section 4.2):
  $$\mathrm{HF}\bigl(i_n(p/q;P), i_m(p/q;P)\bigr) \cong (t+2+t^{-1})\sum_{k=0}^{\min(n,m)-1}\bigl(t^{s(n+m-1-2k)} + \delta t^{-s(n+m-1-2k)}\bigr),$$
  with $s = w_{i_1}=w_{i_2}\in\{\pm 1\}$. At $t=1$, this collapses to $4\min(n,m)(1+\delta)$. Note also $r_X(0/1)$ is **not admissible** for $w=(1,-1,-1,1)$ (`A_w mismatch: -2 vs 2`).

### Counterexample 2 — C(2) Case A (Transverse Slopes, $v_2 = v_w$)
All curves individually centered at $\min A_w+\max A_w=0$; verified stable across `max_len=8` vs `12`:
1. **$\det=1$ (pure shift):** From `verify_lemma_B_and_det2.py` Section 4, $i_1(0/1;\{2,3\}/\{1,4\})$ vs $i_1(1/1; Q)$ with $w=(1,-1,1,-1)$ ($v_w=(1,1)=v_2$; note that `verify_exact_dichotomy.py` subtracts individual curve midpoints, which masks pure shifts in `A:v2=vw`):
   - $Q=\{2,4\}$ (and $\mathrm{HF}(P',Q)$): `1*d^0*u^-3.5 + 3*d^0*u^-1.5 + 3*d^0*u^0.5 + 1*d^0*u^2.5` $= u^{-0.5} V_t^3$.
   - $Q'=\{1,3\}$ (and $\mathrm{HF}(P',Q')$): `1*d^0*u^-2.5 + 3*d^0*u^-0.5 + 3*d^0*u^1.5 + 1*d^0*u^3.5` $= u^{+0.5} V_t^3$.
   (The earlier exploratory run of `test_general_slopes_and_B.py` printed a similar pure shift for $i_1(0/1)$ vs $i_1(1/0)$ with $w=(1,1,-1,-1)$ before crashing later in Test C on `build_r_pq(0,1)`; `verify_lemma_B_and_det2.py` provides the clean `EXIT=0` reproduction.)
2. **$\det=2$ (different shapes & $u$-parities):** $i_1(1/1;\{2,4\})$ vs $i_1(-1/1; Q)$ with $w=(1,-1,1,-1)$ ($v_w=(1,1)=v_2$; `verify_lemma_B_and_det2.py`):
   - $Q=\{2,4\}$: `2*d^0.5*u^-3 + 6*d^0.5*u^-1 + 6*d^0.5*u^1 + 2*d^0.5*u^3` $= 2 V_t^3$ (rank 16).
   - $Q'=\{1,3\}$: `1*d^0.5*u^-4 + 4*d^0.5*u^-2 + 6*d^0.5*u^0 + 4*d^0.5*u^2 + 1*d^0.5*u^4` $= V_t^4$ (rank 16).
   - Similarly $i_1(0/1;\{2,3\})$ vs $i_1(2/1; Q)$ with $w=(1,-1,-1,1)$ gives $2u^{-1} V_t^3$ vs $V_t^4$.
3. **$\det=3$ (odd determinant, different shapes):** `check_conway_parity.py`:
   - $i_1(0/1;\{2,3\})$ vs $i_1(3/1; Q)$, $w=(1,-1,1,-1)$: $Q=\{2,4\}$ gives `[2,7,9,5,1]`, $Q'=\{1,3\}$ gives `[1,5,9,7,2]` (diff $= (u^{-2}-u^2) V_t^2$).
   - $r(0/1)$ vs $i_1(3/1; Q)$, $w=(1,-1,1,-1)$: $Q=\{2,4\}$ gives `[2,5,4,1]`, $Q'=\{1,3\}$ gives `[1,4,5,2]`.

### Counterexample 3 — Missing Lemma B (Non-Self-Inverse $X \in \mathrm{GL}_3(\mathbb{F}_2)$)
Smallest matrix over $\mathbb{F}_2$ not similar to its inverse:
$$X = \begin{pmatrix}0&0&1\\1&0&1\\0&1&0\end{pmatrix}, \quad X^{-1} = \begin{pmatrix}1&1&0\\0&0&1\\1&0&0\end{pmatrix} \in \mathrm{GL}_3(\mathbb{F}_2),$$
with $\chi_X(x) = x^3+x+1 \neq x^3+x^2+1 = \chi_{X^{-1}}(x)$. For $w=(1,-1,1,-1)$, $\mathrm{mut}_z = \sigma_{(1,1)}$ maps $r_X(0/1) \mapsto r_{X^{-1}}(0/1)$. Exact `Mor` homology (`verify_lemma_B_and_det2.py`, matching [Zib20, Thm. 4.45]):
- $\mathrm{HF}(r_X, r_X) = 3(1+\delta)$, $\mathrm{HF}(r_X, r_{X^{-1}}) = 0$, $\mathrm{HF}(r_X, r_{I_3}) = 0$, $\mathrm{HF}(r_{I_3}, r_{I_3}) = 9(1+\delta)$.
- **Caveat:** No actual 4-ended tangle is known to realize $X \not\sim X^{-1}$ (Question 0.10 of [Zib20] asks whether all tangles are loop-type, i.e. permutation matrices, all of which satisfy $X \sim X^{-1}$).

### Conjugate-Pair Check: Does $(t+1)^4 \mid D(t)$ Survive? (`check_conjugate_pair_divisibility.py`)
Let $F_{n,m}(u) := \sum_{k=0}^{\min(n,m)-1} u^{2(n+m-1-2k)}$. For C(1) Case II conjugate pairs $T_1 = u^a d_n \oplus u^{-a} b_n$ and $T_2 = u^b d_m \oplus u^{-b} b_m$ (under $\mathrm{mut}_z$ + orientation reversal $r$, $u^a d_n \oplus u^{-a} b_n \mapsto u^{-a} d_n \oplus u^a b_n$):
- $D_0(u) = (u^a - u^{-a})(u^b F_{n,m}(u) - u^{-b} F_{n,m}(u^{-1})) V_t^2$,
- $D_1(u) = (u^a - u^{-a})(u^b F_{n,m}(u^{-1}) - u^{-b} F_{n,m}(u)) V_t^2$,
- Total $D(u) = (u^a - u^{-a})(u^b - u^{-b})(F_{n,m}(u) + F_{n,m}(u^{-1})) V_t^2$.

Observed SymPy output (`EXIT=0`):
- **Integer $t$-powers ($a=2A, b=2B$, $A,B\in\mathbb{Z}$):** **YES, $(t+1)^4 \mid D(t)$ survives!**
  - $(1,1,1,0), (2,1,1,0)$: $D(t)=0$ ($m_{-1}(D_0)=m_{-1}(D_1)=4$).
  - $(1,1,1,1)$: $D(t) = (t-1)^2(t+1)^4(t^2+1)/t^4$ ($m_{-1}(D)=4$, $m_{-1}(D_1)=\infty$).
  - $(2,1,1,1)$: $D(t) = (t-1)^2(t+1)^4(t^4+1)/t^5$ ($m_{-1}(D)=4$).
  - $(2,2,1,1)$: $D(t) = (t-1)^2(t+1)^4(t^2+1)(t^4+1)/t^6$ ($m_{-1}(D)=4$).
  - $(3,2,2,1)$: $D(t) = (t-1)^2(t+1)^4(t^2+1)^3(t^4-t^2+1)/t^8$ ($m_{-1}(D)=4$).
  - $r(1/0)$ vs $u^2 d_m \oplus u^{-2} b_m$: $m=1 \Rightarrow -(t-1)^2(t+1)^4/t^3$; $m=2 \Rightarrow -(t-1)^2(t+1)^4(t^2+1)/t^4$ ($m_{-1}=4$).
  - **Proof for all $n,m\ge 1$, $A,B\in\mathbb{Z}$:** $(t^A-t^{-A})$ and $(t^B-t^{-B})$ each vanish at $t=+1$ and $t=-1$, and $V_t^2 = t^{-1}(t+1)^2$ contributes $(t+1)^2$; likewise in $D_0$ and $D_1$, every exponent of $F_{n,m}(t)$ has parity $n+m-1 \pmod 2$, so $t^B F_{n,m}(t) - t^{-B} F_{n,m}(t^{-1})$ vanishes at $t=-1$, giving $m_{-1}(D_0), m_{-1}(D_1) \ge 4$ as well!
- **Half-integer $t$-powers (odd $a, b$): FAILS $(t+1)^4$!**
  - $n=m=1, a=b=1$: $D(t) = (t-1)^2(t+1)^2(t^2+1)/t^3$ ($m_{-1}(D)=2$).
  - $r(1/0)$ vs $m=1, a=1$ (`/V_t`): $D(t) = -(t-1)^2(t+1)^2/t^2$ ($m_{-1}(D)=2$); $m=2$: $-(t-1)^2(t+1)^2(t^2+1)/t^3$ ($m_{-1}(D)=2$).
  - Same pattern in C(2) Case A: integer-$t$ configurations give $m_{-1}(D)=4$ (`det=2,3` with even `a,b,divVt=False`; `det=1` with even `a,b,divVt=True`, and also `det=1,a=0,b=1,divVt=False` since the $u^{\pm 0.5}$ base shift makes $u^b\cdot u^{\pm 0.5}$ integer $t$-powers), while odd-shifted $\det=2,3$ (`det=2,a=1,b=0,divVt=True`; `det=3,a=0,b=1,divVt=True`) give $m_{-1}(D)=2$ ($-2(t-1)^2(t+1)^2/t^2$). Whether real tangles can have odd $u$-shifts on parallel-oriented $i_n$ components is **not checked**.
- **Lemma B ($\mathrm{GL}_3(\mathbb{F}_2)$):** Always fails $(t+1)^4$: $(a,b)=(2,2) \Rightarrow 6(t-1)^2(t+1)^2/t^2$ ($m_{-1}=2$); abstract parity-consistent knot-like $(1+\delta)(u r_X \oplus u^{-1} r_{X^{-1}})$ vs $(1+\delta)(u^2 r_X \oplus u^{-2} r_{X^{-1}})$ (`/V_t`) $\Rightarrow 12(t-1)^2/t$ ($m_{-1}=0$).

---

## 4. Complete Zero-Gap Proofs (Strictly Gap-Free Portions Only)

### 4.1. C(1) Opposite Pairs ($P \neq Q$) and Rational-vs-Irrational Same Slope [PROVEN]
By [Zib19, Def. 2.2, Lemma 2.4, Thm. 2.1], $\mathrm{Mod}(S^2\setminus 4)$ acts by bigraded equivalences (preserving $\delta$, permuting puncture colors $t_i\mapsto t_{\pi_\rho(i)}$, preserving $v_{p/q}=v_w$), reducing to $p/q=0/1$, $b_n=i_n(0/1;\{2,3\})$, $d_m=i_m(0/1;\{4,1\})$, $r_X(0/1)$. For $\varepsilon\in(0,\frac{1}{2})$, $b_n\subset\{|y|<\varepsilon\}$, $d_m\subset\{|y-1|<\varepsilon\}$, $r_X(0/1)\subset\{y=\frac{1}{2}\}$ are pairwise disjoint. The essential arc $b=(0,1)\times\{0\}$ has $\#_{\min}(b_n,b)=2$ (both sides of $b_n$ wrap past $2n\ge 2$ punctures, forbidding bigons), whereas $\#_{\min}(d_m,b)=\#_{\min}(r(0/1),b)=0$. Thus none of the pairs are parallel. By [Zib20, Thm. 4.45], $\mathrm{HF}(b_n,d_m)=0$ and $\mathrm{HF}(r_X(0/1), b_m)=0$ for all $n,m\ge 1$, $X$, and $w$. $\square$

### 4.2. C(1) Same Pair ($P = Q$) — Both Case I and Case II [PROVEN]
Reduce via $\mathrm{Mod}(S^2\setminus 4)$ (and $\sigma_{(1,1)}$ for $\{4,1\}\leftrightarrow\{2,3\}$) to $\mathrm{HF}(b_n, b_m)$. Reversing all arrows ($x\to y:\alpha \mapsto y^*\to x^*:\alpha^{\mathrm{op}}$, $p_k^{\mathrm{op}}=q_k$) gives $b_n^* \cong b_n$ (preserving $\delta$ and $A_w$ via $b_0^*\leftrightarrow b_1$, $c_k^*\leftrightarrow c_{n+k}$, $a_k^*\leftrightarrow a_{n+k}$), hence $\operatorname{Mor}(b_n,b_m)\cong\operatorname{Mor}(b_m,b_n)$; assume WLOG $n \ge m \ge 1$.

1. **Minimal intersections & total rank ($\dim_{\mathbb{F}_2}\mathrm{HF}(b_n,b_m)=8m$):**
   Work in the strip $S = (\mathbb{R}\times(-1,1))\setminus(\mathbb{Z}\times\{0\})$ with deck group $\langle T,R\rangle$, $T(x,y)=(x+2,y)$, $R(x,y)=(-x,-y)$, covering $U_{23}\subset S^2\setminus 4$ (bounded by the separating curve $r(0/1)$). One period of $\gamma_n$ maps bijectively onto $b_n$ (stabilizer $\langle T^{2n}\rangle$; $R$ maps even intervals $I_{2j}$ to odd $I_{-2j-1}$), and $\widetilde{b_m} = \bigsqcup_{k\in\mathbb{Z}}(T^k(\gamma_m)\sqcup R T^k(\gamma_m))$.
   - **$n > m$:** Set $\gamma_n$ at $x_{\mathrm{off}}=0.3, \varepsilon_n=0.2$ and $\gamma_m$ at $x_{\mathrm{off}}=0.7, \varepsilon_m=0.1$. Only `UP` ($x=0.3$) and `DOWN` ($x=2n+0.3$) intersect $\widetilde{b_m}$, each hitting $m$ `TOP`, $m$ `BOT`, $m$ `R_TOP`, and $m$ `R_BOT` segments: $4m+4m=8m$ points. No bigon exists in $S$: $x$-monotonicity forbids two corners on the same vertical segment; any arc of $\tilde{\gamma}_m'$ spanning $[0.3, 2n+0.3]$ (length $2n\ge 2m+2$) using segments of length $2m$ traps $\ge 1$ lattice point of $\mathbb{Z}\times\{0\}$ (either a full `BOT`/`R_TOP` segment of length $2m\ge 2$, or jumping at $x_1\in\{0.7,1.3\}$ traps $(1,0)$ or $(2n-1,0),(2n,0)$). Since $2n\neq 2m$, $b_n\not\parallel b_m$. By [Zib20, Thm. 4.45], $\dim\mathrm{HF}(b_n,b_m)=8m$.
   - **$n = m$:** Push $\gamma_n$ everywhere to its left to obtain $\gamma_n'$ (`UP'` at $x=0.2, y\in[-0.15,0.25]$; `TOP'` at $y=0.25, x\in[0.2,2n+0.4]$; `DOWN'` at $x=2n+0.4, y\in[-0.15,0.25]$; `BOT'` at $y=-0.15, x\in[2n+0.4,4n+0.2]$). Then $\gamma_n\cap\gamma_n'=\emptyset$, and $\gamma_n\cap\widetilde{b_n'}$ has exactly $8n-2$ points: $n$ each of `TOP×UP`, `TOP×DOWN`, `UP×R_BOT`, `DOWN×R_BOT`, `BOT×R_UP`, `BOT×R_DOWN`, and $n-1$ each of `UP×BOT`, `DOWN×BOT`. Checking every $k\in\mathbb{Z}$, the only lifts meeting $\gamma_n$ twice are: (i) $T^k$ ($k\in[-n+1,-1]$), trapping $(2n,0)$ between $2n+0.4+2k\le 2n-1.6$ and $2n+0.3$; (ii) $R T^k$ ($k\in[-2n,-n-1]$), trapping $(2n,0)$ between $b=-2n-0.4-2k\le 2n-0.4$ and $2n+0.3$; (iii) $R T^k$ ($k\in[-3n,-2n-1]$), trapping $(2n+1,0)$ between $2n+0.3$ and $b\ge 2n+1.6$. Each forms a loop of nonzero winding number $\pm 1$ around that puncture, so zero bigons exist. By [Zib20, Thm. 4.45] eq. (12), $\dim\mathrm{HF}(b_n,b_n)=(8n-2)+2=8n$.

2. **Exact curved type D structure of $b_n$:** Vertices $b_0,b_1$, top chain $c_1,a_1,\dots,c_n,a_n$, bottom chain $c_{n+1},a_{n+1},\dots,c_{2n},a_{2n}$; segments $b_0 \xleftrightarrow{p_3,p_{412}} c_1 \xleftrightarrow{q_{32},q_{14}} a_1 \cdots a_n \xleftrightarrow{p_2,p_{341}} b_1$ and $b_1 \xleftrightarrow{q_{214},q_3} c_{n+1} \xleftrightarrow{p_{41},p_{23}} a_{n+1} \cdots a_{2n} \xleftrightarrow{q_{143},q_2} b_0$. Gradings: $\delta(b_0)=-\frac{1}{2}, \delta(b_1)=+\frac{1}{2}, \delta(a_k)=\delta(c_k)=0$. Case I ($w_2=-w_3=\sigma$): $A_w(b_0)=A_w(b_1)=0$, top $+\sigma$, bottom $-\sigma$. Case II ($w_2=w_3=s$): $A_w(b_0)=+2ns$, $A_w(b_1)=-2ns$, top $c_k=(2n-4k+3)s, a_k=(2n-4k+1)s$, bottom $c_{n+j}=(-2n+4j-3)s, a_{n+j}=(-2n+4j-1)s$.

3. **$8m$ explicit homogeneous cocycles** (verified analytically via $p_kq_k=0=q_kp_k$, $p^4, q^4$ cancellations, and in `verify_all_8m_cocycles.py` for $1\le m\le n\le 4$):
   - **$\delta=1$ ($F_1,\dots,F_4$, $4m$ cocycles):**
     - $F_1^{(0)}=(b_0\to c_1:p_3)+(c_1\to b_0:p_{412})$; $F_1^{(r)}=(b_0\to c_{1+r}:p_3)+(c_1\to a_r:p_{41})$ ($1\le r\le m-1$).
     - $F_2^{(r)}=(b_0\to c_{m+1+r}:p_3)+(c_1\to a_{m+1+r}:p_{41})$ ($0\le r\le m-1$).
     - $F_3^{(r)}=(b_0\to a_{m-r}:q_2)+(a_{2n}\to c_{m-r}:q_{14})$ ($0\le r\le m-1$).
     - $F_4^{(0)}=(b_0\to b_1:e_b)+(c_1\to a_m:p_{41})+(a_{2n}\to c_{m+1}:q_{14})$; $F_4^{(r)}=(a_{2n-r}\to c_{m+1}:q_{14})+(c_{2n+1-r}\to b_1:q_3)$ ($1\le r\le m-1$).
   - **$\delta=0$ ($G_1,\dots,G_4$, $4m$ cocycles):**
     - $G_1^{(r)}=(a_{n-r}\to b_0:p_2)+\sum_{j=1}^r[(c_{n-r+j}\to c_j:e_c)+(a_{n-r+j}\to a_j:e_a)]+(b_1\to c_{r+1}:p_3)$ ($0\le r\le m-1$).
     - $G_2^{(r)}=(c_{n-r}\to b_0:q_3)+\sum_{j=0}^r(a_{n-r+j}\to a_{2m-j}:e_a)+\sum_{j=0}^{r-1}(c_{n-r+j+1}\to c_{2m-j}:e_c)+(b_1\to c_{2m-r}:p_3)$ ($0\le r\le m-1$).
     - $G_3^{(r)}=(b_1\to a_{r+1}:q_2)+\sum_{j=0}^r(c_{n+1+j}\to c_{r+1-j}:e_c)+\sum_{j=0}^{r-1}(a_{n+1+j}\to a_{r-j}:e_a)+(a_{n+1+r}\to b_0:p_2)$ ($0\le r\le m-1$).
     - $G_4^{(0)}$: $(b_0\to b_0:e_b)$ [if $n=m$] or $(a_{n-m}\to b_0:p_2)$ [if $n>m$] $+\sum_{j=1}^m[(c_{n-m+j}\to c_j:e_c)+(a_{n-m+j}\to a_j:e_a)]+(b_1\to b_1:e_b)+\sum_{j=1}^m[(c_{n+j}\to c_{m+j}:e_c)+(a_{n+j}\to a_{m+j}:e_a)]+$ [$(c_{n+m+1}\to b_0:q_3)$ if $n>m$]; $G_4^{(r)}=(b_1\to a_{m+r}:q_2)+\sum_{j=0}^{m-r-1}[(c_{n+1+j}\to c_{m+r+1+j}:e_c)+(a_{n+1+j}\to a_{m+r+1+j}:e_a)]+(c_{n+1+m-r}\to b_0:q_3)$ ($1\le r\le m-1$).

4. **Linear independence:**
   - **$H_0$:** $\operatorname{Mor}_{\delta=-1}(b_n,b_m) = \mathbb{F}_2\langle b_1\to b_0:e_b\rangle$, and $D(b_1\to b_0:e_b)$ contains $(c_{n+1}\to b_0:q_3)$, absent from all $G_j^{(r)}$. Each $G_j^{(r)}$ has a unique leading term absent from all others: $(a_{n-r}\to b_0:p_2)$, $(c_{n-r}\to b_0:q_3)$, $(b_1\to a_{r+1}:q_2)$, $(b_1\to b_1:e_b)$, $(b_1\to a_{m+r}:q_2)$. Thus $\dim H_0 \ge 4m$.
   - **$H_1$:** The $4m$ length-$\le 2$ functionals $\psi_1^{(r)},\psi_2^{(r)},\psi_3^{(r)},\psi_4^{(r)}$ defined in `verify_4m_duals.py` satisfy $\psi_i\circ D_0=0$ identically (no $|\alpha|\ge 2$ hits length $\le 2$; every $|\alpha|=1$ in $\operatorname{Mor}_0$ has source $b_1$ or target $b_0$ and maps outside the support of all $\psi_i$; every $|\alpha|=0$ hits $0$ or $2$ consecutive terms) and $(\psi_i(F_j)) = I_{4m}$ (verified in `verify_4m_duals.py` for all $1\le m\le n\le 5$). Thus $\dim H_1 \ge 4m$.
   - Since $\dim H_0 + \dim H_1 \le \dim\mathrm{HF}(b_n,b_m) = 8m$, these $8m$ cocycles form an exact bigraded basis. Reading off their $(A_w,\delta)$ gives Case I and Case II verbatim. $\square$

### 4.3. C(2) Transverse Slopes — Proven Subcases Only [PROVEN]
- **Minimal intersections:** On $T^2=\mathbb{R}^2/(2\mathbb{Z})^2$, primitive lifts $(2q_1,2p_1)$ and $(2q_2,2p_2)$ meet in $4\Delta$ points ($\Delta=|p_1q_2-p_2q_1|>0$), giving $2\Delta$ in $S^2\setminus 4$. Replacing a line by $i_n$ (resp. $i_m$) multiplies by $2n$ (resp. $2m$) locally inside small $\varepsilon$-disks around the $2\Delta$ crossings (regular or punctured); zero bigons exist because distinct-slope lines meet once in $\mathbb{R}^2$ and any quadrilateral around a central puncture traps that puncture. By [Zib20, Thm. 4.45], $\dim\mathrm{HF}$ equals $2\Delta(\dim X_1\dim X_2)$, $4m\Delta(\dim X_1)$, or $8nm\Delta$ in a single $\delta$-grading, independent of local systems.
- **Case B ($v_1=v_w, v_2\neq v_w$, $i_n$ vs $i_m$):** $\sigma_{v_w}$ preserves $w$ pointwise and $\delta$, swaps $Q\leftrightarrow Q'$, and maps $i_n(p_1/q_1;P)\mapsto i_n(p_1/q_1;P)$ with zero $(\delta,A_w)$-shift (swapping top and bottom chains while preserving $b_0,b_1$ and all gradings).
- **Cases C & D for $r_X$ vs $i_m$ ($v_1\neq v_w, v_2\neq v_w$):** $\sigma_{v_w}$ preserves $w$ pointwise and $\delta$, swaps $Q\leftrightarrow Q'$, and maps $r_X\mapsto r_{X'}$ ($X'\in\{X,X^{-1}\}$); [Zib20, Thm. 4.45] drops dependence on $X$ vs $X'$.
- **Case D for $i_n$ vs $i_m$ ($v_1,v_2,v_w$ distinct):** $\sigma_{v_1}$ fixes $P$ (sending $w\mapsto -w$) and swaps $Q\leftrightarrow Q'$; $\sigma_{v_2}$ gives $r(Q)\cong Q$, $\sigma_{v_1}$ gives $r(P)\cong P$. Thus $\mathrm{HF}(P,Q')(d,u) \cong \mathrm{HF}(P,Q)(d,u^{-1}) \cong \mathrm{HF}(r(P),r(Q))(d,u) \cong \mathrm{HF}(P,Q)(d,u)$. $\square$

### 4.4. Explicitly OPEN / Needs Check
1. **C(2) Case C ($v_1=v_2\neq v_w$) for $i_n$ vs $i_m$:** Computationally verified `44/44` (`verify_exact_dichotomy.py` + `verify_case_C_deep.py`), plus `70/70` for $\mathrm{HF}(i_n, i_m)\cong nm V_t^2 \mathrm{HF}(r,r)$ (`verify_universal_factorization.py`). A formal proof that the $4nm$ corner grid around a shared puncture $z\in P\cap Q$ has the same $A_w$-grading $nm V_t^2 u^{A(z)}$ as a non-puncture crossing is **not yet written**.
2. **Lemma A cross-slope compatibility ($L_{p_1/q_1} = L_{p_2/q_2}$):** Only per-slope bigraded conjugation symmetry is proven (from [Zib19, Thm. 2.1, Def. 2.2, Lemma 2.4, Thm. 6.1]). Simultaneous equality of the lifts across multiple distinct slopes is **OPEN** (explicitly noted on p. 6 of `arXiv:1909.04267v2`).
3. **Lemma B tangle realizability:** Whether any actual 4-ended tangle realizes a non-self-inverse $X\in\mathrm{GL}_k(\mathbb{F}_2)$ ($k\ge 3$) is **OPEN** (Zibrowius Question 0.10, `arXiv:1712.05050v3`).
4. **Odd $u$-shifts on parallel-oriented $i_n$ components:** Not ruled out for real tangles; required to close the Case II / Case A conjugate-pair $(t+1)^4$ check.

---

## 5. Reproduction Commands and Observed Outputs

Python executable: `c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe`. Working folder: `c:\github\paper\knotai-slice-genus-gap\v9_deep_structure\counterexamples_and_audit`. All scripts listed below exited with **`EXIT=0`**. (Note: `test_general_slopes_and_B.py` is imported as a helper for `build_in_pq`; its own `__main__` was intentionally kept verbatim from scratch and fails on `build_r_pq(0,1)` with `AssertionError: got 1 for 0/1`, fixed in `verify_transverse_det2.py:build_r_pq_fixed`.)

```powershell
$py = 'c:\github\paper\knotai-slice-genus-gap\.venv\Scripts\python.exe'
$dir = 'c:\github\paper\knotai-slice-genus-gap\v9_deep_structure\counterexamples_and_audit'
& $py "$dir\check_conjugate_pair_divisibility.py"  # EXIT=0
& $py "$dir\verify_all_mor.py"                     # EXIT=0 (C(1) Case I & II, 1<=n,m<=4, max_len=10 vs 14)
& $py "$dir\verify_transverse_det2.py"             # EXIT=0 (C(2) Case A det=1,2,4 + Lemma B)
& $py "$dir\verify_lemma_B_and_det2.py"            # EXIT=0 (Lemma B GL_3(F_2) + C(2) unshifted det=1,2)
& $py "$dir\check_conway_parity.py"                # EXIT=0 (16/16 Case II + C(2) Case A det=3)
& $py "$dir\verify_exact_dichotomy.py"             # EXIT=0 (60/60 i_n vs i_m + 40/40 r vs i_m; 0 unexpected)
& $py "$dir\verify_case_C_deep.py"                 # EXIT=0 (28/28 i_n vs i_m + 28/28 r vs i_m)
& $py "$dir\verify_universal_factorization.py"     # EXIT=0 (70/70 i_n vs i_m + 70/70 r vs i_m + r vs i_1(3/1))
& $py "$dir\exact_bn_bm_bigons.py"                 # EXIT=0 (8*min(n,m) strip count; SyntaxWarning only)
& $py "$dir\check_bn_self_pushoff.py"              # EXIT=0 (8n-2=6,14,22,30,38; SyntaxWarning only)
& $py "$dir\verify_all_8m_cocycles.py"             # EXIT=0 (all 8m cocycles for 1<=m<=n<=4)
& $py "$dir\verify_4m_duals.py"                    # EXIT=0 (all 4m duals psi o D_0=0, I_{4m} for 1<=m<=n<=5)
```

Key observed lines (verbatim excerpts):
- `verify_all_mor.py` (`EXIT=0`):
  - `w = 1,-1,1,-1` / `1,1,-1,-1`: `(1,1)..(4,4)` all give `min(n,m)*(1+d)*(u^-2 + 2 + u^2)`; `HF(d_n, b_m) = 0`.
  - `w = 1,-1,-1,1`: `r(0/1): not admissible`; `(1,1) rk=8 min_edge_d=5 | 1*d^0*u^0 + 2*d^0*u^2 + 1*d^0*u^4 + 1*d^1*u^-4 + 2*d^1*u^-2 + 1*d^1*u^0`; `(2,1)..(4,4)` match Case II exactly.
- `check_conway_parity.py` (`EXIT=0`): `ALL 16/16 pairs (n, m) in {1..4}^2 MATCH EXACT FORMULA`; `i_1(0/1;(2,3)) vs i_1(3/1;(2,4) vs (1,3)) w=(1,-1,1,-1): shape((2,4))=[2,7,9,5,1], shape((1,3))=[1,5,9,7,2]`; `r(0/1) vs i_1(3/1) w=(1,-1,1,-1): shape((2,4))=[2,5,4,1], shape((1,3))=[1,4,5,2]`.
- `verify_lemma_B_and_det2.py` (`EXIT=0`): `HF(r_X, r_X) = 3*d^0*u^0 + 3*d^1*u^0`, `HF(r_X, r_{X^-1}) = 0`, `HF(r_X, r_I3) = 0`, `HF(r_I3, r_I3) = 9*d^0*u^0 + 9*d^1*u^0`; `i_1(1/1;(2,4)) vs i_1(-1/1): HF(P,Q)=2*d^0.5*u^-3+6*d^0.5*u^-1+6*d^0.5*u^1+2*d^0.5*u^3`, `HF(P,Q')=1*d^0.5*u^-4+4*d^0.5*u^-2+6*d^0.5*u^0+4*d^0.5*u^2+1*d^0.5*u^4`.
- `verify_exact_dichotomy.py` (`EXIT=0`): `Unexpected failures (delta !=, or B/C/D bigrad !=): 0` (`B: 12/12`, `C: 16/16`, `D: 12/12`; `r` vs `i_m`: `C: 16/16`, `D: 12/12`).
- `verify_case_C_deep.py` (`EXIT=0`): `i_n vs i_m Case C: 28/28 equal (counterexamples: 0)`; `r vs i_m Case C: 28/28 equal (counterexamples: 0)`.
- `verify_universal_factorization.py` (`EXIT=0`): `HF(i_n, i_m) == n*m*V_t^2 * HF(r, r) [Cases C&D]: 70/70`; `HF(r, i_m) == m*V_t * HF(r, r) [Cases C&D]: 70/70`.
- `verify_all_8m_cocycles.py` (`EXIT=0`): all 10 pairs `1<=m<=n<=4` verified (`D=0`, homogeneous, exact Case I & II bigradings).
- `verify_4m_duals.py` (`EXIT=0`): all 15 pairs `1<=m<=n<=5` verified (`psi(D_0)=0` and `(psi_i(F_j)) = I_{4m}`).
- `exact_bn_bm_bigons.py` / `check_bn_self_pushoff.py` (`EXIT=0`, docstring `SyntaxWarning` on `\ `): `8*min(n,m)` for `(2,1)..(5,2)` and `8n-2 = 6,14,22,30,38` for `n=1..5`.
- `check_conjugate_pair_divisibility.py` (`EXIT=0`): Case II integer `A,B` give `m_-1(D)=4` (or `999` for `D=0`); odd `a,b` give `m_-1(D)=2`; Lemma B gives `m_-1(D)=2` (integer) and `m_-1(D)=0` (`a=1,b=2,divVt=True`).

---

## References
- C. Zibrowius, *On symmetries of peculiar modules; or, $\delta$-graded link Floer homology is mutation invariant*, JEMS 25.8 (2023), https://arxiv.org/pdf/1909.04267
- C. Zibrowius, *Peculiar modules for 4-ended tangles*, J. Topol. 13.1 (2020), https://arxiv.org/pdf/1712.05050
- T. Lidman, A. H. Moore, C. Zibrowius, *L-space knots have no essential Conway spheres*, G&T 26.5 (2022), https://arxiv.org/pdf/2006.03521
