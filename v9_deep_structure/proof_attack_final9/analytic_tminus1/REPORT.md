# Analytic attack on `D''_δ(-1) = 0` in `χ_n`-combinations

**Workspace:** `v9_deep_structure/proof_attack_final9/analytic_tminus1/` (no files outside this folder were modified).
**Script:** `01_taylor_at_minus1.py` (`sympy 1.14`, exact rational arithmetic, `EXIT = 0`, ~8 s).
**Python:** `.venv\Scripts\python.exe`.

**One-line answer.** For palindromic `D_δ`, `D_δ(-1) = 0` is automatic for our formulas and `D_δ''(-1) = 0` is *exactly* the remaining condition for `(t+1)^4 | D_δ` (`D'` and `D'''` vanish automatically; the multiplicity at `-1` is even). In the parallel-slope (`v_s = v_w`) `χ_n`-combination the second derivative is a **positive-definite quadratic form in the odd-`u`-shift coefficients** `p_{i,n}`:
\[
D''_{\delta,\mathrm{total}}(-1)=4\,Q(p_1,p_2),\qquad
Q(p_1,p_2)=\sum_{n,m\ge 1}(-1)^{n+m}\min(n,m)\,p_{1,n}p_{2,m},
\]
while the rational-closure cancellation `g_s = Σ χ_n P_n = 0` gives only **linear** relations on the `p_{i,n}` (the `t=-1` shadow is `Σ (-1)^{n-1} n p_n = 0`). The linear cancellation does **not** imply `D''(-1)=0`: the abstract `M_odd` example satisfies `g_s = 0` identically with `p = (4i, 2i)` and has `Q = -8`, i.e. `mult(t+1) = 2`. Since `M = (min(n,m))` is positive definite, for `T_1 = T_2` one has `D''(-1) = -4 s^T M s ≤ 0`, with equality **iff** all odd-`u`-shift parts vanish. Hence the "real theorem" hiding at `D''_δ(-1)=0` is not another linear parity identity; it is a **vanishing (or quadratic non-degeneracy) theorem for the odd-`u`-shift data at the parallel slope** — precisely the sharp form of the open odd-`(a,b)` problem ("Missing Lemma D").

---

## 1. Conventions and the objects

- `u = t^{1/2}`, so `u^2 = t`, `V_t = u+u^{-1}`, `V_t^2 = t+2+t^{-1} = t^{-1}(t+1)^2`.
- `χ_n(t) = (t^n - t^{-n})/(t - t^{-1}) = Σ_{k=0}^{n-1} t^{n-1-2k}`; `χ_n(-t) = (-1)^{n-1} χ_n(t)`; `χ_n(t^{-1}) = χ_n(t)`.
- For a tangle `T` and a slope `s` with `v_s = v_w` (the parallel / same-matching-class case, `w` balanced, `s = w_i = w_j = ±1`), the curves at slope `s` are `f_{s,n}(u) i_n(P) ⊕ f_{s,n}(u^{-1}) i_n(Q)` (with a conjugate pair `P,Q`).
- `P_n(t) := f_{s,n}(u) - f_{s,n}(u^{-1})`. It is a Laurent polynomial in `u`, antisymmetric under `u → u^{-1}`; `p_n := P_n(i)` (the value of its odd-`u` part at `u=i`; equivalently `f_{s,n}(i)-f_{s,n}(-i)`).
- Pairing formula at the parallel slope (PROVEN in `proof_attack_final6` / `counterexamples_and_audit/AUDIT_REPORT.md` §4.2, exact Mor homology `verify_all_mor.py`, `check_conway_parity.py`):
  \[
  \mathrm{HF}(\mathfrak{i}_n(P),\mathfrak{i}_m(P))=(t+2+t^{-1})\sum_{k=0}^{\min(n,m)-1}\bigl(t^{s(n+m-1-2k)}+d\,t^{-s(n+m-1-2k)}\bigr),\qquad
  \mathrm{HF}(\mathfrak{i}_n(P),\mathfrak{i}_m(Q))=0,
  \]
  where `d` records the `δ`-difference between the two `δ` slices.
- For `T_1` (coefficients `f_{1,n}`) and `T_2` (coefficients `f_{2,m}`) at the same parallel slope, the mutation difference is (master-proof algebra, `(f_1 f_2 + \bar f_1 \bar f_2) - (f_1 \bar f_2 + \bar f_1 f_2) = P_1 P_2`):
  \[
  D_{s,\delta}(t)=V_t^2\sum_{n,m\ge1}P_{1,n}(t)P_{2,m}(t)\,
  t^{s_\delta\max(n,m)}\,\chi_{\min(n,m)}(t^{s_\delta}),\qquad s_\delta\in\{+s,-s\},
  \]
  one `s_\delta` per `δ` slice; summing the two slices gives `t^{\pm\max}` both. (Identity `F^s_{n,m}(t) = t^{s\max(n,m)}χ_{\min(n,m)}(t^s)` is exact; check `F^s(-1)=(-1)^{n+m-1}\min(n,m)`.)

**Important correction to an earlier draft note.** `F_{n,m}(t)=Σ_{k<min} t^{n+m-1-2k}` equals `t^{\max(n,m)} χ_{\min(n,m)}(t)`, **not** `t^{|n-m|}χ_{\min}`. (For `n=m=1`, `F=t`, not `1`.) The script uses the correct `F`; the `t=-1` value `(-1)^{n+m-1}\min(n,m)` is unchanged.

---

## 2. `t = -1` Taylor data of `χ_n` and of the right-hand side

### 2.1 `χ_n` (PROVEN; verified T1)

`χ_n(t) = U_{n-1}((t+t^{-1})/2)` (Chebyshev `U`). Hence
\[
\chi_n(-1+s)=(-1)^{n-1}U_{n-1}\!\Bigl(1+\frac{s^2}{2(1-s)}\Bigr).
\]
At `t=-1` (`s=0`):
\[
\begin{aligned}
\chi_n(-1)&=(-1)^{n-1}n,\\
\chi_n'(-1)&=0,\\
\chi_n''(-1)&=(-1)^{n-1}\frac{n(n^2-1)}{3},\\
\chi_n'''(-1)&=(-1)^{n-1}n(n^2-1),\\
\chi_n''''(-1)&=(-1)^{n-1}\frac{n(n^2-1)(n^2+16)}{5}.
\end{aligned}
\]
The structural relation `χ_n'''(-1) = 3 χ_n''(-1)` (i.e. `C_n = 3B_n`) is what makes the `s^4`-coefficient of a vanishing `g_s` automatically zero (T8).

### 2.2 General `χ`-combination (PROVEN; verified T2)

For a `t`-Laurent polynomial `R_n(t)` and `H(t)=Σ_n χ_n(t)R_n(t)`,
\[
H''(-1)=\sum_n (-1)^{n-1}n\Bigl[R_n''(-1)+\frac{n^2-1}{3}R_n(-1)\Bigr].
\]
This is the general analytic meaning of "`D''(-1)` in `χ_n`-combinations": the `χ_n(-1)` and `χ_n''(-1)` moments of the coefficient polynomials. `χ_n'(-1)=0` removes all cross terms involving `R_n'(-1)`.

---

## 3. Palindromic reduction: why `D''_δ(-1)=0` is the whole game

`D_δ(t)` is palindromic (`D_δ(t^{-1})=D_δ(t)`), being a `δ`-slice HFK difference. Expand at `t=-1+s`:
\[
D_δ(-1+s)=a_0+a_1s+a_2s^2+a_3s^3+a_4s^4+\cdots .
\]
Palindromicity `D(t^{-1})=D(t)` with `t^{-1}=-1-s-s^2-s^3-\cdots` gives (PROVEN; verified T3)
\[
a_1=0,\qquad a_3=a_2,\qquad a_0=D_δ(-1).
\]
Consequences:

1. **The multiplicity of `(t+1)` in a palindromic `D_δ` is always even** (if `a_0=0`, then `a_1=0` as well).
2. `D_δ(-1)=0` and `D_δ''(-1)≠0` `⟺` `mult_{-1}(D_δ)=2` (`D_δ''(-1)=2a_2`).
3. `D_δ(-1)=0` and `D_δ''(-1)=0` `⟺` `a_0=a_2=0` `⟹` `a_3=0` `⟺` `(t+1)^4 | D_δ`.
4. They are equivalent precisely for the second derivative: `(t+1)^4 | D_δ` `⟺` `D_δ(-1)=D_δ''(-1)=0` (with `D_δ(-1)=0` automatic in the formulas below). Odd derivatives at `-1` vanish automatically; they carry no information.

For a genuine `δ`-slice, `D_δ = V_t^2 C_δ(t)` with `C_δ` a palindromic `t`-Laurent polynomial (the `d^0`/`d^1` model slices of §4 are `t`-Laurent polynomials; the genuine slices are their palindromic combinations), so `D_δ(-1)=0` automatically and
\[
D_δ''(-1)=-2\,C(-1) \qquad (V_t^2=t^{-1}(t+1)^2,\ \text{verify T3}).
\]
Thus **`D''_δ(-1)=0` is equivalent to a single scalar condition `C(-1)=0`**; there is no hidden derivative bookkeeping.

---

## 4. `D''_δ(-1)` in the parallel-slope `χ_n`-combination (VERIFIED T2–T7; algebra exact)

Take the case where all `f_{s,n}` have odd-`u` parts (the relevant dangerous case; even-`u` parts give `p_n=0`). Write `P_{i,n}(u)=u A_{i,n}(t)` (or a sum of even and odd parts; the odd part controls `p_{i,n}`). Then `P_{1,n}P_{2,m}` is even in `u`, i.e. a `t`-Laurent polynomial, and
\[
C(t)=\sum_{n,m}P_{1,n}P_{2,m}\,t^{s_\delta\max(n,m)}\chi_{\min(n,m)}(t^{s_\delta}).
\]
Evaluate at `t=-1`:
\[
t^{s_\delta\max(n,m)}\chi_{\min}(t^{s_\delta})\big|_{t=-1}
=(-1)^{\max(n,m)}(-1)^{\min(n,m)-1}\min(n,m)
=(-1)^{n+m-1}\min(n,m).
\]
Therefore
\[
\boxed{\ C(-1)=-\sum_{n,m}(-1)^{n+m}\min(n,m)\,p_{1,n}p_{2,m}=-Q(p_1,p_2)\ }
\]
Here `D_0 = V_t² Σ P_1P_2 F^+` and `D_1 = V_t² Σ P_1P_2 F^-` are the `d^0` / `d^1` *model slices* (each a `t`-Laurent polynomial; the total `D_0+D_1` is palindromic). A genuine `δ`-slice of the knot is a palindromic combination of these terms; since `F^+(-1)=F^-(-1)=(-1)^{n+m-1}\min(n,m)`, every such combination has the same `C_δ(-1)=-Q`, and the two `δ` slices share the value. Using `D''=-2C(-1)`:
\[
\boxed{\ D''_{\delta}(-1)=2\,Q(p_1,p_2)\ \text{(each genuine }\delta\text{-slice)},\qquad D''_{\mathrm{total}}(-1)=4\,Q(p_1,p_2),\qquad
Q(p_1,p_2)=\sum_{n,m\ge1}(-1)^{n+m}\min(n,m)\,p_{1,n}p_{2,m}.\ }
\]
Here `p_{i,n}=P_{i,n}(i) = f_{s,n}(i)-f_{s,n}(-i) = 2i\,\sum_{\text{odd }k} a_{n,k} i^{k-1}` (purely imaginary for real input; `p=0` iff `P_n` is a `t`-polynomial, i.e. `f_{s,n}` has only even `u`-powers). The script verifies `D_0''=D_1''=2Q`, `D_{\rm total}''=4Q` on random data and on `M_odd` (T5–T6).

**Consequences.**

- **Even `u`-shifts (`p=0`):** `D''(-1)=0` and `(t+1)^4 | D_δ` hold termwise (T4). This is the good case, and is what the master proof's "Missing Lemma D" (`f` divisible by `V_t`) is designed to guarantee.
- **Odd `u`-shifts (`p≠0`):** `D''(-1)=2Q` (per slice genuinely).
  - For `T_1=T_2` (so `p_1=p_2=p`): writing `p_n=i r_n` (`r_n∈ℤ`), `s_n=(-1)^n r_n`,
    \[
    Q(p,p)=-\sum_{n,m}(-1)^{n+m}\min(n,m)r_n r_m=-s^T M s,\qquad M_{nm}=\min(n,m),
    \]
    and `M = A A^T` with `A` lower-triangular all-ones is **positive definite** (leading minors `1`; verified T7). Hence
    \[
    D''_{\mathrm{total}}(-1)=-4\,s^T M s\le 0,\qquad D''_{\mathrm{total}}(-1)=0\iff p=0.
    \]
  - For general `T_1,T_2`, `D''_{\mathrm{total}}(-1)=-4\,s_1^T M s_2` is a nondegenerate bilinear form on the odd-`u`-shift data.

Thus, in the parallel-slope sector, `(t+1)^4 | D_δ` is equivalent to the **vanishing of the positive-definite quadratic form** `Q(p_1,p_2)`; it is not a termwise divisibility statement, and it fails exactly when odd `u`-shifts survive.

---

## 5. What the `t=-1` cancellation `g_s = 0` actually imposes

Rational closure invariance gives, for every slope with `v_s=v_w`,
\[
g_s(t):=\sum_{n\ge1}\chi_n(t)\,P_n(t)=0
\]
(identity of Laurent polynomials; `proof_attack_blindspots/REPORT.md`). Expand at `t=-1+s`.

**Even case (`P_n=(t-t^{-1})Q_n`, `Q_n` palindromic, `Q_n(-1+s)=c_n+e_n s^2+e_n s^3+\cdots`):**
using `P_n(-1+s)=2c_n s+c_n s^2+(c_n+2e_n)s^3+(c_n+3e_n)s^4+\cdots` and the Taylor data of `χ_n`:
\[
\begin{aligned}
[s^1]\,g_s&=2\sum_n A_n c_n,\\
[s^2]\,g_s&=\sum_n A_n c_n,\\
[s^3]\,g_s&=\sum_n\bigl(A_n c_n+2A_n e_n+B_n c_n\bigr),\\
[s^4]\,g_s&=\sum_n\bigl(A_n c_n+3A_n e_n+\tfrac{B_n}{2}c_n+\tfrac{C_n}{3}c_n\bigr).
\end{aligned}
\]
Setting `g_s=0` yields
\[
\text{(I)}\quad \sum_n(-1)^{n-1}n\,c_n=0
\quad\text{(the parity theorem; }g_s'(-1)=0\text{)},
\]
\[
\text{(II)}\quad 2\sum_n(-1)^{n-1}n\,e_n+\sum_n B_n c_n=0
\quad\text{(the }s^3\text{ relation; }g_s'''(-1)=0\text{)},
\]
and the `s^4` equation reduces to `Σ c_n(C_n/3-B_n)=0`, which is **identically zero** because `C_n=3B_n` (T8). Higher derivatives give further linear relations among the Taylor coefficients of the `Q_n`. These are the complete linear shadow of the `t=-1` cancellation in the even sector; they involve `c_n,e_n` (the even-`u` data), **not** the odd-`u` coefficients `p_n`.

**Odd case (`P_n=u A_n(t)`):** `g_s = u Σ_n χ_n A_n`, so `g_s=0` is equivalent to the `t`-polynomial identity `Σ_n χ_n(t) A_n(t)=0`. Evaluating at `t=-1`:
\[
\text{(III)}\quad \sum_n(-1)^{n-1}n\,A_n(-1)=0
\quad\Longleftrightarrow\quad \sum_n(-1)^{n-1}n\,p_n=0 .
\]
(Its higher `t=-1` derivatives give further linear relations among `A_n^{(\nu)}(-1)`.)

**Key counterexample (`M_odd`, T6).** Take `n=1,2`, `T_1=T_2`, `f_2(u)=u`, `f_1(u)=χ_2(t)u^{-1}` — i.e. the abstract `M_odd` module `u i_2 + χ_2 u^{-1} i_1`. Then
- `P_2=u-u^{-1}`, `P_1=χ_2(u^{-1}-u)=-χ_2 P_2`;
- `g_s=χ_1P_1+χ_2P_2=0` **identically** (not only at `t=-1`; (III) holds: `1·4i+(-2)·2i=0`);
- `p=(4i,2i)`, `Q(p,p)=-8≠0`, `D''_{\mathrm{total}}(-1)=-32`, `D_0''(-1)=-16`, `mult_{-1}(D)=2`.

So even the **full** cancellation identity `g_s≡0` coexists with odd `u`-shifts and `D''(-1)≠0`. Since `g_s=0` is linear in the `P_n` (and only yields linear relations on `p_n`), **no consequence of `g_s=0` can force the quadratic condition `Q(p_1,p_2)=0`**. Conversely, `Q(p,p)=0` with real `p` forces `p=0` by positive definiteness, so the only way to satisfy `(t+1)^4 | D_δ` in this sector is:
- **(a)** `p=0` (no odd `u`-shifts at the parallel slope), or
- **(b)** a cross-slope cancellation of the quadratic form with contributions from other slope pairs (a genuinely new *bilinear* identity, not a consequence of `g_s=0`).

For `T_1=T_2` there is no cancellation within the parallel slope: `D''_{\mathrm{total}}(-1)=-4s^TMs≤0`, `=0` iff `p=0`.

---

## 6. Where the real theorem may be hiding

1. **`D''_δ(-1)=0` is the exact obstruction.** By §3 it is the only non-automatic derivative condition; `(t+1)^4 | D_δ` is equivalent to `D_δ''(-1)=0`. So any proof of the conjecture must control `Q(p_1,p_2)`.
2. **The `t=-1` cancellation is linear; `D''(-1)` is quadratic.** The parity theorem is the `t=-1` shadow of the *even* part of `g_s=0`; the *odd* part of `g_s=0` gives only linear relations `Σ A_n p_n=0` (plus derivatives), while `D''` is the positive-definite quadratic form `Q`. The `M_odd` example shows the gap is real: linear cancellation holds, quadratic form does not vanish.
3. **Sharp form of the open obstruction.** The conjecture (in the parallel-slope sector) is equivalent to:
   > for every real 4-ended tangle `T` and every slope `s` with `v_s=v_w`, the odd-`u`-shift vector `p_{s,n}` vanishes (or the quadratic form `Q(p_1,p_2)` cancels across slopes).
   For `T_1=T_2` this is forced by positivity: `D''(-1)=0` iff `p=0`. Thus the "odd-`(a,b)` / Missing Lemma D" issue is not a parity accident: it is a **positive-definite norm** of the half-integer `u`-shifts. The parity theorem rules out some odd-only configurations in the even data; it is orthogonal to this quadratic obstruction.
4. **Parallel vs transverse sectors.** The `χ_n`-combinations occur at the parallel slope `v_s=v_w` (pairing `F_{n,m}=t^{\max}χ_{\min}`, not `min(n,m)`); in the transverse sector `v_s≠v_w` the master formula is `V_t^2 P_1(g_2-\bar g_2)` with two antisymmetric factors and `(t+1)^4` termwise (given the divisibility assumptions), and no `χ_n` appear. The cocycle/(L) work (`v_s≠v_w`) and the `D''(-1)` obstruction (`v_s=v_w`) are therefore the two complementary pieces of the conjecture; `(L)` controls the transverse sector, while the open odd-`(a,b)` problem is exactly the quadratic/positivity condition in the parallel sector.
5. **Possible approaches to the missing theorem** (all open):
   - prove that real tangles have `p_{s,n}=0` at `s=v_w` (e.g. via `δ`-grading parity/Alexander integrality plus the pairing structure of the two conjugate curves; the abstract `M_odd` passes all linear/determinant/Euler tests, so this needs a genuinely new invariant — a quadratic or positivity argument);
   - or prove the cross-slope bilinear identity `Σ_{\text{slopes}} s_1^T M s_2 = 0` from tangle topology (a "quadratic cancellation theorem" replacing the linear `g_s=0`).
   The sign/definiteness of `Q` suggests a Floer-theoretic or metric interpretation is more likely than a purely algebraic parity one.

---

## 7. Verified computations (`01_taylor_at_minus1.py`, `EXIT = 0`, ~8 s)

| Test | Content | Result |
|---|---|---|
| T1 | `χ_n` values and derivatives at `-1` (`n=1..8`); Chebyshev identity and series | all OK |
| T2 | `H''(-1)` formula for `H=Σχ_nR_n` | OK |
| T3 | palindromic `D`: `a_1=0`, `a_3=a_2`; `mult` even; `(t+1)^4|D ⟺ D''(-1)=0` (`mult=0,2,4,6`); `D=V_t^2 C ⇒ D''(-1)=-2C(-1)` | all OK |
| T4 | even-`u`-shift parallel case: `D_0''=D_1''=D_{\rm total}''=0`, `(t+1)^4|D` (mult 4), `Q=0` | all OK |
| T5 | odd-`u`-shift parallel case (3 random trials): `D_0''=D_1''=2Q`, `D_{\rm total}''=4Q`, `mult≥4 ⟺ Q=0` (else `mult=2`) | all OK |
| T6 | `M_odd` (`n=1,2`, `T_1=T_2`): `g_s≡0`, `p=(4i,2i)`, (III) holds, `Q=-8`, `D_0''=-16`, `D_{\rm total}''=-32`, `mult=2`; `s^TMs=8` | all OK |
| T7 | linear relation `p_1=2p_2` holds but `Q≠0` (`Q=-2b^2`); `M=(min(n,m))` positive definite (all leading minors `1`); `s^TMs≥0` | all OK |
| T8 | Taylor hierarchy of `g_s=0` (even): `[s^1],[s^2],[s^3],[s^4]` formulas; `g_s=0` example `P_1=-χ_2P_2`; `C=3B` makes `[s^4]` automatic | all OK |

**Status tags.** The algebraic identities of §§2–5 are **PROVEN** (checked exactly in sympy); the pairing formula is **PROVEN** in the audited Mor-homology work; the statements about real tangles (`p=0`, cross-slope cancellation) are **OPEN** and are the sharpened form of the odd-`(a,b)` exclusion. The positive-definiteness of `M` and the `M_odd` computations are **VERIFIED** (exact).

**Relation to Paper B.** Paper B's §3.3 / Open Problem 2 (Lemma (L)) lives in the transverse sector `v_s≠v_w`; Open Problem 3 (odd-`(a,b)` exclusion) lives in the parallel sector `v_s=v_w`. This note makes the latter analytic: its `t=-1` reduction is the positive-definite quadratic form `Q`, not another linear parity relation. A short remark could be added to §3.4 (parity theorem) or §6 item (3) stating this; the paper was left unchanged pending review.

**Suggested next checks:**
1. Search the real-tangle database (`lemma_d_hunt`, `case3b_hunt`, `proof_attack_blindspots`) for the `δ`-slice odd-`u` parts `p_{s,n}` directly from `kht++`/`HFT` data: does `p=0` hold for every real tangle at `s=v_w`, or do some have `p≠0` with cross-slope cancellation?
2. Extend `01` to the cross-slope full `D(t)` (sum of parallel + transverse contributions) and test whether the quadratic form cancels across slopes for real examples.
3. Check whether knot integrality/`δ`-grading parity already forces `p_{s,n}=0` at slope `v_w` (the `M_odd` examples pass integrality only when two odd shifts are paired, so this is delicate).
