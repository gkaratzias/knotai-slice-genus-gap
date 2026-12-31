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

## 5. Status summary

| Item | Status |
|---|---|
| Old `02` failure diagnosed (wrong functor input, inadmissible $w_H$) | done |
| Corrected $A_4$ lifts ($n=1,2,3$, verified against Fig. 6.1 / closed formula) | done |
| Full cancellation + $d^2=0$ | done |
| $n=1,2,3$, reference-block symmetry about $0$ | done |
| Individual $b_n,d_n$ midpoints equal | **false in general** (w_D: $\mp 1/2$); replaced by block statement |
| Homology-level midpoint | blocked: $F_{34}$ output not pairable over $A_4$; need inverse $F_{34}$ |
| General half-twist words | structural argument; functoriality $r\circ\rho=\rho\circ r$ on the reference set to be written; explicit 2-generator computation needs full $A_4$ lift |
