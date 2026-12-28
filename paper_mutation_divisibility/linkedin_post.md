# LinkedIn Post Drafts (Sober, Credible, Zero Hype)

Commit reference: `76c705a` — https://github.com/gkaratzias/knotai-slice-genus-gap

---

## English Version (Recommended for international topology / math audience)

A small update on our open computational-and-theoretical investigation into **Conway mutation** and **knot Floer homology** ($\widehat{\mathrm{HFK}}$):

It is known (Zibrowius, *J. Eur. Math. Soc.* 2023) that $\delta$-graded knot Floer homology is invariant under Conway mutation, while bigraded $\widehat{\mathrm{HFK}}$ is not. We study the Alexander-collapsed difference $D_\delta(t) = P_\delta(\widehat{\mathrm{HFK}}(K_1)) - P_\delta(\widehat{\mathrm{HFK}}(K_2))$ on each mirror-aligned $\delta$-slice.

**Empirical observation (0 counterexamples so far):**
Across all verified mutant cohorts we tested—including non-algebraic tangles such as Zibrowius's $T_{\mathrm{CKMC}}$, $T_{16n197566} \mid T_b$, and high-rank pairings up to closure rank $453$—whenever $D(t) \neq 0$, we observe:
$$(t+1)^4 \mid D_\delta(t)$$
on every mirror-aligned $\delta$-slice. (For composite 2-mutation knots, the fixed-sign property of $Q = D/((t-1)^2(t+1)^4)$ fails; for single mutations, it holds in all tested examples.)

**What we actually proved vs. what remains open:**
- **Proved (unconditional):** Single-$d_2$ vanishing $H_{d_2 \neq 2}(\mathrm{Mor}(\mathfrak{r}(p/q), b_1)) = 0$ for all coprime $(p,q)$ ($p$ odd, $q \ge 0$), closing the $\chi_n(u)$ cone and Beatty/Euler closed forms; the true $\Gamma_0(2)$-equivariant rank and half-width laws (refuting our own earlier naive linear half-width formulas); an $n$-by-$n$ parity theorem showing only even-index irrational curves $i_n$ can yield multiplicity $2$ at $t=-1$; and an orthogonal-basis theorem for the three balanced weightings $\{w_H, w_V, w_D\}$.
- **Proved (conditional reduction):** Slope-independence of the gluing shift $c_0(p/q) = -a_0$ from relative gluing additivity (`[PQMod]`, Thm 5.9), closed-link conjugation symmetry, and per-slope univariate symmetry.
- **Still open:** Lemma A.1 (pulled-back reference-curve midpoint), an elementary closed form for $\mathrm{hw}_r(p/q)$ without Beatty walks, theoretically excluding even-$n$ odd-$(a,b)$ cancellations in real $\mathrm{HFT}(T)$, and full $\widehat{\mathrm{HFL}}$ on 2-component closures.

We also explicitly documented refuted intermediate claims and primary-source arXiv audits (`1909.04267v2`, `1712.05050v3`) so every claim is reproducible and auditable.

Preprint source (LaTeX), verification scripts, and data:
https://github.com/gkaratzias/knotai-slice-genus-gap/tree/main/paper_mutation_divisibility

Next step: closing the remaining gaps—and testing whether analogous structure extends from 3D ($\widehat{\mathrm{HFK}}$) to 4D invariants ($\mathrm{CFK}^-$, $\tau$, $g_4$).

#KnotTheory #LowDimensionalTopology #HeegaardFloer #Mathematics #OpenProblems #ComputationalMath

---

## Greek Version (Ελληνική έκδοση)

Νέα ενημέρωση στην ανοιχτή μας έρευνα για τη **μετάλλαξη Conway** και την **ομολογία Heegaard Floer κόμβων** ($\widehat{\mathrm{HFK}}$):

Είναι γνωστό (Zibrowius, *J. Eur. Math. Soc.* 2023) ότι η $\delta$-διαβαθμισμένη $\widehat{\mathrm{HFK}}$ είναι αναλλοίωτη στη μετάλλαξη Conway, ενώ η δισδιαβαθμισμένη όχι. Μελετάμε τη διαφορά $D_\delta(t)$ σε κάθε mirror-aligned $\delta$-φέτα.

**Παρατήρηση (0 αντιπαραδείγματα μέχρι σήμερα):**
Σε όλα τα ελεγμένα cohorts—μαζί με μη-αλγεβρικά tangles όπως το $T_{\mathrm{CKMC}}$, το $T_{16n197566} \mid T_b$ και ζεύγη υψηλής τάξης έως $453$—κάθε φορά που $D(t) \neq 0$ ισχύει $(t+1)^4 \mid D_\delta(t)$ σε κάθε $\delta$-φέτα. (Για σύνθετους κόμβους με 2 μεταλλάξεις το σταθερό πρόσημο του $Q = D/((t-1)^2(t+1)^4)$ καταρρίφθηκε· για μονή μετάλλαξη παραμένει χωρίς αντιπαράδειγμα.)

**Τι αποδείχθηκε και τι μένει ανοιχτό:**
- **Αποδείχθηκε άνευ όρων:** single-$d_2$ vanishing για όλες τις κλίσεις $(p,q)$, οι αληθινοί $\Gamma_0(2)$-equivariant νόμοι half-width (διορθώνοντας τους δικούς μας αρχικούς αφελείς τύπους), θεώρημα αρτιότητας ανά $n$ (μόνο άρτια $n$ μπορούν θεωρητικά να δώσουν πολλαπλότητα $2$ στο $t=-1$), και το θεώρημα ορθογώνιας βάσης για τα 3 balanced weightings $\{w_H, w_V, w_D\}$.
- **Αποδείχθηκε υπό όρους:** ανεξαρτησία της μετατόπισης $c_0(p/q) = -a_0$ από την κλίση $p/q$.
- **Ανοιχτά:** Lemma A.1, στοιχειώδης κλειστός τύπος για $\mathrm{hw}_r(p/q)$, θεωρητικός αποκλεισμός περιττών $(a,b)$ σε πραγματικά $\mathrm{HFT}(T)$ και πλήρες $\widehat{\mathrm{HFL}}$ σε 2-component closures.

Το νέο LaTeX preprint, όλα τα scripts επαλήθευσης και τα logs (μαζί με όσα ενδιάμεσα λήμματα καταρρίφθηκαν) βρίσκονται δημόσια στο GitHub:
https://github.com/gkaratzias/knotai-slice-genus-gap/tree/main/paper_mutation_divisibility

Επόμενο βήμα: να κλείσουμε τα τελευταία κενά και να δούμε αν η ίδια δομή περνάει από το 3D ($\widehat{\mathrm{HFK}}$) στα 4D αναλλοίωτα ($\mathrm{CFK}^-$, $\tau$, $g_4$).

#KnotTheory #Topology #Mathematics #HeegaardFloer #Research #OpenScience
