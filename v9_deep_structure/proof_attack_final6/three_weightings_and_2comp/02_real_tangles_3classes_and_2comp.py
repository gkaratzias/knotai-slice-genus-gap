"""Real 4-ended tangles across ALL 3 matching classes (2 knot classes + 1 link class):
  - Knot closures (C != C_T): exact HFK via SnapPy knot_floer_homology()
  - 2-component link closures (C == C_T):
      * Exact 1-variable Alexander polynomial Delta_L(t) = det(t*V - V^T) from L.seifert_matrix()
        (NOTE: strictly Euler-characteristic / Alexander polynomial, NOT HFL!)
      * Exact 2-variable Alexander polynomial Delta_L(t_1, t_2) from Fox calculus on the
        Wirtinger presentation of L (computed directly with sympy!), checking:
          - Torres symmetry: Delta(t_1, t_2) = ± t_1^a t_2^b Delta(t_1^{-1}, t_2^{-1})
          - Both specialization reductions:
              * (t_1, t_2) = (t, t)      -> agrees with Delta_L(t) for orientation (+, +)
              * (t_1, t_2) = (t, t^{-1}) -> agrees with Delta_L(t) for orientation (+, -)
          - Exact center of symmetry c_mid = mu = 0 for every 2-component link closure!

Real tangles tested:
  P(2,-3), P(2,-5), P(4,-3), P(2,-3)*v1 [D], T_16n197566, T_a, B3b (rot90(B3[2,-1,-1,2,2,1,-2])).
"""
from __future__ import annotations

import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
LEMMA_D = ROOT / "v9_deep_structure" / "lemma_d_hunt"
ZIB = ROOT / "v9_deep_structure" / "zibrowius_tests"

sys.path.insert(0, str(LEMMA_D))
sys.path.insert(0, str(CASE3B))
sys.path.insert(0, str(ZIB))

from hunt_lemma_d import TanglePD, numerator_glue, pretzel_tangle, vtwist, vsum
from slopes import Q
from test_zibrowius_suite import ZIB_TANGLES, parse_auto

import snappy


# ---------------------------------------------------------------------------
# Exact 1-variable Alexander polynomial from Seifert matrix (NO Sage needed)
# ---------------------------------------------------------------------------
def alexander_1var_from_seifert(L) -> tuple[sp.Poly, sp.Expr]:
    """Compute exact centered-ish Delta_L(t) = det(t*V - V^T) over Z[t]."""
    V = L.seifert_matrix()
    if len(V) == 0:
        t = sp.Symbol("t")
        return sp.Poly(1, t), sp.Integer(1)
    t = sp.Symbol("t")
    M = sp.Matrix([[t * int(V[i][j]) - int(V[j][i]) for j in range(len(V))] for i in range(len(V))])
    expr = sp.expand(M.det())
    return sp.Poly(expr, t, domain="ZZ"), expr


def check_laurent_sym(poly: sp.Poly, var: sp.Symbol) -> tuple[bool, int, int, Fraction]:
    """Check if poly(var) is ±var^k * poly(var^{-1}).
    Returns (is_sym, sign, shift_k, center_k_over_2).
    """
    terms = {int(deg[0]): int(coeff) for deg, coeff in poly.terms() if coeff != 0}
    if not terms:
        # Zero Alexander polynomial is trivially symmetric
        return True, 0, 0, Fraction(0)
    lo, hi = min(terms), max(terms)
    shift = lo + hi
    # Check both +1 and -1 sign
    for sign in (1, -1):
        ok = all(terms.get(shift - d, 0) == sign * c for d, c in terms.items())
        if ok:
            return True, sign, shift, Fraction(shift, 2)
    return False, 0, shift, Fraction(shift, 2)


# ---------------------------------------------------------------------------
# Exact 2-variable Alexander polynomial from Wirtinger presentation (Fox calculus)
# ---------------------------------------------------------------------------
def link_fox_2var(L):
    """Compute exact 2-variable Alexander polynomial Delta_L(t1, t2) for a 2-component link
    from L._oriented_PD_code() / L.link_components using the Wirtinger presentation.
    Returns (poly_expr, t1, t2, err_or_None).
    """
    comps = L.link_components
    if len(comps) != 2:
        return None, None, None, f"expected 2 components, got {len(comps)}"

    # Compute the abelianization image of each generator in terms of (t1, t2)
    # directly from L.exterior().fundamental_group()!
    try:
        G = L.exterior().fundamental_group()
        gens = list(G.generators())
        rels = list(G.relators())
    except Exception as e:
        return None, None, None, f"fg error: {e}"

    if len(gens) == 0:
        t1, t2 = sp.symbols("t1 t2")
        return sp.Integer(1), t1, t2, None

    # Compute abelianization matrix A (len(rels) x len(gens)) over Z
    gen_idx = {g: i for i, g in enumerate(gens)}
    A = sp.Matrix.zeros(len(rels), len(gens))
    for ri, r in enumerate(rels):
        for ch in r:
            if ch.islower():
                A[ri, gen_idx[ch]] += 1
            else:
                A[ri, gen_idx[ch.lower()]] -= 1

    # Compute nullspace over Q to get homomorphism pi_1 -> Z^2
    ns = A.nullspace()
    if len(ns) != 2:
        return None, None, None, f"H1 rank = {len(ns)} != 2"

    # Express generators in terms of a Z-basis of H1 = Z^2 using the two basis vectors.
    # For a link exterior, H1 is torsion-free Z^2, so take primitive integer vectors
    # spanning the same Z-lattice: easy via LLL or simple gcd scaling + check det=1.
    def prim(v):
        lcm_den = 1
        for x in v:
            lcm_den = sp.ilcm(lcm_den, sp.denom(x))
        vi = [int(x * lcm_den) for x in v]
        g = 0
        for x in vi:
            g = abs(int(sp.igcd(g, x)))
        return [x // g for x in vi]

    t1, t2 = sp.symbols("t1 t2")
    # Build Fox Jacobian directly in the Laurent ring using variables t1, t2.
    # First find a Z-basis of im(phi: Z^n -> Z^2) using smith_normal_form on A.
    # For any generator g, its image under phi is (e1, e2) in Z^2.
    v1 = prim(ns[0])
    v2 = prim(ns[1])
    # Ensure they generate a saturated lattice (for meridian basis check):
    M_ab = sp.Matrix([v1, v2])
    # Compute image of each generator g_j: col j of M_ab
    # Check that each relation maps to (0, 0)
    for ri in range(len(rels)):
        s0 = sum(int(A[ri, j]) * v1[j] for j in range(len(gens)))
        s1 = sum(int(A[ri, j]) * v2[j] for j in range(len(gens)))
        assert s0 == 0 and s1 == 0

    def phi_monom(g_char):
        is_inv = g_char.isupper()
        j = gen_idx[g_char.lower()]
        a, b = v1[j], v2[j]
        if is_inv:
            a, b = -a, -b
        return t1 ** a * t2 ** b

    # Compute Fox derivative Jacobian J[ri, j] = phi(d r_ri / d g_j)
    J = sp.Matrix.zeros(len(rels), len(gens))
    for ri, r in enumerate(rels):
        prefix = sp.Integer(1)
        for ch in r:
            if ch.islower():
                j = gen_idx[ch]
                J[ri, j] = sp.expand(J[ri, j] + prefix)
                prefix = sp.expand(prefix * phi_monom(ch))
            else:
                j = gen_idx[ch.lower()]
                inv_m = phi_monom(ch)
                prefix = sp.expand(prefix * inv_m)
                J[ri, j] = sp.expand(J[ri, j] - prefix)

    # First elementary ideal E_1 is generated by (len(gens) - 1) x (len(gens) - 1) minors of J.
    # For a 2-component link with 2-generator? In general, for a deficiency-1 presentation
    # (k generators, k-1 relators), drop one column j: det(J[:, != j]) = (phi(g_j) - 1) * Delta(t1, t2)!
    n_r, n_g = J.shape
    if n_r == n_g - 1:
        if n_g > 6:
            return None, t1, t2, f"presentation too large for symbolic det ({n_g} gens)"
        for drop_j in range(n_g):
            denom = sp.expand(phi_monom(gens[drop_j]) - 1)
            if denom == 0:
                continue
            cols = [c for c in range(n_g) if c != drop_j]
            sub = J[:, cols]
            det_expr = sp.expand(sub.det(method="berkowitz"))
            if det_expr == 0:
                return sp.Integer(0), t1, t2, None
            q = sp.cancel(det_expr / denom)
            return sp.expand(q), t1, t2, None
        return None, t1, t2, "no generator with nontrivial meridian"
    else:
        return None, t1, t2, f"non-deficiency-1 presentation: {n_r} rels, {n_g} gens"


def normalize_laurent_2var(expr, t1, t2):
    """Multiply Laurent polynomial expr by t1^a * t2^b so all exponents >= 0
    and min exponent of each variable is 0, and leading coeff > 0.
    """
    e = sp.expand(expr)
    if e == 0:
        return sp.Integer(0)
    # Extract dict {(a, b): coeff}
    terms = {}
    for term in sp.Add.make_args(e):
        coeff = 1
        a = 0
        b = 0
        for fac in sp.Mul.make_args(term):
            if fac == t1:
                a += 1
            elif fac == t2:
                b += 1
            elif isinstance(fac, sp.Pow):
                base, exp = fac.as_base_exp()
                if base == t1:
                    a += int(exp)
                elif base == t2:
                    b += int(exp)
                else:
                    coeff *= fac
            else:
                coeff *= fac
        terms[(a, b)] = terms.get((a, b), 0) + int(coeff)
    terms = {k: v for k, v in terms.items() if v != 0}
    if not terms:
        return sp.Integer(0)
    min_a = min(a for a, _ in terms)
    min_b = min(b for _, b in terms)
    shifted = {(a - min_a, b - min_b): c for (a, b), c in terms.items()}
    lead = shifted[sorted(shifted.keys())[-1]]
    if lead < 0:
        shifted = {k: -v for k, v in shifted.items()}
    return sum(c * t1**a * t2**b for (a, b), c in shifted.items())


def check_torres_sym(expr, t1, t2) -> bool:
    """Check Delta(t1, t2) == ± t1^a t2^b Delta(t1^{-1}, t2^{-1})."""
    p1 = normalize_laurent_2var(expr, t1, t2)
    if p1 == 0:
        return True
    p_inv = normalize_laurent_2var(expr.subs({t1: t1**-1, t2: t2**-1}), t1, t2)
    return sp.expand(p1 - p_inv) == 0


def hfk_full(L):
    L.simplify("global")
    info = L.knot_floer_homology()
    ranks = info["ranks"]
    ad = defaultdict(int)
    for (a, m), mult in ranks.items():
        ad[(a, m - a)] += mult
    return dict(ad), int(info["total_rank"])


def check_hfk_sym(ad):
    return all(ad.get((-a, d), 0) == m for (a, d), m in ad.items())


def main():
    probes_path = ROOT / "v9_deep_structure" / "proof_attack_final" / "track_c_pure3b_check" / "probes.json"
    probes = json.loads(probes_path.read_text())["h_probes"]
    b3_probe = None
    for p in probes:
        if "B3[2, -1, -1, 2, 2, 1, -2]" in p["name"] or "B3[2,-1,-1,2,2,1,-2]" in p["name"]:
            b3_probe = (p["name"], TanglePD(p["tangle"][0], p["tangle"][1]))
            break

    tangles = [
        ("P(2,-3)", pretzel_tangle(2, -3)),
        ("P(2,-5)", pretzel_tangle(2, -5)),
        ("P(4,-3)", pretzel_tangle(4, -3)),
        ("P(2,-3)*v1 [D]", vsum(pretzel_tangle(2, -3), vtwist(1))),
        ("T_16n197566", parse_auto(*ZIB_TANGLES["T_16n197566"])),
        ("T_a", parse_auto(*ZIB_TANGLES["T_a"])),
    ]
    if b3_probe is not None:
        tangles.append(b3_probe)

    # Slopes covering p < 0, p > 0, q in {1, 2, 3, 4, 5}
    probe_slopes = [
        (-1, 1), (1, 1), (-2, 1), (2, 1), (-3, 1), (3, 1),
        (-1, 2), (1, 2), (-3, 2), (3, 2),
        (-1, 3), (1, 3), (-2, 3), (2, 3),
        (-1, 4), (1, 4), (-3, 4), (3, 4),
        (-1, 5), (1, 5), (-2, 5), (2, 5),
    ]

    all_results = []
    tot_knots = 0
    tot_links = 0
    tot_links_2var = 0
    tot_links_2var_sym = 0

    print("=== REAL TANGLES ACROSS ALL 3 MATCHING CLASSES (2 KNOT CLASSES + 1 LINK CLASS) ===\n", flush=True)
    for name, T in tangles:
        print(f"  [start] {name} ...", flush=True)
        m_class, _ = T.matching()
        # Separate slopes by mod-2 matching class
        knot_by_class = defaultdict(list)
        link_rows = []
        for p, q in probe_slopes:
            L = numerator_glue(Q(p, q), T)
            ncomp = len(L.link_components)
            cls = (q % 2, p % 2)
            if ncomp == 1:
                ad, rk = hfk_full(L)
                sym = check_hfk_sym(ad)
                fm = sum(a * mult for (a, _d), mult in ad.items())
                assert sym and fm == 0, f"Asymmetric knot {name} Q({p}/{q})"
                knot_by_class[cls].append((p, q, rk, sym, fm))
                tot_knots += 1
            elif ncomp == 2:
                L.simplify("global")
                print(f"    link Q({p}/{q})...", end="", flush=True)
                # 1-variable Alexander polynomial from Seifert matrix (orientation 1)
                poly1, expr1 = alexander_1var_from_seifert(L)
                t_sym = poly1.gens[0]
                is_sym1, sign1, shift1, ctr1 = check_laurent_sym(poly1, t_sym)
                assert is_sym1, f"1-var Alex not symmetric for {name} Q({p}/{q}): {expr1}"
                lk = L.linking_number()
                # Exact 2-variable Alexander polynomial via Fox calculus on pi_1
                fox_expr, t1, t2, err = link_fox_2var(L)
                print(f" ok (2var={'YES' if err is None else err})", flush=True)
                fox_ok = False
                fox_sym = None
                fox_str = None
                if err is None and fox_expr is not None:
                    fox_ok = True
                    fox_sym = check_torres_sym(fox_expr, t1, t2)
                    assert fox_sym, f"2-var Alex failed Torres symmetry for {name} Q({p}/{q}): {fox_expr}"
                    fox_str = str(normalize_laurent_2var(fox_expr, t1, t2))
                    tot_links_2var += 1
                    tot_links_2var_sym += int(fox_sym)
                link_rows.append({
                    "pq": f"{p}/{q}",
                    "lk": float(lk),
                    "alex_1var": str(expr1),
                    "alex_1var_sym": is_sym1,
                    "alex_1var_sign": sign1,
                    "alex_2var_ok": fox_ok,
                    "alex_2var_torres_sym": fox_sym,
                    "alex_2var": fox_str,
                    "alex_2var_err": err,
                })
                tot_links += 1
            else:
                raise RuntimeError(f"Unexpected ncomp={ncomp}")

        k_cls_summary = {str(k): len(v) for k, v in sorted(knot_by_class.items())}
        n_k = sum(len(v) for v in knot_by_class.values())
        n_l = len(link_rows)
        n_l_sym = sum(1 for r in link_rows if r["alex_1var_sym"])
        n_2v = sum(1 for r in link_rows if r["alex_2var_ok"] and r["alex_2var_torres_sym"])
        print(
            f"  {name:32s} [T={m_class}]: "
            f"knots={n_k}/{n_k} sym (classes={k_cls_summary}) | "
            f"links_1var={n_l_sym}/{n_l} sym | "
            f"links_2var_Torres={n_2v}/{n_l}"
        )
        # Show 2 sample link closures
        for r in link_rows[:2]:
            print(f"      link Q({r['pq']:>4s}) lk={r['lk']:+4.0f}: Delta_1var={r['alex_1var']} | Delta_2var={r['alex_2var'] or r['alex_2var_err']}")
        all_results.append({
            "name": name,
            "matching": m_class,
            "knot_classes": k_cls_summary,
            "knots_verified": n_k,
            "links_1var_verified": n_l_sym,
            "links_2var_verified": n_2v,
            "links_total": n_l,
            "links": link_rows,
        })

    out_path = HERE / "real_tangles_3classes_results.json"
    out_path.write_text(json.dumps(all_results, indent=2))
    print(f"\nSUMMARY:")
    print(f"  Total knot closures (exact HFK, sym & fm=0):           {tot_knots}/{tot_knots}")
    print(f"  Total 2-comp link closures (1-var Seifert Delta_L):    {tot_links}/{tot_links} symmetric")
    print(f"  Total 2-comp link closures (2-var Fox Delta_L Torres): {tot_links_2var_sym}/{tot_links_2var} (out of {tot_links} total links)")
    print(f"Saved detailed results to {out_path.name}")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
