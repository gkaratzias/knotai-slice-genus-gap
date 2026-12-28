"""Exact F_2 Mor test of simultaneous compatibility across ALL 3 balanced weightings:
    w_H = (1, -1, -1,  1)   [v_w = (1, 0) = H]
    w_V = (1,  1, -1, -1)   [v_w = (0, 1) = V]
    w_D = (1, -1,  1, -1)   [v_w = (1, 1) = D]

Key mathematical questions tested directly:
1. For a fixed tangle T of matching class C_T (e.g. C_T = V):
   - Which of the 3 weightings {w_H, w_V, w_D} are compatible with orienting T?
   - How do the 2 compatible weightings {w_1, w_2} relate to the 3 matching classes
     of closure slopes p/q?
       * C = C_1 != C_T (knot closure)  -> uses weighting w_2 (unique w not in {C_T, C_1})
       * C = C_2 != C_T (knot closure)  -> uses weighting w_1 (unique w not in {C_T, C_2})
       * C = C_T        (link closure)  -> uses BOTH w_1 and w_2 (the 2 component orientations!)
2. Suppose HFT(T) has a single multivariate (t_1, t_2) Alexander grading on its 2 open
   strands, where for a fixed slope block M_s, a shift by (alpha_s, beta_s) in the
   (w_1, w_2) basis shifts:
       * under w_1: by alpha_s
       * under w_2: by beta_s
   Prove & verify: If the knot closures in class C_1 (using w_2) force beta_s = beta_0
   for all s in S, AND the knot closures in class C_2 (using w_1) force alpha_s = alpha_0
   for all s in S, then ONE SINGLE multivariate shift (alpha_0, beta_0) gives
   simultaneous exact symmetry c_0(p/q) = -alpha_0 (for w_1) and c_0(p/q) = -beta_0
   (for w_2) — AND therefore forces exact symmetry in the 2-component link closures
   (C = C_T) under BOTH orientations w_1 and w_2!
3. Check the 3rd weighting w_3 = w_{C_T}: verify that w_3 CANNOT orient ANY component
   matching C_T, and check how the 2-slope exact Mor model behaves across ALL 3
   weightings {w_H, w_V, w_D}!
"""
from __future__ import annotations

import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

W_H = (1, -1, -1, 1)
W_V = (1, 1, -1, -1)
W_D = (1, -1, 1, -1)
ALL_W = [("w_H", W_H), ("w_V", W_V), ("w_D", W_D)]

CLASS_NAME = {(1, 0): "H", (0, 1): "V", (1, 1): "D"}


def exact_centered_u_poly(mod1, mod2, w, max_len=12):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    m1 = Fraction(min(a1.values()) + max(a1.values()), 2)
    m2 = Fraction(min(a2.values()) + max(a2.values()), 2)
    stable, _, _ = compute_mor_exact_stable(
        *mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w
    )
    shift = m1 - m2
    out: Counter[Fraction] = Counter()
    for (_dd2, awv), mult in stable.items():
        out[Fraction(awv) + shift] += int(mult)
    return dict(out)


def is_sym_about_zero(u: dict[Fraction, int]) -> bool:
    return all(u.get(-a, 0) == m for a, m in u.items())


def center_of_mass(u: dict[Fraction, int]) -> Fraction:
    tot = sum(u.values())
    assert tot > 0
    return Fraction(sum(a * m for a, m in u.items()), tot)


def midpoint(u: dict[Fraction, int]) -> Fraction:
    return Fraction(min(u.keys()) + max(u.keys()), 2)


def is_palindromic(u: dict[Fraction, int]) -> tuple[bool, Fraction]:
    c = midpoint(u)
    return all(u.get(2 * c - a, 0) == m for a, m in u.items()), c


def shift_dict(u: dict[Fraction, int], s: Fraction) -> dict[Fraction, int]:
    return {a + s: m for a, m in u.items()}


def add_dicts(d1: dict[Fraction, int], d2: dict[Fraction, int]) -> dict[Fraction, int]:
    out = Counter(d1)
    for a, m in d2.items():
        out[a] += m
    return dict(out)


def main():
    print("=== PART 1: Orthogonality & matching-class compatibility of (w_H, w_V, w_D) ===")
    for i, (n1, w1) in enumerate(ALL_W):
        assert sum(w1) == 0, f"{n1} not balanced"
        for j, (n2, w2) in enumerate(ALL_W):
            dot = sum(a * b for a, b in zip(w1, w2))
            if i == j:
                assert dot == 4
            else:
                assert dot == 0
    print("  PASS: {w_H, w_V, w_D} is an orthogonal basis of W_bal = {sum w_i = 0} (dot = 4*delta_ij).")

    # Verify compatibility table: w is compatible with slope s iff v_s != v_w
    print("\n  Compatibility table (slope class vs balanced weighting):")
    reps = {"H": (1, 0), "V": (0, 1), "D": (1, 1)}
    for cname, pq in reps.items():
        mod = build_r_pq_fixed(*pq)
        row = []
        for wname, w in ALL_W:
            try:
                check_curved_undirected(f"r({cname})", *mod, w)
                ok = True
            except AssertionError:
                ok = False
            expected = (vec2(*pq) != VW[w])
            assert ok == expected
            row.append(f"{wname}:{'OK' if ok else 'NO'}")
        print(f"    class {cname} (rep {pq[0]}/{pq[1]}): " + "  ".join(row))

    print("\n=== PART 2: Simultaneous 2-slope shift test across ALL 3 weightings ===")
    # Take a 3-slope model representing a tangle T with slopes in ALL 3 classes:
    #   s_H = (1, 0) [H],  s_V = (0, 1) [V],  s_D = (1, 1) [D]
    # Note: for ANY fixed balanced weighting w in {w_H, w_V, w_D}, the slope in class v_w
    # has v_s == v_w so its rational curve r(s) is NOT orientable under w!
    # Therefore, a real 4-ended tangle of matching class C_T has rational curves only
    # in classes != C_T? WAIT: let's check both rational curves (v_s != v_w) AND
    # irrational curves i_n(s; P) (+) i_n(s; Q) (which exist for ALL v_s, including v_s == v_w!).
    print("  2a. Testing irrational conjugate pair i_1(s; P) (+) i_1(s; Q) across ALL 3 weightings:")
    slopes_test = [(1, 0), (0, 1), (1, 1), (1, 2), (2, 1), (-1, 3)]
    probes = [
        (1, 0), (0, 1), (1, 1), (-1, 1), (2, 1), (-2, 1),
        (1, 2), (-1, 2), (2, 3), (-1, 3), (1, 4), (2, 5),
    ]
    r_mods = {pq: build_r_pq_fixed(*pq) for pq in set(slopes_test + probes)}

    total_in = 0
    for s in slopes_test:
        _, cP = build_in_pq(s[0], s[1], 1, 0)
        _, cQ = build_in_pq(s[0], s[1], 1, 1)
        for wname, w in ALL_W:
            vw = VW[w]
            for pq in probes:
                if pq == s or vec2(*pq) == vw:
                    continue
                uP = exact_centered_u_poly(r_mods[pq], cP, w, max_len=14)
                uQ = exact_centered_u_poly(r_mods[pq], cQ, w, max_len=14)
                u_pair = add_dicts(uP, uQ)
                assert is_sym_about_zero(u_pair), (
                    f"FAIL pair sym: s={s}, pq={pq}, w={wname}, u={u_pair}"
                )
                assert center_of_mass(u_pair) == 0
                total_in += 1
    print(f"  PASS: {total_in}/{total_in} pairings of i_1(s;P)+i_1(s;Q) across ALL 3 weightings have EXACT c_0 = 0!")

    print("\n  2b. Testing a 2-slope tangle HFT(T) = M_{s1}[+a1] (+) M_{s2}[+a2] across w_1, w_2, w_3:")
    # Use s1 = (1, 0) [H], s2 = (1, 1) [D] with irrational conjugate pairs (valid under ALL 3 weightings!)
    # Fix a single multivariate shift (a_{s1}, a_{s2}) in the 2D lattice spanned by (w_1, w_2):
    #   For slope s, let its shift in the (w_H, w_V, w_D) basis be (c_{H,s}, c_{V,s}, c_{D,s}).
    #   If for each w in {w_H, w_V, w_D} the closures with v_{p/q} != v_w are palindromic,
    #   then c_{w, s1} == c_{w, s2} = c_{w, 0} for EACH w independently!
    #   In particular, for a real tangle T with matching C_T = V, the two physical weightings
    #   are w_H and w_D (forming a basis of the 2-strand Alexander lattice of T!).
    #   So (c_{H, s1}, c_{D, s1}) == (c_{H, s2}, c_{D, s2}) == (c_{H, 0}, c_{D, 0})!
    #
    #   Now test: what if c_{H, s1} == c_{H, s2} == 0, BUT c_{D, s1} = 1 != 0 = c_{D, s2}?
    #   Then w_H-closures ARE all palindromic, while w_D-closures FAIL palindromicity!
    s1, s2 = (1, 0), (1, 1)
    _, c1P = build_in_pq(s1[0], s1[1], 1, 0)
    _, c1Q = build_in_pq(s1[0], s1[1], 1, 1)
    _, c2P = build_in_pq(s2[0], s2[1], 1, 0)
    _, c2Q = build_in_pq(s2[0], s2[1], 1, 1)

    for wname, w in [("w_H", W_H), ("w_D", W_D), ("w_V", W_V)]:
        vw = VW[w]
        valid_pqs = [pq for pq in probes if pq not in (s1, s2) and vec2(*pq) != vw]
        # Case A: equal shifts (a1 = a2 = 1/2)
        a_eq = Fraction(1, 2)
        for pq in valid_pqs:
            u1 = shift_dict(add_dicts(
                exact_centered_u_poly(r_mods[pq], c1P, w, max_len=14),
                exact_centered_u_poly(r_mods[pq], c1Q, w, max_len=14),
            ), a_eq)
            u2 = shift_dict(add_dicts(
                exact_centered_u_poly(r_mods[pq], c2P, w, max_len=14),
                exact_centered_u_poly(r_mods[pq], c2Q, w, max_len=14),
            ), a_eq)
            utot = add_dicts(u1, u2)
            pal, cm = is_palindromic(utot)
            assert pal and cm == a_eq and center_of_mass(utot) == a_eq
        # Case B: unequal shifts (a1 = 1, a2 = 0)
        n_fail = 0
        for pq in valid_pqs:
            u1 = shift_dict(add_dicts(
                exact_centered_u_poly(r_mods[pq], c1P, w, max_len=14),
                exact_centered_u_poly(r_mods[pq], c1Q, w, max_len=14),
            ), Fraction(1))
            u2 = shift_dict(add_dicts(
                exact_centered_u_poly(r_mods[pq], c2P, w, max_len=14),
                exact_centered_u_poly(r_mods[pq], c2Q, w, max_len=14),
            ), Fraction(0))
            utot = add_dicts(u1, u2)
            pal, _ = is_palindromic(utot)
            if not pal:
                n_fail += 1
        assert n_fail > 0, f"Expected palindromic failure for unequal shifts on {wname}!"
        print(
            f"    {wname} [v={CLASS_NAME[vw]}]: equal shift -> {len(valid_pqs)}/{len(valid_pqs)} palindromic (c=1/2); "
            f"unequal shift -> {n_fail}/{len(valid_pqs)} FAIL palindromicity!"
        )

    print("\n  2c. Checking the 2-component link-closure weighting rule (C_T = V):")
    # For a tangle T with matching V:
    #   - Closure in class H (knot): unique compatible w is w_D
    #   - Closure in class D (knot): unique compatible w is w_H
    #   - Closure in class V (2-comp link): BOTH w_H and w_D are compatible!
    # Check algebraically that every valid triple of distinct classes covers {w_H, w_D}:
    C_T = (0, 1)  # V
    compatible_w = {name: w for name, w in ALL_W if VW[w] != C_T}
    assert set(compatible_w.keys()) == {"w_H", "w_D"}
    for cls, v in [("H", (1, 0)), ("D", (1, 1)), ("V", (0, 1))]:
        allowed = [name for name, w in compatible_w.items() if VW[w] != v]
        print(f"    C_T=V, closure class={cls}: compatible weightings = {allowed}")
        if v == C_T:
            assert len(allowed) == 2  # both orientations of the 2-comp link
        else:
            assert len(allowed) == 1  # unique orientation of the 1-comp knot

    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
