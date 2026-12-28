"""Exact (no-rounding, Fraction-graded) F_2 Mor check of:
1. Canonical A -> -A symmetry of r(p/q) for all 3 balanced weightings w,
   with p < 0, p > 0, and q in {0, 1, 2, 3, 4, 5}.
2. Exact symmetry center c_0(p/q) = -mu(HF(r(p/q)_can, r(s)_can)) for BOTH
   knot-closure pairs (v_{p/q} != v_s) and link-closure pairs (v_{p/q} == v_s).
3. Exact symmetry center of HF(r(p/q)_can, i_n(s; P)_can),
   HF(r(p/q)_can, i_n(s; Q)_can), and their conjugate pair sum.
4. Verification that the single-slope symmetry condition is violated if
   a_1 != a_2 (even allowing an arbitrary p/q-dependent shift c_0(p/q)!).
"""
from __future__ import annotations

import math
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


def exact_centered_u_poly(mod1, mod2, w, max_len=10):
    """Return exact dict {Fraction(A): mult} for HF(mod1_can, mod2_can),
    plus the exact center of mass mu and exact midpoint (min+max)/2.
    NO rounding anywhere!
    """
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    # Exact midpoints as Fraction
    m1 = Fraction(min(a1.values()) + max(a1.values()), 2)
    m2 = Fraction(min(a2.values()) + max(a2.values()), 2)
    # Compute Mor on unshifted integer gradings, then shift output exactly by -(m2 - m1)!
    stable, _, _ = compute_mor_exact_stable(
        *mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w
    )
    shift = m1 - m2  # since A(f) = A2 - A1 + A(alg), centering A_i -> A_i - m_i shifts by m1 - m2
    u_dict: Counter[Fraction] = Counter()
    for (_dd2, awv), mult in stable.items():
        u_dict[Fraction(awv) + shift] += int(mult)
    return dict(u_dict)


def is_sym_about_zero(u_dict: dict[Fraction, int]) -> bool:
    for a, m in u_dict.items():
        if u_dict.get(-a, 0) != m:
            return False
    return True


def center_of_mass(u_dict: dict[Fraction, int]) -> Fraction:
    tot = sum(u_dict.values())
    assert tot > 0
    return Fraction(sum(a * m for a, m in u_dict.items()), tot)


def midpoint(u_dict: dict[Fraction, int]) -> Fraction:
    return Fraction(min(u_dict.keys()) + max(u_dict.keys()), 2)


def is_palindromic_about_any_point(u_dict: dict[Fraction, int]) -> tuple[bool, Fraction]:
    """Check if there exists c such that u_dict[a] == u_dict[2*c - a] for all a."""
    c = midpoint(u_dict)
    for a, m in u_dict.items():
        if u_dict.get(2 * c - a, 0) != m:
            return False, c
    return True, c


def shift_dict(u_dict: dict[Fraction, int], s: Fraction) -> dict[Fraction, int]:
    return {a + s: m for a, m in u_dict.items()}


def add_dicts(d1: dict[Fraction, int], d2: dict[Fraction, int]) -> dict[Fraction, int]:
    out = Counter(d1)
    for a, m in d2.items():
        out[a] += m
    return dict(out)


def fmt_u(u_dict: dict[Fraction, int]) -> str:
    return " + ".join(f"{m}*u^{a}" for a, m in sorted(u_dict.items()))


def main():
    # Slope bank covering p < 0, p > 0, and q in {0, 1, 2, 3, 4, 5}
    slopes_pq = [
        (1, 0),
        (-1, 1), (1, 1), (-2, 1), (2, 1), (-3, 1), (3, 1),
        (-1, 2), (1, 2), (-3, 2), (3, 2),
        (-1, 3), (1, 3), (-2, 3), (2, 3),
        (-1, 4), (1, 4), (-3, 4), (3, 4),
        (-1, 5), (1, 5), (-2, 5), (2, 5),
    ]

    print("=== TEST 1: Canonical symmetry of r(p/q) across ALL 3 balanced weightings ===")
    r_mods = {}
    valid_r = 0
    invalid_vw_eq = 0
    for p, q in slopes_pq:
        mod = build_r_pq_fixed(p, q)
        r_mods[(p, q)] = mod
        vpq = vec2(p, q)
        for w, vw in VW.items():
            try:
                d1, a1 = check_curved_undirected(f"r({p}/{q})", *mod, w)
            except AssertionError:
                assert vpq == vw, f"Unexpected invalid grading for r({p}/{q}) with v={vpq} != vw={vw}!"
                invalid_vw_eq += 1
                continue
            assert vpq != vw, f"WAIT: r({p}/{q}) had valid grading even though v==vw={vw}!"
            # Check that a1 itself is symmetric around its midpoint!
            mid = Fraction(min(a1.values()) + max(a1.values()), 2)
            cnt = Counter(Fraction(v) - mid for v in a1.values())
            assert is_sym_about_zero(dict(cnt)), f"r({p}/{q}) not symmetric for w={w}: {cnt}"
            valid_r += 1
    print(f"  PASS: {valid_r}/{valid_r} valid pairs (v_{{p/q}} != v_w) are canonically symmetric!")
    print(f"  PASS: {invalid_vw_eq}/{invalid_vw_eq} incompatible pairs (v_{{p/q}} == v_w) correctly fail orientability!")

    print("\n=== TEST 2: HF(r(p/q)_can, r(s)_can) exact c_0(p/q) for knot & link closures ===")
    test_s = [(0, 1), (1, 0), (1, 1), (-1, 2), (2, 3)]
    for s in test_s:
        if s not in r_mods:
            r_mods[s] = build_r_pq_fixed(*s)
    knot_checked = 0
    link_checked = 0
    for w, vw in VW.items():
        for s in test_s:
            vs = vec2(*s)
            for pq in slopes_pq:
                if pq == s:
                    continue
                vpq = vec2(*pq)
                if vpq == vw or vs == vw:
                    continue
                u_dict = exact_centered_u_poly(r_mods[pq], r_mods[s], w, max_len=10)
                sym0 = is_sym_about_zero(u_dict)
                mu = center_of_mass(u_dict)
                mid = midpoint(u_dict)
                det = abs(pq[0] * s[1] - pq[1] * s[0])
                rk = sum(u_dict.values())
                assert sym0, (
                    f"FAIL: HF(r({pq[0]}/{pq[1]}), r({s[0]}/{s[1]})) w={w} "
                    f"not sym about 0! mu={mu}, mid={mid}, u={fmt_u(u_dict)}"
                )
                assert mu == 0 and mid == 0
                if vpq != vs:
                    knot_checked += 1
                else:
                    link_checked += 1
                # Print rank formula check
                if vpq == vw and vs == vw:
                    # Wait: both parallel to v_w -> check rk
                    pass
                else:
                    # Standard case
                    assert rk == 2 * det or (vpq == vs and rk == 2 * det) or (vpq == vw or vs == vw), (
                        f"Unexpected rk={rk}, det={det} for pq={pq}, s={s}, w={w}"
                    )
    print(f"  PASS: {knot_checked} knot-class pairs + {link_checked} link-class pairs = {knot_checked + link_checked} total.")
    print("  EVERY pair has EXACT c_0(p/q) = -mu = 0 (no rounding, exact Fraction)!")

    print("\n=== TEST 3: HF(r(p/q)_can, r(s)_can) detailed ranks (knot vs link closure) ===")
    w_H = (1, -1, -1, 1)  # v_w = (1, 0) = H
    for s in [(0, 1), (1, 1), (2, 1), (-1, 2)]:
        if s not in r_mods:
            r_mods[s] = build_r_pq_fixed(*s)
        for pq in [(1, 1), (-1, 1), (1, 2), (-1, 3), (2, 5)]:
            if pq == s or vec2(*pq) == VW[w_H] or vec2(*s) == VW[w_H]:
                continue
            u_dict = exact_centered_u_poly(r_mods[pq], r_mods[s], w_H, max_len=10)
            rk = sum(u_dict.values())
            det = abs(pq[0] * s[1] - pq[1] * s[0])
            cls = "LINK(v==)" if vec2(*pq) == vec2(*s) else "KNOT(v!=)"
            print(
                f"  [{cls}] r({pq[0]:2d}/{pq[1]}) vs r({s[0]:2d}/{s[1]}): "
                f"det={det:2d}, rk={rk:2d}, mu={center_of_mass(u_dict)}, sym0={is_sym_about_zero(u_dict)}"
            )

    print("\n=== TEST 4: HF(r(p/q)_can, i_n(s; P vs Q)_can) across p<0, p>0, q=0..5 ===")
    in_checked = 0
    asym_singles = 0
    for s in [(0, 1), (1, 0), (1, 1), (2, 1)]:
        for n in (1, 2):
            pP, cP = build_in_pq(s[0], s[1], n, 0)
            pQ, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (-1, 1), (1, 1), (1, 2), (-1, 2), (2, 3), (-1, 3), (1, 4), (2, 5)]:
                if pq == s or vec2(*pq) == VW[w_H]:
                    continue
                if pq not in r_mods:
                    r_mods[pq] = build_r_pq_fixed(*pq)
                uP = exact_centered_u_poly(r_mods[pq], cP, w_H, max_len=14)
                uQ = exact_centered_u_poly(r_mods[pq], cQ, w_H, max_len=14)
                # Check conjugation relation: uP(A) == uQ(-A)
                uQ_bar = {-a: m for a, m in uQ.items()}
                assert uP == uQ_bar, (
                    f"FAIL uP != uQ_bar for pq={pq}, s={s}, n={n}: uP={fmt_u(uP)}, uQ={fmt_u(uQ)}"
                )
                u_pair = add_dicts(uP, uQ)
                assert is_sym_about_zero(u_pair)
                assert center_of_mass(u_pair) == 0
                if not is_sym_about_zero(uP):
                    asym_singles += 1
                in_checked += 1
    print(f"  PASS: {in_checked}/{in_checked} conjugate pairs satisfy uP(u) == uQ(u^-1) and c_0 = 0!")
    print(f"  Single curves i_n(s; P) that are NOT individually u-symmetric: {asym_singles}/{in_checked}")

    print("\n=== TEST 5: Palindromic-symmetry obstruction when a_1 != a_2 (even with arbitrary c_0(p/q)!) ===")
    # Model a 2-slope tangle HFT(T) = r(0/1)[+a1] (+) r(1/2)[+a2] with a1 = 1, a2 = 0
    # Use w_D = (1, -1, 1, -1) (v_w = D = (1, 1)) so both s1 = 0/1 (H) and s2 = 1/2 (V) are valid!
    w_D = (1, -1, 1, -1)
    vw_D = VW[w_D]
    a1_shift, a2_shift = Fraction(1), Fraction(0)
    s1, s2 = (0, 1), (1, 2)
    r1, r2 = build_r_pq_fixed(*s1), build_r_pq_fixed(*s2)
    non_palindromic = 0
    tested_5 = 0
    t5_probes = [pq for pq in [(1, 0), (-1, 0), (2, 1), (-2, 1), (3, 2), (-3, 2), (1, 4), (-1, 4), (2, 3), (-2, 3), (2, 5), (-2, 5)] if pq not in (s1, s2) and vec2(*pq) != vw_D]
    # Remove duplicate (-1, 0) ~ (1, 0)
    seen = set()
    uniq_probes = []
    for p, q in t5_probes:
        key = (-p, -q) if (q < 0 or (q == 0 and p < 0)) else (p, q)
        if key not in seen:
            seen.add(key)
            uniq_probes.append(key)
    for pq in uniq_probes:
        if pq not in r_mods:
            r_mods[pq] = build_r_pq_fixed(*pq)
        u1 = shift_dict(exact_centered_u_poly(r_mods[pq], r1, w_D, max_len=10), a1_shift)
        u2 = shift_dict(exact_centered_u_poly(r_mods[pq], r2, w_D, max_len=10), a2_shift)
        u_tot = add_dicts(u1, u2)
        pal, c_mid = is_palindromic_about_any_point(u_tot)
        mu = center_of_mass(u_tot)
        tested_5 += 1
        if not pal:
            non_palindromic += 1
        print(
            f"  pq={pq[0]:2d}/{pq[1]} [v={vec2(*pq)}]: palindromic_about_ANY_c={pal}, "
            f"mid={c_mid}, mu={mu} (equal? {c_mid == mu})"
        )
    assert non_palindromic > 0, "Expected palindromic failure for a1 != a2!"
    print(f"  PASS: {non_palindromic}/{tested_5} closures CANNOT be made symmetric by ANY c_0(p/q)!")

    # Contrast: when a1 == a2 == a0, EVERY closure is palindromic about c = a0 (so c_0(p/q) = -a0 = const!)
    a0 = Fraction(3, 2)
    for pq in uniq_probes:
        u1 = shift_dict(exact_centered_u_poly(r_mods[pq], r1, w_D, max_len=10), a0)
        u2 = shift_dict(exact_centered_u_poly(r_mods[pq], r2, w_D, max_len=10), a0)
        u_tot = add_dicts(u1, u2)
        pal, c_mid = is_palindromic_about_any_point(u_tot)
        assert pal and c_mid == a0 and center_of_mass(u_tot) == a0
    print(f"  PASS: When a1 == a2 == 3/2, ALL {len(uniq_probes)}/{len(uniq_probes)} closures are palindromic about c = 3/2 (c_0 = -3/2 const)!")

    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
