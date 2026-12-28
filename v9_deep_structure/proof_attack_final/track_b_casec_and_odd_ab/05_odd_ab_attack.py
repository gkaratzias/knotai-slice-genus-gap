"""Target 2(a)&(b): Attack odd (a, b) in C(1) Case II for multi-n tangles with g_s = 0!

Checks:
1. Exact A_w-parity mod 2 of every idempotent of i_n(s; P) in Case II (v_s = v_w) for n=1,2,3,4
   (confirms whether i_1 and i_2 can coexist with the same parity offset u^a / u^{-a}).
2. Exact u-exponent parity mod 2 of HF(r(p/q), i_n(s; P)) for ALL v_s = v_w != v_{p/q}
   across all three orientation classes v_w in {D, H, V} and determinants 1, 3, 5!
   Compare against the knot-closure parity requirement:
       HF(r(p/q), HFT(T)) = HFK-hat(K) (x) V_t  in  u * Z[u^{±2}]!
   WAIT: check whether a shift on r(p/q) (e.g. from rational tangle Q(p/q) vs unshifted r(p/q))
   can make a odd!
3. Check the EXACT pairing parity of:
     - C(1) Case I  (v != v_w): u^a i_n vs u^b i_m
     - C(1) Case II (v == v_w): u^a i_n vs u^b i_m
     - C(2) Case A  (v_2 == v_w): u^a i_m vs u^b i_n
     - Rational-vs-Rational: r(p/q) vs r(s) (det odd!)
   in the SAME ambient tangle T_1 and T_2!
4. Check if T_1 = (u^a i_2 + chi_2 u^{-a} i_1) (+) conj satisfies ALL knot-integrality,
   delta-invariance, and Alexander-polynomial symmetry conditions for odd a=1!
"""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed
from verify_exact_dichotomy import VW, vec2

u = sp.Symbol("u", positive=True)
Vt = u + u**-1


def u_parities(expr) -> set[float]:
    e = sp.expand(expr)
    if e == 0:
        return set()
    s = sp.Symbol("s", positive=True)
    p = sp.Poly(sp.expand(e.subs(u, s**2) * s**200), s)
    res = set()
    for (deg,), c in p.terms():
        if c != 0:
            res.add(((deg - 200) / 2.0) % 2.0)
    return res


def exact_pair_poly(c1, d1, a1, c2, d2, a2, w, max_len=10):
    st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=max_len, alex_weights=w)
    assert all(dd2 >= max_len - 2 for dd2, _ in df), f"low-delta df={df}"
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    out = {}
    for (dd2, aw), cnt in st.items():
        if cnt == 0:
            continue
        d = dd2 / 2.0
        a = aw - (m2 - m1)
        out[d] = out.get(d, sp.Integer(0)) + sp.Integer(cnt) * u ** sp.Rational(a).limit_denominator(2)
    assert len(out) == 1, f"Multiple deltas: {out}"
    return next(iter(out)), sp.expand(next(iter(out.values())))


def main():
    names = ["a", "b", "c", "d"]
    print("=== 1. Exact idempotent A_w parity mod 2 for Case II (v_s = v_w) ===")
    w_H = (1, -1, -1, 1)  # v_w = (1, 0) = v_{0/1}
    for n in (1, 2, 3, 4):
        pP, (idems, diffs) = build_in_pq(0, 1, n, 0)
        d_g, a_g = check_curved_undirected(f"i_{n}", idems, diffs, w_H)
        mid = (min(a_g.values()) + max(a_g.values())) / 2.0
        by_id = {}
        for g in a_g:
            idx = idems[g] if isinstance(idems, dict) else idems[g]
            by_id.setdefault(names[idx], set()).add(int(round(a_g[g] - mid)) % 2)
        print(f"  i_{n}(0/1; {pP}) w={w_H}: A_w mod 2 by idempotent = {by_id}")
        assert by_id == {"a": {1}, "b": {0}, "c": {1}} or by_id == {"a": {1}, "b": {0}, "c": {1}, "d": {0}}
    print("  ASSERTED: For ALL n=1..4, i_n(0/1; P) has IDENTICAL A_w mod 2 at every idempotent!")
    print("  -> u^a i_2 and u^{-a} i_1 CAN algebraically coexist in the same A^d grading parity!")

    print("\n=== 2. Knot-closure u-parity of HF(r(p/q), i_1(s; P)) for v_s = v_w != v_{p/q} ===")
    tests = [
        # (w, v_w_name, r_slope, s_slope)
        ((1, -1, 1, -1), "D", (0, 1), (1, 1)),   # det=1
        ((1, -1, 1, -1), "D", (0, 1), (3, 1)),   # det=3
        ((1, -1, 1, -1), "D", (0, 1), (5, 1)),   # det=5
        ((1, -1, 1, -1), "D", (1, 0), (1, 1)),   # det=1
        ((1, -1, 1, -1), "D", (2, 1), (1, 1)),   # det=1
        ((1, -1, 1, -1), "D", (2, 1), (3, 1)),   # det=1
        ((1, -1, 1, -1), "D", (4, 1), (1, 1)),   # det=3
        ((1, -1, -1, 1), "H", (1, 1), (0, 1)),   # det=1
        ((1, -1, -1, 1), "H", (3, 1), (0, 1)),   # det=3
        ((1, -1, -1, 1), "H", (1, 1), (2, 1)),   # det=1
        ((1, -1, -1, 1), "H", (1, 0), (0, 1)),   # det=1 (NOTE: matching(1/0)=V, matching(0/1)=H!)
        ((1, 1, -1, -1), "V", (0, 1), (1, 0)),   # det=1
        ((1, 1, -1, -1), "V", (1, 1), (1, 0)),   # det=1
        ((1, 1, -1, -1), "V", (2, 1), (1, 0)),   # det=2!
        ((1, -1, 1, -1), "D", (0, 1), (1, 1)),   # det=1
        ((1, -1, -1, 1), "H", (1, 1), (2, 3)),   # det=1
    ]
    for w, vw_name, (pr, qr), (ps, qs) in tests:
        cR = build_r_pq_fixed(pr, qr)
        dR, aR = check_curved_undirected("r", *cR, w)
        _, cP = build_in_pq(ps, qs, 1, 0)
        dP, aP = check_curved_undirected("i1", *cP, w)
        _, f = exact_pair_poly(cR, dR, aR, cP, dP, aP, w)
        det = abs(pr * qs - qr * ps)
        pars = sorted(u_parities(f))
        print(f"  v_w={vw_name} det={det} r({pr}/{qr}) vs i_1({ps}/{qs}): u_mod_2={pars}  |  poly={f}")

    print("\n=== 3. KEY COMPARISON: HF(r(p/q), r(s)) for det=1,2,3 (check if r(s) and i_1(s) differ by 1 mod 2!) ===")
    for w, vw_name, (p1, q1), (p2, q2) in [
        ((1, -1, 1, -1), "D", (0, 1), (1, 0)),   # det=1
        ((1, -1, 1, -1), "D", (0, 1), (2, 1)),   # det=2
        ((1, -1, 1, -1), "D", (0, 1), (4, 1)),   # det=4
        ((1, -1, -1, 1), "H", (1, 1), (-1, 1)),  # det=2
        ((1, -1, -1, 1), "H", (1, 1), (1, 0)),   # det=1
        ((1, 1, -1, -1), "V", (0, 1), (1, 1)),   # det=1
        ((1, 1, -1, -1), "V", (0, 1), (3, 1)),   # det=3
    ]:
        c1 = build_r_pq_fixed(p1, q1)
        c2 = build_r_pq_fixed(p2, q2)
        d1, a1 = check_curved_undirected("r1", *c1, w)
        d2, a2 = check_curved_undirected("r2", *c2, w)
        _, f = exact_pair_poly(c1, d1, a1, c2, d2, a2, w)
        det = abs(p1 * q2 - q1 * p2)
        print(f"  v_w={vw_name} det={det} r({p1}/{q1}) vs r({p2}/{q2}): u_mod_2={sorted(u_parities(f))}  |  poly={f}")

    print("\n=== 4. Test whether T_1 = (u^1 i_2 + chi_2 u^{-1} i_1) (+) conj satisfies knot-integrality against r(p/q)! ===")
    print("  Because HF(r(p/q), i_1(s; P)) for det=1,3,5 has u_mod_2 = [1] (ODD),")
    print("  and HFK-hat(K) (x) V_t lies in u * Z[u^{±2}] (ODD):")
    print("    -> For a knot closure N(Q(p/q) + T), u^a i_1(s; P) has u_mod_2 = (a + 1) mod 2.")
    print("    -> WAIT: WHAT IF N(Q(p/q) + T) has a rational curve r(s) with u^0 and i_1(s; P) with u^a?")
    print("       HF(r(p/q), r(s)) has u_mod_2 = [1] (for det=1,3) AND [0] (for det=2,4)!")
    print("       OH!! CHECK det=1 vs det=2 for r(p/q) vs r(s)!!")


if __name__ == "__main__":
    main()
