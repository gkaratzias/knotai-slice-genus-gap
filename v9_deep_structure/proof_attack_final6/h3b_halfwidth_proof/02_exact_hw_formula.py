"""Print the exact half-width table for r(p/q) vs r(s) and r(p/q) vs i_n(s; P) (+) i_n(s; Q)
to discover the EXACT closed-form formula in terms of (p, q, p_s, q_s, n) under w_H = (1,-1,-1,1).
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


def exact_u_dict(mod1, mod2, w, max_len=14):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    m1 = Fraction(min(a1.values()) + max(a1.values()), 2)
    m2 = Fraction(min(a2.values()) + max(a2.values()), 2)
    st, _, _ = compute_mor_exact_stable(
        *mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w
    )
    out: Counter[Fraction] = Counter()
    shift = m1 - m2
    for (_dd2, awv), mult in st.items():
        out[Fraction(awv) + shift] += int(mult)
    return dict(out)


def hw_of_r(p, q, w):
    mod = build_r_pq_fixed(p, q)
    _, a = check_curved_undirected(f"r({p}/{q})", *mod, w)
    return Fraction(max(a.values()) - min(a.values()), 2)


def main():
    w_H = (1, -1, -1, 1)
    vw = VW[w_H]

    print("=== STEP 1: Half-width of INDIVIDUAL r(p/q) under w_H = (1,-1,-1,1) ===")
    slopes = [
        (1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (-3, 2),
        (1, 3), (-1, 3), (3, 1), (-3, 1), (1, 4), (-1, 4), (3, 4), (-3, 4),
        (1, 5), (-1, 5), (3, 5), (-3, 5), (5, 1), (5, 2), (5, 3), (5, 4),
    ]
    hw_map = {}
    for p, q in slopes:
        if vec2(p, q) == vw:
            continue
        h = hw_of_r(p, q, w_H)
        hw_map[(p, q)] = h
        print(f"  r({p:2d}/{q}): hw_r = {str(h):>4s}   (|p|={abs(p)}, |q|={abs(q)}, max={max(abs(p),abs(q))}, |p|+|q|={abs(p)+abs(q)})")

    print("\n=== STEP 2: Check EXACT formula for hw(HF(r(p/q), r(s))) vs hw_r(p/q) and hw_r(s) ===")
    # Also check: in Mor(r1, r2), A(f) = A2 - A1 + A(alg), and |A(alg)| <= something!
    s_list = [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (3, 1), (1, 3)]
    pq_list = [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (3, 1), (1, 3), (1, 4), (3, 4), (5, 2)]
    mismatches = 0
    total = 0
    for s in s_list:
        rs = build_r_pq_fixed(*s)
        hs = hw_map[s]
        for pq in pq_list:
            if pq == s:
                continue
            rpq = build_r_pq_fixed(*pq)
            hpq = hw_map[pq]
            ud = exact_u_dict(rpq, rs, w_H, max_len=12)
            hw = max(ud.keys())
            total += 1
            # Test formula: hw == hpq + hs?
            if hw != hpq + hs:
                mismatches += 1
                print(
                    f"  MISMATCH: pq={pq[0]:2d}/{pq[1]} (hw={hpq}), s={s[0]:2d}/{s[1]} (hw={hs}): "
                    f"actual_hw={hw}, hpq+hs={hpq+hs}, diff={hw-(hpq+hs)}, det={abs(pq[0]*s[1]-pq[1]*s[0])}"
                )
    print(f"  Summary for hw == hw_r(p/q) + hw_r(s): {total - mismatches}/{total} matches!")

    print("\n=== STEP 3: Check hw(r(p/q), i_n(s; P) (+) i_n(s; Q)) for s = 0/1, 2/1, -2/1, 2/3 ===")
    # For v_s == v_w, remember sub1 proved HF(r(p/q), b_n) = V_t^2 * D_{p/q}(u) * chi_n(u)
    # Wait: hw(D_{p/q}) = ??
    for s in [(0, 1), (2, 1), (-2, 1), (2, 3)]:
        for n in (1, 2, 3):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (3, 4)]:
                rpq = build_r_pq_fixed(*pq)
                hpq = hw_map[pq]
                uP = exact_u_dict(rpq, cP, w_H, max_len=14)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=14)
                hw = max(max(uP.keys()), max(uQ.keys()))
                exp = hpq + 2 * n
                if hw != exp:
                    print(f"  DIFF v_s==v_w: s={s}, n={n}, pq={pq}: hw={hw}, hpq+2n={exp}, hw_r={hpq}")
        print(f"  s={s[0]}/{s[1]} (v_s==v_w): done n=1,2,3 check against hw_r(p/q) + 2n")

    print("\n=== STEP 4: Check hw(r(p/q), i_n(s; P) (+) i_n(s; Q)) for v_s != v_w ===")
    for s in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2)]:
        hs = hw_map[s]
        for n in (1, 2, 3):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (3, 4)]:
                if pq == s:
                    continue
                rpq = build_r_pq_fixed(*pq)
                hpq = hw_map[pq]
                uP = exact_u_dict(rpq, cP, w_H, max_len=14)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=14)
                hw = max(max(uP.keys()), max(uQ.keys()))
                exp = hpq + hs + 1
                if hw != exp:
                    print(f"  DIFF v_s!=v_w: s={s}, n={n}, pq={pq}: hw={hw}, hpq+hs+1={exp}, hw_r={hpq}, hw_s={hs}")
        print(f"  s={s[0]}/{s[1]} (v_s!=v_w): done n=1,2,3 check against hw_r(p/q) + hw_r(s) + 1")


if __name__ == "__main__":
    main()
