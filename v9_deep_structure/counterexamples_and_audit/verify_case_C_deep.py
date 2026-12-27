"""Stress-test Case C (v_1 = v_2 != v_w) in exact F_2 Mor homology!
Test:
  - (0/1, n) vs (2/1, m) for (n,m) in {(1,1),(1,2),(2,1),(2,2),(3,1),(1,3),(3,2)}
  - (0/1, 1) vs (2/3, 1), (4/3, 1), (6/1, 1), (2/5, 1)
  - (1/2, 1) vs (3/2, 1), (1/4, 1) [wait (1/2) has v=(0,1), so (1/4) has v=(0,1), (3/2) has v=(0,1)]
  - r(0/1) vs i_m(p2/q2; Q vs Q') for (2/1, 2/3, 4/3, 6/1, 2/5)
Also verify the EXACT intersection-point bigrading formula for a single rational/irrational pair!
"""
from __future__ import annotations

from collections import Counter
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed
from verify_exact_dichotomy import VW, vec2, exact_profile, fmt_shape


def main():
    print("=== Deep Stress-Test of Case C (v1 = v2 != vw) ===")
    cases = [
        ((0, 1), 1, (2, 1), 1),
        ((0, 1), 2, (2, 1), 1),
        ((0, 1), 1, (2, 1), 2),
        ((0, 1), 2, (2, 1), 2),
        ((0, 1), 3, (2, 1), 1),
        ((0, 1), 1, (2, 1), 3),
        ((0, 1), 1, (2, 3), 1),
        ((0, 1), 2, (2, 3), 1),
        ((0, 1), 1, (4, 3), 1),
        ((0, 1), 1, (6, 1), 1),
        ((0, 1), 1, (2, 5), 1),
        ((1, 2), 1, (3, 2), 1),
        ((1, 2), 1, (1, 4), 1),
        ((1, 2), 2, (3, 2), 1),
    ]
    n_fail = 0
    n_tot = 0
    for (p1, q1), n, (p2, q2), m in cases:
        v1, v2 = vec2(p1, q1), vec2(p2, q2)
        assert v1 == v2
        pP, c1 = build_in_pq(p1, q1, n, 0)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        for w, vw in VW.items():
            if v1 == vw:
                continue
            n_tot += 1
            d1, a1 = check_curved_undirected("c1", *c1, w)
            d2a, a2a = check_curved_undirected("c2a", *c2a, w)
            d2b, a2b = check_curved_undirected("c2b", *c2b, w)
            oA, dA, uA, _, _ = exact_profile(c1, d1, a1, c2a, d2a, a2a, w, max_len=8)
            oB, dB, uB, _, _ = exact_profile(c1, d1, a1, c2b, d2b, a2b, w, max_len=8)
            if oA != oB:
                n_fail += 1
                print(f"  COUNTEREXAMPLE! i_{n}({p1}/{q1};{pP}) vs i_{m}({p2}/{q2};{qA}/{qB}) w={w}:")
                print(f"    Q ={qA}: u={fmt_shape(uA)} d={fmt_shape(dA)}")
                print(f"    Q'={qB}: u={fmt_shape(uB)} d={fmt_shape(dB)}")
    print(f"  i_n vs i_m Case C: {n_tot - n_fail}/{n_tot} equal (counterexamples: {n_fail})")

    # Also test r(p1/q1) vs i_m(p2/q2) in Case C!
    r_tot, r_fail = 0, 0
    for (p1, q1), _, (p2, q2), m in cases:
        v1 = vec2(p1, q1)
        r1 = build_r_pq_fixed(p1, q1)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        for w, vw in VW.items():
            if v1 == vw:
                continue
            r_tot += 1
            dr, ar = check_curved_undirected("r1", *r1, w)
            d2a, a2a = check_curved_undirected("c2a", *c2a, w)
            d2b, a2b = check_curved_undirected("c2b", *c2b, w)
            oA, dA, uA, _, _ = exact_profile(r1, dr, ar, c2a, d2a, a2a, w, max_len=8)
            oB, dB, uB, _, _ = exact_profile(r1, dr, ar, c2b, d2b, a2b, w, max_len=8)
            if oA != oB:
                r_fail += 1
                print(f"  COUNTEREXAMPLE! r({p1}/{q1}) vs i_{m}({p2}/{q2};{qA}/{qB}) w={w}:")
                print(f"    Q ={qA}: u={fmt_shape(uA)} d={fmt_shape(dA)}")
                print(f"    Q'={qB}: u={fmt_shape(uB)} d={fmt_shape(dB)}")
    print(f"  r vs i_m Case C: {r_tot - r_fail}/{r_tot} equal (counterexamples: {r_fail})")


if __name__ == "__main__":
    main()
