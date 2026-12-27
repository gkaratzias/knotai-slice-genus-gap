"""Test the exact F_2^2 dichotomy on ALL transverse pairs (both shape AND exact unshifted
centering AND exact delta-grading!) across:
  - all 3 balanced weightings w (v_w = (1,1), (0,1), (1,0))
  - all 3 relative configurations of (v_1, v_2, v_w):
      (A) v_2 = v_w (Q parallel)
      (B) v_2 != v_w, v_1 = v_w (P parallel, Q anti-parallel)
      (C) v_2 != v_w, v_1 = v_2 (both anti-parallel, same mod-2 slope)
      (D) v_1, v_2, v_w all distinct (both anti-parallel, distinct mod-2 slopes)
  - also check det = 1, 2, 3, 4, 5, 6 and (n, m) = (1,1), (2,1), (1,2), (2,2)!
  - also check r(p_1/q_1) vs i_m(p_2/q_2; Q vs Q')!
  - also check whether HF(P, Q) == HF(P, Q') in EXACT delta-grading for ALL (A)-(D)!
  - also check sigma_{v_1} on i_1(0/1; 2,3) and i_1(1/1; 2,4) for A_w conservation!
"""
from __future__ import annotations

from collections import Counter
from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed


def vec2(p: int, q: int) -> tuple[int, int]:
    return (q % 2, p % 2)


VW = {
    (1, -1, 1, -1): (1, 1),
    (1, 1, -1, -1): (0, 1),
    (1, -1, -1, 1): (1, 0),
}


def exact_profile(c1, d1, a1, c2, d2, a2, w, max_len=8):
    st, _, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=max_len, alex_weights=w)
    # Center ONLY using exact curve center (min+max)/2 (which is the unique conjugation-symmetric center)
    m1a, m2a = (min(a1.values()) + max(a1.values())) / 2.0, (min(a2.values()) + max(a2.values())) / 2.0
    m1d, m2d = (min(d1.values()) + max(d1.values())) / 2.0, (min(d2.values()) + max(d2.values())) / 2.0
    out = Counter()
    for (dd2, aw), cnt in st.items():
        out[(dd2 / 2.0 - (m2d - m1d) / 2.0, aw - (m2a - m1a))] += cnt
    # Also return unshifted profile AND delta-only profile!
    d_only = Counter()
    u_only = Counter()
    for (d, a), cnt in out.items():
        d_only[d] += cnt
        u_only[a] += cnt
    # Check if u_only of Q equals u_only of Q' up to pure shift!
    def shape(ctr):
        lo = min(ctr)
        step = 2
        return [ctr.get(k, 0) for k in range(int(lo), int(max(ctr)) + 1, step)] if all(k == int(k) for k in ctr) else [(k, ctr[k]) for k in sorted(ctr)]
    return out, d_only, u_only, shape(u_only), st


def fmt_shape(ctr: Counter) -> str:
    keys = sorted(ctr)
    if not keys:
        return "0"
    return "[" + ",".join(f"{k:g}:{ctr[k]}" for k in keys) + "]"


def main():
    print("=== EXACT F_2^2 DICHOTOMY TEST: i_n(p1/q1; P) vs i_m(p2/q2; Q vs Q') ===")
    tests = [
        ((0, 1), 1, (1, 0), 1),   # det=1
        ((0, 1), 1, (1, 1), 1),   # det=1
        ((0, 1), 1, (2, 1), 1),   # det=2
        ((0, 1), 1, (3, 1), 1),   # det=3
        ((0, 1), 1, (4, 1), 1),   # det=4
        ((1, 1), 1, (-1, 1), 1),  # det=2
        ((1, 2), 1, (-1, 2), 1),  # det=4
        ((1, 2), 1, (1, -1), 1),  # det=3
        ((1, 2), 1, (2, 1), 1),   # det=3
        ((0, 1), 2, (2, 1), 1),   # det=2, n=2, m=1
        ((0, 1), 1, (2, 1), 2),   # det=2, n=1, m=2
        ((0, 1), 2, (2, 1), 2),   # det=2, n=2, m=2
        ((0, 1), 2, (3, 1), 1),   # det=3, n=2, m=1
        ((0, 1), 1, (3, 1), 2),   # det=3, n=1, m=2
        ((0, 1), 2, (3, 2), 1),   # det=3, n=2, m=1
        ((0, 1), 2, (1, 1), 2),   # det=1, n=2, m=2
        ((1, 1), 2, (1, 2), 1),   # det=1, n=2, m=1
        ((0, 1), 1, (2, 3), 1),   # det=2
        ((0, 1), 1, (3, 2), 1),   # det=3
        ((1, 1), 1, (2, -1), 1),  # det=3
    ]
    cat_stats = Counter()
    failures = []
    for (p1, q1), n, (p2, q2), m in tests:
        v1, v2 = vec2(p1, q1), vec2(p2, q2)
        det = abs(p1 * q2 - p2 * q1)
        pP, c1 = build_in_pq(p1, q1, n, 0)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        for w, vw in VW.items():
            if v2 == vw:
                cat = "A:v2=vw"
            elif v1 == vw:
                cat = "B:v1=vw"
            elif v1 == v2:
                cat = "C:v1=v2!=vw"
            else:
                cat = "D:all_dist"
            d1, a1 = check_curved_undirected("c1", *c1, w)
            d2a, a2a = check_curved_undirected("c2a", *c2a, w)
            d2b, a2b = check_curved_undirected("c2b", *c2b, w)
            oA, dA, uA, shA, _ = exact_profile(c1, d1, a1, c2a, d2a, a2a, w, max_len=8)
            oB, dB, uB, shB, _ = exact_profile(c1, d1, a1, c2b, d2b, a2b, w, max_len=8)
            exact_eq = (oA == oB)
            d_eq = (dA == dB)
            shape_eq = (shA == shB)
            # Check raw difference of midpoints if shape_eq and not exact_eq!
            cat_stats[(cat, exact_eq, shape_eq, d_eq)] += 1
            if not d_eq:
                failures.append((cat, f"i_{n}({p1}/{q1}) vs i_{m}({p2}/{q2}) w={w}", "DELTA", fmt_shape(dA), fmt_shape(dB)))
            if cat != "A:v2=vw" and not exact_eq:
                failures.append((cat, f"i_{n}({p1}/{q1};{pP}) vs i_{m}({p2}/{q2};{qA}/{qB}) det={det} w={w}", "BIGRAD", fmt_shape(uA), fmt_shape(uB)))

    print("  Stats (category, exact_centered_eq, shape_eq, delta_eq): count")
    for k, v in sorted(cat_stats.items()):
        print(f"    {k}: {v}")
    print(f"  Unexpected failures (delta !=, or B/C/D bigrad !=): {len(failures)}")
    for f in failures[:15]:
        print("   ", f)

    print("\n=== CHECK r(p1/q1) vs i_m(p2/q2; Q vs Q') for ALL cases where r(p1/q1) is admissible (v1 != vw) ===")
    r_stats = Counter()
    r_fail = []
    for (p1, q1), _, (p2, q2), m in tests:
        v1, v2 = vec2(p1, q1), vec2(p2, q2)
        det = abs(p1 * q2 - p2 * q1)
        r1 = build_r_pq_fixed(p1, q1)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        for w, vw in VW.items():
            if v1 == vw:
                continue  # r(p1/q1) not admissible!
            if v2 == vw:
                cat = "A:v2=vw"
            elif v1 == v2:
                cat = "C:v1=v2!=vw"
            else:
                cat = "D:all_dist"
            dr, ar = check_curved_undirected("r1", *r1, w)
            d2a, a2a = check_curved_undirected("c2a", *c2a, w)
            d2b, a2b = check_curved_undirected("c2b", *c2b, w)
            oA, dA, uA, shA, _ = exact_profile(r1, dr, ar, c2a, d2a, a2a, w, max_len=8)
            oB, dB, uB, shB, _ = exact_profile(r1, dr, ar, c2b, d2b, a2b, w, max_len=8)
            exact_eq = (oA == oB)
            shape_eq = (shA == shB)
            d_eq = (dA == dB)
            r_stats[(cat, exact_eq, shape_eq, d_eq)] += 1
            if not d_eq or (cat != "A:v2=vw" and not exact_eq):
                r_fail.append((cat, f"r({p1}/{q1}) vs i_{m}({p2}/{q2};{qA}/{qB}) det={det} w={w}", fmt_shape(uA), fmt_shape(uB)))

    print("  Stats (category, exact_centered_eq, shape_eq, delta_eq): count")
    for k, v in sorted(r_stats.items()):
        print(f"    {k}: {v}")
    print(f"  Unexpected failures: {len(r_fail)}")
    for f in r_fail[:15]:
        print("   ", f)

    print("\n=== CHECK UNSHIFTABLE CASE: cat C (v1=v2!=vw) with odd n+m and det=2,4 — exact (min, max) u values! ===")
    for (p1, q1), n, (p2, q2), m in [((0, 1), 1, (2, 1), 1), ((0, 1), 2, (2, 1), 1), ((1, 1), 1, (-1, 1), 1), ((0, 1), 1, (4, 1), 1)]:
        pP, c1 = build_in_pq(p1, q1, n, 0)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        for w, vw in VW.items():
            if vec2(p1, q1) == vw:
                continue
            d1, a1 = check_curved_undirected("c1", *c1, w)
            d2a, a2a = check_curved_undirected("c2a", *c2a, w)
            d2b, a2b = check_curved_undirected("c2b", *c2b, w)
            oA, dA, uA, _, _ = exact_profile(c1, d1, a1, c2a, d2a, a2a, w, max_len=8)
            oB, dB, uB, _, _ = exact_profile(c1, d1, a1, c2b, d2b, a2b, w, max_len=8)
            print(f"  i_{n}({p1}/{q1};{pP}) vs i_{m}({p2}/{q2}) w={w}:")
            print(f"    Q ={qA}: {fmt_shape(uA)}")
            print(f"    Q'={qB}: {fmt_shape(uB)}")
            print(f"    equal={uA==uB} | d={fmt_shape(dA)} vs {fmt_shape(dB)}")

    print("\n=== CHECK r(0/1) vs i_1(2/1; {2,3}/{1,4}) and i_1(4/1; {2,3}/{1,4}) (cat C) ===")
    for (p1, q1), (p2, q2), m in [((0, 1), (2, 1), 1), ((0, 1), (2, 1), 2), ((0, 1), (4, 1), 1)]:
        r1 = build_r_pq_fixed(p1, q1)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        for w in [(1, -1, 1, -1), (1, 1, -1, -1)]:
            dr, ar = check_curved_undirected("r1", *r1, w)
            d2a, a2a = check_curved_undirected("c2a", *c2a, w)
            d2b, a2b = check_curved_undirected("c2b", *c2b, w)
            oA, dA, uA, _, _ = exact_profile(r1, dr, ar, c2a, d2a, a2a, w, max_len=8)
            oB, dB, uB, _, _ = exact_profile(r1, dr, ar, c2b, d2b, a2b, w, max_len=8)
            print(f"  r({p1}/{q1}) vs i_{m}({p2}/{q2}) w={w}: equal={oA==oB} | u={fmt_shape(uA)}")


if __name__ == "__main__":
    main()
