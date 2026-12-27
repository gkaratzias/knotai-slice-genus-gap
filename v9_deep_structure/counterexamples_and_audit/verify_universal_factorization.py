"""1. Test universal factorization:
      HF(i_n(p1/q1; P), i_m(p2/q2; Q)) == n * m * (u + u^-1)^2 * HF(r(p1/q1), r(p2/q2))
   for ALL v1 != vw, v2 != vw (Cases C and D) in full (delta, u) bigrading!
2. Test universal factorization:
      HF(r(p1/q1), i_m(p2/q2; Q)) == m * (u + u^-1) * HF(r(p1/q1), r(p2/q2))
   for ALL v1 != vw, v2 != vw!
3. Check the exact formula for HF(r(0/1), r(p/q)) for p=1..6, q=1..5!
4. Check Case A (v2 = vw) exact formula for r(0/1) vs i_1(p/q; Q vs Q') for (1/0, 1/1, 3/1, 2/1)!
"""
from __future__ import annotations

from collections import Counter
import math
from test_general_slopes_and_B import build_in_pq
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed
from verify_exact_dichotomy import VW, vec2, exact_profile, fmt_shape


def mul_vt(ctr: Counter, power: int, scale: int = 1) -> Counter:
    cur = Counter({k: v * scale for k, v in ctr.items()})
    for _ in range(power):
        nxt = Counter()
        for (d, a), c in cur.items():
            nxt[(d, a - 1)] += c
            nxt[(d, a + 1)] += c
        cur = nxt
    return cur


def shift_d_only(c1: Counter, c2: Counter) -> bool:
    """True iff c1 equals c2 up to a single global shift in delta (same exact u-distribution!)."""
    if not c1 and not c2:
        return True
    if len(c1) != len(c2):
        return False
    d1 = min(d for d, _ in c1)
    d2 = min(d for d, _ in c2)
    return Counter({(d - d1, a): v for (d, a), v in c1.items()}) == Counter({(d - d2, a): v for (d, a), v in c2.items()})


def main():
    print("=== 1. Universal Factorization Test (Cases C & D: v1 != vw, v2 != vw) ===")
    pairs = [
        ((0, 1), 1, (1, 0), 1),
        ((0, 1), 2, (1, 0), 2),
        ((0, 1), 1, (1, 1), 1),
        ((0, 1), 2, (1, 1), 1),
        ((0, 1), 1, (2, 1), 1),
        ((0, 1), 2, (2, 1), 2),
        ((0, 1), 1, (3, 1), 1),
        ((0, 1), 1, (4, 1), 1),
        ((0, 1), 1, (5, 1), 1),
        ((0, 1), 1, (2, 3), 1),
        ((0, 1), 2, (2, 3), 2),
        ((0, 1), 1, (3, 2), 1),
        ((0, 1), 1, (4, 3), 1),
        ((0, 1), 1, (2, 5), 1),
        ((1, 0), 1, (1, 2), 1),
        ((1, 0), 1, (2, 3), 1),
        ((1, 1), 1, (-1, 1), 1),
        ((1, 1), 2, (-1, 1), 1),
        ((1, 1), 1, (1, 2), 1),
        ((1, 1), 1, (2, 3), 1),
        ((1, 2), 1, (3, 2), 1),
        ((1, 2), 1, (2, 1), 1),
        ((1, 2), 1, (-1, 2), 1),
    ]
    n_ok_ii, n_tot_ii = 0, 0
    n_ok_ri, n_tot_ri = 0, 0
    for (p1, q1), n, (p2, q2), m in pairs:
        v1, v2 = vec2(p1, q1), vec2(p2, q2)
        r1 = build_r_pq_fixed(p1, q1)
        r2 = build_r_pq_fixed(p2, q2)
        pP, c1 = build_in_pq(p1, q1, n, 0)
        qA, c2a = build_in_pq(p2, q2, m, 0)
        qB, c2b = build_in_pq(p2, q2, m, 1)
        for w, vw in VW.items():
            if v1 == vw or v2 == vw:
                continue
            dr1, ar1 = check_curved_undirected("r1", *r1, w)
            dr2, ar2 = check_curved_undirected("r2", *r2, w)
            o_rr, _, _, _, _ = exact_profile(r1, dr1, ar1, r2, dr2, ar2, w, max_len=8)
            exp_ii = mul_vt(o_rr, 2, scale=n * m)
            exp_ri = mul_vt(o_rr, 1, scale=m)

            d1, a1 = check_curved_undirected("c1", *c1, w)
            d2a, a2a = check_curved_undirected("c2a", *c2a, w)
            d2b, a2b = check_curved_undirected("c2b", *c2b, w)
            o_iiA, _, _, _, _ = exact_profile(c1, d1, a1, c2a, d2a, a2a, w, max_len=8)
            o_iiB, _, _, _, _ = exact_profile(c1, d1, a1, c2b, d2b, a2b, w, max_len=8)
            n_tot_ii += 2
            if shift_d_only(o_iiA, exp_ii):
                n_ok_ii += 1
            else:
                print(f"  FAIL iiA: i_{n}({p1}/{q1};{pP}) vs i_{m}({p2}/{q2};{qA}) w={w}: got {o_iiA} vs exp {exp_ii}")
            if shift_d_only(o_iiB, exp_ii):
                n_ok_ii += 1
            else:
                print(f"  FAIL iiB: i_{n}({p1}/{q1};{pP}) vs i_{m}({p2}/{q2};{qB}) w={w}: got {o_iiB} vs exp {exp_ii}")

            o_riA, _, _, _, _ = exact_profile(r1, dr1, ar1, c2a, d2a, a2a, w, max_len=8)
            o_riB, _, _, _, _ = exact_profile(r1, dr1, ar1, c2b, d2b, a2b, w, max_len=8)
            n_tot_ri += 2
            if shift_d_only(o_riA, exp_ri):
                n_ok_ri += 1
            else:
                print(f"  FAIL riA: r({p1}/{q1}) vs i_{m}({p2}/{q2};{qA}) w={w}: got {o_riA} vs exp {exp_ri}")
            if shift_d_only(o_riB, exp_ri):
                n_ok_ri += 1
            else:
                print(f"  FAIL riB: r({p1}/{q1}) vs i_{m}({p2}/{q2};{qB}) w={w}: got {o_riB} vs exp {exp_ri}")

    print(f"  HF(i_n, i_m) == n*m*V_t^2 * HF(r, r) [Cases C&D]: {n_ok_ii}/{n_tot_ii}")
    print(f"  HF(r,   i_m) ==   m*V_t   * HF(r, r) [Cases C&D]: {n_ok_ri}/{n_tot_ri}")

    print("\n=== 2. Exact HF(r(0/1), r(p/q)) table (to derive closed-form lattice formula!) ===")
    r0 = build_r_pq_fixed(0, 1)
    for p in range(1, 7):
        for q in range(1, 6):
            if math.gcd(p, q) != 1:
                continue
            rp = build_r_pq_fixed(p, q)
            row = []
            for w in [(1, -1, 1, -1), (1, 1, -1, -1)]:
                if vec2(p, q) == VW[w]:
                    row.append(f"w={w}:N/A")
                    continue
                dr0, ar0 = check_curved_undirected("r0", *r0, w)
                drp, arp = check_curved_undirected("rp", *rp, w)
                o, _, u, _, _ = exact_profile(r0, dr0, ar0, rp, drp, arp, w, max_len=8)
                # Divide by V_t = u + u^-1
                row.append(f"w={w}:{fmt_shape(u)}")
            print(f"  {p}/{q}: " + " | ".join(row))

    print("\n=== 3. Case A (v2 = vw) for r(0/1) vs i_1(p/q; Q vs Q') (unshifted difference!) ===")
    for (p, q) in [(1, 1), (3, 1), (1, 3), (3, 2)]:
        r0 = build_r_pq_fixed(0, 1)
        qA, c2a = build_in_pq(p, q, 1, 0)
        qB, c2b = build_in_pq(p, q, 1, 1)
        w = (1, -1, 1, -1)  # vw = (1, 1)
        if vec2(p, q) != (1, 1):
            continue
        dr0, ar0 = check_curved_undirected("r0", *r0, w)
        d2a, a2a = check_curved_undirected("c2a", *c2a, w)
        d2b, a2b = check_curved_undirected("c2b", *c2b, w)
        oA, _, uA, _, _ = exact_profile(r0, dr0, ar0, c2a, d2a, a2a, w, max_len=8)
        oB, _, uB, _, _ = exact_profile(r0, dr0, ar0, c2b, d2b, a2b, w, max_len=8)
        print(f"  r(0/1) vs i_1({p}/{q}; {qA} vs {qB}) w={w}:")
        print(f"    Q ={qA}: {fmt_shape(uA)}")
        print(f"    Q'={qB}: {fmt_shape(uB)}")


if __name__ == "__main__":
    main()
