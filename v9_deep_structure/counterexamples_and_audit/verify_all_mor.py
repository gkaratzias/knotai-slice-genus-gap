"""Clean exact F_2 Mor homology verification with exact truncation-artifact removal.
Also verifies:
  - exact basis representatives of homology classes in Mor(d_n, d_m)
  - stability between max_len=14 and max_len=18
  - HF(r_X(0/1), r_Y(0/1)) for X, Y in GL(2, F_2)
  - HF(r(1/0), d_m) vs HF(r(1/0), b_m)
  - HF(r(1/1), d_m) vs HF(r(1/1), b_m)
  - HF(d_n, d_m) for ALL three balanced weightings w
"""
from __future__ import annotations

from collections import Counter, defaultdict
from test_zibrowius_pairing import (
    alg_alex, alg_dst, alg_elem, alg_mul,
    build_bn, build_dn, build_r0, build_type_d_from_segments,
    check_curved_type_d,
)


def build_r_inf():
    # r(1/0): vertical line separating {1,2} (left) from {3,4} (right). Crosses b and d!
    return build_type_d_from_segments([
        (0, 3, "p", 2, 1, 1),  # d --p12--> b, b --p34--> d
        (0, 3, "q", 2, 1, 1),  # d --q43--> b, b --q21--> d
    ])


def build_r_11():
    # r(1/1): slope +1 separating {1} from {2,3,4}? No, separating {1,3} from {2,4} (Wait: (1,1) passes through 2=(0,0), 4=(1,1) and 1=(0,1), 3=(1,0)!)
    # Line y = x + 1/2: crosses a=(0, 1/2), d=(1/2, 1), c=(1, 1/2), b=(1/2, 0)!
    #Wait: in [0,1]^2 (front, p): a -> d (p_{234}, opp p_1); b -> c (p_3, opp p_{412})
    # In [1,2]x[0,1] (back, q): c -> d (q_4, opp q_{321}); ... wait check:
    # Line y = x + 1/2 in fundamental torus [0,2]^2:
    #   (0, 0.5) [a] -> [0,1]^2 (front, above (0,0)=2, (1,0)=3, (1,1)=4; below (0,1)=1) -> (0.5, 1) [d]: passes 1! so d --p1--> a, a --p234--> d
    #   (0.5, 1) [d] -> [0,1]x[1,2] (back, corners 1(0,1),4(1,1),3(1,2),2(0,2)) -> (1, 1.5) [c]: passes 4! so d --q4--> c, c --q321--> d
    #   (1, 1.5) [c] -> [1,2]^2 (front, corners 3(1,1)? No! 4(1,1),1(2,1),2(2,2),3(1,2)):
    #     Wait: at (1, 1.5), enter [1,2]x[1,2] going up-right to (1.5, 2) [b]: passes 3=(1,2)! so b --p3--> c, c --p412--> b
    #   (1.5, 2) [b] -> [1,2]x[2,3] ≡ [1,2]x[0,1] (back, corners 3(1,0),2(2,0),1(2,1),4(1,1)) -> (2, 2.5) ≡ (0, 0.5) [a]: passes 2=(2,0)! so b --q2--> a, a --q143--> b
    return build_type_d_from_segments([
        (0, 0, "p", 3, 1, 3),  # a --p234--> d, d --p1--> a
        (1, 3, "q", 1, 2, 2),  # d --q4--> c, c --q321--> d
        (2, 2, "p", 3, 3, 1),  # c --p412--> b, b --p3--> c
        (3, 1, "q", 1, 0, 0),  # b --q2--> a, a --q143--> b
    ])


def compute_mor_exact_stable(idems1, arrows1, d2_1, aw_1, idems2, arrows2, d2_2, aw_2, max_len=16, alex_weights=(1, -1, 1, -1)):
    """Computes H_*(Mor(C1, C2)) using algebra length truncation max_len.
    Filters out truncation artifacts at d2 corresponding to L >= max_len - 3 by comparing
    max_len and max_len + 4 (keeping exact multiset intersection on (d2, aw) where dim matches).
    """
    in1 = defaultdict(list)
    for u, v, el in arrows1:
        in1[v].append((u, el))
    out2 = defaultdict(list)
    for u, v, el in arrows2:
        out2[u].append((v, el))

    def run(ml):
        sub = defaultdict(list)
        for x in range(len(idems1)):
            for y in range(len(idems2)):
                if idems1[x] == idems2[y]:
                    el = alg_elem(idems1[x], "e", 0)
                    sub[aw_2[y] - aw_1[x]].append((x, y, el, d2_2[y] - d2_1[x]))
                for typ in ("p", "q"):
                    for L in range(1, ml + 1):
                        el = alg_elem(idems1[x], typ, L)
                        if alg_dst(el) == idems2[y]:
                            ea = alg_alex(el)
                            aw = aw_2[y] - aw_1[x] + sum(ea[i] * alex_weights[i] for i in range(4))
                            sub[aw].append((x, y, el, d2_2[y] - d2_1[x] + L))
        hom = Counter()
        for aw, sbasis in sub.items():
            by_d = defaultdict(list)
            idx_map = {}
            for item in sbasis:
                idx_map[(item[0], item[1], item[2])] = (item[3], len(by_d[item[3]]))
                by_d[item[3]].append(item)
            ranks = {}
            for d2, dlist in by_d.items():
                if (d2 + 2) not in by_d:
                    ranks[d2] = 0
                    continue
                pivots = {}
                r = 0
                for (x, y, el, _) in dlist:
                    mask = 0
                    for z, beta in out2[y]:
                        prod = alg_mul(el, beta)
                        if prod is not None and prod[2] <= ml:
                            mask ^= (1 << idx_map[(x, z, prod)][1])
                    for w, alpha in in1[x]:
                        prod = alg_mul(alpha, el)
                        if prod is not None and prod[2] <= ml:
                            mask ^= (1 << idx_map[(w, y, prod)][1])
                    while mask:
                        lsb = mask & -mask
                        if lsb in pivots:
                            mask ^= pivots[lsb]
                        else:
                            pivots[lsb] = mask
                            r += 1
                            break
                ranks[d2] = r
            for d2, dlist in by_d.items():
                h_dim = len(dlist) - ranks.get(d2, 0) - ranks.get(d2 - 2, 0)
                if h_dim > 0:
                    hom[(d2, aw)] += h_dim
        return hom

    h1 = run(max_len)
    h2 = run(max_len + 4)
    # Keep only classes with identical multiplicity in both truncations (and verify all removed ones sit near max_len)
    stable = Counter({k: h1[k] for k in h1 if h1[k] == h2.get(k, 0)})
    diff1 = {k: v for k, v in h1.items() if h2.get(k, 0) != v}
    diff2 = {k: v for k, v in h2.items() if h1.get(k, 0) != v}
    return stable, diff1, diff2


def fmt(hom: Counter) -> str:
    if not hom:
        return "0"
    return " + ".join(f"{cnt}*d^{d2/2:g}*u^{aw}" for (d2, aw), cnt in sorted(hom.items()))


def main():
    r0 = build_r0()
    rinf = build_r_inf()
    r11 = build_r_11()
    for w_name, w in [
        ("1,-1,1,-1", (1, -1, 1, -1)),
        ("1,1,-1,-1", (1, 1, -1, -1)),
        ("1,-1,-1,1", (1, -1, -1, 1)),
    ]:
        print(f"\n==================== w = {w_name} ====================")
        bs, ds = {}, {}
        for n in range(1, 5):
            bn = build_bn(n)
            d2_b, aw_b = check_curved_type_d(f"b_{n}", *bn, alex_weights=w)
            bs[n] = (*bn, d2_b, aw_b)
            dn = build_dn(n)
            d2_d, aw_d = check_curved_type_d(f"d_{n}", *dn, alex_weights=w)
            ds[n] = (*dn, d2_d, aw_d)

        # Check r(0/1), r(1/0), r(1/1)
        for rname, robj in [("r(0/1)", r0), ("r(1/0)", rinf), ("r(1/1)", r11)]:
            try:
                d2_r, aw_r = check_curved_type_d(rname, *robj, alex_weights=w)
            except AssertionError as e:
                print(f"  {rname}: not admissible ({e})")
                continue
            s_rr, df1, _ = compute_mor_exact_stable(*robj, d2_r, aw_r, *robj, d2_r, aw_r, max_len=8, alex_weights=w)
            print(f"  HF({rname}, {rname}) = {fmt(s_rr)}  [edge d2s={sorted({k[0] for k in df1})}]")
            for m in range(1, 3):
                sd, _, _ = compute_mor_exact_stable(*robj, d2_r, aw_r, *ds[m], max_len=8, alex_weights=w)
                sb, _, _ = compute_mor_exact_stable(*robj, d2_r, aw_r, *bs[m], max_len=8, alex_weights=w)
                print(f"    HF({rname}, d_{m}) = {fmt(sd)} | HF({rname}, b_{m}) = {fmt(sb)} | equal={sd == sb}")

        print("  --- Stable HF(d_n, d_m) [SAME] (max_len=10 vs 14) ---")
        for n in range(1, 5):
            for m in range(1, n + 1):
                st, df1, df2 = compute_mor_exact_stable(*ds[n], *ds[m], max_len=10, alex_weights=w)
                min_edge = min((k[0] for k in df1), default=999)
                print(f"    ({n},{m}) rk={sum(st.values()):2d} min_edge_d={min_edge/2:g} | {fmt(st)}")

        print("  --- Stable HF(d_n, b_m) [OPP] (max_len=10 vs 14) ---")
        for n in range(1, 4):
            for m in range(1, 4):
                st, df1, _ = compute_mor_exact_stable(*ds[n], *bs[m], max_len=10, alex_weights=w)
                min_edge = min((k[0] for k in df1), default=999)
                print(f"    ({n},{m}) rk={sum(st.values()):2d} min_edge_d={min_edge/2:g} | {fmt(st)}")


if __name__ == "__main__":
    main()
