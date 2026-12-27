"""Exact F_2 chain-complex verification of Zibrowius's peculiar module pairing
H_*(Mor(C, C')) over the peculiar algebra A^partial for:
  - r(0/1)
  - b_n = i_n(0/1; 2, 3)
  - d_n = i_n(0/1; 4, 1)
  - r_X(0/1) with local system X in GL(k, F_2)
"""
from __future__ import annotations

from collections import Counter, defaultdict


def alg_elem(src: int, typ: str, length: int) -> tuple[int, str, int]:
    if length == 0:
        return (src, "e", 0)
    return (src, typ, length)


def alg_dst(el: tuple[int, str, int]) -> int:
    s, t, L = el
    if t == "e":
        return s
    if t == "p":
        return (s + L) % 4
    return (s - L) % 4


def alg_mul(a: tuple[int, str, int], b: tuple[int, str, int]) -> tuple[int, str, int] | None:
    if alg_dst(a) != b[0]:
        return None
    if a[2] == 0:
        return b
    if b[2] == 0:
        return a
    if a[1] != b[1]:
        return None  # p_k q_k = 0 = q_k p_k
    return (a[0], a[1], a[2] + b[2])


def alg_alex(el: tuple[int, str, int]) -> tuple[int, int, int, int]:
    s, t, L = el
    cnt = [0, 0, 0, 0]
    if L == 0:
        return (0, 0, 0, 0)
    cur = s
    for _ in range(L):
        if t == "p":
            nxt = (cur + 1) % 4
            cnt[nxt] += 1
            cur = nxt
        else:
            cnt[cur] += 1
            cur = (cur - 1) % 4
    return (cnt[0], cnt[1], cnt[2], cnt[3])


def build_type_d_from_segments(segments):
    arrows = []
    idems: dict[int, int] = {}
    for (u, u_id, typ, L, v, v_id) in segments:
        el1 = alg_elem(u_id, typ, L)
        assert alg_dst(el1) == v_id
        el2 = alg_elem(v_id, typ, 4 - L)
        assert alg_dst(el2) == u_id
        arrows.append((u, v, el1))
        arrows.append((v, u, el2))
        idems[u] = u_id
        idems[v] = v_id
    n = max(idems) + 1
    return [idems[i] for i in range(n)], arrows


def build_r0():
    return build_type_d_from_segments([
        (0, 2, "p", 2, 1, 0),  # c --p41--> a, a --p23--> c
        (0, 2, "q", 2, 1, 0),  # c --q32--> a, a --q14--> c
    ])


def build_bn(n: int):
    segs = [(0, 1, "p", 1, 1, 2)]  # b0 --p3--> c1
    for k in range(1, n):
        segs.append((2 * k - 1, 2, "q", 2, 2 * k, 0))      # c_k --q32--> a_k
        segs.append((2 * k, 0, "p", 2, 2 * k + 1, 2))      # a_k --p23--> c_{k+1}
    segs.append((2 * n - 1, 2, "q", 2, 2 * n, 0))          # c_n --q32--> a_n
    segs.append((2 * n, 0, "p", 1, 2 * n + 1, 1))          # a_n --p2--> b1
    segs.append((2 * n + 1, 1, "q", 3, 2 * n + 2, 2))      # b1 --q214--> c_{n+1}
    for k in range(n):
        c_idx = 2 * n + 2 + 2 * k
        a_idx = c_idx + 1
        segs.append((c_idx, 2, "p", 2, a_idx, 0))          # c --p41--> a
        if k < n - 1:
            segs.append((a_idx, 0, "q", 2, a_idx + 1, 2))  # a --q14--> c
        else:
            segs.append((a_idx, 0, "q", 3, 0, 1))          # a_{2n} --q143--> b0
    return build_type_d_from_segments(segs)


def build_dn(n: int):
    idems_b, arrows_b = build_bn(n)
    swap = {0: 2, 2: 0, 1: 3, 3: 1}  # a<->c, b<->d
    return [swap[x] for x in idems_b], [(u, v, (swap[el[0]], el[1], el[2])) for u, v, el in arrows_b]


def check_curved_type_d(name: str, idems, arrows, alex_weights=(1, -1, 1, -1)):
    out_map = defaultdict(list)
    for u, v, el in arrows:
        assert el[0] == idems[u] and alg_dst(el) == idems[v]
        out_map[u].append((v, el))
    for u in range(len(idems)):
        cnt = Counter()
        for v, el1 in out_map[u]:
            for w, el2 in out_map[v]:
                prod = alg_mul(el1, el2)
                if prod is not None:
                    cnt[(w, prod)] ^= 1
        nonzero = {k for k, val in cnt.items() if val}
        expected = {(u, (idems[u], "p", 4)), (u, (idems[u], "q", 4))}
        assert nonzero == expected, f"{name}: d^2({u}) = {nonzero}, expected {expected}"

    d2 = {0: 0}
    aw = {0: 0}
    q = [0]
    while q:
        u = q.pop()
        for v, el in out_map[u]:
            nd = d2[u] + 2 - el[2]
            ea = alg_alex(el)
            na = aw[u] - sum(ea[i] * alex_weights[i] for i in range(4))
            if v not in d2:
                d2[v] = nd
                aw[v] = na
                q.append(v)
            else:
                assert d2[v] == nd, f"{name}: delta mismatch at {u}->{v}"
                assert aw[v] == na, f"{name}: A_w mismatch at {u}->{v} for w={alex_weights}: {aw[v]} vs {na}"
    return d2, aw


def compute_mor_homology_by_grading(idems1, arrows1, d2_1, aw_1, idems2, arrows2, d2_2, aw_2, max_len=8, alex_weights=(1, -1, 1, -1)):
    """Computes H_*(Mor(C1, C2)) grouped by (2*delta, A_w) over F_2.
    Notice: in Mor(C1, C2), p^k and q^k with k > max_len are truncated.
    We check stability comparing max_len vs max_len+4.
    Also note: for D(f) = partial' o f + f o partial, we check f's output has len <= max_len.
    """
    in1 = defaultdict(list)
    for u, v, el in arrows1:
        in1[v].append((u, el))
    out2 = defaultdict(list)
    for u, v, el in arrows2:
        out2[u].append((v, el))

    def a_val(ea):
        return sum(ea[i] * alex_weights[i] for i in range(4))

    sub = defaultdict(list)
    for x in range(len(idems1)):
        for y in range(len(idems2)):
            if idems1[x] == idems2[y]:
                el = alg_elem(idems1[x], "e", 0)
                aw = aw_2[y] - aw_1[x]
                d2 = d2_2[y] - d2_1[x]
                sub[aw].append((x, y, el, d2))
            for typ in ("p", "q"):
                for L in range(1, max_len + 1):
                    el = alg_elem(idems1[x], typ, L)
                    if alg_dst(el) == idems2[y]:
                        aw = aw_2[y] - aw_1[x] + a_val(alg_alex(el))
                        d2 = d2_2[y] - d2_1[x] + L
                        sub[aw].append((x, y, el, d2))

    hom = Counter()
    for aw, sbasis in sub.items():
        by_d = defaultdict(list)
        idx_map = {}
        for item in sbasis:
            d2 = item[3]
            idx_map[(item[0], item[1], item[2])] = (d2, len(by_d[d2]))
            by_d[d2].append(item)
        ranks = {}
        for d2, dlist in by_d.items():
            tgt_d = d2 + 2
            if tgt_d not in by_d:
                ranks[d2] = 0
                continue
            pivots: dict[int, int] = {}
            r = 0
            for (x, y, el, _) in dlist:
                mask = 0
                for z, beta in out2[y]:
                    prod = alg_mul(el, beta)
                    if prod is not None and prod[2] <= max_len:
                        mask ^= (1 << idx_map[(x, z, prod)][1])
                for w, alpha in in1[x]:
                    prod = alg_mul(alpha, el)
                    if prod is not None and prod[2] <= max_len:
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


def fmt_hom(hom: Counter) -> str:
    if not hom:
        return "0"
    return " + ".join(f"{cnt}*d^{d2/2:g}*u^{aw}" for (d2, aw), cnt in sorted(hom.items()))


def check_d_squared_mor(idems1, arrows1, idems2, arrows2, max_len=8):
    # Sanity check: D(D(f)) = 0 for every basis element with len <= max_len - 8
    in1 = defaultdict(list)
    for u, v, el in arrows1:
        in1[v].append((u, el))
    out2 = defaultdict(list)
    for u, v, el in arrows2:
        out2[u].append((v, el))
    for x in range(len(idems1)):
        for y in range(len(idems2)):
            for typ, Ls in [("e", [0]), ("p", [1, 2]), ("q", [1, 2])]:
                for L in Ls:
                    el = alg_elem(idems1[x], typ, L)
                    if alg_dst(el) != idems2[y]:
                        continue
                    def apply_d(terms):
                        out = Counter()
                        for (cx, cy, cel), v in terms.items():
                            if not v:
                                continue
                            for z, beta in out2[cy]:
                                prod = alg_mul(cel, beta)
                                if prod is not None:
                                    out[(cx, z, prod)] ^= 1
                            for w, alpha in in1[cx]:
                                prod = alg_mul(alpha, cel)
                                if prod is not None:
                                    out[(w, cy, prod)] ^= 1
                        return {k: v for k, v in out.items() if v}
                    d2f = apply_d(apply_d({(x, y, el): 1}))
                    assert not d2f, f"D^2 != 0 on {(x, y, el)}: {d2f}"


def main():
    r0 = build_r0()
    b1 = build_bn(1)
    d1 = build_dn(1)
    check_d_squared_mor(*r0, *r0)
    check_d_squared_mor(*d1, *d1)
    check_d_squared_mor(*d1, *b1)
    print("D^2 = 0 verified on Mor(r,r), Mor(d_1,d_1), Mor(d_1,b_1)!")

    # NOTE: Check HF(d_n, d_m) with alex_weights=(1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)
    # Wait: in a knot pairing, p^4 = (1,1,1,1) has A_w = 0 whenever sum(w) == 0.
    for w_name, w in [
        ("1,-1,1,-1 (P={1,2},{3,4})", (1, -1, 1, -1)),
        ("1,1,-1,-1 (P={1,4},{2,3})", (1, 1, -1, -1)),
        ("1,-1,-1,1 (1,4 in; 2,3 out)", (1, -1, -1, 1)),
    ]:
        print(f"\n==================== WEIGHTING w = {w_name} ====================")
        r_ok = True
        try:
            d2_r, aw_r = check_curved_type_d("r(0/1)", *r0, alex_weights=w)
            print(f"r(0/1): OK! d2={d2_r}, aw={aw_r}")
        except AssertionError as e:
            r_ok = False
            print(f"r(0/1): NOT ADMISSIBLE ({e})")

        bs, ds = {}, {}
        for n in range(1, 5):
            bn = build_bn(n)
            d2_b, aw_b = check_curved_type_d(f"b_{n}", *bn, alex_weights=w)
            bs[n] = (bn[0], bn[1], d2_b, aw_b)
            dn = build_dn(n)
            d2_d, aw_d = check_curved_type_d(f"d_{n}", *dn, alex_weights=w)
            ds[n] = (dn[0], dn[1], d2_d, aw_d)

        if r_ok:
            h8 = compute_mor_homology_by_grading(*r0, d2_r, aw_r, *r0, d2_r, aw_r, max_len=8, alex_weights=w)
            h12 = compute_mor_homology_by_grading(*r0, d2_r, aw_r, *r0, d2_r, aw_r, max_len=12, alex_weights=w)
            print(f"  HF(r, r) stab(8==12)={h8==h12}: {fmt_hom(h12)}")
            for m in range(1, 4):
                hd = compute_mor_homology_by_grading(*r0, d2_r, aw_r, *ds[m], max_len=12, alex_weights=w)
                hb = compute_mor_homology_by_grading(*r0, d2_r, aw_r, *bs[m], max_len=12, alex_weights=w)
                print(f"  HF(r, d_{m})={fmt_hom(hd)} | HF(r, b_{m})={fmt_hom(hb)}")

        print("  --- HF(d_n, d_m) [SAME] ---")
        for n in range(1, 5):
            for m in range(1, n + 1):
                h8 = compute_mor_homology_by_grading(*ds[n], *ds[m], max_len=8, alex_weights=w)
                h12 = compute_mor_homology_by_grading(*ds[n], *ds[m], max_len=12, alex_weights=w)
                print(f"    ({n},{m}) stab(8==12)={h8==h12} rk={sum(h12.values()):2d} | {fmt_hom(h12)}")

        print("  --- HF(d_n, b_m) [OPP] ---")
        for n in range(1, 4):
            for m in range(1, 4):
                h8 = compute_mor_homology_by_grading(*ds[n], *bs[m], max_len=8, alex_weights=w)
                h12 = compute_mor_homology_by_grading(*ds[n], *bs[m], max_len=12, alex_weights=w)
                print(f"    ({n},{m}) stab(8==12)={h8==h12} rk={sum(h12.values()):2d} | {fmt_hom(h12)}")


if __name__ == "__main__":
    main()
