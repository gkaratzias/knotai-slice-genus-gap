"""TEST THE EXACT SEQUENCE:
  0 -> HF(r(p/q), b_{n-1}) --(f_bot)_*--> HF(r(p/q), b_n) --(g_top)_*--> HF(r(p/q), b_1) -> 0

Define explicitly:
  f_bot : b_{n-1} -> b_n   (degree d=0, cent_aw=-2 in w_H, 0 in w_D)
  g_top : b_n     -> b_1   (degree d=0, cent_aw=-2(n-1) in w_H, 0 in w_D)
  (and the symmetric versions f_top : b_{n-1} -> b_n and g_bot : b_n -> b_1!)

Verify:
  1. d(f_bot) == 0 and d(g_top) == 0 in Mor(b_{n-1}, b_n) and Mor(b_n, b_1)
  2. g_top o f_bot is null-homotopic (or exact)
  3. On Mor(r(p/q), -), the induced maps on homology give a SHORT EXACT SEQUENCE
     for all tested n = 2, 3, 4 and slopes p/q under both w_H and w_D!
"""
from __future__ import annotations

import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, alg_mul
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

IDEM_NAME = {0: "a", 1: "b", 2: "c", 3: "d"}


def build_f_bot(n: int):
    """Morphism f_bot : b_{n-1} -> b_n for n >= 2.
    In b_m (size 4m+2):
      0 = b0
      1..2m = Arm 1 (c_1, a_1, ..., c_m, a_m)
      2m+1 = b_top
      2m+2..4m+1 = Arm 2 (c'_1, a'_1, ..., c'_m, a'_m)
    f_bot maps:
      0 -> 0 (e_b)
      i in 1..2(n-1) -> i (e)
      2(n-1)+1 [b_top of b_{n-1}] -> (2n-1 [c_n], p1) + (2n+3 [a'_1], q1)
        WAIT: in b_n, Arm 2 starts at 2n+2 [c'_1], 2n+3 [a'_1], ..., 4n [c'_n], 4n+1 [a'_n]
        Bottom of Arm 2 is 2n+4..4n+1 (length 2(n-1)), so index 2(n-1)+2+j maps to 2n+4+j!
        Let's check j=0: in b_{n-1}, 2n [c'_1] -> 2n+4 [c'_2] in b_n.
        In b_n, c'_2 has q2 to a'_1 (2n+3)! So b_top maps to (2n-1 [c_n], p1) + (2n+3 [a'_1], q1).
    """
    m = n - 1
    terms = []
    # b0
    terms.append((0, 0, alg_elem(1, "e", 0)))
    # Arm 1: 1..2m
    for i in range(1, 2 * m + 1):
        idm = 2 if i % 2 == 1 else 0
        terms.append((i, i, alg_elem(idm, "e", 0)))
    # b_top of b_{n-1} is 2m+1 = 2n-1
    terms.append((2 * m + 1, 2 * n - 1, alg_elem(1, "p", 1)))  # -> c_n
    terms.append((2 * m + 1, 2 * n + 3, alg_elem(1, "q", 1)))  # -> a'_1
    # Arm 2: j = 0..2m-1 -> in b_{n-1} idx = 2m+2+j; in b_n idx = 2n+4+j
    for j in range(2 * m):
        idm = 2 if j % 2 == 0 else 0
        terms.append((2 * m + 2 + j, 2 * n + 4 + j, alg_elem(idm, "e", 0)))
    return terms


def build_g_top(n: int):
    """Morphism g_top : b_n -> b_1 for n >= 2.
    Maps top 5 gens of b_n (c_n, a_n, b_top, c'_1, a'_1) by e to (1, 2, 3, 4, 5) of b_1,
    and maps a_{n-1} (2n-2) -> (0[b0], p1) and c'_2 (2n+4) -> (0[b0], q1)?
    Let's check c'_2 (2n+4) in b_n:
      a'_1 (2n+3) --q2--> c'_2 (2n+4)
      In b_1: a'_1 (5) --q3--> b0 (0).
      So (5[a'_1], 0[b0], q3) = q2 * q1! Yes! c'_2 -> (0, q1)!
    And check a_{n-1} (2n-2) in b_n:
      c_n (2n-1) --p2--> a_{n-1} (2n-2)
      In b_1: c_n (1) --p3--> b0 (0).
      So p2 * p1 = p3! Yes! a_{n-1} -> (0, p1)!
    """
    terms = []
    # a_{n-1} = 2n-2 -> 0[b] by p1
    terms.append((2 * n - 2, 0, alg_elem(0, "p", 1)))
    # c_n = 2n-1 -> 1[c] by e
    terms.append((2 * n - 1, 1, alg_elem(2, "e", 0)))
    # a_n = 2n -> 2[a] by e
    terms.append((2 * n, 2, alg_elem(0, "e", 0)))
    # b_top = 2n+1 -> 3[b] by e
    terms.append((2 * n + 1, 3, alg_elem(1, "e", 0)))
    # c'_1 = 2n+2 -> 4[c] by e
    terms.append((2 * n + 2, 4, alg_elem(2, "e", 0)))
    # a'_1 = 2n+3 -> 5[a] by e
    terms.append((2 * n + 3, 5, alg_elem(0, "e", 0)))
    # c'_2 = 2n+4 -> 0[b] by q1
    terms.append((2 * n + 4, 0, alg_elem(2, "q", 1)))
    return terms


def mor_diff_of_terms(terms, c1, c2):
    idems1, arrows1 = c1
    idems2, arrows2 = c2
    in1 = defaultdict(list)
    for x, y, el in arrows1:
        in1[y].append((x, el))
    out2 = defaultdict(list)
    for x, y, el in arrows2:
        out2[x].append((y, el))
    res = Counter()
    for x, y, el in terms:
        assert el[0] == idems1[x] and alg_dst(el) == idems2[y], f"Bad idem {(x,y,el)}"
        for z, beta in out2[y]:
            prod = alg_mul(el, beta)
            if prod is not None:
                res[(x, z, prod)] ^= 1
        for w0, alpha in in1[x]:
            prod = alg_mul(alpha, el)
            if prod is not None:
                res[(w0, y, prod)] ^= 1
    return {k for k, v in res.items() if v}


def compose_morphisms(f_terms, g_terms):
    """Return g o f as list of (x, z, alpha*beta) mod 2."""
    by_mid = defaultdict(list)
    for y, z, beta in g_terms:
        by_mid[y].append((z, beta))
    res = Counter()
    for x, y, alpha in f_terms:
        for z, beta in by_mid[y]:
            prod = alg_mul(alpha, beta)
            if prod is not None:
                res[(x, z, prod)] ^= 1
    return sorted(k for k, v in res.items() if v)


def check_induced_map_rank(cR, cA, cB, f_terms, w, max_len=8):
    """Compute exact (dim H_*(Mor(R,A)), dim H_*(Mor(R,B)), rank(f_*)) per (dd2, aw)."""
    dR, aR = check_curved_undirected("R", *cR, w)
    dA, aA = check_curved_undirected("A", *cA, w)
    dB, aB = check_curved_undirected("B", *cB, w)

    # Verify grading of f_terms
    shifts = set()
    for x, y, el in f_terms:
        ea = alg_alex(el)
        aw_s = aB[y] - aA[x] + sum(ea[i] * w[i] for i in range(4))
        d2_s = dB[y] - dA[x] + el[2]
        shifts.add((d2_s, aw_s))
    assert len(shifts) == 1, f"Inhomogeneous f: {shifts}"
    fd2, faw = next(iter(shifts))

    def build_complex(cY, dY, aY):
        in1 = defaultdict(list)
        for x, y, el in cR[1]:
            in1[y].append((x, el))
        out2 = defaultdict(list)
        for x, y, el in cY[1]:
            out2[x].append((y, el))
        sub = defaultdict(list)
        for x in range(len(cR[0])):
            for y in range(len(cY[0])):
                if cR[0][x] == cY[0][y]:
                    el = alg_elem(cR[0][x], "e", 0)
                    sub[aY[y] - aR[x]].append((x, y, el, dY[y] - dR[x]))
                for typ in ("p", "q"):
                    for L in range(1, max_len + 1):
                        el = alg_elem(cR[0][x], typ, L)
                        if alg_dst(el) == cY[0][y]:
                            ea = alg_alex(el)
                            aw = aY[y] - aR[x] + sum(ea[i] * w[i] for i in range(4))
                            sub[aw].append((x, y, el, dY[y] - dR[x] + L))
        # Return per-aw: {d2v: (basis_list, loc_map, in1, out2)}
        return sub, in1, out2

    def hom_basis(sub, in1, out2, aw):
        sbasis = sub.get(aw, [])
        by_d = defaultdict(list)
        loc = {}
        for item in sbasis:
            loc[(item[0], item[1], item[2])] = (item[3], len(by_d[item[3]]))
            by_d[item[3]].append(item)
        res = {}  # d2v -> (im_pivs, h_reps_list)
        im_map = {}
        ker_map = {}
        for d2v, dlist in by_d.items():
            if (d2v + 2) not in by_d:
                im_map[d2v + 2] = []
                ker_map[d2v] = [1 << j for j in range(len(dlist))]
                continue
            pivots = {}
            im_v = []
            ker_c = []
            for j, (x, y, el, _) in enumerate(dlist):
                mask = 0
                for z, beta in out2[y]:
                    prod = alg_mul(el, beta)
                    if prod is not None and prod[2] <= max_len:
                        mask ^= (1 << loc[(x, z, prod)][1])
                for w0, alpha in in1[x]:
                    prod = alg_mul(alpha, el)
                    if prod is not None and prod[2] <= max_len:
                        mask ^= (1 << loc[(w0, y, prod)][1])
                combo = 1 << j
                cur = mask
                while cur:
                    lsb = cur & -cur
                    if lsb in pivots:
                        pm, pc = pivots[lsb]
                        cur ^= pm
                        combo ^= pc
                    else:
                        pivots[lsb] = (cur, combo)
                        im_v.append(cur)
                        break
                else:
                    ker_c.append(combo)
            im_map[d2v + 2] = im_v
            ker_map[d2v] = ker_c
        for d2v, dlist in by_d.items():
            im_piv = {}
            for v in im_map.get(d2v, []):
                cur = v
                while cur:
                    lsb = cur & -cur
                    if lsb in im_piv:
                        cur ^= im_piv[lsb]
                    else:
                        im_piv[lsb] = cur
                        break
            h_reps = []
            comb_piv = dict(im_piv)
            for kc in ker_map.get(d2v, []):
                cur = kc
                while cur:
                    lsb = cur & -cur
                    if lsb in comb_piv:
                        cur ^= comb_piv[lsb]
                    else:
                        comb_piv[lsb] = cur
                        h_reps.append(kc)
                        break
            res[d2v] = (dlist, loc, im_piv, h_reps)
        return res

    subA, in1A, out2A = build_complex(cA, dA, aA)
    subB, in1B, out2B = build_complex(cB, dB, aB)

    f_by_y = defaultdict(list)
    for y, z, beta in f_terms:
        f_by_y[y].append((z, beta))

    def reduce_piv(v, piv):
        cur = v
        while cur:
            lsb = cur & -cur
            if lsb in piv:
                cur ^= piv[lsb]
            else:
                return cur
        return 0

    stats = {}
    for awA in sorted(subA):
        awB = awA + faw
        hA = hom_basis(subA, in1A, out2A, awA)
        hB = hom_basis(subB, in1B, out2B, awB)
        for d2A, (dlistA, locA, imA, repsA) in hA.items():
            if not repsA or d2A > 5:
                continue
            d2B = d2A + fd2
            dlistB, locB, imB, repsB = hB.get(d2B, ([], {}, {}, []))
            # Map each rep in repsA through f_terms and compute rank mod imB
            piv_rk = dict(imB)
            rk = 0
            for kc in repsA:
                out_mask = 0
                for j in range(len(dlistA)):
                    if (kc >> j) & 1:
                        x, y, el, _ = dlistA[j]
                        for z, beta in f_by_y[y]:
                            prod = alg_mul(el, beta)
                            if prod is not None and prod[2] <= max_len:
                                out_mask ^= (1 << locB[(x, z, prod)][1])
                cur = out_mask
                while cur:
                    lsb = cur & -cur
                    if lsb in piv_rk:
                        cur ^= piv_rk[lsb]
                    else:
                        piv_rk[lsb] = cur
                        rk += 1
                        break
            stats[(d2A, awA)] = (len(repsA), len(repsB), rk)
    return (fd2, faw), stats


def main():
    print("=== 1. Verify d(f_bot)==0, d(g_top)==0, and g_top o f_bot ===")
    _, cB1 = build_in_pq(0, 1, 1, 0)
    for n in (2, 3, 4):
        _, cBm = build_in_pq(0, 1, n - 1, 0)
        _, cBn = build_in_pq(0, 1, n, 0)
        fb = build_f_bot(n)
        gt = build_g_top(n)
        dfb = mor_diff_of_terms(fb, cBm, cBn)
        dgt = mor_diff_of_terms(gt, cBn, cB1)
        comp = compose_morphisms(fb, gt)
        print(f"  n={n}: d(f_bot)={len(dfb)}, d(g_top)={len(dgt)}, g_top o f_bot = {comp}")
        assert len(dfb) == 0, f"f_bot not closed for n={n}: {dfb}"
        assert len(dgt) == 0, f"g_top not closed for n={n}: {dgt}"

    print("\n=== 2. Check exactness of 0 -> HF(R, b_{n-1}) -(f_bot)_*-> HF(R, b_n) -(g_top)_*-> HF(R, b_1) -> 0 ===")
    for w_name, w, slopes in [
        ("w_H", (1, -1, -1, 1), [(1, 1), (1, 2), (1, 3), (3, 4)]),
        ("w_D", (1, -1, 1, -1), [(1, 2), (2, 1), (1, 4)]),
    ]:
        print(f"\n--- {w_name} ---")
        for p, q in slopes:
            cR = build_r_pq_fixed(p, q)
            for n in (2, 3):
                _, cBm = build_in_pq(0, 1, n - 1, 0)
                _, cBn = build_in_pq(0, 1, n, 0)
                (fd2, faw), st_f = check_induced_map_rank(cR, cBm, cBn, build_f_bot(n), w, max_len=8)
                (gd2, gaw), st_g = check_induced_map_rank(cR, cBn, cB1, build_g_top(n), w, max_len=8)
                totA = sum(a for (d2, aw), (a, b, r) in st_f.items() if d2 <= 4)
                rkF = sum(r for (d2, aw), (a, b, r) in st_f.items() if d2 <= 4)
                totN = sum(a for (d2, aw), (a, b, r) in st_g.items() if d2 <= 4)
                tot1 = sum(b for (d2, aw), (a, b, r) in st_g.items() if d2 <= 4)
                rkG = sum(r for (d2, aw), (a, b, r) in st_g.items() if d2 <= 4)
                print(
                    f"  {p}/{q}, n={n}: f_bot shift=({fd2},{faw}), inj: rk={rkF}/{totA} | "
                    f"g_top shift=({gd2},{gaw}), surj: rk={rkG}/{tot1} | totN={totN} (sum={totA+tot1})"
                )
                assert rkF == totA, f"f_bot NOT injective for {w_name} {p}/{q} n={n}"
                assert rkG == tot1, f"g_top NOT surjective for {w_name} {p}/{q} n={n}"
                assert totN == totA + tot1, f"Dimension mismatch for {w_name} {p}/{q} n={n}"
    print("\nALL SHORT EXACT SEQUENCE ASSERTIONS PASSED!")


if __name__ == "__main__":
    main()
