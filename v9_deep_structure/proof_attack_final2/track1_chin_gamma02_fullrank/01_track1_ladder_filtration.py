"""Mission 1: Exact ladder filtration k = 0..n-1 on Mor(r(p/q), b_n) over F_2.

Checks for n = 2, 3, 4 and multiple slopes p/q:
  1. Dumps the exact cyclic type D structure of b_n = i_n(0/1; {2,3}).
  2. Assigns each generator y of b_n a ladder index k(y) in {0..n-1} (with
     turnarounds b_0 at k=0 and b_top at k=n-1, or separate).
  3. Checks directly on the F_2 Mor(r(p/q), b_n) complex:
     - Whether d preserves k (delta_k = 0), strictly increases k, or has
       both signs of delta_k (i.e. whether there is a chain-level filtration).
     - Exact homology H_*(Mor(r(p/q), b_n)) vs chi_n(u) * HF(r(p/q), b_1)
       (for v_s = v_w) and vs n * HF(r(p/q), b_1) (for v_s != v_w).
     - Also checks the case v_{p/q} = v_w (e.g. p/q = 2/1 with w_H).
"""
from __future__ import annotations

import sys
from collections import Counter, defaultdict
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import (
    alg_alex, alg_dst, alg_elem, alg_mul, build_type_d_from_segments,
)
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

u = sp.Symbol("u", positive=True)
IDEM_NAME = {0: "a", 1: "b", 2: "c", 3: "d"}


def classify_bn_generators(n: int, idems, arrows):
    """Assign each generator y of b_n = i_n(0/1; {2,3}) its exact role and sheet k in 0..n-1.
    Returns dict: y -> (role, k).
    """
    # Build undirected adjacency to trace the cyclic walk starting at the unique b_0 turnaround
    adj = defaultdict(list)
    for x, y, el in arrows:
        adj[x].append((y, el))
    assert len(idems) == 4 * n + 2
    roles = {}
    for i, idm in enumerate(idems):
        outs = [(y, el) for (y, el) in adj[i]]
        # Turnarounds have idm == b (1) and both outgoing arrows are length 2 (p2, q2) or wait:
        # Let's identify them by their exact outgoing arrow types!
        types = sorted((el[1], el[2], IDEM_NAME[idems[y]]) for y, el in outs)
        if idm == 1:
            # b_0 has two length-1 outgoing arrows to c (p1, q1) or b_top has two to a (p1, q1)
            roles[i] = (IDEM_NAME[idm], types)
    # Use distance along top/bottom ladder from b_0
    # In b_n, there are exactly two idm==1 generators: the ones connecting to c (or a)
    b_gens = [i for i, idm in enumerate(idems) if idm == 1]
    assert len(b_gens) == 2, f"Expected 2 b-generators, got {len(b_gens)}"
    return b_gens, roles


def analyze_bn_structure(n: int, w, w_name: str):
    pP, cP = build_in_pq(0, 1, n, 0)
    idems, arrows = cP
    d2, aw = check_curved_undirected(f"b_{n} ({w_name})", idems, arrows, w)
    mid_a = (min(aw.values()) + max(aw.values())) / 2.0
    print(f"\n--- b_{n} = i_{n}(0/1; {pP}), w={w_name} ({w}), n_gen={len(idems)}, n_arr={len(arrows)} ---")
    # Verify exact sheet structure from d2 and centered aw
    by_idem = defaultdict(list)
    for i, idm in enumerate(idems):
        by_idem[IDEM_NAME[idm]].append((i, d2[i], int(round(aw[i] - mid_a))))
    for k in ("b", "a", "c", "d"):
        if k in by_idem:
            vals = sorted((d, a) for _, d, a in by_idem[k])
            print(f"  idem {k}: count={len(vals)}, (d2, cent_aw)={vals}")
    if n <= 3:
        for i, idm in enumerate(idems):
            outs = [f"{el[1]}{el[2]}({IDEM_NAME[el[0]]})->{y}" for (x, y, el) in arrows if x == i]
            print(f"    gen {i:2d} [{IDEM_NAME[idm]}] d2={d2[i]} cent_aw={aw[i]-mid_a:+5.1f}: {', '.join(outs)}")
    return cP, d2, aw


def mor_differential_sheet_stats(cR, dR, aR, cB, dB, aB, w, n: int, max_len: int = 8):
    """Build exact Mor(r(p/q), b_n) and check delta_k = k(z) - k(y) for every
    nonzero differential term.
    For w_H (v_s = v_w), each generator y of b_n has centered aw(y) in:
      b_0: -2n, b_top: +2n, ladder generators: 2*(2k - n + 1) ± 1 -> wait we assign
      k(y) directly from exact generator index/role!
    """
    idems1, arrows1 = cR
    idems2, arrows2 = cB
    midB = (min(aB.values()) + max(aB.values())) / 2.0

    # For b_n, trace the exact ladder index using distance from the two b-turnarounds.
    # First check which generators are b (idm==1):
    b_gens = [i for i, idm in enumerate(idems2) if idm == 1]
    assert len(b_gens) == 2
    # Distinguish b_0 (smaller aw under w_H, or check its outgoing arrow target idems)
    # Under both w_H and w_D, the underlying type D structure b_n is IDENTICAL!
    # So compute sheet k purely from topology of arrows of b_n:
    out2 = defaultdict(list)
    for x, y, el in arrows2:
        out2[x].append((y, el))
    # One b-gen has two outgoing arrows of length 1 (say p1, q1), the other has length 3? Check:
    b_info = {b: sorted((el[1], el[2]) for _, el in out2[b]) for b in b_gens}
    # In build_in_pq(0, 1, n, 0), b_0 is generator 0 (with d2=0 in w_H) and b_top is generator 2n+1 (with d2=2)
    b0 = min(b_gens, key=lambda b: (dB[b], b))
    # Actually use pure BFS along the two arms from b0 (there are two disjoint paths of length 2n from b0 to b_top)
    btop = [b for b in b_gens if b != b0][0]
    sheet_of = {b0: 0, btop: n - 1}
    # Arm 1 and Arm 2 from b0:
    arms = []
    for (nxt, el) in out2[b0]:
        path = [nxt]
        prev, cur = b0, nxt
        while cur != btop:
            nxts = [y for y, _ in out2[cur] if y != prev]
            assert len(nxts) == 1, f"Branching at {cur}: {nxts}"
            prev, cur = cur, nxts[0]
            if cur != btop:
                path.append(cur)
        assert len(path) == 2 * n, f"Arm len={len(path)}, expected {2*n}"
        arms.append(path)
    # Each arm has 2n vertices: pairs (2k, 2k+1) belong to ladder step k in 0..n-1
    for path in arms:
        for idx, v in enumerate(path):
            sheet_of[v] = idx // 2
    assert len(sheet_of) == len(idems2)

    # Now compute Mor(R, B) differential transitions (k_src -> k_dst)
    in1 = defaultdict(list)
    for x, y, el in arrows1:
        in1[y].append((x, el))

    # Build basis of Mor
    basis = []
    idx_map = {}
    for x in range(len(idems1)):
        for y in range(len(idems2)):
            if idems1[x] == idems2[y]:
                el = alg_elem(idems1[x], "e", 0)
                idx_map[(x, y, el)] = len(basis)
                basis.append((x, y, el, dB[y] - dR[x], aB[y] - aR[x]))
            for typ in ("p", "q"):
                for L in range(1, max_len + 1):
                    el = alg_elem(idems1[x], typ, L)
                    if alg_dst(el) == idems2[y]:
                        ea = alg_alex(el)
                        aw = aB[y] - aR[x] + sum(ea[i] * w[i] for i in range(4))
                        idx_map[(x, y, el)] = len(basis)
                        basis.append((x, y, el, dB[y] - dR[x] + L, aw))

    # Count differential edges by (delta_k, from_role, to_role)
    dk_counts = Counter()
    b0_out_aw = set()
    btop_out_aw = set()
    for (x, y, el, d2v, awv) in basis:
        ky = sheet_of[y]
        for z, beta in out2[y]:
            prod = alg_mul(el, beta)
            if prod is not None and prod[2] <= max_len:
                kz = sheet_of[z]
                dk_counts[kz - ky] += 1
                if y == b0 and z != b0:
                    b0_out_aw.add((z, beta[1] + str(beta[2])))
                if y == btop and z != btop:
                    btop_out_aw.add((z, beta[1] + str(beta[2])))
        for w0, alpha in in1[x]:
            prod = alg_mul(alpha, el)
            if prod is not None and prod[2] <= max_len:
                dk_counts[0] += 1

    # Also compute exact H_*(Mor(R, B)) split by Alexander grading vs sheet filtration E_1 page!
    # Wait: does the complex split into a chain complex with d only changing k by 0 or ±1?
    # Let's check exact E_0/E_1 homology if we restrict to delta_k == 0!
    sub = defaultdict(list)
    for item in basis:
        sub[item[4]].append(item)

    def hom_of_sub(restrict_dk0: bool):
        hom = Counter()
        for awv, sbasis in sub.items():
            by_d = defaultdict(list)
            loc = {}
            for item in sbasis:
                loc[(item[0], item[1], item[2])] = (item[3], len(by_d[item[3]]))
                by_d[item[3]].append(item)
            ranks = {}
            for d2v, dlist in by_d.items():
                if (d2v + 2) not in by_d:
                    ranks[d2v] = 0
                    continue
                pivots = {}
                r = 0
                for (x, y, el, _, _) in dlist:
                    mask = 0
                    ky = sheet_of[y]
                    for z, beta in out2[y]:
                        if restrict_dk0 and sheet_of[z] != ky:
                            continue
                        prod = alg_mul(el, beta)
                        if prod is not None and prod[2] <= max_len:
                            mask ^= (1 << loc[(x, z, prod)][1])
                    for w0, alpha in in1[x]:
                        prod = alg_mul(alpha, el)
                        if prod is not None and prod[2] <= max_len:
                            mask ^= (1 << loc[(w0, y, prod)][1])
                    while mask:
                        lsb = mask & -mask
                        if lsb in pivots:
                            mask ^= pivots[lsb]
                        else:
                            pivots[lsb] = mask
                            r += 1
                            break
                ranks[d2v] = r
            for d2v, dlist in by_d.items():
                h_dim = len(dlist) - ranks.get(d2v, 0) - ranks.get(d2v - 2, 0)
                if h_dim > 0:
                    hom[(d2v, awv)] += h_dim
        return hom

    return dk_counts, hom_of_sub(False), hom_of_sub(True), sheet_of, b0, btop


def poly_from_hom(hom: Counter, mR: float, mB: float):
    by_d = defaultdict(lambda: sp.Integer(0))
    for (dd2, aw), cnt in hom.items():
        if cnt:
            by_d[dd2 / 2.0] += sp.Integer(cnt) * u ** sp.Rational(aw - (mB - mR)).limit_denominator(2)
    return {d: sp.expand(v) for d, v in sorted(by_d.items())}


def chi_n(n: int):
    return sp.expand(sum(u ** (2 * (n - 1 - 2 * k)) for k in range(n)))


def main():
    w_H = (1, -1, -1, 1)  # v_w = H = v_{0/1}
    w_D = (1, -1, 1, -1)  # v_w = D != v_{0/1}

    print("=== 1. Exact cyclic ladder structure of b_1, b_2, b_3 under w_H and w_D ===")
    for n in (1, 2, 3):
        analyze_bn_structure(n, w_H, "w_H")
    analyze_bn_structure(2, w_D, "w_D")

    print("\n=== 2. Exact F_2 Mor(r(p/q), b_n) factorization & sheet-differential check ===")
    # Case A: v_s = v_w = H, v_{p/q} != H (p odd)
    _, cB1 = build_in_pq(0, 1, 1, 0)
    dB1_H, aB1_H = check_curved_undirected("b1_H", *cB1, w_H)
    mB1_H = (min(aB1_H.values()) + max(aB1_H.values())) / 2.0

    for p, q in [(1, 1), (1, 2), (1, 3), (3, 4)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected("R", *cR, w_H)
        mR = (min(aR.values()) + max(aR.values())) / 2.0
        st1, df1, _ = compute_mor_exact_stable(*cR, dR, aR, *cB1, dB1_H, aB1_H, max_len=8, alex_weights=w_H)
        assert all(dd2 >= 6 for dd2, _ in df1)
        p1 = poly_from_hom(st1, mR, mB1_H)
        assert len(p1) == 1
        d0, f1 = next(iter(p1.items()))
        for n in (2, 3, 4):
            if (p, q) in ((3, 4),) and n == 4:
                continue
            _, cBn = build_in_pq(0, 1, n, 0)
            dBn, aBn = check_curved_undirected(f"b{n}_H", *cBn, w_H)
            mBn = (min(aBn.values()) + max(aBn.values())) / 2.0
            stn, dfn, _ = compute_mor_exact_stable(*cR, dR, aR, *cBn, dBn, aBn, max_len=8, alex_weights=w_H)
            assert all(dd2 >= 6 for dd2, _ in dfn)
            pn = poly_from_hom(stn, mR, mBn)
            assert len(pn) == 1 and d0 in pn
            expected = sp.expand(chi_n(n) * f1)
            assert sp.expand(pn[d0] - expected) == 0, f"FAIL w_H {p}/{q} n={n}: got {pn[d0]} vs {expected}"
            # Also check differential delta_k distribution on n <= 3
            dk_str = ""
            if n <= 3 and (p, q) in ((1, 1), (1, 2), (1, 3)):
                dk, h_full, h_dk0, _, _, _ = mor_differential_sheet_stats(cR, dR, aR, cBn, dBn, aBn, w_H, n, max_len=6)
                # Filter to stable d2 <= 2
                same_stable = all(h_full.get((dd2, aw), 0) == h_dk0.get((dd2, aw), 0) for (dd2, aw) in set(h_full) | set(h_dk0) if dd2 <= 2)
                dk_str = f" | dk_counts={dict(sorted(dk.items()))} | H(d_full)==H(d_k0) on d<=1: {same_stable}"
            print(f"  OK [w_H, v_s==v_w] {p}/{q}, n={n}: HF = chi_{n}(u) * HF_1 (d={d0:g}){dk_str}")

    # Case B: v_s = H != v_w = D, v_{p/q} != D (p/q with p+q odd => p odd q even OR p even q odd; wait r(1/2) has v=1/2=H!=D)
    print("\n=== 3. Case B: v_s = H != v_w = D (expect factor n, NOT chi_n(u)) ===")
    dB1_D, aB1_D = check_curved_undirected("b1_D", *cB1, w_D)
    mB1_D = (min(aB1_D.values()) + max(aB1_D.values())) / 2.0

    for p, q in [(1, 2), (2, 1), (1, 4), (3, 2)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected("R", *cR, w_D)
        mR = (min(aR.values()) + max(aR.values())) / 2.0
        st1, df1, _ = compute_mor_exact_stable(*cR, dR, aR, *cB1, dB1_D, aB1_D, max_len=8, alex_weights=w_D)
        assert all(dd2 >= 6 for dd2, _ in df1)
        p1 = poly_from_hom(st1, mR, mB1_D)
        assert len(p1) == 1
        d0, f1 = next(iter(p1.items()))
        for n in (2, 3, 4):
            if (p, q) in ((1, 4), (3, 2)) and n == 4:
                continue
            _, cBn = build_in_pq(0, 1, n, 0)
            dBn, aBn = check_curved_undirected(f"b{n}_D", *cBn, w_D)
            mBn = (min(aBn.values()) + max(aBn.values())) / 2.0
            stn, dfn, _ = compute_mor_exact_stable(*cR, dR, aR, *cBn, dBn, aBn, max_len=8, alex_weights=w_D)
            assert all(dd2 >= 6 for dd2, _ in dfn)
            pn = poly_from_hom(stn, mR, mBn)
            assert len(pn) == 1 and d0 in pn
            expected = sp.expand(n * f1)
            assert sp.expand(pn[d0] - expected) == 0, f"FAIL w_D {p}/{q} n={n}: got {pn[d0]} vs {expected}"
            dk_str = ""
            if n <= 3 and (p, q) in ((1, 2), (2, 1)):
                dk, h_full, h_dk0, _, _, _ = mor_differential_sheet_stats(cR, dR, aR, cBn, dBn, aBn, w_D, n, max_len=6)
                same_stable = all(h_full.get((dd2, aw), 0) == h_dk0.get((dd2, aw), 0) for (dd2, aw) in set(h_full) | set(h_dk0) if dd2 <= 2)
                dk_str = f" | dk_counts={dict(sorted(dk.items()))} | H(d_full)==H(d_k0) on d<=1: {same_stable}"
            print(f"  OK [w_D, v_s!=v_w] {p}/{q}, n={n}: HF = {n} * HF_1 (d={d0:g}){dk_str}")

    # Case C: What happens when v_{p/q} == v_w (e.g. p/q = 2/1 with w_H)?
    print("\n=== 4. Boundary case: v_{p/q} == v_w == v_s = H (e.g. p/q = 2/1, 2/3, 4/3) ===")
    for p, q in [(2, 1), (2, 3)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected("R", *cR, w_H)
        mR = (min(aR.values()) + max(aR.values())) / 2.0
        st1, df1, _ = compute_mor_exact_stable(*cR, dR, aR, *cB1, dB1_H, aB1_H, max_len=8, alex_weights=w_H)
        p1 = poly_from_hom(st1, mR, mB1_H)
        print(f"  {p}/{q}, n=1: {p1}")
        for n in (2, 3):
            _, cBn = build_in_pq(0, 1, n, 0)
            dBn, aBn = check_curved_undirected(f"b{n}_H", *cBn, w_H)
            mBn = (min(aBn.values()) + max(aBn.values())) / 2.0
            stn, dfn, _ = compute_mor_exact_stable(*cR, dR, aR, *cBn, dBn, aBn, max_len=8, alex_weights=w_H)
            pn = poly_from_hom(stn, mR, mBn)
            ratio = {d: sp.simplify(pn[d] / p1[d]) for d in pn if d in p1 and p1[d] != 0}
            print(f"  {p}/{q}, n={n}: {pn} | ratio={ratio}")

    print("\nALL ASSERTIONS PASSED!")


if __name__ == "__main__":
    main()
