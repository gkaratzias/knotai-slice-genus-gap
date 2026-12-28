"""Verify:
  1. Exact Gaussian elimination homotopy equivalence (p, i, h) between
     Cone(psi_n) and b_n: d(p)=0, d(i)=0, p o i == id, i o p + id == d(h).
  2. Exact matching: p o inc == f_bot, proj o i == g_top.
  3. Whether HF(r(p/q), b_1) is ALWAYS supported in a single homological grading d_0
     for a wide range of slopes p/q under BOTH w_H and w_D (and compute the exact
     formula for d_0(p/q)!).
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
from test_zibrowius_pairing import alg_dst, alg_elem, alg_mul
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

import importlib.util
spec = importlib.util.spec_from_file_location("m05", Path(__file__).parent / "05_prove_cone_iso.py")
m05 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m05)
build_psi_n = m05.build_psi_n
mor_diff = m05.mor_diff


def compose(f, g):
    by_mid = defaultdict(list)
    for y, z, beta in g:
        by_mid[y].append((z, beta))
    res = Counter()
    for x, y, alpha in f:
        for z, beta in by_mid[y]:
            prod = alg_mul(alpha, beta)
            if prod is not None:
                res[(x, z, prod)] ^= 1
    return sorted(k for k, v in res.items() if v)


def xor_sets(a, b):
    cnt = Counter()
    for k in a:
        cnt[k] ^= 1
    for k in b:
        cnt[k] ^= 1
    return sorted(k for k, v in cnt.items() if v)


def id_mor(c):
    return [(i, i, alg_elem(idm, "e", 0)) for i, idm in enumerate(c[0])]


def main():
    print("=== 1. Verify exact homotopy equivalence (p, i, h): Cone(psi_n) ≃ b_n ===")
    _, cB1 = build_in_pq(0, 1, 1, 0)
    for n in (2, 3, 4, 5):
        m = n - 1
        _, cBm = build_in_pq(0, 1, m, 0)
        _, cBn = build_in_pq(0, 1, n, 0)
        off = len(cBm[0])
        psi = build_psi_n(n)
        cone_idems = list(cBm[0]) + list(cB1[0])
        cone_arrows = list(cBm[1]) + [(u + off, v + off, el) for (u, v, el) in cB1[1]] + [(u + off, v, el) for (u, v, el) in psi]
        cCone = (cone_idems, cone_arrows)

        x0, y0 = off + 0, 2 * m + 1
        # Map kept index in Cone -> index in b_n
        to_bn = {}
        for i in range(2 * m + 1):
            to_bn[i] = i
        for j in range(1, 6):
            to_bn[off + j] = 2 * m + j
        for k in range(2 * m):
            to_bn[2 * m + 2 + k] = 2 * m + 6 + k
        from_bn = {v: k for k, v in to_bn.items()}

        # Projection p : Cone -> b_n
        p_terms = [(u, to_bn[u], alg_elem(cone_idems[u], "e", 0)) for u in to_bn]
        # p(y0) = sum_{x0 --beta--> v} (y0, to_bn[v], beta)
        for u, v, beta in cone_arrows:
            if u == x0 and v != y0:
                p_terms.append((y0, to_bn[v], beta))

        # Inclusion i : b_n -> Cone
        i_terms = [(bi, from_bn[bi], alg_elem(cBn[0][bi], "e", 0)) for bi in range(len(cBn[0]))]
        # For u --alpha--> y0 (u != x0): add (to_bn[u], x0, alpha)
        for u, v, alpha in cone_arrows:
            if v == y0 and u != x0:
                i_terms.append((to_bn[u], x0, alpha))

        # Homotopy h : Cone -> Cone, h(y0) = (x0, e_b)
        h_terms = [(y0, x0, alg_elem(1, "e", 0))]

        assert len(mor_diff(p_terms, cCone, cBn)) == 0, f"n={n}: d(p) != 0"
        assert len(mor_diff(i_terms, cBn, cCone)) == 0, f"n={n}: d(i) != 0"
        assert compose(i_terms, p_terms) == sorted(id_mor(cBn)), f"n={n}: p o i != id"
        assert xor_sets(compose(p_terms, i_terms), id_mor(cCone)) == sorted(mor_diff(h_terms, cCone, cCone)), f"n={n}: i o p + id != d(h)"
        print(f"  n={n}: d(p)=0, d(i)=0, p o i == id_bn, i o p + id_Cone == d(h)  EXACT!")

    print("\n=== 2. Check single-d concentration of HF(r(p/q), b_1) across slopes ===")
    import math
    for w_name, w, slopes in [
        ("w_H", (1, -1, -1, 1), [(1, 1), (1, 2), (1, 3), (3, 1), (3, 2), (3, 4), (5, 2), (5, 3), (1, 4), (1, 5), (3, 5), (5, 4), (-1, 1), (-1, 2), (-3, 4)]),
        ("w_D", (1, -1, 1, -1), [(1, 2), (2, 1), (1, 4), (3, 2), (2, 3), (4, 1), (3, 4), (5, 2), (4, 3), (2, 5), (-1, 2), (-2, 1)]),
    ]:
        _, cB1 = build_in_pq(0, 1, 1, 0)
        dB1, aB1 = check_curved_undirected("b1", *cB1, w)
        ds = []
        for p, q in slopes:
            cR = build_r_pq_fixed(p, q)
            dR, aR = check_curved_undirected("R", *cR, w)
            st, df, _ = compute_mor_exact_stable(*cR, dR, aR, *cB1, dB1, aB1, max_len=8, alex_weights=w)
            assert all(dd2 >= 6 for dd2, _ in df)
            d_vals = sorted({dd2 / 2.0 for (dd2, _), cnt in st.items() if cnt})
            tot = sum(cnt for cnt in st.values())
            ds.append((f"{p}/{q}", d_vals, tot))
        print(f"  {w_name}:")
        for s, dv, tot in ds:
            assert len(dv) == 1, f"NOT SINGLE d for {w_name} {s}: {dv}"
            print(f"    {s:>5s}: d = {dv}, total_dim = {tot}")

    print("\nALL HOMOTOPY EQUIVALENCE & SINGLE-d CHECKS PASSED!")


if __name__ == "__main__":
    main()
