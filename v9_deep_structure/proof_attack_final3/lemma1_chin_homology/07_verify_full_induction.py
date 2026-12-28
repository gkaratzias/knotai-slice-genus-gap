"""Comprehensive verification of Lemma 1 (chi_n(u) and n factorization) via:
  Cone(psi_n : b_1 -> b_{n-1}) ≃ b_n
  ==> Exact triangle HF(R, b_1) --(psi_n)_*--> HF(R, b_{n-1}) --(f_bot)_*--> HF(R, b_n) --(g_top)_*--> HF(R, b_1)[1]
  ==> (psi_n)_* = 0 whenever HF(R, b_1) sits in a single homological grading d_0
  ==> Short exact sequence:
        0 -> u^{-2} HF(R, b_{n-1}) -> HF(R, b_n) -> u^{2(n-1)} HF(R, b_1) -> 0  (v_s = v_w)
        0 -> HF(R, b_{n-1})        -> HF(R, b_n) -> HF(R, b_1)             -> 0  (v_s != v_w)
  ==> By induction: chi_n(u) * HF(R, b_1)  (v_s = v_w)  and  n * HF(R, b_1)  (v_s != v_w).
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
from test_zibrowius_pairing import alg_alex, alg_elem
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

import importlib.util
spec04 = importlib.util.spec_from_file_location("m04", Path(__file__).parent / "04_test_short_exact_seq.py")
m04 = importlib.util.module_from_spec(spec04)
spec04.loader.exec_module(m04)

spec05 = importlib.util.spec_from_file_location("m05", Path(__file__).parent / "05_prove_cone_iso.py")
m05 = importlib.util.module_from_spec(spec05)
spec05.loader.exec_module(m05)

spec06 = importlib.util.spec_from_file_location("m06", Path(__file__).parent / "06_verify_he_and_single_d.py")
m06 = importlib.util.module_from_spec(spec06)
spec06.loader.exec_module(m06)

u = sp.Symbol("u", positive=True)


def chi_n(n: int):
    return sp.expand(sum(u ** (2 * (n - 1 - 2 * k)) for k in range(n)))


def centered_poly(st, mR, mB):
    by_d = defaultdict(lambda: sp.Integer(0))
    for (dd2, aw), cnt in st.items():
        if cnt:
            by_d[dd2 / 2.0] += sp.Integer(cnt) * u ** sp.Rational(aw - (mB - mR)).limit_denominator(2)
    return {d: sp.expand(v) for d, v in sorted(by_d.items())}


def main():
    print("=== 1. Verify p o inc == f_bot and proj o i == g_top for n = 2..6 ===")
    _, cB1 = build_in_pq(0, 1, 1, 0)
    for n in (2, 3, 4, 5, 6):
        m = n - 1
        _, cBm = build_in_pq(0, 1, m, 0)
        _, cBn = build_in_pq(0, 1, n, 0)
        off = len(cBm[0])
        psi = m05.build_psi_n(n)
        cone_idems = list(cBm[0]) + list(cB1[0])
        cone_arrows = list(cBm[1]) + [(x + off, y + off, el) for (x, y, el) in cB1[1]] + [(x + off, y, el) for (x, y, el) in psi]
        cCone = (cone_idems, cone_arrows)
        x0, y0 = off + 0, 2 * m + 1
        to_bn = {i: i for i in range(2 * m + 1)}
        for j in range(1, 6):
            to_bn[off + j] = 2 * m + j
        for k in range(2 * m):
            to_bn[2 * m + 2 + k] = 2 * m + 6 + k
        from_bn = {v: k for k, v in to_bn.items()}

        p_terms = [(x, to_bn[x], alg_elem(cone_idems[x], "e", 0)) for x in to_bn]
        for x, y, beta in cone_arrows:
            if x == x0 and y != y0:
                p_terms.append((y0, to_bn[y], beta))
        i_terms = [(bi, from_bn[bi], alg_elem(cBn[0][bi], "e", 0)) for bi in range(len(cBn[0]))]
        for x, y, alpha in cone_arrows:
            if y == y0 and x != x0:
                i_terms.append((to_bn[x], x0, alpha))
        h_terms = [(y0, x0, alg_elem(1, "e", 0))]

        inc_terms = [(x, x, alg_elem(cBm[0][x], "e", 0)) for x in range(len(cBm[0]))]
        proj_terms = [(off + x, x, alg_elem(cB1[0][x], "e", 0)) for x in range(len(cB1[0]))]

        assert len(m05.mor_diff(psi, cB1, cBm)) == 0
        assert len(m05.mor_diff(p_terms, cCone, cBn)) == 0
        assert len(m05.mor_diff(i_terms, cBn, cCone)) == 0
        assert m06.compose(i_terms, p_terms) == sorted(m06.id_mor(cBn))
        assert m06.xor_sets(m06.compose(p_terms, i_terms), m06.id_mor(cCone)) == sorted(m05.mor_diff(h_terms, cCone, cCone))
        assert sorted(m06.compose(inc_terms, p_terms)) == sorted(m04.build_f_bot(n))
        assert sorted(m06.compose(i_terms, proj_terms)) == sorted(m04.build_g_top(n))
        print(f"  n={n}: ALL cone/GE identities OK (p o inc == f_bot, proj o i == g_top)")

    print("\n=== 2. Verify (psi_n)_* == 0 and exact induction for chi_n(u) and n ===")
    for w_name, w, slopes in [
        ("w_H", (1, -1, -1, 1), [(1, 1), (1, 2), (1, 3), (3, 4)]),
        ("w_D", (1, -1, 1, -1), [(1, 2), (2, 1), (1, 4), (3, 2)]),
    ]:
        dB1, aB1 = check_curved_undirected("b1", *cB1, w)
        mB1 = (min(aB1.values()) + max(aB1.values())) / 2.0
        for p, q in slopes:
            cR = build_r_pq_fixed(p, q)
            dR, aR = check_curved_undirected("R", *cR, w)
            mR = (min(aR.values()) + max(aR.values())) / 2.0
            st1, df1, _ = compute_mor_exact_stable(*cR, dR, aR, *cB1, dB1, aB1, max_len=8, alex_weights=w)
            assert all(dd2 >= 6 for dd2, _ in df1)
            p1 = centered_poly(st1, mR, mB1)
            assert len(p1) == 1
            d0, f1 = next(iter(p1.items()))
            for n in (2, 3, 4):
                if (p, q) in ((3, 4), (1, 4), (3, 2)) and n == 4:
                    continue
                _, cBm = build_in_pq(0, 1, n - 1, 0)
                _, cBn = build_in_pq(0, 1, n, 0)
                dBn, aBn = check_curved_undirected(f"b{n}", *cBn, w)
                mBn = (min(aBn.values()) + max(aBn.values())) / 2.0
                stn, dfn, _ = compute_mor_exact_stable(*cR, dR, aR, *cBn, dBn, aBn, max_len=8, alex_weights=w)
                assert all(dd2 >= 6 for dd2, _ in dfn)
                pn = centered_poly(stn, mR, mBn)
                assert list(pn.keys()) == [d0]
                fac = chi_n(n) if w_name == "w_H" else sp.Integer(n)
                assert sp.expand(pn[d0] - fac * f1) == 0
                # Check (psi_n)_* rank == 0 explicitly for n <= 3
                psi_str = ""
                if n <= 3:
                    (pd2, paw), st_psi = m04.check_induced_map_rank(cR, cB1, cBm, m05.build_psi_n(n), w, max_len=8)
                    rk_psi = sum(r for (d2, _), (_, _, r) in st_psi.items() if d2 <= 4)
                    assert rk_psi == 0 and pd2 == 2
                    psi_str = f" | rk(psi_{n}_*)={rk_psi} (d2_shift={pd2}, a_shift={paw})"
                print(f"  OK [{w_name}] {p}/{q}, n={n}: d={d0:g}, factor={'chi_'+str(n) if w_name=='w_H' else n}{psi_str}")

    print("\nALL VERIFICATION ASSERTIONS PASSED (EXIT = 0)!")


if __name__ == "__main__":
    main()
