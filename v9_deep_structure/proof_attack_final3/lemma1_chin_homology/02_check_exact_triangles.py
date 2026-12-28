"""Check exact H_*(Mor(b_1, b_n)) and H_*(Mor(b_n, b_1)) and H_*(Mor(b_1, b_1))
under w_H and w_D to discover exact triangles / morphisms involving b_n!
Also check the exact subcomplex / quotient structure of Mor(r(1/1), b_2).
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
from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, alg_mul
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed

u = sp.Symbol("u", positive=True)
IDEM_NAME = {0: "a", 1: "b", 2: "c", 3: "d"}


def fmt_hom(st, m1, m2):
    by_d = defaultdict(lambda: sp.Integer(0))
    for (dd2, aw), cnt in st.items():
        if cnt:
            by_d[dd2 / 2.0] += sp.Integer(cnt) * u ** sp.Rational(aw - (m2 - m1)).limit_denominator(2)
    return {d: sp.expand(v) for d, v in sorted(by_d.items())}


def main():
    for w_name, w in [("w_H", (1, -1, -1, 1)), ("w_D", (1, -1, 1, -1))]:
        print(f"\n================ {w_name} ================")
        _, cB1 = build_in_pq(0, 1, 1, 0)
        dB1, aB1 = check_curved_undirected("b1", *cB1, w)
        mB1 = (min(aB1.values()) + max(aB1.values())) / 2.0

        for n in (1, 2, 3):
            _, cBn = build_in_pq(0, 1, n, 0)
            dBn, aBn = check_curved_undirected(f"b{n}", *cBn, w)
            mBn = (min(aBn.values()) + max(aBn.values())) / 2.0
            st, df, _ = compute_mor_exact_stable(*cB1, dB1, aB1, *cBn, dBn, aBn, max_len=8, alex_weights=w)
            print(f"  Mor(b_1, b_{n}): {fmt_hom(st, mB1, mBn)}")

        # Also check Mor(b_2, b_1)
        _, cB2 = build_in_pq(0, 1, 2, 0)
        dB2, aB2 = check_curved_undirected("b2", *cB2, w)
        mB2 = (min(aB2.values()) + max(aB2.values())) / 2.0
        st, df, _ = compute_mor_exact_stable(*cB2, dB2, aB2, *cB1, dB1, aB1, max_len=8, alex_weights=w)
        print(f"  Mor(b_2, b_1): {fmt_hom(st, mB2, mB1)}")

        # Check Mor(r(0/1), b_n)!!
        cR0 = build_r_pq_fixed(0, 1)
        try:
            dR0, aR0 = check_curved_undirected("r(0/1)", *cR0, w)
            mR0 = (min(aR0.values()) + max(aR0.values())) / 2.0
            for n in (1, 2, 3):
                _, cBn = build_in_pq(0, 1, n, 0)
                dBn, aBn = check_curved_undirected(f"b{n}", *cBn, w)
                mBn = (min(aBn.values()) + max(aBn.values())) / 2.0
                st, df, _ = compute_mor_exact_stable(*cR0, dR0, aR0, *cBn, dBn, aBn, max_len=8, alex_weights=w)
                print(f"  Mor(r(0/1), b_{n}): {fmt_hom(st, mR0, mBn)}")
        except AssertionError as e:
            print(f"  r(0/1) not gradable under {w_name}: {e}")

        # Check Mor(b_1, d_1)
        _, cD1 = build_in_pq(0, 1, 1, 1)
        dD1, aD1 = check_curved_undirected("d1", *cD1, w)
        mD1 = (min(aD1.values()) + max(aD1.values())) / 2.0
        st, df, _ = compute_mor_exact_stable(*cB1, dB1, aB1, *cD1, dD1, aD1, max_len=8, alex_weights=w)
        print(f"  Mor(b_1, d_1): {fmt_hom(st, mB1, mD1)}")


if __name__ == "__main__":
    main()
