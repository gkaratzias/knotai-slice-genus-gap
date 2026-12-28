"""Explore exact half-widths and u-polynomials for:
1. r_X(s) (v_s != v_w) for m = 1, 2, 3 (identity, cyclic, Jordan, non-split irred)
2. i_n(s; P) (+) i_n(s; Q) (v_s != v_w) for n = 1, 2, 3, 4
3. i_n(s; P) (+) i_n(s; Q) (v_s == v_w) for n = 1, 2, 3, 4 and multiple slopes s
"""
from __future__ import annotations

import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed


def exact_u_dict(mod1, mod2, w, max_len=16):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    m1 = Fraction(min(a1.values()) + max(a1.values()), 2)
    m2 = Fraction(min(a2.values()) + max(a2.values()), 2)
    st, _, _ = compute_mor_exact_stable(
        *mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w
    )
    out: Counter[Fraction] = Counter()
    shift = m1 - m2
    for (_dd2, awv), mult in st.items():
        out[Fraction(awv) + shift] += int(mult)
    return dict(out)


def fmt_u(ud):
    return " + ".join(f"{m}*u^{a}" for a, m in sorted(ud.items()))


def det(pq, s):
    return abs(pq[0] * s[1] - pq[1] * s[0])


def main():
    w_H = (1, -1, -1, 1)
    vw = VW[w_H]
    print(f"w_H = {w_H}, VW[w_H] = {vw}, vec2(0,1) = {vec2(0,1)}, vec2(1,0) = {vec2(1,0)}, vec2(1,1) = {vec2(1,1)}")

    print("\n=== EXPLORE 1: i_n(s; P) (+) i_n(s; Q) with v_s == v_w ===")
    for s in [(0, 1), (2, 1), (-2, 1), (2, 3)]:
        print(f"\nSlope s = {s[0]}/{s[1]} (vec2={vec2(*s)}, vs==vw: {vec2(*s)==vw}):")
        for n in (1, 2, 3):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (3, 4), (2, 5)]:
                if pq == s or vec2(*pq) == vw:
                    continue
                rpq = build_r_pq_fixed(*pq)
                uP = exact_u_dict(rpq, cP, w_H, max_len=14)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=14)
                hw = max(max(uP.keys()), max(uQ.keys()))
                d = det(pq, s)
                print(
                    f"  n={n}, pq={pq[0]:2d}/{pq[1]}: |p|={abs(pq[0])}, |q|={abs(pq[1])}, "
                    f"det={d:2d}, hw={str(hw):>3s}, |p|+2n={abs(pq[0])+2*n:2d}, |q|+2n={abs(pq[1])+2*n:2d}, "
                    f"det+2n={d+2*n:2d}, rk={sum(uP.values())+sum(uQ.values()):3d}"
                )

    print("\n=== EXPLORE 2: i_n(s; P) (+) i_n(s; Q) with v_s != v_w ===")
    for s in [(1, 0), (1, 1), (-1, 2)]:
        print(f"\nSlope s = {s[0]}/{s[1]} (vec2={vec2(*s)}, vs==vw: {vec2(*s)==vw}):")
        for n in (1, 2, 3):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 1), (1, 4)]:
                if pq == s or vec2(*pq) == vw:
                    continue
                rpq = build_r_pq_fixed(*pq)
                uP = exact_u_dict(rpq, cP, w_H, max_len=14)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=14)
                hw = max(max(uP.keys()), max(uQ.keys()))
                d = det(pq, s)
                diff = hw - d
                if diff != 1 or n == 1:
                    print(
                        f"  n={n}, pq={pq[0]:2d}/{pq[1]}: det={d:2d}, hw={str(hw):>3s}, hw-det={diff}, "
                        f"rk={sum(uP.values())+sum(uQ.values()):3d}"
                    )
            else:
                print(f"  n={n}: checked all probes (see any diff != 1 above)")

    print("\n=== EXPLORE 3: r(s) with v_s != v_w (check exact hw - det) ===")
    for s in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2)]:
        rs = build_r_pq_fixed(*s)
        diffs = Counter()
        for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (2, 5)]:
            if pq == s or vec2(*pq) == vw:
                continue
            rpq = build_r_pq_fixed(*pq)
            ud = exact_u_dict(rpq, rs, w_H, max_len=12)
            hw = max(ud.keys())
            d = det(pq, s)
            diffs[hw - d] += 1
            if hw != d:
                print(f"  DIFF: s={s}, pq={pq}, det={d}, hw={hw}, u={fmt_u(ud)}")
        print(f"  s={s[0]}/{s[1]}: (hw - det) counts = {dict(diffs)}")


if __name__ == "__main__":
    main()
