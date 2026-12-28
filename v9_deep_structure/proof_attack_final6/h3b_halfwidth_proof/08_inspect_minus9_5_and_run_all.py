"""Inspect -9/5 (where hw(b_1) != hw_r + 2!) and also run Tests 2, 3, 4, 5
to see EXACTLY what happens for all 5 H3b identities!
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))
sys.path.insert(0, str(HERE))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import build_bn, build_dn
from verify_exact_dichotomy import VW
from verify_lemma_B_and_det2 import check_curved_undirected

import importlib.util
spec = importlib.util.spec_from_file_location("v07", HERE / "07_verify_true_h3b.py")
v07 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v07)

build_r_pq_safe = v07.build_r_pq_safe
exact_u_dict = v07.exact_u_dict
hw_of_r = v07.hw_of_r
gamma02_map_to_10 = v07.gamma02_map_to_10
gamma02_map_to_01 = v07.gamma02_map_to_01
apply_g = v07.apply_g
check_r_local_system_builder = v07.check_r_local_system_builder


def main():
    w_H = (1, -1, -1, 1)

    print("=== CHECK 1: hw(HF(r(p/q), b_1)) vs hw_r(p/q) + 2 AND vs max_a - min_a ===")
    b1 = build_bn(1)
    d1 = build_dn(1)
    _, cP0 = build_in_pq(0, 1, 1, 0)
    _, cQ0 = build_in_pq(0, 1, 1, 1)
    diffs = []
    for p in range(-9, 10, 2):
        for q in range(0, 10):
            if math.gcd(abs(p), q) != 1:
                continue
            rpq = build_r_pq_safe(p, q)
            _, a = check_curved_undirected("r", *rpq, w_H)
            hw_r = Fraction(max(a.values()) - min(a.values()), 2)
            ud_b1 = exact_u_dict(rpq, b1, w_H, max_len=12)
            ud_d1 = exact_u_dict(rpq, d1, w_H, max_len=12)
            hw_b1 = max(ud_b1.keys())
            hw_d1 = max(ud_d1.keys())
            uP = exact_u_dict(rpq, cP0, w_H, max_len=12)
            uQ = exact_u_dict(rpq, cQ0, w_H, max_len=12)
            hw_i1 = max(max(uP.keys()), max(uQ.keys()))
            if hw_b1 != hw_r + 2 or hw_i1 != hw_r + 2:
                diffs.append((p, q, hw_r, hw_b1, hw_d1, hw_i1))
                print(f"  DIFF r({p:2d}/{q}): hw_r={hw_r}, hw_b1={hw_b1}, hw_d1={hw_d1}, hw_i1(0/1)={hw_i1}")
                print(f"    b1={dict(sorted((int(k),v) for k,v in ud_b1.items()))}")
                print(f"    d1={dict(sorted((int(k),v) for k,v in ud_d1.items()))}")
                # Check D_{p/q}(u) = b1 / (u + u^-1)^2
    print(f"  Total diffs out of all |p|<=9, q<=9: {len(diffs)}")
    print("  NOTE: Check exact D_{p/q}(u) = HF(r(p/q), b_1) / V_t^2 for -9/5!")
    # Notice -9/5 vs 9/5!
    for p, q in [(-9, 5), (9, 5), (-7, 5), (7, 5), (-5, 3), (5, 3), (-9, 4), (9, 4)]:
        rpq = build_r_pq_safe(p, q)
        hw_r = hw_of_r(p, q, w_H)
        hw_b1 = max(exact_u_dict(rpq, b1, w_H, max_len=12).keys())
        hw_d1 = max(exact_u_dict(rpq, d1, w_H, max_len=12).keys())
        print(f"  r({p:2d}/{q}): hw_r={hw_r}, hw_b1={hw_b1}, hw_d1={hw_d1}")

    print("\n=== TEST 2: Local system X invariance (m = 1, 2, 3) ===")
    mats = [
        ("I_1", [[1]]),
        ("I_2", [[1, 0], [0, 1]]),
        ("X_2_jord", [[1, 1], [0, 1]]),
        ("X_2_cyc", [[0, 1], [1, 1]]),
        ("X_3_jord", [[1, 1, 0], [0, 1, 1], [0, 0, 1]]),
        ("X_3_irred", [[0, 0, 1], [1, 0, 1], [0, 1, 0]]),
    ]
    t2_cnt = 0
    for s in [(1, 0), (1, 1), (1, 2), (3, 2)]:
        rs_base = build_r_pq_safe(*s)
        for pq in [(1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 4)]:
            if pq == s:
                continue
            rpq = build_r_pq_safe(*pq)
            u_base = exact_u_dict(rpq, rs_base, w_H, max_len=12)
            for mname, X in mats:
                m = len(X)
                rs_x = rs_base if m == 1 else check_r_local_system_builder(s[0], s[1], X)
                u_x = exact_u_dict(rpq, rs_x, w_H, max_len=12)
                expected = {a: mult * m for a, mult in u_base.items()}
                assert u_x == expected, f"FAIL X={mname} for pq={pq}, s={s}"
                t2_cnt += 1
    print(f"  PASS: {t2_cnt}/{t2_cnt} pairs (m=1,2,3 incl. Jordan & non-split irred)!")

    print("\n=== TEST 3: Gamma_0(2) law for hw(HF(r(p/q), r(s))) = hw_r(g(p/q)) ===")
    t3_cnt = 0
    for s in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (3, 4), (5, 2), (1, 3), (-1, 3)]:
        g = gamma02_map_to_10(s)
        rs = build_r_pq_safe(*s)
        for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (3, 4)]:
            if pq == s:
                continue
            pq_p = apply_g(g, pq)
            hw_actual = max(exact_u_dict(build_r_pq_safe(*pq), rs, w_H, max_len=12).keys())
            hw_pred = hw_of_r(*pq_p, w_H)
            assert hw_actual == hw_pred, f"FAIL s={s}, pq={pq}, pq'={pq_p}: actual={hw_actual}, pred={hw_pred}"
            t3_cnt += 1
    print(f"  PASS: {t3_cnt}/{t3_cnt} pairs!")

    print("\n=== TEST 4: v_s != v_w: HF(r(p/q), i_n(s; P) (+) i_n(s; Q)) vs 2n(u+u^-1)HF(r(p/q), r(s)) ===")
    t4_cnt = 0
    t4_hw_ok = 0
    t4_poly_mismatch = 0
    for s in [(1, 0), (1, 1), (1, 2), (-1, 2), (3, 2)]:
        rs = build_r_pq_safe(*s)
        for n in (1, 2, 3, 4):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 4)]:
                if pq == s:
                    continue
                if n == 4 and (abs(pq[0]) + abs(pq[1]) > 4 or abs(s[0]) + abs(s[1]) > 3):
                    continue
                rpq = build_r_pq_safe(*pq)
                uP = exact_u_dict(rpq, cP, w_H, max_len=12)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=12)
                u_r = exact_u_dict(rpq, rs, w_H, max_len=12)
                hw_in = max(max(uP.keys()), max(uQ.keys()))
                hw_r_pair = max(u_r.keys())
                pair = Counter(uP)
                for a, m in uQ.items():
                    pair[a] += m
                pred = Counter()
                for a, m in u_r.items():
                    pred[a + 1] += 2 * n * m
                    pred[a - 1] += 2 * n * m
                assert hw_in == hw_r_pair + 1, f"FAIL hw: s={s}, n={n}, pq={pq}: {hw_in} != {hw_r_pair+1}"
                t4_hw_ok += 1
                if dict(pair) != dict(pred):
                    t4_poly_mismatch += 1
                    if t4_poly_mismatch <= 3:
                        print(f"  POLY MISMATCH s={s}, n={n}, pq={pq}: pair={dict(sorted(pair.items()))}, pred={dict(sorted(pred.items()))}")
                t4_cnt += 1
    print(f"  PASS hw == hw_r(g(p/q)) + 1: {t4_hw_ok}/{t4_cnt}!")
    print(f"  Exact poly == 2n(u+u^-1)u_r: {t4_cnt - t4_poly_mismatch}/{t4_cnt}!")

    print("\n=== TEST 5: v_s == v_w: hw(HF(r(p/q), i_n(s; P) (+) i_n(s; Q))) == hw_r(g(p/q)) + 2n ===")
    t5_cnt = 0
    for s in [(0, 1), (2, 1), (-2, 1), (2, 3)]:
        g = gamma02_map_to_01(s)
        for n in (1, 2, 3, 4):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            _, cQ = build_in_pq(s[0], s[1], n, 1)
            for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (3, 4)]:
                if n == 4 and (abs(pq[0]) + abs(pq[1]) > 4 or abs(s[0]) + abs(s[1]) > 3):
                    continue
                rpq = build_r_pq_safe(*pq)
                uP = exact_u_dict(rpq, cP, w_H, max_len=12)
                uQ = exact_u_dict(rpq, cQ, w_H, max_len=12)
                hw_in = max(max(uP.keys()), max(uQ.keys()))
                pq_p = apply_g(g, pq)
                hw_pred = hw_of_r(*pq_p, w_H) + 2 * n
                assert hw_in == hw_pred, f"FAIL v_s==v_w: s={s}, n={n}, pq={pq}, pq'={pq_p}: actual={hw_in}, pred={hw_pred}"
                t5_cnt += 1
    print(f"  PASS: {t5_cnt}/{t5_cnt} pairs (n=1,2,3,4, incl. s=2/3)!")


if __name__ == "__main__":
    main()
