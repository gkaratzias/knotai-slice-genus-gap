"""Verify single-class knot-closure full rank, derivative-jump isolation,
and the universal rank formula rk HF(r(p/q), i_n(s; P)) = 4n * |det(p/q, s)|.

This tests the exact ingredients of the proof that:
  (single-slope conjugation symmetry in Thm 0.9)
  + (gluing Thm 1.13 + knot conjugation symmetry for all p/q in a SINGLE class)
  ==> L_{s_1} = L_{s_2} for ALL slopes s_1, s_2 in HFT(T).
"""
from __future__ import annotations

import math
import sys
from math import gcd
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed


def det(s1, s2):
    return abs(s1[0] * s2[1] - s1[1] * s2[0])


def main():
    # 1. Single-class full column rank (D-class only: p odd, q odd, fixed w=(1,-1,-1,1))
    print("=== 1. Single knot-closure class (D-class: p,q both odd) full rank ===")
    all_s = [(p, q) for q in range(1, 5) for p in range(-4, 5) if gcd(p, q) == 1] + [(1, 0)]
    d_probes = [(p, q) for q in range(1, 20, 2) for p in range(-19, 20, 2) if gcd(p, q) == 1]
    # Remove any probe coinciding with a slope in all_s
    s_set = set(all_s)
    d_probes = [pq for pq in d_probes if pq not in s_set]
    M_d = np.array([[abs(p * qs - q * ps) for ps, qs in all_s] for p, q in d_probes], dtype=float)
    r_d = int(np.linalg.matrix_rank(M_d))
    print(f"  |S|={len(all_s)}, D-class probes={len(d_probes)}, rank={r_d}/{len(all_s)}")
    assert r_d == len(all_s)
    M_dc = np.column_stack([M_d, np.ones(len(d_probes))])
    r_dc = int(np.linalg.matrix_rank(M_dc))
    print(f"  With constant column (|S|+1={len(all_s)+1}): rank={r_dc}/{len(all_s)+1}")
    assert r_dc == len(all_s) + 1

    # Also check V-class only (p odd, q even)
    v_probes = [(p, q) for q in range(2, 20, 2) for p in range(-19, 20, 2) if gcd(p, q) == 1 and (p, q) not in s_set]
    M_v = np.array([[abs(p * qs - q * ps) for ps, qs in all_s] for p, q in v_probes], dtype=float)
    r_v = int(np.linalg.matrix_rank(M_v))
    print(f"  |S|={len(all_s)}, V-class probes={len(v_probes)}, rank={r_v}/{len(all_s)}")
    assert r_v == len(all_s)

    # 2. Numerical check of the exact derivative-jump identity at each slope s_0 in S
    print("\n=== 2. Derivative-jump isolation of each slope s_0 in S ===")
    rng = np.random.default_rng(42)
    alpha = rng.uniform(-3.0, 3.0, size=len(all_s))
    eps = 1e-6

    def F(theta):
        ct, st = math.cos(theta), math.sin(theta)
        return sum(a * abs(ct * qs - st * ps) for a, (ps, qs) in zip(alpha, all_s))

    max_err = 0.0
    for i, (ps0, qs0) in enumerate(all_s):
        th0 = math.atan2(qs0, ps0)
        # Right and left finite-difference derivatives
        df_plus = (F(th0 + eps) - F(th0)) / eps
        df_minus = (F(th0) - F(th0 - eps)) / eps
        jump = df_plus - df_minus
        expected = 2.0 * alpha[i] * math.hypot(ps0, qs0)
        err = abs(jump - expected)
        max_err = max(max_err, err)
        assert err < 1e-4, f"Jump mismatch at {ps0}/{qs0}: {jump} vs {expected}"
    print(f"  Verified derivative jump = 2*alpha_i*hypot(p_i, q_i) at all {len(all_s)} slopes (max_err={max_err:.2e})")

    # 3. Verify rk HF(r(p/q), i_n(s; P)) = 4*n*|det(p/q, s)| for n=1,2,3 (both v_s=v_w and v_s!=v_w)
    print("\n=== 3. Exact rank formula for i_n(s; P) with n=1,2,3 ===")
    w = (1, -1, -1, 1)  # H-class
    vw = VW[w]
    checked = 0
    for s in [(0, 1), (1, 0), (1, 1)]:
        vs_eq = (vec2(*s) == vw)
        for n in (1, 2, 3):
            _, cP = build_in_pq(s[0], s[1], n, 0)
            d2, a2 = check_curved_undirected("i", *cP, w)
            m2 = (min(a2.values()) + max(a2.values())) / 2.0
            a2c = {k: int(round(v - m2)) for k, v in a2.items()}
            for pq in [(1, 1), (3, 1), (1, 2)]:
                if pq == s or vec2(*pq) == vw:
                    continue
                rpq = build_r_pq_fixed(*pq)
                d1, a1 = check_curved_undirected("r", *rpq, w)
                m1 = (min(a1.values()) + max(a1.values())) / 2.0
                a1c = {k: int(round(v - m1)) for k, v in a1.items()}
                stable, diff1, diff2 = compute_mor_exact_stable(*rpq, d1, a1c, *cP, d2, a2c, max_len=10, alex_weights=w)
                rk = sum(stable.values())
                expected = 4 * n * det(pq, s)
                assert rk == expected, f"Mismatch s={s}, n={n}, pq={pq}: rk={rk}, expected={expected}"
                checked += 1
                print(f"  s={s[0]}/{s[1]} (vs==vw:{vs_eq}) n={n} pq={pq[0]}/{pq[1]}: det={det(pq,s)}, rk={rk} == {expected}")
    print(f"  Verified {checked}/{checked} exact i_n rank checks (including n=3)!")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
