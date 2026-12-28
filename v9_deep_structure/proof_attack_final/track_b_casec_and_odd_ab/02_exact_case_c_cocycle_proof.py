"""Inspect the EXACT A_w grading of the 4 minimal-intersection blocks
between i_1(0/1; {2,3}) and i_1(2/1; {2,3}) vs i_1(2/1; {1,4}),
and compare with r(0/1) vs r(2/1) (which has 4 = 2 * det(0/1, 2/1) points!).

Also verify the exact pairing formula:
    HF(r(0/1), r(2k/q)) for k=1..3, q=1,3,5, w=(1,-1,1,-1) and w=(1,1,-1,-1).
"""
from __future__ import annotations

import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import alg_alex, alg_dst, alg_mul
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed
from verify_exact_dichotomy import VW, vec2, exact_profile, fmt_shape


def check_r_r_shape():
    print("=== 1. Exact HF(r(0/1), r(p/q)) for even p (Case C slopes, v_1=v_2=(1,0)) ===")
    r0 = build_r_pq_fixed(0, 1)
    for p, q in [(2, 1), (4, 1), (6, 1), (2, 3), (4, 3), (2, 5)]:
        rp = build_r_pq_fixed(p, q)
        for w in [(1, -1, 1, -1), (1, 1, -1, -1)]:
            dr0, ar0 = check_curved_undirected("r0", *r0, w)
            drp, arp = check_curved_undirected("rp", *rp, w)
            _, _, u, _, _ = exact_profile(r0, dr0, ar0, rp, drp, arp, w, max_len=8)
            print(f"  0/1 vs {p}/{q} (det={p}) w={w}: {fmt_shape(u)}")


def check_length_zero_and_one_in_mor(label, c1, c2, w):
    id1, df1 = c1
    id2, df2 = c2
    d1, a1 = check_curved_undirected("c1", id1, df1, w)
    d2, a2 = check_curved_undirected("c2", id2, df2, w)
    st, df, _ = compute_mor_exact_stable(id1, df1, d1, a1, id2, df2, d2, a2, max_len=8, alex_weights=w)
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    # Show total rank and A_w distribution
    u_dist = Counter()
    for (dd2, aw), cnt in st.items():
        if cnt:
            u_dist[int(round(aw - (m2 - m1)))] += cnt
    print(f"  {label:38s}: rk={sum(u_dist.values()):2d}, u={dict(sorted(u_dist.items()))}")
    # Also check how many generators of (c1, c2) share each idempotent (a,b,c,d)!
    names = ["a", "b", "c", "d"]
    l1 = list(id1.values()) if isinstance(id1, dict) else list(id1)
    l2 = list(id2.values()) if isinstance(id2, dict) else list(id2)
    i1c = Counter(l1)
    i2c = Counter(l2)
    print(f"    idem1={ {names[k]: i1c[k] for k in range(4)} }, idem2={ {names[k]: i2c[k] for k in range(4)} }")
    # Check A_w distribution split by idempotent!
    for idx in range(4):
        if i1c[idx] and i2c[idx]:
            a1_i = Counter(a1[g] - m1 for g in a1 if (id1[g] if isinstance(id1, dict) else id1[g]) == idx)
            a2_i = Counter(a2[g] - m2 for g in a2 if (id2[g] if isinstance(id2, dict) else id2[g]) == idx)
            # Compute convolution a2_i - a1_i (length-0 morphisms!)
            conv = Counter()
            for x1, c_1 in a1_i.items():
                for x2, c_2 in a2_i.items():
                    conv[x2 - x1] += c_1 * c_2
            if conv:
                print(f"    len-0 at idem {names[idx]}: a1={dict(sorted(a1_i.items()))} a2={dict(sorted(a2_i.items()))} -> diff={dict(sorted(conv.items()))}")


def main():
    check_r_r_shape()
    print("\n=== 2. Idempotent & length-0 A_w structure for C(2) Case C (0/1 vs 2/1, w=(1,-1,1,-1)) ===")
    w = (1, -1, 1, -1)
    r0 = build_r_pq_fixed(0, 1)
    r2 = build_r_pq_fixed(2, 1)
    _, b1 = build_in_pq(0, 1, 1, 0)
    _, qA = build_in_pq(2, 1, 1, 0)
    _, qB = build_in_pq(2, 1, 1, 1)
    check_length_zero_and_one_in_mor("r(0/1) vs r(2/1)", r0, r2, w)
    check_length_zero_and_one_in_mor("r(0/1) vs i_1(2/1; {2,3})", r0, qA, w)
    check_length_zero_and_one_in_mor("r(0/1) vs i_1(2/1; {1,4})", r0, qB, w)
    check_length_zero_and_one_in_mor("i_1(0/1; {2,3}) vs i_1(2/1; {2,3})", b1, qA, w)
    check_length_zero_and_one_in_mor("i_1(0/1; {2,3}) vs i_1(2/1; {1,4})", b1, qB, w)


if __name__ == "__main__":
    main()
