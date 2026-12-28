"""Check the exact u-parity of HF(i_1(1/1), i_1(1/1)) in w_D = (1, -1, 1, -1)
and compare against HF(r(0/1), r(1/0)), HF(r(0/1), i_1(1/1)), HF(r(1/0), i_1(1/1))!
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed


def show(label, c1, d1, a1, c2, d2, a2, w):
    st, df, _ = compute_mor_exact_stable(*c1, d1, a1, *c2, d2, a2, max_len=10, alex_weights=w)
    assert all(dd2 >= 8 for dd2, _ in df), df
    m1 = (min(a1.values()) + max(a1.values())) / 2.0
    m2 = (min(a2.values()) + max(a2.values())) / 2.0
    by = {}
    for (dd2, aw), cnt in st.items():
        if cnt:
            by.setdefault(dd2 / 2.0, {})[aw - (m2 - m1)] = cnt
    pars = sorted({int(round(a)) % 2 for d in by.values() for a in d})
    print(f"  {label:28s}: u_mod_2={pars} | by_delta={ {k: dict(sorted(v.items())) for k, v in sorted(by.items())} }")
    return pars


def main():
    w_D = (1, -1, 1, -1)
    r01 = build_r_pq_fixed(0, 1)
    r10 = build_r_pq_fixed(1, 0)
    _, i0 = build_in_pq(1, 1, 1, 0)
    _, i1 = build_in_pq(1, 1, 1, 1)
    d01, a01 = check_curved_undirected("r01", *r01, w_D)
    d10, a10 = check_curved_undirected("r10", *r10, w_D)
    di0, ai0 = check_curved_undirected("i0", *i0, w_D)
    di1, ai1 = check_curved_undirected("i1", *i1, w_D)

    print("=== v_w = D (H x V, s = 1/1) exact centered u-parities ===")
    p_rr = show("r(0/1) x r(1/0)", r01, d01, a01, r10, d10, a10, w_D)
    p_0i = show("r(0/1) x i_1(1/1; P0)", r01, d01, a01, i0, di0, ai0, w_D)
    p_1i = show("r(1/0) x i_1(1/1; P0)", r10, d10, a10, i0, di0, ai0, w_D)
    p_ii0 = show("i_1(1/1; P0) x i_1(1/1; P0)", i0, di0, ai0, i0, di0, ai0, w_D)
    p_ii1 = show("i_1(1/1; P0) x i_1(1/1; P1)", i0, di0, ai0, i1, di1, ai1, w_D)

    print("\n=== CHECK CONSISTENCY OF (a, b) mod 2 IN v_w = D! ===")
    print(f"  r(0/1) x r(1/0) = {p_rr[0]}  (knot requires ALL pairings ≡ {p_rr[0]} mod 2!)")
    print(f"  r(0/1) x u^b i1 ≡ (b + {p_0i[0]}) mod 2  =>  b ≡ {(p_rr[0] - p_0i[0]) % 2} mod 2")
    print(f"  u^a i1 x r(1/0) ≡ (a + {p_1i[0]}) mod 2  =>  a ≡ {(p_rr[0] - p_1i[0]) % 2} mod 2")
    print(f"  u^a i1 x u^b i1 ≡ (a + b + {p_ii0[0]}) mod 2")
    a_req = (p_rr[0] - p_1i[0]) % 2
    b_req = (p_rr[0] - p_0i[0]) % 2
    self_got = (a_req + b_req + p_ii0[0]) % 2
    print(f"  REQUIRED self parity = {p_rr[0]}, GOT = {self_got}  --> CONSISTENT = {self_got == p_rr[0]}!!")

    print("\n=== Also check v_w = H (V x D, s = 0/1)! ===")
    w_H = (1, -1, -1, 1)
    r10H = build_r_pq_fixed(1, 0)
    r11H = build_r_pq_fixed(1, 1)
    _, j0 = build_in_pq(0, 1, 1, 0)
    _, j1 = build_in_pq(0, 1, 1, 1)
    d10H, a10H = check_curved_undirected("r10H", *r10H, w_H)
    d11H, a11H = check_curved_undirected("r11H", *r11H, w_H)
    dj0, aj0 = check_curved_undirected("j0", *j0, w_H)
    dj1, aj1 = check_curved_undirected("j1", *j1, w_H)
    pH_rr = show("r(1/0) x r(1/1)", r10H, d10H, a10H, r11H, d11H, a11H, w_H)
    pH_1i = show("r(1/0) x i_1(0/1; P0)", r10H, d10H, a10H, j0, dj0, aj0, w_H)
    pH_2i = show("r(1/1) x i_1(0/1; P0)", r11H, d11H, a11H, j0, dj0, aj0, w_H)
    pH_ii = show("i_1(0/1; P0) x i_1(0/1; P0)", j0, dj0, aj0, j0, dj0, aj0, w_H)
    aH = (pH_rr[0] - pH_2i[0]) % 2
    bH = (pH_rr[0] - pH_1i[0]) % 2
    selfH = (aH + bH + pH_ii[0]) % 2
    print(f"  v_w = H: a ≡ {aH}, b ≡ {bH} (mod 2) | REQUIRED self={pH_rr[0]}, GOT={selfH} --> CONSISTENT = {selfH == pH_rr[0]}!!")


if __name__ == "__main__":
    main()
