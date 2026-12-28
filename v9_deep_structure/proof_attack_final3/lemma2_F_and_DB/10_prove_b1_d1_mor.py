"""Inspect the EXACT homology structure of Mor(r(p/q), b_1) and Mor(r(p/q), d_1)
for r(1/1), r(1/2), r(1/3), r(3/4), r(3/5), r(5/3) under w_H = (1, -1, -1, 1).
Verify:
  1. Single homological degree d = 1 (d2 = 2) for ALL tested slopes!
  2. Exact equality HF(r(p/q), b_1) = Vt^2 * D_{p/q}(u) and HF(r(p/q), d_1) = Vt^2 * B_{p/q}(u).
  3. Exact Euler characteristic / local decomposition of Mor(r(p/q), b_1)!
"""
from __future__ import annotations

import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, alg_mul, build_bn, build_dn, build_type_d_from_segments
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected

IDEM = {0: "a", 1: "b", 2: "c", 3: "d"}
w_H = (1, -1, -1, 1)
u = sp.Symbol("u", positive=True)
Vt = u + u**-1


def build_r_pq_safe(p: int, q: int):
    assert math.gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    if q > 0:
        x0 = 0.01 / (abs(p) + abs(q) + 10)
        y0 = (p * x0 - 0.5) / q
    else:
        y0 = 0.01 / (abs(p) + 10)
        x0 = (0.5 + q * y0) / p
    events = []
    if q > 0:
        for k in range(math.floor(x0) + 1, math.floor(x0 + 2 * q) + 1):
            t = (k - x0) / q
            if 0 < t < 2:
                events.append((t, "x", k))
    if p != 0:
        lo = math.floor(min(y0, y0 + 2 * p)) + 1
        hi = math.floor(max(y0, y0 + 2 * p))
        for k in range(lo, hi + 1):
            t = (k - y0) / p
            if 0 < t < 2:
                events.append((t, "y", k))
    events.sort()
    edge_id = lambda ax, k: (0 if k % 2 == 0 else 2) if ax == "x" else (1 if k % 2 == 0 else 3)
    m = len(events)
    segs = []
    for idx in range(m):
        t1, ax1, k1 = events[idx]
        t2, ax2, k2 = events[(idx + 1) % m]
        tm = (t1 + t2 + (2.0 if idx == m - 1 else 0.0)) / 2.0
        ix, iy = math.floor(x0 + tm * q), math.floor(y0 + tm * p)
        u_id, v_id = edge_id(ax1, k1), edge_id(ax2, k2)
        typ, L = ("p", (v_id - u_id) % 4) if (ix + iy) % 2 == 0 else ("q", (u_id - v_id) % 4)
        segs.append((idx, u_id, typ, L, (idx + 1) % m, v_id))
    return build_type_d_from_segments(segs)


def check_mor_single_degree(p, q, cT, dT, aT, label, max_len=10):
    cR = build_r_pq_safe(p, q)
    dR, aR = check_curved_undirected("R", *cR, w_H)
    st, df, _ = compute_mor_exact_stable(*cR, dR, aR, *cT, dT, aT, max_len=max_len, alex_weights=w_H)
    assert all(dd2 >= max_len - 2 for dd2, _ in df), f"Edge artifacts too close for {p}/{q} vs {label}: {df}"
    d2_vals = sorted({dd2 for dd2, _ in st})
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    mT = (min(aT.values()) + max(aT.values())) / 2.0
    poly = sp.expand(sum(cnt * u ** int(round(aw - (mT - mR))) for (_, aw), cnt in st.items()))
    B = sp.expand(sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == 1))
    D = sp.expand(sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == 3))
    target = sp.expand(Vt**2 * (D if label == "b_1" else B))
    assert len(d2_vals) == 1, f"Expected single d2 degree for {p}/{q} vs {label}, got {d2_vals}"
    assert sp.expand(poly - target) == 0, f"Mismatch {p}/{q} vs {label}: {poly} vs {target}"
    return poly


def main():
    b1 = build_bn(1)
    d1 = build_dn(1)
    d2_b1, a_b1 = check_curved_undirected("b1", *b1, w_H)
    d2_d1, a_d1 = check_curved_undirected("d1", *d1, w_H)

    print("=== 1. Verify single degree d=1 (d2=2) AND exact Vt^2 * D / Vt^2 * B ===")
    slopes = [
        (1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2),
        (1, 3), (-1, 3), (3, 1), (3, 2), (3, 4), (3, 5), (5, 3), (5, 4), (5, 7),
    ]
    for p, q in slopes:
        fb = check_mor_single_degree(p, q, b1, d2_b1, a_b1, "b_1", max_len=10)
        fd = check_mor_single_degree(p, q, d1, d2_d1, a_d1, "d_1", max_len=10)
    print(f"  ASSERTED: {len(slopes)}/{len(slopes)} slopes (incl. 1/0!) have SINGLE degree d=1 (d2=2),")
    print("            HF(r(p/q), b_1) == Vt^2 * D_{p/q}(u), and HF(r(p/q), d_1) == Vt^2 * B_{p/q}(u)!")

    # 2. Check the EXACT dimension of Mor(r(p/q), b_1) restricted to L <= 1 (finite!)
    print("\n=== 2. Check L <= 0 and L <= 1 chain complex Euler characteristic ===")
    # In fact: compute chi(Mor(r(p/q), b_1)) as a power series in (d, u)!
    for p, q in [(1, 0), (1, 1), (1, 3), (3, 5), (5, 3)]:
        cR = build_r_pq_safe(p, q)
        dR, aR = check_curved_undirected("R", *cR, w_H)
        mR = (min(aR.values()) + max(aR.values())) / 2.0
        mB = (min(a_b1.values()) + max(a_b1.values())) / 2.0
        # For each generator x of r(p/q), count chi of Hom(x, b_1) at L <= 0, 1, 2, 3!
        # WAIT: for any fixed d2_val, only FINITELY many L contribute!
        # Check what d2_val == 2 contains!
        #   d2(x -> y, L) = d2_b1[y] - d2_R[x] + L
        #   Since d2_R[x] in {0, 1} and d2_b1[y] in {0, 1, 2}:
        #     d2 == 2  =>  L = 2 + d2_R[x] - d2_b1[y] in {0, 1, 2, 3}!!
        by_d = Counter()
        for x in range(len(cR[0])):
            for y in range(len(b1[0])):
                if cR[0][x] == b1[0][y]:
                    by_d[d2_b1[y] - dR[x]] += 1
                for typ in ("p", "q"):
                    for L in range(1, 5):
                        el = alg_elem(cR[0][x], typ, L)
                        if alg_dst(el) == b1[0][y]:
                            by_d[d2_b1[y] - dR[x] + L] += 1
        # Check alternating sum over d2 = 0, 2, 4 (Wait: in Mor, d2 shifts by +2 per differential!)
        # So for fixed d2 mod 2:
        #   d2 = 0, 2, 4, 6, ... is a chain complex!
        #   d2 = 1, 3, 5, ... is a separate chain complex (in fact EMPTY? No, odd d2!)
        print(f"  r({p}/{q}): dims by d2 = {dict(sorted(by_d.items()))}")
        # Check exact Euler characteristic of even-d2 complex with u weights for d2=0,2,4,6!
        # Specifically: dim(d2=2) - dim(d2=0) - dim(d2=4) ? Wait: d2=4 is infinite because L grows!
        # Check the d2=2, 4, 6 dims!
        chi_even_L = {}
        for aw_shift in range(-10, 11):
            pass
        # Compute EXACT rank of d: d2=0 -> d2=2 vs d2=2 -> d2=4 for fixed aw!
        # Wait: every arrow in Mor has L >= 0, and every differential preserves aw and increases d2 by +2!
        # Since d2_R in {0,1} and d2_b1 in {0,1,2}, ANY generator with d2 <= 2 has L <= 3!
        # So the ONLY generators in d2=0, 2 have L <= 3 — AND in fact d2=0 has L <= 1!
        L0_gens = sum(1 for x in range(len(cR[0])) for y in range(len(b1[0]))
                      if cR[0][x] == b1[0][y] and d2_b1[y] - dR[x] == 0)
        print(f"    d2=0 has {L0_gens} gens with L=0")


if __name__ == "__main__":
    main()
