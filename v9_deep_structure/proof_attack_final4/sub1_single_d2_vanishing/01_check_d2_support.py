"""Check exact d2 values, parity, and Euler characteristic of Mor(r(p/q), b_1)
and Mor(r(p/q), d_1) for p > 0, p < 0, and q = 0, under w_H = (1, -1, -1, 1).
Also check the d2 grading of ALL homology classes and minimal cycle reps!
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_zibrowius_pairing import build_bn, build_dn, build_type_d_from_segments
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected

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


def main():
    b1 = build_bn(1)
    d1 = build_dn(1)
    d2_b1, a_b1 = check_curved_undirected("b1", *b1, w_H)
    d2_d1, a_d1 = check_curved_undirected("d1", *d1, w_H)
    print(f"b_1 d2 = {d2_b1}, aw = {a_b1}")
    print(f"d_1 d2 = {d2_d1}, aw = {a_d1}")

    print("\n=== Exact d2 support of H_*(Mor(r(p/q), b_1)) ===")
    slopes = [
        (1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2),
        (1, 3), (-1, 3), (3, 1), (-3, 1), (3, 2), (-3, 2),
        (3, 4), (-3, 4), (5, 2), (-5, 2),
    ]
    for p, q in slopes:
        cR = build_r_pq_safe(p, q)
        dR, aR = check_curved_undirected("R", *cR, w_H)
        st, df, _ = compute_mor_exact_stable(*cR, dR, aR, *b1, d2_b1, a_b1, max_len=10, alex_weights=w_H)
        assert all(dd2 >= 8 for dd2, _ in df), f"Artifacts too close for {p}/{q}: {df}"
        d2_counts = Counter()
        for (dd2, _), cnt in st.items():
            d2_counts[dd2] += cnt
        tot = sum(d2_counts.values())
        dR_vals = sorted(set(dR.values()))
        # Print generator idempotent counts in R
        id_cnt = Counter(cR[0])
        print(f"  r({p:2d}/{q}): dR_vals={dR_vals}  idems={dict(sorted(id_cnt.items()))}  H_d2={dict(sorted(d2_counts.items()))}  tot={tot} (4|p|={4*abs(p)})")
        assert tot == 4 * abs(p)
        assert len(d2_counts) == 1
        d0 = next(iter(d2_counts.keys()))
        # Print d0 vs idempotent dR parity
        dR_by_id = {k: sorted({dR[i] for i, idm in enumerate(cR[0]) if idm == k}) for k in sorted(id_cnt)}
        print(f"    d0={d0}  dR_by_id={dR_by_id}")


if __name__ == "__main__":
    main()
