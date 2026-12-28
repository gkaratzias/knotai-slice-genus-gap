"""Verify the EXACT closed-form formula for hw_r(p/q) under w_H = (1,-1,-1,1):
For p odd > 0, q >= 0, gcd(p, q) = 1:
  q = k*p + r (k >= 0, 0 <= r < p)
  hw_r(p/q) = 0 if q == 0 else k + min(r, p + 1 - r)
AND check the shocking corollary:
  hw(HF(r(p/(p-1)), r(1/0))) == 2 for ALL odd p >= 3!
  hw(HF(r(p/(p+1)), r(1/0))) == 2 for ALL odd p >= 1!
AND check the exact Alexander polynomial of HF(r(p/q), r(1/0)) for q = p-1, p+1!
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_zibrowius_pairing import build_type_d_from_segments
from verify_all_mor import compute_mor_exact_stable
from verify_lemma_B_and_det2 import check_curved_undirected


def build_r_pq_safe(p: int, q: int):
    """Exact straight-line model of r(p/q) without the strict 1e-3 assert issue for large p, q."""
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


def predicted_hw_r(p: int, q: int) -> int:
    p, q = abs(p), abs(q)
    assert math.gcd(p, q) == 1 and p % 2 == 1
    if q == 0:
        return 0
    k, r = divmod(q, p)
    return k + min(r, p + 1 - r)


def exact_u_dict(mod1, mod2, w, max_len=12):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    m1 = Fraction(min(a1.values()) + max(a1.values()), 2)
    m2 = Fraction(min(a2.values()) + max(a2.values()), 2)
    st, _, _ = compute_mor_exact_stable(*mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w)
    out = Counter()
    shift = m1 - m2
    for (_dd2, awv), mult in st.items():
        out[Fraction(awv) + shift] += int(mult)
    return dict(out)


def main():
    w_H = (1, -1, -1, 1)
    print("=== TEST 1: Verify predicted_hw_r(p, q) = floor(q/p) + min(q%p, p+1-(q%p)) ===")
    checked = 0
    for p in range(1, 20, 2):
        for q in range(0, 30):
            if math.gcd(p, q) != 1:
                continue
            mod = build_r_pq_safe(p, q)
            _, a = check_curved_undirected(f"r({p}/{q})", *mod, w_H)
            hw_actual = (max(a.values()) - min(a.values())) // 2
            hw_pred = predicted_hw_r(p, q)
            assert hw_actual == hw_pred, f"FAIL r({p}/{q}): actual={hw_actual}, pred={hw_pred}"
            checked += 1
    print(f"  PASS: {checked}/{checked} coprime (p odd <= 19, 0 <= q <= 29) match EXACTLY!")

    print("\n=== TEST 2: Verify SHOCKING behavior for p/(p-1) and p/(p+1) against r(1/0) ===")
    r10 = build_r_pq_safe(1, 0)
    for p in (3, 5, 7, 9, 11, 13):
        for q in (p - 1, p + 1):
            rpq = build_r_pq_safe(p, q)
            ud = exact_u_dict(rpq, r10, w_H, max_len=10)
            hw = max(ud.keys())
            rk = sum(ud.values())
            print(f"  r({p:2d}/{q:2d}) vs r(1/0): det={q:2d}, rk={rk:2d}, hw={hw}, poly={dict(sorted((int(k),v) for k,v in ud.items()))}")
            assert hw == 2 and rk == 2 * q

    print("\n=== TEST 3: Check hw_r(p/q) directly on NEGATIVE p ===")
    neg_checked = 0
    for p in range(-15, 0, 2):
        for q in range(1, 16):
            if math.gcd(abs(p), q) != 1:
                continue
            mod = build_r_pq_safe(p, q)
            _, a = check_curved_undirected(f"r({p}/{q})", *mod, w_H)
            hw_actual = (max(a.values()) - min(a.values())) // 2
            hw_pred = predicted_hw_r(p, q)
            assert hw_actual == hw_pred, f"FAIL r({p}/{q}): actual={hw_actual}, pred={hw_pred}"
            neg_checked += 1
    print(f"  PASS: {neg_checked}/{neg_checked} negative-p slopes match EXACTLY!")


if __name__ == "__main__":
    main()
