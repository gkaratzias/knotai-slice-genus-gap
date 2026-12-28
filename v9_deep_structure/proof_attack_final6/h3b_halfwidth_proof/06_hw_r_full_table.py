"""Print hw_r(p/q) for p odd = 1..13, q = 0..p, AND test the exact Beatty walk formula
AND test the shocking behavior for p/(p-1) and p/(p+1) against r(1/0)!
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


def beatty_D_hw_formula(p: int, q: int) -> int:
    """For p > 0 odd, q >= 0 coprime, compute max_{k} |S(k)| - ... from Sub-1's exact formula
    for D_{p/q}(u)!
    """
    p, q = abs(p), abs(q)
    if q == 0:
        return 0
    # In Zibrowius / Sub-1:
    # For odd t = p, r = q:
    #   S(k) = sum_{j=1}^k (-1)^{floor((2j-1) t / (2 r)) ?}
    # No, let's check both candidate S(k) directly!
    # In Sub-1 Theorem 2: tau_a = (-1)^{floor(-a * p_s / t)} where q_s * t - p_s * r_s = 1
    # Here we want exact max(P) - min(P) for r(p/q) directly!
    mod = build_r_pq_safe(p, q)
    _, a = check_curved_undirected("r", *mod, (1, -1, -1, 1))
    return (max(a.values()) - min(a.values())) // 2


def main():
    w_H = (1, -1, -1, 1)
    print("=== TABLE: hw_r(p/q) for p odd = 1..15, q = 0..14 ===")
    print("     " + " ".join(f"{q:3d}" for q in range(15)))
    for p in range(1, 16, 2):
        row = []
        for q in range(15):
            if math.gcd(p, q) != 1:
                row.append("  .")
            else:
                row.append(f"{beatty_D_hw_formula(p, q):3d}")
        print(f"p={p:2d}: " + " ".join(row))

    print("\n=== TEST: p/(p-1) and p/(p+1) vs r(1/0) ===")
    r10 = build_r_pq_safe(1, 0)
    for p in (3, 5, 7, 9, 11, 13):
        for q in (p - 1, p + 1):
            rpq = build_r_pq_safe(p, q)
            ud = exact_u_dict(rpq, r10, w_H, max_len=10)
            hw = max(ud.keys())
            rk = sum(ud.values())
            print(f"  r({p:2d}/{q:2d}) vs r(1/0): det={q:2d}, rk={rk:2d}, hw={hw}, poly={dict(sorted((int(k),v) for k,v in ud.items()))}")

    print("\n=== CHECK: What is hw_r(11/q) for q = 1..10 compared to a_H values? ===")
    for q in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10):
        mod = build_r_pq_safe(11, q)
        _, a = check_curved_undirected("r", *mod, w_H)
        hw = (max(a.values()) - min(a.values())) // 2
        # Print sorted idempotent a values for b, d
        bd_vals = [a[i] for i, idm in enumerate(mod[0]) if idm in (1, 3)]
        ac_vals = [a[i] for i, idm in enumerate(mod[0]) if idm in (0, 2)]
        print(f"  r(11/{q:2d}): hw={hw}, bd_range=[{min(bd_vals)},{max(bd_vals)}], ac_range=[{min(ac_vals)},{max(ac_vals)}]")


if __name__ == "__main__":
    main()
