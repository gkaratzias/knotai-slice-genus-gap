"""Compute exact hw_r(p/q) for p odd up to 11, q up to 25, and discover the exact formula
for hw_r(p/q) in terms of (p, q)! Also check whether hw_r(p/q) / q -> 1 or something else,
and check whether hw_r(p/q) == hw_r(p / (q mod 2p)) + ...
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed


def hw_of_r(p, q, w=(1, -1, -1, 1)):
    mod = build_r_pq_fixed(p, q)
    _, a = check_curved_undirected(f"r({p}/{q})", *mod, w)
    vals = sorted(a.values())
    return (vals[-1] - vals[0]) // 2


def main():
    print("=== EXACT hw_r(p/q) TABLE (p odd, q = 0..20) ===")
    for p in (1, 3, 5, 7):
        row = []
        for q in range(0, 21):
            if math.gcd(p, q) != 1:
                row.append("  .")
            else:
                row.append(f"{hw_of_r(p, q):3d}")
        print(f"p={p}: " + " ".join(row))
        # Also print q mod 2p for comparison
        mods = [f"{q:3d}" for q in range(0, 21)]
        if p == 1:
            print("  q: " + " ".join(mods))

    print("\n=== CHECK LINEARITY IN q -> q + 2p and q -> q + p ===")
    for p in (1, 3, 5, 7, 9, 11):
        diffs_p = []
        diffs_2p = []
        for q in range(1, 20):
            if math.gcd(p, q) != 1:
                continue
            h0 = hw_of_r(p, q)
            h1 = hw_of_r(p, q + p)
            h2 = hw_of_r(p, q + 2 * p)
            diffs_p.append(h1 - h0)
            diffs_2p.append(h2 - h0)
        print(f"p={p:2d}: hw(p,q+p)-hw(p,q) = {sorted(set(diffs_p))},  hw(p,q+2p)-hw(p,q) = {sorted(set(diffs_2p))}")

    print("\n=== CHECK hw(r(p/q), r(1/0)) vs max-min of D_{p/q} ===")
    for p, q in [(1, 2), (3, 2), (3, 4), (5, 4), (3, 5), (5, 3), (3, 7), (7, 5), (5, 6), (5, 7), (7, 6)]:
        mod = build_r_pq_fixed(p, q)
        _, a = check_curved_undirected(f"r({p}/{q})", *mod, (1, -1, -1, 1))
        lo, hi = min(a.values()), max(a.values())
        print(f"  r({p}/{q}): hw_r={(hi-lo)//2}, a_range=[{lo},{hi}], |q|={q}, |q|-hw={q-(hi-lo)//2}")


if __name__ == "__main__":
    main()
