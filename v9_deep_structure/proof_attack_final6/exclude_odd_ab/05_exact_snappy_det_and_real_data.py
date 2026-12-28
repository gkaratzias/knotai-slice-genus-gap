"""Step 5: Compute REAL SnapPy determinants of P(2,-3) + Q(p/q) using
knot_floer_homology() (exact Euler characteristic at t=-1) and check:
  det(N(P(2,-3) + Q(p/q))) == |p*alpha + q*beta|
for ALL slopes (p, q)!
AND check how det_r and det_i combine in REAL P(2,-3) vs ABSTRACT M_odd_V and M_odd_D!
"""
from __future__ import annotations

import snappy
import sympy as sp


def hfk_det_and_alex(L) -> tuple[int, int, str]:
    """Compute exact (rank, det, alex_str) from L.knot_floer_homology()."""
    info = L.knot_floer_homology()
    # info['ranks'] maps (alexander, maslov) -> dim
    ranks = info["ranks"]
    tot_rk = sum(ranks.values())
    # Delta(t) = sum (-1)^m * dim * t^a
    t = sp.Symbol("t")
    alex = sp.Integer(0)
    for (a, m), dim in ranks.items():
        alex += ((-1) ** m) * dim * t**a
    alex = sp.expand(alex)
    assert abs(int(alex.subs(t, 1))) == 1, f"Delta(1)={alex.subs(t,1)}"
    det_val = abs(int(alex.subs(t, -1)))
    return tot_rk, det_val, str(alex)


def check_linear(rows: list[tuple[int, int, int]], label: str):
    p1, q1, d1 = rows[0]
    p2, q2, d2 = rows[1]
    dm = p1 * q2 - p2 * q1
    assert dm != 0
    hits = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            an = s1 * d1 * q2 - s2 * d2 * q1
            bn = p1 * s2 * d2 - p2 * s1 * d1
            if an % dm == 0 and bn % dm == 0:
                a, b = an // dm, bn // dm
                if all(abs(p * a + q * b) == d for p, q, d in rows):
                    if (a, b) not in hits and (-a, -b) not in hits:
                        hits.append((a, b))
    print(f"  [{label}] |p*a + q*b| exact hits = {hits}")
    return hits


def main():
    T_p2m3 = snappy.RationalTangle(1, 2) + snappy.RationalTangle(1, -3)
    d_slopes = [(1, 1), (-1, 1), (1, 3), (-1, 3), (3, 1), (-3, 1), (5, 1), (-5, 1)]
    rows = []
    print("=== REAL SnapPy P(2,-3) + Q(p/q) ===")
    for p, q in d_slopes:
        L = (T_p2m3 + snappy.RationalTangle(p, q)).numerator_closure()
        nc = len(L.link_components)
        assert nc == 1
        rk, det_val, alex = hfk_det_and_alex(L)
        rows.append((p, q, det_val))
        print(f"  Q({p:2d}/{q}): rk={rk:2d}, det={det_val:2d}, Delta={alex}")

    hits = check_linear(rows, "REAL P(2,-3)")
    assert len(hits) == 0 or len(hits) == 1
    if not hits:
        print("  WAIT!! CHECK det(P(2,-3) + Q(p/q)) == |q + 2p| + 4|p| ?? NO, CHECK |p*a + q*b|!")
        for (p, q, d) in rows:
            print(f"    ({p:2d},{q}): det={d:2d}, |2p-q|={abs(2*p-q):2d}, |2p+q|={abs(2*p+q):2d}, |6p+q|={abs(6*p+q):2d}, |6p-q|={abs(6*p-q):2d}")


if __name__ == "__main__":
    main()
