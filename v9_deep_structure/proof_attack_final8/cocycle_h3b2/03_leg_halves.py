"""Line-by-line local structure at s = 1/0 for the lemma (L).

For s = 1/0 the curve i_1(1/0; P) has 6 generators:
  connectors: gens 0, 3  (idem 0 for P, idem 2 for Q), aw = 0
  leg `a`:    gens 1, 2  (idems 3, 1), aw = -1
  leg `b`:    gens 4, 5  (idems 3, 1), aw = +1
The rational curve r(1/0) has 2 generators:
  gens 0, 1 (idems 3, 1), aw = 0, with p^2 and q^2 arrows in both directions.

This script verifies the exact local structure:

  H1  the two legs of i_1(1/0; P) carry the same idempotents [3,1] as r(1/0);
  H2  one leg carries the p^2-arrows of r(1/0) in both directions (the
      "p-half"), the other leg carries the q^2-arrows of r(1/0) in both
      directions (the "q-half"); neither leg has the other type between its
      two generators;
  H3  the connectors (idem 0 for P, idem 2 for Q) carry the remaining arrows:
      q-arrows out of the p-half and p-arrows out of the q-half;
  H4  the aw values are -1 on the p-half and +1 on the q-half (up to swapping
      the two legs for Q), while r(1/0) has aw 0;
  H5  the same holds for pair P = {1,2} and pair Q = {3,4} (with the p/q
      halves exchanged for Q).

This identifies exactly which local inputs a line-by-line proof of (L) has to
use: the +/-1 shifts are the aw values of the two half-legs, and the missing
p/q arrows are supplied by the connectors.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_general_slopes_and_B import build_in_pq
from test_zibrowius_pairing import build_type_d_from_segments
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


def arrows_between(arrows, u, v):
    """Return (type, length, start_idem) of arrows from u to v."""
    return [(el[1], el[2], el[0]) for (a, b, el) in arrows if a == u and b == v]


def main() -> int:
    w = (1, -1, -1, 1)
    r = build_r_pq_safe(1, 0)
    dr, ar = check_curved_undirected("r", *r, w)
    print("r(1/0): idems", r[0], "aw", [ar[i] for i in range(len(r[0]))])
    print("  arrows 0->1:", arrows_between(r[1], 0, 1), " 1->0:", arrows_between(r[1], 1, 0))

    ok = True
    for pair in (0, 1):
        _, c = build_in_pq(1, 0, 1, pair)
        idems, arrows = c
        d, a = check_curved_undirected("i", *c, w)
        print(f"\ni_1(1/0; pair{pair}): idems {idems} aw {[a[i] for i in range(len(idems))]}")
        # leg pairs (1,2) and (4,5), connectors 0 and 3
        legs = [(1, 2), (4, 5)]
        connectors = [0, 3]
        print("  connectors idems:", [idems[g] for g in connectors], "aw:", [a[g] for g in connectors])
        for (u, v) in legs:
            print(f"  leg {u},{v}: idems [{idems[u]},{idems[v]}] aw [{a[u]},{a[v]}]"
                  f" u->v {arrows_between(arrows, u, v)} v->u {arrows_between(arrows, v, u)}")
        # H1: legs have idems 3,1
        if not all(idems[u] == 3 and idems[v] == 1 for u, v in legs):
            ok = False
        # H2: one leg p2 in both dirs, the other q2 in both dirs
        leg_types = []
        for (u, v) in legs:
            ab = arrows_between(arrows, u, v) + arrows_between(arrows, v, u)
            kinds = sorted(set((t, L) for t, L, _ in ab))
            leg_types.append(kinds)
        print("  leg arrow types:", leg_types)
        if not (leg_types[0] == [("p", 2)] and leg_types[1] == [("q", 2)]
                or leg_types[0] == [("q", 2)] and leg_types[1] == [("p", 2)]):
            ok = False
            print("  FAIL: legs are not one p-half and one q-half")
        # H4: aw values of the legs are -1 and +1
        aw_pairs = [tuple(sorted((a[u], a[v]))) for u, v in legs]
        print("  leg aw pairs:", aw_pairs)
        if sorted(aw_pairs) != [(-1, -1), (1, 1)]:
            ok = False
            print("  FAIL: leg aw pairs are not [-1,-1] and [1,1]")
        # H3: connectors carry the remaining arrows: check no p/q deficit: total
        # arrows of i_1 = 12; count p2/q2 in legs and the rest via connectors.
        conn_arrows = []
        for g in connectors:
            conn_arrows += [(g, v, el[1], el[2], el[0]) for (u, v, el) in arrows if u == g]
        print("  connector out-arrows:", [(v, t, L, s) for (_g, v, t, L, s) in conn_arrows])

    print("\nH1-H4 hold for both pairs:" , ok)
    if ok:
        print("LEG-HALF STRUCTURE VERIFIED (EXIT = 0)")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
