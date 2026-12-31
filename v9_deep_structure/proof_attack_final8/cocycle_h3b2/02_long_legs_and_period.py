"""Period structure of i_n(s; P): the local aw data on the long legs repeats n times.

Supports step (B) of the H3b-2 arbitrary-n cocycle:
  * i_n(s; P) is the same immersed curve image as i_1(s; P) traversed n times:
    the top long leg is repeated n times, the bottom long leg n times;
  * every crossing of r(p/q) with i_n lies on the long legs (the two short
    connector pieces can be avoided by a generic representative of r(p/q));
  * the local relative Alexander grading (aw) attached to the crossings of the
    long legs of i_n is n copies of that of i_1.

This script reconstructs the segment/crossing sequence of `build_in_pq` with
each crossing tagged by the straight piece it belongs to:
  piece 0: connector P0 -> P1
  piece 1: top long leg P1 -> P2
  piece 2: connector P2 -> P3
  piece 3: bottom long leg P3 -> P4
and verifies:

  L1  the multiset of aw values of the crossings on the long pieces (1, 3) of
      i_n equals n copies of that of i_1, for n = 1..4, both puncture pairs,
      slopes s in {1/0, 1/1, 1/2, -1/2, 3/2, 1/3, 3/1} (v_s != v_w, w_H);
  L2  for s = 1/0, the long-leg aw values of i_1 are exactly {-1, +1} (two
      each) while the r(1/0) generators have aw 0 --- the +-1 shift seen in
      u_P = (u + u^-1) u_r;
  L3  generator counts: s=1/1: 2n * 4; s=1/2: 2n * 6; s=1/0: 4n + 2 (two
      extra connector generators, contractible in HF).
"""
from __future__ import annotations

import math
import sys
from collections import Counter
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from verify_lemma_B_and_det2 import check_curved_undirected
from test_zibrowius_pairing import build_type_d_from_segments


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


def segments_in_pq_tagged(p: int, q: int, n: int, pair: int):
    """Return (segments, piece_of_each_crossing, module) for i_n(p/q; pair)."""
    assert math.gcd(abs(p), abs(q)) == 1
    if q < 0 or (q == 0 and p < 0):
        p, q = -p, -q
    if pair == 0:
        bx, by = 0, 0
    else:
        if (q % 2, p % 2) != (1, 0):
            bx, by = 1, 0
        else:
            bx, by = 0, 1
    nx, ny = -p, q
    eps = 0.01 / ((abs(p) + abs(q) + 1) ** 2)

    def seg_crossings(p1, p2):
        x1, y1 = p1
        x2, y2 = p2
        dx, dy = x2 - x1, y2 - y1
        evs = []
        if dx != 0:
            lo, hi = (math.floor(x1) + 1, math.floor(x2)) if dx > 0 else (math.floor(x2) + 1, math.floor(x1))
            for k in range(lo, hi + 1):
                t = (k - x1) / dx
                if 0 < t < 1:
                    evs.append((t, "x", k))
        if dy != 0:
            lo, hi = (math.floor(y1) + 1, math.floor(y2)) if dy > 0 else (math.floor(y2) + 1, math.floor(y1))
            for k in range(lo, hi + 1):
                t = (k - y1) / dy
                if 0 < t < 1:
                    evs.append((t, "y", k))
        evs.sort()
        return [(x1 + t * dx, y1 + t * dy, ax, k) for t, ax, k in evs]

    s0 = 0.23 / (abs(p) + abs(q) + 1)
    pts = [
        (bx + s0 * q - eps * nx, by + s0 * p - eps * ny),
        (bx + s0 * q + eps * nx, by + s0 * p + eps * ny),
        (bx + (2 * n + s0) * q + eps * nx, by + (2 * n + s0) * p + eps * ny),
        (bx + (2 * n + s0) * q - eps * nx, by + (2 * n + s0) * p - eps * ny),
        (bx + (4 * n + s0) * q - eps * nx, by + (4 * n + s0) * p - eps * ny),
    ]
    crossings = []
    pieces = []
    for i in range(4):
        cs = seg_crossings(pts[i], pts[i + 1])
        crossings.extend(cs)
        pieces.extend([i] * len(cs))

    def edge_id(axis, k):
        if axis == "x":
            return 0 if (k % 2 == 0) else 2
        return 1 if (k % 2 == 0) else 3

    m = len(crossings)
    segs = []
    for idx in range(m):
        x1, y1, ax1, k1 = crossings[idx]
        x2, y2, ax2, k2 = crossings[(idx + 1) % m]
        if idx == m - 1:
            x2 -= 4 * n * q
            y2 -= 4 * n * p
        ix, iy = math.floor((x1 + x2) / 2.0), math.floor((y1 + y2) / 2.0)
        u_id, v_id = edge_id(ax1, k1), edge_id(ax2, k2)
        if (ix + iy) % 2 == 0:
            typ, L = "p", (v_id - u_id) % 4
        else:
            typ, L = "q", (u_id - v_id) % 4
        assert L in (1, 2, 3), f"backtrack at {p}/{q} n={n} pair={pair} idx={idx}"
        segs.append((idx, u_id, typ, L, (idx + 1) % m, v_id))
    mod = build_type_d_from_segments(segs)
    return segs, pieces, mod


def long_aw(segs, pieces, aw):
    c = Counter()
    for idx in range(len(segs)):
        if pieces[idx] in (1, 3):  # crossing generated by a long leg
            c[aw[idx]] += 1
    return c


def main() -> int:
    w = (1, -1, -1, 1)
    slopes = [(1, 0), (1, 1), (1, 2), (-1, 2), (3, 2), (1, 3), (3, 1)]

    print("=== L1: long-leg crossing aw multiset of i_n == n * that of i_1 ===")
    ok = total = 0
    for s in slopes:
        for pair in (0, 1):
            segs1, pieces1, mod1 = segments_in_pq_tagged(s[0], s[1], 1, pair)
            _, a1 = check_curved_undirected("i1", *mod1, w)
            m1 = long_aw(segs1, pieces1, a1)
            for n in (2, 3, 4):
                segsn, piecesn, modn = segments_in_pq_tagged(s[0], s[1], n, pair)
                _, an = check_curved_undirected("in", *modn, w)
                mn = long_aw(segsn, piecesn, an)
                total += 1
                expected = Counter({k: v * n for k, v in m1.items()})
                if mn == expected:
                    ok += 1
                else:
                    print(f"  FAIL s={s[0]}/{s[1]} pair={pair} n={n}: got {dict(mn)} expected {dict(expected)}")
        print(f"  done s={s[0]}/{s[1]}")
    print(f"L1: {ok}/{total} cases pass")

    print("\n=== L2: s = 1/0, long-leg aw of i_1 vs r(1/0) ===")
    r = build_r_pq_safe(1, 0)
    _, ar = check_curved_undirected("r", *r, w)
    print("  r(1/0) gens:", len(r[0]), "aw:", [ar[i] for i in range(len(r[0]))])
    for pair in (0, 1):
        segs, pieces, mod = segments_in_pq_tagged(1, 0, 1, pair)
        _, a = check_curved_undirected("i1", *mod, w)
        print(f"  i_1(1/0; pair{pair}): long-leg aw = {dict(long_aw(segs, pieces, a))}")

    print("\n=== L3: generator counts ===")
    for s in [(1, 0), (1, 1), (1, 2)]:
        rs = build_r_pq_safe(*s)
        counts = [len(rs[0])] + [len(segments_in_pq_tagged(s[0], s[1], n, 0)[0]) for n in (1, 2, 3, 4)]
        print(f"  s={s[0]}/{s[1]}: r gens={counts[0]}, i_n gens for n=1..4: {counts[1:]}")

    if ok == total:
        print("\nALL L1 CHECKS PASS (EXIT = 0)")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
