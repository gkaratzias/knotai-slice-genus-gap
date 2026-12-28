"""Derive the EXACT pure-integer Beatty-sequence formula for B_{p/q}(u) and D_{p/q}(u)
and compare the two lines g_s(+1/(2m)) and g_s(-1/(2m)) term-by-term!
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_zibrowius_pairing import build_type_d_from_segments
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u", positive=True)
w_H = (1, -1, -1, 1)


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


def exact_BD(p: int, q: int):
    cR = build_r_pq_safe(p, q)
    _, aR = check_curved_undirected("R", *cR, w_H)
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    B = sp.expand(sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == 1))
    D = sp.expand(sum(u ** int(round(aR[i] - mR)) for i, idm in enumerate(cR[0]) if idm == 3))
    return B, D


def pure_integer_BD(p: int, q: int):
    """PURE INTEGER Beatty-sequence formula for B_{p/q}(u), D_{p/q}(u) (p odd, q >= 1).
    Let's track the exact Alexander weight A(x, y) as a potential on the grid edges!
    Check: on a line crossing the vertical line x = k at height y, does aw depend only on
    sum of (-1)^{...} over crossings?
    Recall: w_H = (1, -1, -1, 1) on punctures (1, 2, 3, 4):
      - b (y even) is between punctures 2(-1) and 3(-1).
      - d (y odd) is between punctures 1(+1) and 4(+1).
      - a (x even) is between punctures 1(+1) and 2(-1).
      - c (x odd) is between punctures 3(-1) and 4(+1).
    In any square cell (ix, iy) (going +x direction):
      - When crossing horizontal line y = j from x = k to x = k+1:
        * If going UP (p > 0):
            - If j is EVEN (edge b): passing from below y=j to above y=j crosses
              a vertical-side? Wait: crossing b adds ±2 depending on parity of ix!
    Let's compute the EXACT increment of aw when crossing:
      1) a vertical line x = k at height floor(y) = j
      2) a horizontal line y = j at width floor(x) = k
    """
    assert p % 2 == 1 and q >= 1 and math.gcd(abs(p), q) == 1
    # Test the EXACT formula for A(k, j) on the edges of the square grid:
    # A vertical edge at x = k, in [j, j+1] has potential 0!
    # A horizontal edge at y = j, in [k, k+1] has potential?
    # Let's just compute it from the exact potential function Phi on edges!
    # For a single unit-square corner crossing:
    #   From (x=k, y in (j,j+1)) to (x=k+1, y in (j,j+1)) [no horizontal crossing]:
    #     - if k+j even (type p): a->c (p12: w=-1+-1=-2) or c->a (p34: w=+1++1=+2)
    #     - if k+j odd (type q):  a->c (q43: w=+1+? -> a--q4-->d--q3-->c? wait: q arrows go d->c->b->a->d!)
    # We found earlier:
    #   a--p1-->b(-1), b--p1-->c(-1), c--p1-->d(+1), d--p1-->a(+1)
    #   a--q1-->d(+1), d--q1-->c(+1), c--q1-->b(-1), b--q1-->a(-1)
    # So going between a(0) and c(2) via b(1) ALWAYS has sum -2; via d(3) ALWAYS has sum +2!
    # That means:
    #   In cell (ix, iy) with ix+iy even (type p): a -> b -> c -> d -> a (CCW).
    #     * moving +x (a->c, or c->a):
    #         if a->c: goes a->b->c (weight -2)
    #         if c->a: goes c->d->a (weight +2)
    #     Wait: in curved type D, if u --el--> v then aw(v) = aw(u) + w(el) (or -w(el))!
    #     Check with r(1/1) from 04_track1:
    #       0[d] -> 1[c] -> 2[b] -> 3[a] -> 0[d]:
    #       aw: 0[d]=+1, 1[c]=0, 2[b]=-1, 3[a]=0!
    #     AHA!! Every generator of idempotent b has aw = -1 (relative to nearest a,c),
    #     and every generator of idempotent d has aw = +1 (relative to nearest a,c)!
    #     Let's define F_cell(ix, iy) = 0 on vertical edges!
    #     When crossing a vertical edge x=k (ix goes k-1 -> k) at y in (j, j+1):
    #       - if k even (edge a): delta_aw = +1 if (a -> c via p? Wait, sign depends on orientation!)
    #     OH!! Even simpler: define potential on horizontal edges!
    #       Let's compute the exact aw at EVERY vertical crossing (x = k) and horizontal crossing (y = j)
    #       of r(p/q) directly from the single rule:
    #         aw(x = k+1) - aw(x = k) = -2 * (-1)^k  ? Wait, let's PRINT the exact sequence for r(3/5) and r(5/7)!
    x0 = 0.01 / (abs(p) + abs(q) + 10)
    y0 = (p * x0 - 0.5) / q
    events = []
    for k in range(math.floor(x0) + 1, math.floor(x0 + 2 * q) + 1):
        t = (k - x0) / q
        if 0 < t < 2:
            events.append((t, "x", k))
    lo = math.floor(min(y0, y0 + 2 * p)) + 1
    hi = math.floor(max(y0, y0 + 2 * p))
    for k in range(lo, hi + 1):
        t = (k - y0) / p
        if 0 < t < 2:
            events.append((t, "y", k))
    events.sort()
    edge_id = lambda ax, k: (0 if k % 2 == 0 else 2) if ax == "x" else (1 if k % 2 == 0 else 3)
    # Exact arrow weight rule matching build_type_d_from_segments + check_curved_undirected:
    #   From build_r_pq_safe:
    #     if typ == "p": arrow from u_id to v_id is p_{L} (starting at u_id)
    #     if typ == "q": arrow from u_id to v_id is q_{L} (starting at u_id)
    #   Check w_H(step):
    #     p: a->b(-1), b->c(-1), c->d(+1), d->a(+1)
    #     q: a->d(+1), d->c(+1), c->b(-1), b->a(-1)
    step_p = (-1, -1, +1, +1)  # index = src (0=a,1=b,2=c,3=d)
    step_q = (+1, -1, -1, +1)  # index = src (0=a,1=b,2=c,3=d)
    m = len(events)
    aw_seq = [0]
    for idx in range(m):
        t1, ax1, k1 = events[idx]
        t2, ax2, k2 = events[(idx + 1) % m]
        tm = (t1 + t2 + (2.0 if idx == m - 1 else 0.0)) / 2.0
        ix, iy = math.floor(x0 + tm * q), math.floor(y0 + tm * p)
        u_id, v_id = edge_id(ax1, k1), edge_id(ax2, k2)
        if (ix + iy) % 2 == 0:
            # p: u_id -> (u_id+1)%4 -> ... -> v_id
            L = (v_id - u_id) % 4
            dw = sum(step_p[(u_id + s) % 4] for s in range(L))
            aw_seq.append(aw_seq[-1] - dw)
        else:
            # q: u_id -> (u_id-1)%4 -> ... -> v_id
            L = (u_id - v_id) % 4
            dw = sum(step_q[(u_id - s) % 4] for s in range(L))
            aw_seq.append(aw_seq[-1] - dw)
    assert aw_seq[-1] == 0, f"holonomy={aw_seq[-1]}"
    return events, aw_seq[:-1]


def main():
    print("=== 1. Inspect exact Alexander weight walk on r(3/5) and r(5/7) ===")
    for p, q in [(1, 1), (1, 3), (3, 5), (5, 3)]:
        events, aws = pure_integer_BD(p, q)
        # Check exact B, D vs exact_BD!
        B_ex, D_ex = exact_BD(p, q)
        mid = (min(aws) + max(aws)) / 2.0
        B_w = sp.expand(sum(u ** int(round(aws[i] - mid)) for i, (_, ax, k) in enumerate(events) if ax == "y" and k % 2 == 0))
        D_w = sp.expand(sum(u ** int(round(aws[i] - mid)) for i, (_, ax, k) in enumerate(events) if ax == "y" and k % 2 == 1))
        # Also try inverted sign if needed
        if sp.expand(B_w - B_ex) != 0:
            aws = [-a for a in aws]
            mid = (min(aws) + max(aws)) / 2.0
            B_w = sp.expand(sum(u ** int(round(aws[i] - mid)) for i, (_, ax, k) in enumerate(events) if ax == "y" and k % 2 == 0))
            D_w = sp.expand(sum(u ** int(round(aws[i] - mid)) for i, (_, ax, k) in enumerate(events) if ax == "y" and k % 2 == 1))
        assert sp.expand(B_w - B_ex) == 0 and sp.expand(D_w - D_ex) == 0, f"Mismatch {p}/{q}: B={B_w} vs {B_ex}, D={D_w} vs {D_ex}"
        print(f"\n  r({p}/{q}):  B={B_ex}  |  D={D_ex}")
        for i, ((t, ax, k), a) in enumerate(zip(events, aws)):
            print(f"    {i:2d}: {ax}={k:2d}  aw={a:+3d} (cent={a-mid:+4.1f})")


if __name__ == "__main__":
    main()
