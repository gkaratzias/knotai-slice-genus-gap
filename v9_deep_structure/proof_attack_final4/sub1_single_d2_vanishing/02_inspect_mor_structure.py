"""Inspect the exact chain-level structure of Mor(r(p/q), b_1) by d_2 degree
and check how d_2=0, d_2=2, d_2=4, d_2=6 cancel!
Also check the action of the central algebra elements p^4, q^4 (Delta d_2 = +4, Delta aw = 0).
"""
from __future__ import annotations

import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[3]
AUDIT = ROOT / "v9_deep_structure" / "counterexamples_and_audit"
sys.path.insert(0, str(AUDIT))

from test_zibrowius_pairing import alg_alex, alg_dst, alg_elem, alg_mul, build_bn, build_type_d_from_segments
from verify_lemma_B_and_det2 import check_curved_undirected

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


def normalize_dR(idems, dR):
    # Find a b(1) or d(3) generator and shift so dR[b] = dR[d] = 0
    b_idx = next(i for i, idm in enumerate(idems) if idm in (1, 3))
    sh = dR[b_idx]
    return {k: v - sh for k, v in dR.items()}


def gf2_rank(rows, n_cols):
    # rows: list of bitmasks
    basis = {}
    r = 0
    for row in rows:
        while row:
            lsb = row & -row
            if lsb in basis:
                row ^= basis[lsb]
            else:
                basis[lsb] = row
                r += 1
                break
    return r


def inspect_mor_levels(p: int, q: int, max_d2: int = 8):
    cR = build_r_pq_safe(p, q)
    dR_raw, aR = check_curved_undirected("R", *cR, w_H)
    dR = normalize_dR(cR[0], dR_raw)
    b1 = build_bn(1)
    dB, aB = check_curved_undirected("b1", *b1, w_H)

    # Check exact b1 differential arrows
    idR, arR = cR[0], cR[1]
    idB, arB = b1[0], b1[1]

    # Build basis elements (x, y, typ, L) with d2 <= max_d2 + 2
    by_d2 = defaultdict(list)
    idx_map = {}
    for x, ix in enumerate(idR):
        for y, iy in enumerate(idB):
            # L = 0
            if ix == iy:
                dd = dB[y] - dR[x]
                if dd <= max_d2 + 2:
                    key = (x, y, "e", 0)
                    idx_map[key] = (dd, len(by_d2[dd]))
                    by_d2[dd].append(key)
            for typ in ("p", "q"):
                for L in range(1, max_d2 + 6):
                    el = alg_elem(ix, typ, L)
                    if alg_dst(el) == iy:
                        dd = dB[y] - dR[x] + L
                        if dd <= max_d2 + 2:
                            key = (x, y, typ, L)
                            idx_map[key] = (dd, len(by_d2[dd]))
                            by_d2[dd].append(key)

    # Build differential matrices d: by_d2[dd] -> by_d2[dd + 2]
    # d(x, y, el) = sum_{(y->y', a)} (x, y', a * el) + sum_{(x'->x, a)} (x', y, el * a)
    # Wait: check convention in verify_all_mor: left or right?
    # Let's check: in alg_mul(u, v) = u * v, src(u)=dst(v) or dst(u)=src(v)?
    # In verify_all_mor, delta_B(y) = sum (a, y'), delta_R(x') = sum (a, x).
    # For f: x -> y with el: id(x) -> id(y):
    #   delta_B o f gives a * el: id(x) -> id(y) -> id(y')
    #   f o delta_R gives el * a: id(x') -> id(x) -> id(y)
    # Test which order matches alg_mul:
    e_a = alg_elem(0, "p", 0)
    p1_ab = alg_elem(0, "p", 1)  # a -> b
    p1_bc = alg_elem(1, "p", 1)  # b -> c
    m1 = alg_mul(p1_ab, p1_bc)
    # m1 is not None => alg_mul(first, second) means first then second!
    def mul(a, b):
        return alg_mul(a, b) if m1 is not None else alg_mul(b, a)

    # Map arrows
    outB = defaultdict(list)
    for src, dst, el in arB:
        outB[src].append((dst, el))
    inR = defaultdict(list)
    for src, dst, el in arR:
        inR[dst].append((src, el))

    def el_to_key(el):
        typ = el[1]
        L = el[2]
        return ("e", 0) if L == 0 else (typ, L)

    ranks = {}
    for dd in sorted(by_d2.keys()):
        if dd > max_d2 or (dd + 2) not in by_d2:
            continue
        cols = defaultdict(int)  # dst_idx -> mask? No, rows = src_idx
        rows = []
        for si, (x, y, typ, L) in enumerate(by_d2[dd]):
            el = alg_elem(idR[x], "p" if typ == "e" else typ, L)
            mask = 0
            # outB: x -> y' with mul(el, elB)
            for y2, elB in outB[y]:
                prod = mul(el, elB)
                if prod is not None:
                    t2, L2 = el_to_key(prod)
                    k2 = (x, y2, t2, L2)
                    if k2 in idx_map:
                        dd2, ti = idx_map[k2]
                        assert dd2 == dd + 2, f"dd mismatch: {dd} -> {dd2}"
                        mask ^= (1 << ti)
            # inR: x' -> y with mul(elR, el)
            for x2, elR in inR[x]:
                prod = mul(elR, el)
                if prod is not None:
                    t2, L2 = el_to_key(prod)
                    k2 = (x2, y, t2, L2)
                    if k2 in idx_map:
                        dd2, ti = idx_map[k2]
                        assert dd2 == dd + 2, f"dd mismatch: {dd} -> {dd2}"
                        mask ^= (1 << ti)
            if mask:
                rows.append(mask)
        ranks[dd] = gf2_rank(rows, len(by_d2[dd + 2]))

    print(f"\nr({p}/{q}) vs b_1  (4|p| = {4*abs(p)}):")
    print(f"  d2    dim   rk_out  rk_in   H_dim")
    for dd in sorted(by_d2.keys()):
        if dd > max_d2:
            continue
        dim = len(by_d2[dd])
        ro = ranks.get(dd, 0)
        ri = ranks.get(dd - 2, 0)
        hd = dim - ro - ri
        print(f"  {dd:2d}  {dim:5d}   {ro:6d}  {ri:5d}   {hd:5d}")
    # Check key fact: does rk_out(d2=0) == dim(d2=0)?
    # And does rk_out(d2=k) == dim(d2=k) - rk_out(d2=k-2) for ALL k >= 4?
    assert by_d2[0] is not None
    # Note: assert d_2 = 0 has H_dim = 0!
    assert len(by_d2[0]) - ranks.get(0, 0) == 0, f"H_0 != 0 for {p}/{q}"


def main():
    for p, q in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (-3, 2)]:
        inspect_mor_levels(p, q, max_d2=8)


if __name__ == "__main__":
    main()
