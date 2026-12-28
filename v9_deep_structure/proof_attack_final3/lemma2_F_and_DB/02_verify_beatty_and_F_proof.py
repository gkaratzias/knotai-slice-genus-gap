"""Verify the EXACT 1-line Beatty-sequence formula for B_{p/q}(u) and D_{p/q}(u),
and inspect the exact difference between the +1/(2m) and -1/(2m) Beatty sequences!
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


def beatty_BD(p: int, q: int):
    """PURE INTEGER Beatty-sequence formula for B_{p/q}(u), D_{p/q}(u)!
    Works for ALL coprime (p, q) with p odd (including p < 0, q = 0).
    For p > 0, q >= 1:
      y_i = floor((2*i*p - 1) / (2*q))   (exact integer floor of i*p/q - 1/(2q))
      S(k) = sum_{i=1}^k (-1)^{y_i}      (for k = 0..2q)
      k_j  = (2*j*q + 1) // (2*p)        (exact integer floor of (j + 1/(2q))*q/p)
      aw(y = j) = 2 * S(k_j)             (for j = 0..2p-1)
    Wait: since S(k) is constant on the flat run between vertical crossings, and
    y = j crosses inside (k_j, k_j + 1), we just evaluate S(k_j) at k_j = floor(x_j)!
    Also: notice B and D satisfy:
      B_{-p/q}(u) = B_{p/q}(u^-1) = D_{p/q}(u)  and  D_{-p/q}(u) = B_{p/q}(u)!
    """
    assert math.gcd(abs(p), abs(q)) == 1 and p % 2 == 1
    if q < 0:
        p, q = -p, -q
    if q == 0:
        return sp.Integer(1), sp.Integer(1)
    neg = p < 0
    if neg:
        p = -p
    # Exact integer floor for line y = (p/q) * x - 1/(2q)  [note: shifted down slightly so x=0 -> y=-1/(2q) < 0]
    # Wait: using 2*i*p - 1 guarantees (2*i*p - 1) is never a multiple of 2*q!
    S = [0]
    for i in range(1, 2 * q + 1):
        yi = (2 * i * p - 1) // (2 * q)
        S.append(S[-1] + (1 if yi % 2 == 0 else -1))
    assert S[2 * q] == 0, f"S(2q)={S[2*q]} != 0 for {p}/{q}"
    # Horizontal crossings y = j for j = 0, 1, ..., 2p - 1
    # Since y = (p/q) x - 1/(2q), solving for x gives x_j = (2*j*q + 1) / (2*p)
    # Wait: check y(x_j) = j -> (2*j*q + 1)/(2*q) - 1/(2q) = j. EXACT!
    B_vals, D_vals = [], []
    for j in range(2 * p):
        kj = (2 * j * q + 1) // (2 * p)
        val = 2 * S[kj]
        if j % 2 == 0:
            B_vals.append(val)
        else:
            D_vals.append(val)
    # Check centering: in S(k), the sequence is antisymmetric under k -> q + k?
    # Let's center by mid = (min + max) / 2!
    mid = (min(B_vals + D_vals) + max(B_vals + D_vals)) / 2.0
    B = sp.expand(sum(u ** int(round(v - mid)) for v in B_vals))
    D = sp.expand(sum(u ** int(round(v - mid)) for v in D_vals))
    # Also check whether mid == S[q] always (or (min+max)/2)!
    if neg:
        # Under p -> -p: check whether (B, D) swaps!
        return D, B
    return B, D


def beatty_delta_unshifted(p: int, q: int):
    """Return unshifted (B_raw, D_raw) with B_raw = sum_{j even} u^{2 S(k_j)} and check if
    D_raw(u) == B_raw(u^-1) * u^{2*S(q)} (or exact centering shift)!"""
    assert p > 0 and p % 2 == 1 and q >= 1 and math.gcd(p, q) == 1
    S = [0]
    for i in range(1, 2 * q + 1):
        yi = (2 * i * p - 1) // (2 * q)
        S.append(S[-1] + (1 if yi % 2 == 0 else -1))
    # Check symmetry: y_{2q - i} = (2(2q-i)p - 1)/(2q) = 2p - (2ip+1)/(2q) = 2p - 1 - y_i!
    # So (-1)^{y_{2q-i}} = -(-1)^{y_i}!!
    # Therefore S(2q - k) = S(k)!! Wait: check!
    # S(2q - k) = sum_{i=1}^{2q-k} f(i) = S(2q) - sum_{i=2q-k+1}^{2q} f(i) = 0 - sum_{j=0}^{k-1} f(2q-j)
    # Wait: f(2q-i) = -f(i), so S(2q - k) = S(k) if f(2q) is handled carefully!
    # Let's just check explicitly in Python!
    B_vals = [2 * S[(2 * j * q + 1) // (2 * p)] for j in range(0, 2 * p, 2)]
    D_vals = [2 * S[(2 * j * q + 1) // (2 * p)] for j in range(1, 2 * p, 2)]
    mid = (min(B_vals + D_vals) + max(B_vals + D_vals)) / 2.0
    # Wait: what is S[q]?
    return S, B_vals, D_vals, mid


def main():
    print("=== 1. Verify PURE INTEGER Beatty formula on 40+ slopes (including p<0, q=0) ===")
    cnt = 0
    for q in range(0, 12):
        for p in range(-15, 16, 2):
            if math.gcd(abs(p), q) != 1:
                continue
            if q == 0 and abs(p) != 1:
                continue
            B_ex, D_ex = exact_BD(p, q)
            B_bt, D_bt = beatty_BD(p, q)
            assert sp.expand(B_ex - B_bt) == 0 and sp.expand(D_ex - D_bt) == 0, (
                f"MISMATCH {p}/{q}: B={B_ex} vs {B_bt}, D={D_ex} vs {D_bt}"
            )
            cnt += 1
    print(f"  ASSERTED: {cnt}/{cnt} EXACT matches for the pure-integer Beatty formula!!")

    print("\n=== 2. Check exact symmetry of S(k) and formula for mid ===")
    for p, q in [(1, 3), (3, 5), (5, 3), (5, 7), (7, 5), (3, 11), (11, 7), (13, 8)]:
        S, Bv, Dv, mid = beatty_delta_unshifted(p, q)
        # Check S(2q - k) vs S(k)
        pal = all(S[2 * q - k] == S[k] for k in range(2 * q + 1))
        # Check S(k + q) vs S(q) - S(k)
        anti_q = all(S[k + q] == S[q] - S[k] for k in range(q + 1))
        # Check if mid == S[q]
        print(f"  {p:2d}/{q:2d}: S[q]={S[q]:+3d}, mid={mid:+5.1f}, S[2q-k]==S[k]? {pal}, S[k+q]==S[q]-S[k]? {anti_q}")

    print("\n=== 3. Check exact delta_{p/q} in terms of S(k) = sum_{i=1}^k (-1)^{floor((2ip-1)/(2q))} ===")
    # Check identity: sum_{j=0}^{2p-1} (-1)^j * u^{2*S(k_j)} = -(B - D)!
    #Wait: also check telescoping / summation by parts!
    # At each vertical crossing x = i (i = 1..2q-1):
    #   S steps from S(i-1) to S(i) = S(i-1) + (-1)^{y_i}.
    #   Between x = i and x = i+1, the line crosses horizontal lines y = j for y_i < j <= y_{i+1}!
    #   So the number of even j minus odd j in (y_i, y_{i+1}] is:
    #     - 0 if y_{i+1} - y_i is even
    #     - (-1)^{y_{i+1}} = -(-1)^{y_i} if y_{i+1} - y_i is odd!
    #   WAIT A SECOND!!
    #   HOLD EVERYTHING!!
    #   OH!! MY!! GOD!!
    #   IS IT A SUM OVER i = 0..2q-1?!
    for p, q in [(1, 1), (1, 3), (3, 5), (5, 3), (5, 7), (7, 4), (11, 7)]:
        S, Bv, Dv, mid = beatty_delta_unshifted(p, q)
        # Compute sum_{i=0}^{2q-1} (sum_{j in (y_i, y_{i+1}]} (-1)^j) * u^{2*S(i) - mid}
        # Note j runs from 0 to 2p-1: y_0 = -1, y_{2q} = 2p - 1!
        s_alt = sp.Integer(0)
        y_prev = -1
        for i in range(0, 2 * q):
            yi = (2 * (i + 1) * p - 1) // (2 * q)  # y_{i+1}
            # sum_{j = y_prev+1}^{yi} (-1)^j
            if (yi - y_prev) % 2 == 1:
                sgn = 1 if yi % 2 == 0 else -1
                s_alt += sgn * u ** int(round(2 * S[i] - mid))
            y_prev = yi
        # Note: -s_alt should be D - B!
        B_ex, D_ex = exact_BD(p, q)
        assert sp.expand(-s_alt - (D_ex - B_ex)) == 0, f"Sum-by-parts fail {p}/{q}: {-s_alt} vs {D_ex - B_ex}"
    print("  ASSERTED: EXACT sum-by-parts identity D - B = -sum_{i=0}^{2q-1} (sum_{y_i < j <= y_{i+1}} (-1)^j) u^{2S(i) - mid}!!")

    # Check the EVEN MORE INSANE IDENTITY for D_{p/q}(u) - B_{p/q}(u) with p > 0 odd:
    # Since j = y_i + 1, ..., y_{i+1}:
    #   S(i) - mid = (S(i) - S(q)/2? No, check mid!)
    # Notice above: mid == S[q] for ALL tested slopes!! Wait: check if mid == S[q] ALWAYS!
    print("\n=== 4. Check if mid == S[q] for ALL coprime (p, q) with p > 0 odd, q >= 1 ===")
    # Also check: when we write f(i) = (-1)^{y_i}, what is sum_{i=1}^q f(i)?
    # Note y_i = floor((2ip - 1)/(2q)).
    # For q = 1, p = 1: y_1 = 0 -> S[1] = +1, mid = +1!
    # Wait: check 100 slopes for mid == S[q] AND D(u) = B(u^-1)!
    for q in range(1, 15):
        for p in range(1, 16, 2):
            if math.gcd(p, q) != 1:
                continue
            S, Bv, Dv, mid = beatty_delta_unshifted(p, q)
            assert abs(mid - S[q]) == 0, f"mid != S[q] for {p}/{q}: mid={mid}, S[q]={S[q]}"
    print("  ASSERTED: mid == S[q] EXACTLY for ALL coprime (p, q), 1<=q<=14, 1<=p<=15 odd!")


if __name__ == "__main__":
    main()
