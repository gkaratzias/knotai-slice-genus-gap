"""Discover the EXACT closed-form formula for:
1. hw_r(p/q) under w_H = (1, -1, -1, 1) (compare with Beatty partial sums of D_{p/q}(u))
2. hw(HF(r(p/q), r(s))) for arbitrary s (v_s != v_w) under SL_2(Z)
3. hw(HF(r(p/q), i_n(s; P) (+) i_n(s; Q))) for arbitrary s (BOTH v_s == v_w and v_s != v_w)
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

from test_general_slopes_and_B import build_in_pq
from verify_all_mor import compute_mor_exact_stable
from verify_exact_dichotomy import VW, vec2
from verify_lemma_B_and_det2 import check_curved_undirected
from verify_transverse_det2 import build_r_pq_fixed


def hw_of_r(p, q, w=None):
    if w is None:
        w = (1, -1, -1, 1)
    mod = build_r_pq_fixed(p, q)
    _, a = check_curved_undirected(f"r({p}/{q})", *mod, w)
    vals = sorted(a.values())
    return Fraction(vals[-1] - vals[0], 2)


def exact_u_dict(mod1, mod2, w, max_len=14):
    d1, a1 = check_curved_undirected("m1", *mod1, w)
    d2, a2 = check_curved_undirected("m2", *mod2, w)
    m1 = Fraction(min(a1.values()) + max(a1.values()), 2)
    m2 = Fraction(min(a2.values()) + max(a2.values()), 2)
    st, _, _ = compute_mor_exact_stable(
        *mod1, d1, a1, *mod2, d2, a2, max_len=max_len, alex_weights=w
    )
    out: Counter[Fraction] = Counter()
    shift = m1 - m2
    for (_dd2, awv), mult in st.items():
        out[Fraction(awv) + shift] += int(mult)
    return dict(out)


def beatty_D_hw(p: int, q: int) -> int:
    """Compute exact half-width of D_{p/q}(u) directly from the Beatty walk."""
    assert math.gcd(abs(p), abs(q)) == 1 and p % 2 == 1
    p_abs, q_abs = abs(p), abs(q)
    # In Zibrowius / Sub-1: S_Beatty(k) = sum_{i=1}^k (-1)^{floor((2i-1) p / (2 q)) ??}
    # For r(p/q), we follow the straight line in R^2/(2Z)^2 and sum w_H on crossings!
    # Check both x-crossings and y-crossings directly:
    if q == 0:
        return 0
    # Compute the exact partial sum along the line:
    # Step along x from 0 to 2q, y from 0 to 2p:
    x0 = 0.01 / (p_abs + q_abs + 10)
    y0 = (p * x0 - 0.5) / q
    events = []
    for k in range(math.floor(x0) + 1, math.floor(x0 + 2 * q) + 1):
        t = (k - x0) / q
        if 0 < t < 2:
            events.append((t, "x", k))
    for k in range(math.floor(min(y0, y0 + 2 * p)) + 1, math.floor(max(y0, y0 + 2 * p)) + 1):
        t = (k - y0) / p
        if 0 < t < 2:
            events.append((t, "y", k))
    events.sort()
    # Edge id: x=even->0(a), x=odd->2(c), y=even->1(b), y=odd->3(d)
    # w_H = (1, -1, -1, 1) -> weight on a=+1, b=-1, c=-1, d=+1
    # Crossing sign: along the line, A changes by (-1)^{ix+iy} * w_H(edge)!
    # Let's check directly from aR of build_r_pq_fixed!
    return -1


def check_hw_vs_walk():
    w_H = (1, -1, -1, 1)
    print("=== CHECK 1: Exact hw_r(p/q) for p odd, 0 <= q <= 7 ===")
    for p in (1, 3, 5, 7, 9):
        row = []
        for q in range(0, 8):
            if math.gcd(p, q) != 1:
                row.append("  .")
            else:
                h = int(hw_of_r(p, q, w_H))
                row.append(f"{h:3d}")
        print(f"  p={p}: " + " ".join(row))

    print("\n=== CHECK 2: Exact hw(HF(r(p/q), r(s))) vs hw(r(g(p/q))) where g in SL_2(Z) fixes w_H! ===")
    # Stabilizer of v_w = (1, 0) in SL_2(Z) is Gamma_0(2) (maps (q, p) with p even -> p' even).
    # For s = (p_s, q_s) with p_s odd (v_s != v_w), e.g., s = 1/0, 1/1, 1/2, 3/2, -1/2,
    # g in Gamma_0(2) can map s -> 1/0 (wait: (0,1) -> (0,1) mod 2) iff p_s odd, q_s even (v_s = (0,1)),
    # or s -> 1/1 iff p_s odd, q_s odd (v_s = (1,1))!
    # So there are TWO orbits of s != v_w under Stab(v_w) = Gamma_0(2):
    #   Orbit V: v_s = (0, 1) ~ 1/0
    #   Orbit D: v_s = (1, 1) ~ 1/1
    # Check Gamma_0(2)-invariance of hw(HF(r(p/q), r(s))):
    def apply_g(g, pq):
        a, b, c, d = g
        p, q = pq
        # (q', p') = [[a, b], [c, d]] (q, p)
        qp, pp = a * q + b * p, c * q + d * p
        if qp < 0 or (qp == 0 and pp < 0):
            pp, qp = -pp, -qp
        return (pp, qp)

    # Test g in Gamma_0(2): c even!
    # E.g. T = [[1, 1], [0, 1]] (adds 1 to q/p, i.e. q' = q+p, p' = p) -> preserves p mod 2!
    # E.g. L^2 = [[1, 0], [2, 1]] (adds 2 to p/q, i.e. p' = p+2q, q' = q) -> preserves p mod 2!
    gens = [
        ("T=[[1,1],[0,1]]", (1, 1, 0, 1)),
        ("T^-1=[[1,-1],[0,1]]", (1, -1, 0, 1)),
        ("L2=[[1,0],[2,1]]", (1, 0, 2, 1)),
        ("L2^-1=[[1,0],[-2,1]]", (1, 0, -2, 1)),
    ]
    base_pairs = [((1, 1), (1, 0)), ((1, 2), (1, 0)), ((1, 3), (1, 1)), ((3, 2), (1, 1)), ((1, 2), (-1, 2))]
    for name, g in gens:
        for pq, s in base_pairs:
            pq2, s2 = apply_g(g, pq), apply_g(g, s)
            h1 = max(exact_u_dict(build_r_pq_fixed(*pq), build_r_pq_fixed(*s), w_H).keys())
            h2 = max(exact_u_dict(build_r_pq_fixed(*pq2), build_r_pq_fixed(*s2), w_H).keys())
            if h1 != h2:
                print(f"  NOT INVARIANT under {name}: ({pq},{s}) hw={h1} vs ({pq2},{s2}) hw={h2}")
            else:
                print(f"  INVARIANT {name}: ({pq},{s}) -> ({pq2},{s2}), hw={h1}")

    print("\n=== CHECK 3: Check hw(HF(r(p/q), r(1/0))) and hw(HF(r(p/q), r(1/1))) ===")
    for s in [(1, 0), (1, 1)]:
        print(f"  s = {s[0]}/{s[1]}:")
        for pq in [(1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (3, 2), (1, 3), (3, 1), (1, 4), (3, 4), (5, 2), (5, 4)]:
            if pq == s:
                continue
            h = max(exact_u_dict(build_r_pq_fixed(*pq), build_r_pq_fixed(*s), w_H).keys())
            d = abs(pq[0] * s[1] - pq[1] * s[0])
            print(f"    pq={pq[0]:2d}/{pq[1]}: hw={h}, det={d}, diff={h-d}")


if __name__ == "__main__":
    check_hw_vs_walk()
