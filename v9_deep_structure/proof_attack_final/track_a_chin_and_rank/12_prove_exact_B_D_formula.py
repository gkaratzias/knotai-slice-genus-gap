"""Derive and verify the EXACT closed-form formula for:
  B_{p/q}(u) = sum_{e(x)=b} u^{A(x)}
  D_{p/q}(u) = sum_{e(x)=d} u^{A(x)} = B_{p/q}(u^{-1})
  HF(r(p/q), i_1(0/1; {2,3})) = Vt^2 * D_{p/q}(u)
  HF(r(p/q), i_1(0/1; {1,4})) = Vt^2 * B_{p/q}(u)
  Delta_{p/q}(0/1, 1; u) = Vt^2 * (D_{p/q}(u) - B_{p/q}(u))
for coprime (p, q) with p odd, q > 0, w = (1, -1, -1, 1)!

Also check the EXACT asymptotic degree bound:
  deg_u D_{p/q}(u) as a function of p mod 2q and q!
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

from verify_transverse_det2 import build_r_pq_fixed
from verify_lemma_B_and_det2 import check_curved_undirected

u = sp.Symbol("u", positive=True)


def exact_B_D_from_curve(p: int, q: int, w=(1, -1, -1, 1)):
    cR = build_r_pq_fixed(p, q)
    dR, aR = check_curved_undirected("R", *cR, w)
    mR = (min(aR.values()) + max(aR.values())) / 2.0
    B = sp.expand(sum(u ** sp.Rational(aR[i] - mR).limit_denominator(2) for i, idm in enumerate(cR[0]) if idm == 1))
    D = sp.expand(sum(u ** sp.Rational(aR[i] - mR).limit_denominator(2) for i, idm in enumerate(cR[0]) if idm == 3))
    return B, D


def closed_form_D_B_sawtooth(p: int, q: int):
    """Exact combinatorial closed-form formula for the centered Alexander weights
    at the y-crossings (b: y even, d: y odd) of the straight line (x0, y0) + t*(q, p)
    on R^2 / (2Z)^2 with w = (1, -1, -1, 1)!

    Wait: on each strip y in (j, j+1), the number of x in Z crossings is n_j.
    Every x-crossing in an even strip shifts A by -1 (going right); in an odd strip by +1.
    At y = 0 (b) we have A_0, at y = 1 (d) we have A_1 = A_0 + n_0, at y = 2 (b) we have A_2 = A_1 - n_1, etc.
    Wait: check the signs from the actual algebra!
      p1 (a->b): w_2 = -1; q1 (a->d): w_1 = +1; p3 (c->d): w_4 = +1; q3 (c->b): w_3 = -1.
    So crossing a or c from even strip (bottom, near b) to odd strip (top, near d): +1!
    """
    assert p > 0 and p % 2 == 1 and q > 0 and math.gcd(p, q) == 1
    # Use exact rational offset x0 = 1/(2q+1), y0 = 1/(2p+1) or just the canonical midpoint eps -> 0+!
    # The crossings of y = j (j = 0..2p-1) are at x_j = j*q/p (mod 2Z).
    # In the j-th interval (y in (j, j+1)), x goes from j*q/p to (j+1)*q/p.
    # For small positive offset eps -> 0+, the count of integer points in (j*q/p + eps, (j+1)*q/p + eps)
    # is simply: floor((j+1)*q/p) - floor(j*q/p)!
    # Wait: check j=0..2p-1 for p=3, q=5:
    #   j=0: floor(5/3)-0 = 1
    #   j=1: floor(10/3)-1 = 2
    #   j=2: floor(15/3)-3 = 2
    #   j=3: floor(20/3)-5 = 1
    #   j=4: floor(25/3)-6 = 2
    #   j=5: floor(30/3)-8 = 2
    # Alternating sum:
    #   A_0 = 0
    #   A_1 = +1
    #   A_2 = +1 - 2 = -1
    #   A_3 = -1 + 2 = +1
    #   A_4 = +1 - 1 = 0
    #   A_5 = 0 + 2 = +2
    #   A_6 = +2 - 2 = 0 (period closes!)
    # Shift by +1? No, check parity of j!
    # Wait: at b (j even): {0, -1, 0}? No! We want {2/u + u^-3} for B and {u^3 + 2u} for D!
    # That's because each step in x across a VERTICAL edge shifts A by +/- 2!
    # Let's check: 2 * n_j?
    #   n_j = [1, 2, 2, 1, 2, 2]:
    #   If each x-crossing shifts A by +2 (even j) or -2 (odd j):
    #     j=0 (b): 0
    #     j=1 (d): +2
    #     j=2 (b): -2
    #     j=3 (d): +2
    #     j=4 (b): 0
    #     j=5 (d): +4
    #   Still not symmetric! Wait — check the sign of a -> c!
    #   Crossing y in Z (b or d) shifts A by +/- 1 (wait: b->d crosses a or c, and b->b crosses 2 of them)!
    # Let's compute A_j with ΔA = 2 * (-1)^j * n_j? No, compute using the exact formula from x-crossing parity!
    # Wait: let's simply print the exact sequence of (idem, A) around r(3/5) first!
    return None


def main():
    w = (1, -1, -1, 1)
    # 1. Inspect exact sequence of (idem, aw) around r(1/3), r(3/5), r(5/7)
    for p, q in [(1, 3), (3, 5), (5, 7)]:
        cR = build_r_pq_fixed(p, q)
        dR, aR = check_curved_undirected("R", *cR, w)
        mR = (min(aR.values()) + max(aR.values())) / 2.0
        names = {0: "a", 1: "b", 2: "c", 3: "d"}
        seq = [(names[cR[0][i]], int(aR[i] - mR)) for i in range(len(cR[0]))]
        print(f"r({p}/{q}) [len={len(seq)}]: {seq}")

    # 2. Check the EXACT combinatorial formula:
    #    For every x in r(p/q), A(x) jumps by:
    #      +1 on moving right in strip y in (2k, 2k+1)? No, look at the printed sequence above!
    #    Once we see it, assert on ALL coprime (p, q) with 1 <= q <= 12, 1 <= p <= 15 (p odd)!
    # 3. Also print the EXACT table of deg_u(D_{p/q}(u)) for q = 1..15, odd p < q!
    print("\n=== Table of max_deg_u(D_{p/q} - B_{p/q}) for q = 1..14, odd 0 < p < q ===")
    for q in range(1, 15):
        items = []
        for p in range(1, q, 2):
            if math.gcd(p, q) != 1:
                continue
            B, D = exact_B_D_from_curve(p, q, w)
            diff = sp.expand(D - B)
            pu = sp.Poly(sp.expand(diff * u**30), u)
            deg = max(d - 30 for (d,), c in pu.terms() if c != 0) if diff != 0 else -1
            items.append(f"{p}/{q}:{deg}")
        if items:
            print(f"  q={q:2d}: " + ", ".join(items))


if __name__ == "__main__":
    main()
