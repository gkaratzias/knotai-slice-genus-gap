"""Check the exact closed form of Piece 1/u^C, Piece 2/u^C, and (Piece 2 / u^C) vs (u - u^-1) sum_{a} u^{-2 P_a}!"""
from __future__ import annotations

import math
import sys

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)


def check_p1_form(ts: int, rs: int):
    ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-rs - 1, ts)
    rho = tau + [1]

    # Piece 1 / u^C
    p1 = (-(-1 - rho[0]) // 2) * (u - u**-1)
    for r in range(1, ts + 1):
        cr = (rho[r - 1] - rho[r % ts]) // 2
        S0 = P[r] if r < ts else 1
        p1 += -cr * u**(1 - 2 * S0)
    p1 = sp.expand(p1)

    # Compare Piece 1 / u^C with:
    #   T1 := sum_{a=0}^{ts-1} (u^{1 - 2 P[a]} - u^{-1 - 2 P[a]}) ?
    # NO: Piece 1 does NOT depend on b at all!
    # So check Piece 1 as a function of P ONLY:
    # Compute sum_{r=0}^{ts-1} (u^{-2 P[r]} * ? )
    # Check:
    #   sum_{r=0}^{ts-1} (1 - rho[r]) / 2 * u^{1 - 2 P[r]} ??
    # Check t_s=3, r_s=-1: P=[0,1,0], tau=[1,-1], p1 = 2u - 2u^-1
    # Check t_s=3, r_s=-2: P=[0,-1,0], tau=[-1,1], p1 = u^3 - u^-1
    # Check t_s=5, r_s=-2: P=[0,1,2,1,0], tau=[1,1,-1,-1], p1 = 2u - u^-1 - u^-3
    # Check t_s=5, r_s=-4: P=[0,-1,0,-1,0], tau=[-1,1,-1,1], p1 = 2u^3 - u - u^-1
    # OH!! STOP EVERYTHING!!
    # COMPUTE:  p1 - (u - u^-1) * sum_{a=0}^{ts-1} u^{-2 P[a]}
    #           WAIT: LOOK AT u * sum_{a=0}^{ts-1} u^{-2 P[a]} - u^-1 * sum_{a=0}^{ts-1} u^{-2 P[a]}
    # Let's compute p1 directly for a few cases:
    #   P=[0,1,0]:       p1 = 2u - 2u^-1          vs  u*sum(u^-2P) = 2u + u^-1
    #   P=[0,-1,0]:      p1 = u^3 - u^-1          vs  u*sum(u^-2P) = u^3 + 2u
    #   P=[0,1,2,1,0]:   p1 = 2u - u^-1 - u^-3    vs  u*sum(u^-2P) = 2u + 2u^-1 + u^-3
    #   P=[0,-1,0,-1,0]: p1 = 2u^3 - u - u^-1     vs  u*sum(u^-2P) = 2u^3 + 3u
    #
    # WHOA!! COMPUTE  p1  AT  u = 1!
    p1_at_1 = p1.subs(u, 1)
    # NOW COMPUTE  p1  AS  u^1 * sum_{a=0}^{ts-1} u^{-2 P[a]}  MINUS ...
    # ACTUALLY COMPUTE  (p1 - (u - u^-1) * sum(u^{-2 P[a]})) / (u - u^-1) !
    tgt = sp.expand((u - u**-1) * sum(u**(-2 * P[a]) for a in range(ts)))
    diff = sp.expand(p1 - tgt)  # == -Piece2 / u^C!
    quot = sp.simplify(diff / (u - u**-1))
    # Print quot as Laurent poly!
    print(f"ts={ts} rs={rs:3d} b={b} Pb={P[b]:2d} | p1(1)={p1_at_1} | p2/(u-u^-1) = {sp.expand(-quot)} | P={P}")


def main():
    for ts in (3, 5, 7):
        for rs in range(-ts + 1, 0):
            if math.gcd(ts, abs(rs)) == 1:
                check_p1_form(ts, rs)


if __name__ == "__main__":
    main()
