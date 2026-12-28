"""Verify the EXACT 1-line formulas for Piece 1 and Piece 2 individually:
  Piece 1 / u^{C_+} == (u - u^-1) * (1 + sum_{a=1..ts-1 : tau[a] == -1} u^{-2 P[a]})
  Piece 2 / u^{C_+} == (u - u^-1) * sum_{a=1..ts-1 : tau[a] == +1} u^{-2 P[a]}
AND notice their sum is trivially (u - u^-1) * sum_{a=0..ts-1} u^{-2 P[a]}!
"""
from __future__ import annotations

import math
import sys

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)


def check_exact_split(ts: int, rs: int):
    ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-rs - 1, ts)
    rho = tau + [1]

    p1 = (-(-1 - rho[0]) // 2) * (u - u**-1)
    p2 = ((rho[(b - 1) % ts] - 1) // 2) * (u - u**-1) * u**-2
    for r in range(1, ts + 1):
        cr = (rho[r - 1] - rho[r % ts]) // 2
        if cr == 0:
            continue
        S0 = P[r] if r < ts else 1
        fl = (b - 1 - r) // ts
        p1 += -cr * u**(1 - 2 * S0)
        p2 += cr * u**(2 * (S0 - P[b] + fl) - 1)

    t1 = sp.expand((u - u**-1) * (1 + sum(u**(-2 * P[a]) for a in range(1, ts) if tau[a - 1] == -1)))
    t2 = sp.expand((u - u**-1) * sum(u**(-2 * P[a]) for a in range(1, ts) if tau[a - 1] == +1))
    assert sp.expand(p1 - t1) == 0, f"p1 mismatch ts={ts} rs={rs}: p1={sp.expand(p1)} vs t1={t1}"
    assert sp.expand(p2 - t2) == 0, f"p2 mismatch ts={ts} rs={rs}: p2={sp.expand(p2)} vs t2={t2}"


def main():
    cnt = 0
    for ts in (1, 3, 5, 7, 9, 11):
        for rs in range(-25, 26):
            if math.gcd(ts, abs(rs)) != 1:
                continue
            check_exact_split(ts, rs)
            cnt += 1
    print(f"ASSERTED: {cnt}/{cnt} EXACT matches for BOTH Piece 1 AND Piece 2 individually!!")


if __name__ == "__main__":
    main()
