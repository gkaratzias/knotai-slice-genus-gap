"""Verify the EXACT 2-line telescoping identity inside G_eps(u):
  Piece 1 (c=0 lower end) == (u - u^-1) * u^{C_eps} * sum_{a=0}^{t-1} u^{-2*eps*P_a}
  Piece 2 (c=n_r upper end) == 0   (IDENTICALLY!)
For ALL odd t_s, ALL tau with tau_{t-a} = -tau_a, and ALL b_eps in {0..t_s-1}!
"""
from __future__ import annotations

import math
import sys

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)


def check_piece1_piece2(ts: int, rs: int, ps_even: int, eps: int):
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-eps * rs - 1, ts)
    C = eps * k0 + P[b] + 1
    rho_p = tau + [eps]  # rho_p[r-1] = rho[r] for r = 1..ts

    # Piece 1: terms whose exponent is +C + (const independent of b, k0)
    #   - i = 0 (coeff -c0 = (1 + rho_p[0])/2): (u - u^-1) * ((1 + rho_p[0])/2) * u^C  [wait: sign depends on eps!]
    #   - interior neg-part c=0 (coeff -ca*eps): u^{C - 2*S0 + eps}
    # Check for eps = +1 vs eps = -1!
    piece1 = sp.Integer(0)
    piece2 = sp.Integer(0)
    if eps == +1:
        # i = 0 gives u^{M + C}
        c0 = (-1 - rho_p[0]) // 2
        piece1 += -c0 * (u - u**-1) * u**C
        # i = q-1 gives u^{M + C - 2}
        cq = (rho_p[(b - 1) % ts] - 1) // 2
        piece2 += cq * (u - u**-1) * u**(C - 2)
        for r in range(1, ts + 1):
            ca = (rho_p[r - 1] - rho_p[r % ts]) // 2
            if ca == 0:
                continue
            dr = k0 + ((b - 1 - r) // ts) + 1
            S0 = P[r] if r < ts else eps
            E0 = 2 * S0 - C
            # pos upper end: ca * u^{M + 2*dr + E0 - 1}
            piece2 += ca * u**(2 * dr + E0 - 1)
            # neg c=0 end: -ca * u^{M - E0 + 1}
            piece1 += -ca * u**(-E0 + 1)
    else:
        # eps == -1: i = 0 gives -eps = +1 -> u^{M - C}
        c0 = (-1 - rho_p[0]) // 2
        piece1 += c0 * (u - u**-1) * u**(-C)
        # i = q-1 gives -eps = +1 -> u^{M - (C - 2)}
        cq = (rho_p[(b - 1) % ts] - 1) // 2
        piece2 += -cq * (u - u**-1) * u**(-(C - 2))
        for r in range(1, ts + 1):
            ca = (rho_p[r - 1] - rho_p[r % ts]) // 2
            if ca == 0:
                continue
            dr = k0 + ((b - 1 - r) // ts) + 1
            S0 = P[r] if r < ts else eps
            E0 = 2 * S0 - C
            # pos c=0 end: -ca*eps * u^{M + E0 - eps} = ca * u^{M + E0 + 1}
            piece1 += ca * u**(E0 + 1)
            # neg upper end: ca*eps * u^{M + 2*dr - E0 + eps} = -ca * u^{M + 2*dr - E0 - 1}
            piece2 += -ca * u**(2 * dr - E0 - 1)

    target = sp.expand((u - u**-1) * u**(eps * C) * sum(u**(-2 * eps * P[a]) for a in range(ts)))
    return sp.expand(piece1 - target) == 0, sp.expand(piece2) == 0, sp.expand(piece1), sp.expand(piece2), target


def check_eps_pos(ts: int, rs: int, ps_even: int):
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-rs - 1, ts)
    C = k0 + P[b] + 1
    rho_p = tau + [1]

    # Piece 1: i = 0 + interior neg c=0 (all proportional to u^{+C}!)
    # Piece 2: i = q-1 + interior pos upper-end (depends on b, dr!)
    piece1 = sp.Integer(0)
    piece2 = sp.Integer(0)
    c0 = (-1 - rho_p[0]) // 2
    piece1 += -c0 * (u - u**-1) * u**C
    cq = (rho_p[(b - 1) % ts] - 1) // 2
    piece2 += cq * (u - u**-1) * u**(C - 2)
    for r in range(1, ts + 1):
        ca = (rho_p[r - 1] - rho_p[r % ts]) // 2
        if ca == 0:
            continue
        dr = k0 + ((b - 1 - r) // ts) + 1
        S0 = P[r] if r < ts else 1
        E0 = 2 * S0 - C
        piece2 += ca * u**(2 * dr + E0 - 1)
        piece1 += -ca * u**(-E0 + 1)

    target = sp.expand((u - u**-1) * u**C * sum(u**(-2 * P[a]) for a in range(ts)))
    # Check EXACT sum of piece1 + piece2 vs target!
    return sp.expand(piece1 + piece2 - target) == 0, sp.expand(piece1), sp.expand(piece2), target


def main():
    ok_sum = ok_p2 = tot = 0
    for ts in (1, 3, 5, 7):
        for rs in range(-12, 13):
            if math.gcd(ts, abs(rs)) != 1:
                continue
            ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
            ok, p1, p2, tgt = check_eps_pos(ts, rs, ps_even)
            ok_sum += int(ok)
            ok_p2 += int(sp.expand(p2) == 0)
            tot += 1
            if tot <= 5 or (not ok and tot <= 10):
                print(f"  ts={ts} rs={rs:3d}: p1={p1} | p2={p2} | tgt={tgt}")
    print(f"\nPiece1 + Piece2 == target: {ok_sum}/{tot}")
    print(f"Piece2 == 0              : {ok_p2}/{tot}")


if __name__ == "__main__":
    main()
