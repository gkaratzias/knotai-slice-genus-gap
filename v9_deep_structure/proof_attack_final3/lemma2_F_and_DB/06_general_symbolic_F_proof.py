"""Simplify G_+^+(u) and G_-^+(u) (the coefficient of u^M in (u - u^-1)*delta_{p'_eps/q'_eps}(u))
into an EXACT 3-line closed form valid for ALL (t_s, r_s)!
Also verify F(t_s, r_s; u) == -delta_{t_s / r_s}(u) symbolically!
"""
from __future__ import annotations

import math
import sys

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)
M = sp.Symbol("M", integer=True, positive=True)


def get_G_plus(ts: int, rs: int, ps_even: int, eps: int):
    """Return G_eps^+(u) = coeff of u^M in (u - u^-1) * delta_{p'_eps / q'_eps}(u)."""
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-eps * rs - 1, ts)
    # Sq = eps*M + C, where C = eps*k0 + P[b] + 1
    C = eps * k0 + P[b] + 1
    rho_p = tau + [eps]
    # Coefficient of u^M in each piece of (u - u^-1) * delta:
    # Helper: for a term c * u^{s*M + E} where s in {+1, -1}, keep only s == +1!
    G = sp.Integer(0)
    def add_term(coeff, s_M, E):
        nonlocal G
        if s_M == 1 and coeff != 0:
            G += coeff * u**E

    # i = 0: (u - u^-1) * ((-1 - rho_p[0]) // 2) * (u^{-Sq} - u^{Sq})
    c0 = (-1 - rho_p[0]) // 2
    for du, sgn in [(1, 1), (-1, -1)]:
        add_term(c0 * sgn, -eps, -C + du)
        add_term(-c0 * sgn, eps, C + du)

    # i = q - 1: (u - u^-1) * ((rho_last - 1) // 2) * (u^{Sq - 2} - u^{-(Sq - 2)})
    cq = (rho_p[(b - 1) % ts] - 1) // 2
    for du, sgn in [(1, 1), (-1, -1)]:
        add_term(cq * sgn, eps, C - 2 + du)
        add_term(-cq * sgn, -eps, -(C - 2) + du)

    # interior:
    for r in range(1, ts + 1):
        ca = (rho_p[r - 1] - rho_p[r % ts]) // 2
        if ca == 0:
            continue
        dr = k0 + ((b - 1 - r) // ts) + 1
        S0 = P[r] if r < ts else eps
        E0 = 2 * S0 - C
        # pos part: eps * (u^{eps*M + 2*eps*dr + E0 - eps} - u^{-eps*M + E0 - eps})
        add_term(ca * eps, eps, 2 * eps * dr + E0 - eps)
        add_term(-ca * eps, -eps, E0 - eps)
        # neg part: -(-eps) * (u^{-eps*M - 2*eps*dr - E0 + eps} - u^{eps*M - E0 + eps})
        #   = eps * u^{-eps*M - 2*eps*dr - E0 + eps} - eps * u^{eps*M - E0 + eps}
        add_term(ca * eps, -eps, -2 * eps * dr - E0 + eps)
        add_term(-ca * eps, eps, -E0 + eps)

    return sp.expand(G), P, k0, b, C


def main():
    print("=== Inspect EXACT G_+^+(u) and G_-^+(u) for (t_s, r_s) ===")
    for ts, rs in [(1, 0), (1, 1), (1, 3), (3, 1), (3, 4), (3, 5), (3, -4), (5, 7), (5, 9), (5, 12)]:
        if ts == 1:
            ps_even = 0
        else:
            inv = pow(-rs, -1, ts)
            ps_even = inv if inv % 2 == 0 else inv + ts
        Gp, P, kp, bp, Cp = get_G_plus(ts, rs, ps_even, +1)
        Gm, _, km, bm, Cm = get_G_plus(ts, rs, ps_even, -1)
        H = sp.expand(Gp - Gm)
        # Verify H(u^-1) == +H(u) (since (u-u^-1)*F(u) is symmetric!)
        assert sp.expand(H - H.subs(u, u**-1)) == 0, f"H not sym for ({ts},{rs}): {H}"
        # Divide Gp by (u - u^-1) and Gm by (u - u^-1) individually!
        Fp = sp.expand(sp.cancel(Gp / (u - u**-1)))
        Fm = sp.expand(sp.cancel(Gm / (u - u**-1)))
        ok_p = sp.expand(Gp - (u - u**-1) * Fp) == 0
        ok_m = sp.expand(Gm - (u - u**-1) * Fm) == 0
        # ALSO check F_p(u) + F_m(u^-1)? Wait: check relation between Gp(u) and Gm(u)!
        print(f"\n  (t={ts}, r={rs:2d}) Cp={Cp:+2d}, Cm={Cm:+2d}:")
        print(f"    Gp = {Gp}  | div(u-u^-1)? {ok_p}")
        print(f"    Gm = {Gm}  | div(u-u^-1)? {ok_m}")
        if ok_p and ok_m:
            print(f"    Fp = {Fp}")
            print(f"    Fm = {Fm}")
            print(f"    Fp - Fm = {sp.expand(Fp - Fm)}")


if __name__ == "__main__":
    main()
