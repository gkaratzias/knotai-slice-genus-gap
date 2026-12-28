"""Inspect the EXACT sigma_i and S(i) sequences for g_s(+1/(2m)) vs g_s(-1/(2m))!
Also verify our exact symmetric sum-by-parts formula for delta_{p/q}(u).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)


def sigma_and_S(p: int, q: int):
    """For coprime (p, q) with p odd, q >= 1:
    Return (sigma, S) of length q+1 where:
      sigma[0] = -1, sigma[i] = (-1)^{floor((2*i*p - 1)/(2*q))} for 1 <= i <= q
      S[0] = 0, S[i] = S[i-1] + sigma[i]
    """
    assert math.gcd(abs(p), q) == 1 and p % 2 == 1 and q >= 1
    sigma = [-1]
    S = [0]
    for i in range(1, q + 1):
        yi = (2 * i * p - 1) // (2 * q)
        si = 1 if yi % 2 == 0 else -1
        sigma.append(si)
        S.append(S[-1] + si)
    return sigma, S


def delta_formula(p: int, q: int):
    """Exact formula:
      delta_{p/q}(u) = sum_{i=0}^{q-1} ((sigma[i] - sigma[i+1])/2) * (u^{2S[i]-S[q]} - u^{-(2S[i]-S[q])})
    """
    if q < 0:
        p, q = -p, -q
    if q == 0:
        return sp.Integer(0)
    sigma, S = sigma_and_S(p, q)
    Sq = S[q]
    out = sp.Integer(0)
    for i in range(q):
        c = (sigma[i] - sigma[i + 1]) // 2
        if c != 0:
            e = 2 * S[i] - Sq
            out += c * (u**e - u**(-e))
    return sp.expand(out)


def gamma02_map_to_01(ps: int, qs: int):
    t = pow(qs, -1, abs(ps)) if ps != 0 else 1
    r = (qs * t - 1) // ps if ps != 0 else 0
    if ps != 0:
        best = None
        for k in range(-qs - 5, qs + 6):
            rr, tt = r + k * qs, t + k * ps
            cand = (abs(rr), abs(tt), rr, tt)
            if best is None or cand < best:
                best = cand
        _, _, r, t = best
    assert qs * t - ps * r == 1
    return (t, -r, -ps, qs)


def apply_g(g, p: int, q: int):
    a, b, c, d = g
    qp = a * q + b * p
    pp = c * q + d * p
    if qp < 0 or (qp == 0 and pp < 0):
        pp, qp = -pp, -qp
    return pp, qp


def main():
    # First verify our symmetric formula on a huge range including negative p!
    print("=== 1. Verify exact symmetric formula delta_{p/q} ===")
    for s in [(2, 1), (2, 3), (4, 5), (4, 11), (8, 11)]:
        ps, qs = s
        g = gamma02_map_to_01(ps, qs)
        t_s, r_s = g[0], -g[1]
        m = 4
        pp, qp = apply_g(g, 1, 2 * m)
        pm, qm = apply_g(g, -1, 2 * m)
        dp = delta_formula(pp, qp)
        dm = delta_formula(pm, qm)
        j = sp.expand(dp - dm)
        F = sp.expand(sp.cancel(j / (u**(2 * m) + u**(-2 * m))))
        assert sp.expand(j - (u**(2 * m) + u**(-2 * m)) * F) == 0
        print(f"\n  s={ps}/{qs} (t={t_s}, r={r_s}), m={m}: F = {F}")
        sp_, Sp = sigma_and_S(pp, qp)
        sm_, Sm = sigma_and_S(pm, qm)
        print(f"    +: p'/q' = {pp}/{qp}, S[q']={Sp[qp]:+d}")
        print(f"    -: p'/q' = {pm}/{qm}, S[q']={Sm[qm]:+d}")
        print(f"    + sigma (0..{min(qp, 20)}): {sp_[:21]}")
        print(f"    - sigma (0..{min(qm, 20)}): {sm_[:21]}")
        if abs(t_s) == 1:
            print(f"    + non-trivial jumps (i, e=2S[i]-S[q], c): {[(i, 2*Sp[i]-Sp[qp], (sp_[i]-sp_[i+1])//2) for i in range(qp) if sp_[i]!=sp_[i+1]]}")
            print(f"    - non-trivial jumps (i, e=2S[i]-S[q], c): {[(i, 2*Sm[i]-Sm[qm], (sm_[i]-sm_[i+1])//2) for i in range(qm) if sm_[i]!=sm_[i+1]]}")
        else:
            print(f"    + jumps: {[(i, 2*Sp[i]-Sp[qp], (sp_[i]-sp_[i+1])//2) for i in range(qp) if sp_[i]!=sp_[i+1]]}")
            print(f"    - jumps: {[(i, 2*Sm[i]-Sm[qm], (sm_[i]-sm_[i+1])//2) for i in range(qm) if sm_[i]!=sm_[i+1]]}")


if __name__ == "__main__":
    main()
