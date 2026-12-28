"""Test the STUNNING 1-line closed-form formula:
  B_{t_s/r_s}(u) = u^{C_+} * sum_{a=0}^{t_s - 1} u^{-2 P[a]}
  D_{t_s/r_s}(u) = u^{-C_+} * sum_{a=0}^{t_s - 1} u^{+2 P[a]}
where:
  -p_s * r_s == 1 (mod t_s)  (p_s even)
  tau[a] = (-1)^{floor(-a * p_s / t_s)}   (1 <= a <= t_s - 1)
  P[0] = 0, P[a] = sum_{j=1}^a tau[j]     (0 <= a <= t_s - 1)
  -r_s - 1 = k_0 * t_s + b                (0 <= b <= t_s - 1)
  C_+ = k_0 + P[b] + 1
and check whether the EXACT algebraic derivation of G_+^+(u) = (u - u^-1) * u^{C_+} * sum_{a=0}^{t-1} u^{-2 P[a]}
holds unconditionally!
"""
from __future__ import annotations

import math
import sys

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)


def beatty_BD(p: int, q: int):
    assert math.gcd(abs(p), abs(q)) == 1 and p % 2 == 1
    if q < 0:
        p, q = -p, -q
    if q == 0:
        return sp.Integer(1), sp.Integer(1)
    neg = p < 0
    if neg:
        p = -p
    S = [0]
    for i in range(1, 2 * q + 1):
        yi = (2 * i * p - 1) // (2 * q)
        S.append(S[-1] + (1 if yi % 2 == 0 else -1))
    mid = S[q]
    B = sp.expand(sum(u ** (2 * S[(2 * j * q + 1) // (2 * p)] - mid) for j in range(0, 2 * p, 2)))
    D = sp.expand(sum(u ** (2 * S[(2 * j * q + 1) // (2 * p)] - mid) for j in range(1, 2 * p, 2)))
    if neg:
        return D, B
    return B, D


def main():
    ok_cnt = 0
    fail_cnt = 0
    for ts in (1, 3, 5, 7, 9):
        for rs in range(-20, 21):
            if math.gcd(ts, abs(rs)) != 1:
                continue
            if ts == 1:
                ps_even = 0
            else:
                inv = pow(-rs, -1, ts)
                ps_even = inv if inv % 2 == 0 else inv + ts
            tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
            P = [0]
            for v in tau:
                P.append(P[-1] + v)
            k0, b = divmod(-rs - 1, ts)
            Cp = k0 + P[b] + 1
            cand_B = sp.expand(u**Cp * sum(u ** (-2 * P[a]) for a in range(ts)))
            B, D = beatty_BD(ts, rs)
            if sp.expand(cand_B - B) == 0:
                ok_cnt += 1
            else:
                fail_cnt += 1
                if fail_cnt <= 8:
                    print(f"  DIFF (t={ts}, r={rs:3d}): cand_B={cand_B}  vs  B={B}  | Cp={Cp}, P={P}")
    print(f"\nResult: {ok_cnt} EXACT matches, {fail_cnt} diffs out of {ok_cnt + fail_cnt}!")


if __name__ == "__main__":
    main()
