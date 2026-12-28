"""Verify the EXACT POINTWISE identity:
  For r_s > 0 (j = 2m even, 0 <= m < t_s):
    2 S_Beatty(k_j) - S_Beatty(r_s) == C_+ - 2 P[(j * r_s) % t_s]
  For r_s < 0 (j = 2m+1 odd, 0 <= m < t_s, r_q = -r_s > 0):
    2 S_Beatty(k_j) - S_Beatty(r_q) == C_+ - 2 P[(j * r_q) % t_s]
AND verify that we also have the EXACT 1-line algebraic relation between
  S_Beatty(k_j)  and  P[(j * |r_s|) % t_s]!
"""
from __future__ import annotations

import math


def main():
    ok = tot = 0
    for ts in (1, 3, 5, 7, 9, 11):
        for rs in range(-25, 26):
            if math.gcd(ts, abs(rs)) != 1:
                continue
            ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
            tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
            P = [0]
            for v in tau:
                P.append(P[-1] + v)
            k0, b = divmod(-rs - 1, ts)
            Cp = k0 + P[b] + 1

            rq = abs(rs)
            S = [0]
            for i in range(1, 2 * rq + 1):
                yi = (2 * i * ts - 1) // (2 * rq)
                S.append(S[-1] + (1 if yi % 2 == 0 else -1))
            mid = S[rq]
            if rs > 0:
                for m in range(ts):
                    j = 2 * m
                    lhs = 2 * S[(2 * j * rq + 1) // (2 * ts)] - mid
                    rhs = Cp - 2 * P[(j * rq) % ts]
                    assert lhs == rhs, f"FAIL ts={ts} rs={rs} j={j}: {lhs} != {rhs}"
            else:
                for m in range(ts):
                    j = 2 * m + 1
                    lhs = 2 * S[(2 * j * rq + 1) // (2 * ts)] - mid
                    rhs = Cp - 2 * P[(j * rq) % ts]
                    assert lhs == rhs, f"FAIL ts={ts} rs={rs} j={j}: {lhs} != {rhs}"
            ok += 1
            tot += 1
    print(f"ASSERTED: {ok}/{tot} EXACT POINTWISE matches (ALL t_s odd <= 11, ALL |r_s| <= 25)!!")


if __name__ == "__main__":
    main()
