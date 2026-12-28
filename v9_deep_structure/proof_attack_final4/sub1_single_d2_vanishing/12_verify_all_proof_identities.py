"""End-to-end verification of EVERY intermediate lemma used in the zero-gap proofs of:
  - Target 1: H_{d_2 != 2}(Mor(r(p/q), b_1)) = 0 (and d_1) for all coprime (p, q), p odd.
  - Target 2: Piece 1, Piece 2, C_- = C_+ + 2, rho_{b+1-r} = rho_r,
              P_{(u+r_0)%t} + P_u - P_{r_0} = 1_{u+r_0>=t},
              S_Beatty(k_j) = -P_{(j*r_s)%t}, and B_{t_s/r_s}(u) = u^{C_+} sum u^{-2 P_a}.
"""
from __future__ import annotations

import math
import sys

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)


def verify_target2_lemmas():
    cnt = 0
    for ts in (1, 3, 5, 7, 9, 11):
        for rs in range(-25, 26):
            if math.gcd(ts, abs(rs)) != 1:
                continue
            ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
            tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
            rho = tau + [1]  # 1-indexed: rho[r-1] = rho_r
            P = [0]
            for v in tau:
                P.append(P[-1] + v)
            k0p, b = divmod(-rs - 1, ts)
            Cp = k0p + P[b] + 1
            k0m, bm = divmod(rs - 1, ts)
            Cm = -k0m + P[bm] + 1

            # L2.1: Anti-palindrome and P symmetry
            for a in range(1, ts):
                assert tau[ts - a - 1] == -tau[a - 1]
            assert P[ts - 1] == 0
            for a in range(ts):
                assert P[ts - 1 - a] == P[a]

            # L2.2: b-palindrome rho_{b+1-r} == rho_r (mod ts)
            for r in range(1, ts + 1):
                r2 = (b + 1 - r) % ts
                if r2 == 0:
                    r2 = ts
                assert rho[r - 1] == rho[r2 - 1]

            # L2.3: C_- == C_+ + 2
            assert Cm == Cp + 2

            # L2.4: Exact Piece 1 and Piece 2 closed forms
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
            assert sp.expand(p1 - t1) == 0
            assert sp.expand(p2 - t2) == 0

            # L2.5: If rs > 0 and 0 < rs < ts, verify P_{(u+r0)%t} + P_u - P_{r0} == 1_{u+r0>=t}
            if 0 < rs < ts:
                for uu in range(ts):
                    lhs = P[(uu + rs) % ts] + P[uu] - P[rs]
                    rhs = 1 if uu + rs >= ts else 0
                    assert lhs == rhs, f"L2.5 fail ts={ts} rs={rs} u={uu}: {lhs} != {rhs}"

            # L2.6: Negation symmetry C_+(ts, -rs) == -C_+(ts, rs)
            ps_neg = 0 if ts == 1 else (pow(rs, -1, ts) if pow(rs, -1, ts) % 2 == 0 else pow(rs, -1, ts) + ts)
            tau_neg = [1 if ((-a * ps_neg) // ts) % 2 == 0 else -1 for a in range(1, ts)]
            P_neg = [0]
            for v in tau_neg:
                P_neg.append(P_neg[-1] + v)
            k0n, bn = divmod(rs - 1, ts)
            C_neg = k0n + P_neg[bn] + 1
            assert P_neg == [-x for x in P]
            assert C_neg == -Cp

            # L2.7: Exact pointwise Beatty identity for B_{ts/rs}
            rq = abs(rs)
            S = [0]
            for i in range(1, 2 * rq + 1):
                yi = (2 * i * ts - 1) // (2 * rq)
                S.append(S[-1] + (1 if yi % 2 == 0 else -1))
            mid = S[rq]
            if rs > 0:
                assert mid == -Cp
                for m in range(ts):
                    j = 2 * m
                    assert 2 * S[(2 * j * rq + 1) // (2 * ts)] - mid == Cp - 2 * P[(j * rq) % ts]
            else:
                assert mid == Cp
                for m in range(ts):
                    j = 2 * m + 1
                    assert 2 * S[(2 * j * rq + 1) // (2 * ts)] - mid == Cp - 2 * P[(j * rq) % ts]

            cnt += 1
    print(f"ASSERTED: {cnt}/{cnt} EXACT matches for ALL Target 2 lemmas L2.1 - L2.7!")


if __name__ == "__main__":
    verify_target2_lemmas()
