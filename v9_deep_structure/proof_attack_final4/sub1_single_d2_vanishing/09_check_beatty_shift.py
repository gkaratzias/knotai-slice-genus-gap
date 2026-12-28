"""Check the exact 1-line identity connecting rhs[m] (from Beatty formula for B_{t_s/r_s})
to lhs[a] = C_+ - 2 P[a] for ALL coprime (t_s, r_s) with t_s odd!
"""
from __future__ import annotations

import math


def check_step_identity(ts: int, rs: int):
    ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-rs - 1, ts)
    Cp = k0 + P[b] + 1

    # Compute rhs[m] for m = 0..ts-1
    if rs > 0:
        S = [0]
        for i in range(1, 2 * rs + 1):
            yi = (2 * i * ts - 1) // (2 * rs)
            S.append(S[-1] + (1 if yi % 2 == 0 else -1))
        mid = S[rs]
        rhs = [2 * S[(2 * (2 * m) * rs + 1) // (2 * ts)] - mid for m in range(ts)]
    else:
        rq = -rs
        S = [0]
        for i in range(1, 2 * rq + 1):
            yi = (2 * i * ts - 1) // (2 * rq)
            S.append(S[-1] + (1 if yi % 2 == 0 else -1))
        mid = S[rq]
        rhs = [2 * S[(2 * (2 * m + 1) * rq + 1) // (2 * ts)] - mid for m in range(ts)]

    # Check exact affine bijection rhs[m] == Cp - 2 * P[(c * m + sh) % ts]
    aff = [(c, sh) for c in range(1, ts) for sh in range(ts)
           if all(rhs[m] == Cp - 2 * P[(c * m + sh) % ts] for m in range(ts))]
    print(f"ts={ts} rs={rs:3d} (-rs%t={(-rs)%ts}, b={b}) Cp={Cp:2d} rhs[0]={rhs[0]:2d} | aff(c,sh)={aff[:4]}")
    assert aff, f"No affine bijection for ts={ts}, rs={rs}!"


def main():
    for ts in (3, 5, 7):
        for rs in range(-10, 11):
            if math.gcd(ts, abs(rs)) == 1:
                check_step_identity(ts, rs)


if __name__ == "__main__":
    main()
