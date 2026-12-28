"""Compare the exact t_s exponents of:
  LHS: C_+ - 2 P[a]   (a = 0 .. t_s - 1)
  RHS: B_{t_s / r_s}  exponents  (m = 0 .. t_s - 1, j = 2m)
to spot the 1-line bijection between a and m!
"""
from __future__ import annotations

import math


def compare_exps(ts: int, rs: int):
    ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-rs - 1, ts)
    Cp = k0 + P[b] + 1
    lhs = [Cp - 2 * P[a] for a in range(ts)]

    # RHS: B_{ts/rs}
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
        # B_{ts / -rq} = D_{ts / rq} (odd j = 2m + 1)
        rhs = [2 * S[(2 * (2 * m + 1) * rq + 1) // (2 * ts)] - mid for m in range(ts)]

    print(f"ts={ts} rs={rs:2d} (b={b}, Cp={Cp:2d}):")
    print(f"  lhs (a=0..t-1): {lhs}  sorted={sorted(lhs)}")
    print(f"  rhs (m=0..t-1): {rhs}  sorted={sorted(rhs)}")
    assert sorted(lhs) == sorted(rhs)


def main():
    compare_exps(5, 2)
    compare_exps(5, -2)
    compare_exps(5, 3)
    compare_exps(5, 4)
    compare_exps(7, 3)
    compare_exps(7, -3)
    compare_exps(7, 5)


if __name__ == "__main__":
    main()
