"""Find the exact 1-line index bijection proving:
  Piece 2 / u^{C_+} == (u - u^-1) * sum_{a=1..ts-1 : tau[a] == +1} u^{-2 P[a]}
by comparing P[r] - P[b] (with fl in {0, -1}) to -P[s(r)]!
"""
from __future__ import annotations

import math


def check_shift(ts: int, rs: int):
    ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-rs - 1, ts)
    rho = tau + [1]  # rho[r-1] for r=1..ts

    # Check the EXACT identity relating rho[(r) mod ts] to rho[(r + b + 1) mod ts]!
    # Actually: let r_new = (b - 1 - r) % ts!
    # Check:
    #   S_ext[0] = 0, S_ext[a] = sum_{j=1}^a rho[j-1]  (so S_ext[ts] = 1!)
    S = [0]
    for v in rho:
        S.append(S[-1] + v)
    # Check the value of S[(r) % ts] + ((r)//ts) - (S[b] + 0) vs -P[(b - 1 - r) % ts]
    # Test linear shifts r -> (A*r + B) mod ts:
    for r in range(1, ts + 1):
        pass
    matches = []
    for sign in (+1, -1):
        for sh in range(ts):
            ok = True
            for r in range(1, ts):
                s = (sign * r + sh) % ts
                if s == 0:
                    s = ts
                # Compare rho[r-1] with -rho[s-1] or +rho[s-1]
                if rho[r - 1] != -rho[s - 1]:
                    ok = False
                    break
            if ok:
                matches.append((sign, sh, "neg"))
            ok = True
            for r in range(1, ts):
                s = (sign * r + sh) % ts
                if s == 0:
                    s = ts
                if rho[r - 1] != rho[s - 1]:
                    ok = False
                    break
            if ok:
                matches.append((sign, sh, "pos"))
    # Also check: P[r] - P[b] + fl  vs  -P[s] for s = b - 1 - r mod ts!
    # Specifically, for r = 1..b-1 (fl=0): compare (P[r] - P[b]) with -P[?]
    # For r = b..ts-1 (fl=-1): compare (P[r] - P[b] - 1) with -P[?]
    lhs_pairs = []
    for r in range(1, ts):
        fl = 0 if r <= b - 1 else -1
        lhs_pairs.append((rho[r - 1], rho[r % ts], P[r] - P[b] + fl))
    # Compare with RHS_2: for s = 1..ts-2: (rho[s-1], rho[s], -P[s])
    rhs_vals = sorted((rho[s - 1], rho[s], -P[s]) for s in range(1, ts))
    # Check exact multiset of exponent (P[r] - P[b] + fl) for cr != 0 vs -P[s] for (rho[s], rho[s-1]) != eq
    lhs_set = sorted((rho[r - 1], rho[r % ts], P[r] - P[b] + (0 if r <= b - 1 else -1))
                     for r in range(1, ts + 1) if rho[r - 1] != rho[r % ts])
    rhs_set = sorted((rho[s], rho[s - 1], -P[s])
                     for s in range(1, ts - 1) if rho[s - 1] != rho[s])
    print(f"ts={ts} rs={rs:2d} b={b}: lhs_cr_len={len(lhs_set)} rhs_cr_len={len(rhs_set)} | rho_sym={matches}")
    print(f"  lhs (rho_r, rho_r+1, P_r-P_b+fl): {lhs_set}")
    print(f"  rhs (rho_s+1, rho_s, -P_s)      : {rhs_set}")


def main():
    check_shift(5, -2)
    check_shift(7, -5)
    check_shift(7, -2)


if __name__ == "__main__":
    main()
