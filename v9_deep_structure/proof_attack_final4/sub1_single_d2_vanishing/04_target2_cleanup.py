"""Inspect the exact index-relabeling structure of:
  1. Piece 1 + Piece 2 == (u - u^-1) * u^{C_+} * sum_{a=0}^{t_s-1} u^{-2 P_a}
  2. u^{C_+} * sum_{a=0}^{t_s-1} u^{-2 P_a} == B_{t_s/r_s}(u)
  3. C_- == C_+ + 2
for ALL odd t_s, ALL b in {0..t_s-1}, and ALL coprime r_s!
"""
from __future__ import annotations

import math
import sys

import sympy as sp

sys.dont_write_bytecode = True

u = sp.Symbol("u", positive=True)


def inspect_p1_p2(ts: int, rs: int):
    ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
    tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
    P = [0]
    for v in tau:
        P.append(P[-1] + v)
    k0, b = divmod(-rs - 1, ts)
    Cp = k0 + P[b] + 1
    k0m, bm = divmod(rs - 1, ts)
    Cm = -k0m + P[bm] + 1
    print(f"\nt_s={ts}, r_s={rs}, p_s={ps_even}, b_+={b}, k0_+={k0}, C_+={Cp}, b_-={bm}, k0_-={k0m}, C_-={Cm}, Cm-Cp={Cm-Cp}")
    print(f"  tau = {tau}")
    print(f"  P   = {P}")

    # Check the EXACT identity:
    #   b_+ + b_- == t_s - 2 (mod t_s)  and  C_- == C_+ + 2!
    # Check: (-rs - 1) + (rs - 1) = -2!
    #   So (k0_+ + k0_-) * t_s + (b_+ + b_-) = -2!
    #   Case 1: b_+ <= t_s - 2 => b_- = t_s - 2 - b_+, k0_+ + k0_- = -1.
    #   Case 2: b_+ == t_s - 1 => b_- = t_s - 1, k0_+ + k0_- = -2.
    # In Case 1: P[b_-] = P[t_s - 2 - b_+]. Wait: P[t_s - 1 - a] = P[a], NOT t_s - 2!
    # WAIT: let's check Cm - Cp!
    assert Cm == Cp + 2, f"Cm={Cm} != Cp+2={Cp+2}"

    # Print normalized Piece 1 / u^{C_+}, Piece 2 / u^{C_+}, and target / u^{C_+}
    rho = tau + [1]  # rho[r-1] for r=1..ts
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
    tgt = sp.expand((u - u**-1) * sum(u**(-2 * P[a]) for a in range(ts)))
    print(f"  Piece1/u^C = {sp.expand(p1)}")
    print(f"  Piece2/u^C = {sp.expand(p2)}")
    print(f"  Target/u^C = {tgt}")
    assert sp.expand(p1 + p2 - tgt) == 0


def check_Cm_Cp_all():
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
            k0p, bp = divmod(-rs - 1, ts)
            k0m, bm = divmod(rs - 1, ts)
            Cp = k0p + P[bp] + 1
            Cm = -k0m + P[bm] + 1
            tot += 1
            if Cm == Cp + 2:
                ok += 1
            else:
                print(f"  FAIL Cm!=Cp+2 at ts={ts}, rs={rs}: Cp={Cp}, Cm={Cm}, bp={bp}, bm={bm}, P={P}")
    print(f"\nCm == Cp + 2: {ok}/{tot}")


def main():
    inspect_p1_p2(3, -1)
    inspect_p1_p2(3, -2)
    inspect_p1_p2(5, -2)
    inspect_p1_p2(5, -4)
    check_Cm_Cp_all()


if __name__ == "__main__":
    main()
