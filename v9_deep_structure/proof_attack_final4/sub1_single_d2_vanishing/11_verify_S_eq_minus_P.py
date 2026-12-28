"""Verify the exact 1-line relation between S_Beatty(k_j) and P[(j * r_s) % t_s]
for r_s > 0 (all j = 0..2*t_s-1, even AND odd!), plus S_Beatty(r_s) == -C_+.
"""
from __future__ import annotations

import math


def main():
    ok = tot = 0
    for ts in (1, 3, 5, 7, 9, 11):
        for rs in range(1, 26):
            if math.gcd(ts, rs) != 1:
                continue
            ps_even = 0 if ts == 1 else (pow(-rs, -1, ts) if pow(-rs, -1, ts) % 2 == 0 else pow(-rs, -1, ts) + ts)
            tau = [1 if ((-a * ps_even) // ts) % 2 == 0 else -1 for a in range(1, ts)]
            P = [0]
            for v in tau:
                P.append(P[-1] + v)
            k0, b = divmod(-rs - 1, ts)
            Cp = k0 + P[b] + 1

            S = [0]
            for i in range(1, 2 * rs + 1):
                yi = (2 * i * ts - 1) // (2 * rs)
                S.append(S[-1] + (1 if yi % 2 == 0 else -1))
            assert S[rs] == -Cp, f"S[rs]={S[rs]} != -Cp={-Cp} at ts={ts}, rs={rs}"
            for m in range(ts):
                j = 2 * m
                kj = (2 * j * rs + 1) // (2 * ts)
                assert S[kj] == -P[(j * rs) % ts]
            # Check odd j too: is S[kj] == -Cp - P[(j*rs)%ts] or something?
            # Since S[k_{j + ts}] = S[rs] - S[k_j] = -Cp - S[k_j]:
            #   for j odd, j + ts is EVEN!
            #   So S[k_j] = -Cp - S[k_{j + ts}] = -Cp + P[((j+ts)*rs) % ts] = -Cp + P[(j*rs) % ts]!!
            for m in range(ts):
                j = 2 * m + 1
                kj = (2 * j * rs + 1) // (2 * ts)
                assert S[kj] == -Cp + P[(j * rs) % ts]
            ok += 1
            tot += 1
    print(f"ASSERTED: {ok}/{tot} EXACT matches for:")
    print("  1. S_Beatty(r_s) == -C_+;")
    print("  2. S_Beatty(k_j) == -P[(j * r_s) % t_s]         (j even);")
    print("  3. S_Beatty(k_j) == -C_+ + P[(j * r_s) % t_s]   (j odd)!")


if __name__ == "__main__":
    main()
