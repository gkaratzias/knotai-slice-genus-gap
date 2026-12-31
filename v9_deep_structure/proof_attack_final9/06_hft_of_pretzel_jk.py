"""Test the exact HFT / R_y-difference structure of the 2-strand pretzel
tangle P(2j+1, -(2k+1)):
  1. Check HFK of the 2-strand pretzel closures P(2j+1, -(2k+1)) | Q(r/s)
     for small rational tangles Q(r/s) to determine its exact rank and HFT
     rational/irrational structure.
  2. Test the exact chi_j(t)*chi_k(t) factorization law for (j,k) up to (3,3)
     on T_a and check (j,k) = (0,k), (j,0) (should give D = 0).
  3. Check the EXACT difference D_delta(T_a | P(3,-3)) vs the HFT prediction
     for P(2j+1, -(2k+1))'s irrational part:
       f_{P(2j+1,-(2k+1))}(t) - f_{P(2j+1,-(2k+1))}(t^-1) = (t^2 - t^-2) * chi_j(t) * chi_k(t)?
"""
from __future__ import annotations

import collections
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "case3b_round2"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "zibrowius_tests"))

import test_possibility_b as P
from hunt_lemma_d import TanglePD, hsum, numerator_glue, pretzel_tangle, vsum, vtwist
from test_t_ckmc import div_once, mult_at, parse_kht_morse, poly_vec

TA_WORD = "r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2"


def chi_poly(n: int) -> list[int]:
    out = [0] * (2 * n - 1)
    for r in range(n):
        out[2 * r] = 1
    return out


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_div_q(vec: list[int]) -> list[int] | None:
    if not vec or mult_at(vec, -1) < 4 or mult_at(vec, 1) < 2:
        return None
    q = list(vec)
    for _ in range(4):
        q = div_once(q, -1)
    for _ in range(2):
        q = div_once(q, 1)
    if q[0] < 0:
        q = [-x for x in q]
    return q


def rational_closure_hfk(T: TanglePD, mode: str) -> tuple[int, dict]:
    from spherogram import Link
    if mode == "N":
        rep = {T.boundary[2]: T.boundary[0], T.boundary[3]: T.boundary[1]}
    elif mode == "D":
        rep = {T.boundary[1]: T.boundary[0], T.boundary[3]: T.boundary[2]}
    else:
        raise ValueError(mode)

    def sub(e):
        while e in rep:
            e = rep[e]
        return e

    pd = [[sub(x) for x in q] for q in T.pd]
    vals = sorted({x for q in pd for x in q})
    mp = {v: i + 1 for i, v in enumerate(vals)}
    L = Link([[mp[x] for x in q] for q in pd])
    if len(L.link_components) != 1:
        return -len(L.link_components), {}
    L.backtrack(15)
    L.simplify("global")
    h, _ = P.hfk_laurent(L)
    return sum(h.values()), h


def fmt_hfk(h: dict) -> str:
    by_d = collections.defaultdict(dict)
    for (a, d), r in h.items():
        by_d[d][a] = r
    parts = []
    for d in sorted(by_d):
        s = ", ".join(f"{a}:{r}" for a, r in sorted(by_d[d].items()))
        parts.append(f"d={d}{{{s}}}")
    return " | ".join(parts)


def main() -> None:
    print("=== 1. Closure HFK of P(2j+1, -(2k+1)) (mode D = 1-comp knot) ===", flush=True)
    for j in (0, 1, 2):
        for k in (0, 1, 2):
            p, q = 2 * j + 1, 2 * k + 1
            pr = pretzel_tangle(p, -q)
            rk_n, h_n = rational_closure_hfk(pr, "N")
            rk_d, h_d = rational_closure_hfk(pr, "D")
            print(f"  P({p},-{q}) match={pr.matching()[0]} rk_N={rk_n} rk_D={rk_d}", flush=True)
            if rk_d > 0 and max(j, k) <= 1:
                print(f"     D-closure HFK: {fmt_hfk(h_d)}", flush=True)

    print("\n=== 2. Check T_a | P(2j+1, -(2k+1)) including (j,k)=(0,*), (*,0), and (3,1..3) ===", flush=True)
    ta = parse_kht_morse(TA_WORD, n_top=2)
    t0 = time.time()
    ok = 0
    tot = 0
    for j in (0, 1, 2, 3):
        for k in (0, 1, 2, 3):
            p, q = 2 * j + 1, 2 * k + 1
            pr = pretzel_tangle(p, -q)
            A = numerator_glue(ta, pr)
            B = numerator_glue(ta, pr.mutate("R_y"))
            if len(A.link_components) != 1 or len(B.link_components) != 1:
                print(f"  ({j},{k}) P({p},-{q}): link", flush=True)
                continue
            A.backtrack(15)
            B.backtrack(15)
            A.simplify("global")
            B.simplify("global")
            a, _ = P.hfk_laurent(A)
            b, _ = P.hfk_laurent(B)
            per = collections.defaultdict(collections.Counter)
            for key in set(a) | set(b):
                v = a.get(key, 0) - b.get(key, 0)
                if v:
                    per[key[1]][key[0]] += v
            tot += 1
            if j == 0 or k == 0:
                passed = (len(per) == 0)
                if passed:
                    ok += 1
                print(f"  ({j},{k}) P({p},-{q}) c={len(A.crossings)} D=0? {passed}", flush=True)
            else:
                got_d = sorted(per)
                got_q = [poly_div_q(poly_vec(per[d])) for d in got_d]
                exp_d = [j - k, j - k + 1]
                exp_q = [poly_mul(chi_poly(j), chi_poly(k))] * 2
                passed = (got_d == exp_d and got_q == exp_q)
                if passed:
                    ok += 1
                print(f"  ({j},{k}) P({p},-{q}) c={len(A.crossings)} deltas={got_d} match={passed}", flush=True)
    print(f"\nDONE in {time.time()-t0:.1f}s | {ok}/{tot} PASS (EXIT = {0 if ok == tot else 1})", flush=True)
    if ok != tot:
        sys.exit(1)


if __name__ == "__main__":
    main()
