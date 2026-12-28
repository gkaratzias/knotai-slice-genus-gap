"""Test P(2,-3) [V] x (P(2,-3)*v1 [D]) and other V x D pairs directly in SnapPy!

Also check the EXACT theoretical formula for Case II in v_w = H when:
  - T_V (V-tangle) has a in 2Z (EVEN)
  - T_D (D-tangle) has b in 2Z+1 (ODD)
"""
from __future__ import annotations

import collections
import sys
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "case3b_round2"))

from hunt_lemma_d import TanglePD, hsum, numerator_glue, pretzel_tangle, vsum, vtwist
import test_possibility_b as P


def poly_vec(cnt: dict[int, int]) -> list[int]:
    nz = {k: v for k, v in cnt.items() if v != 0}
    if not nz:
        return []
    lo, hi = min(nz), max(nz)
    return [nz.get(i, 0) for i in range(lo, hi + 1)]


def mult_at(v: list[int], r: int) -> int:
    if not v:
        return 999
    cur = list(v)
    k = 0
    while len(cur) > 1:
        val = sum(c * (r ** i) for i, c in enumerate(cur))
        if val != 0:
            break
        q, acc = [], 0
        for c in cur[:-1]:
            acc = acc * r + c
            q.append(acc)
        assert acc * r + cur[-1] == 0
        cur = q
        k += 1
    return k


def eval_pair(name: str, T1: TanglePD, T2: TanglePD):
    m1, m2 = T1.matching(), T2.matching()
    if m1 == m2:
        print(f"  {name}: LINK (both {m1})")
        return
    for kind in ("R_x", "R_y", "R_z"):
        A = numerator_glue(T1, T2)
        B = numerator_glue(T1, T2.mutate(kind))
        if len(A.link_components) != 1 or len(B.link_components) != 1:
            print(f"  {name} ({kind}): link")
            continue
        A.simplify("global")
        B.simplify("global")
        if len(A.crossings) > 34 or len(B.crossings) > 34:
            print(f"  {name} ({kind}): large ({len(A.crossings)}, {len(B.crossings)})")
            continue
        try:
            iso = A.exterior().is_isometric_to(B.exterior())
        except Exception:
            iso = None
        h, _ = P.hfk_laurent(A)
        g, _ = P.hfk_laurent(B)
        per = collections.defaultdict(collections.Counter)
        tot = collections.Counter()
        dl = collections.Counter()
        for k in set(h) | set(g):
            v = h.get(k, 0) - g.get(k, 0)
            if v:
                per[k[1]][k[0]] += v
                tot[k[0]] += v
                dl[k[1]] += v
        if not tot:
            print(f"  {name} ({kind}) [{m1}x{m2}]: iso={iso} D=0")
        else:
            dv = poly_vec(tot)
            sm = {str(d): mult_at(poly_vec(c), -1) for d, c in sorted(per.items())}
            print(f"  HIT! {name} ({kind}) [{m1}x{m2}]: iso={iso} mult(t+1)={mult_at(dv,-1)} "
                  f"mult(t-1)={mult_at(dv,1)} slices={sm} D={dv} delta_bad={sum(1 for v in dl.values() if v)}")


def main():
    print("=== 1. Theoretical check of Case II for (a even, b odd) in v_w = H ===")
    u = sp.Symbol("u", positive=True)
    t = sp.Symbol("t")
    Vt = u + u**-1
    # Single i_1(0/1) curve pair: HF(i_1(P), i_1(P)) = u^2 Vt^2, HF(i_1(P), i_1(P')) = u^-2 Vt^2
    # Wait: delta difference gives + on one, - on the other!
    for a, b in [(2, 1), (2, 2), (1, 1)]:
        # In single delta slice, (P,P) - (P,P') for M=N=1:
        #   D(u) = (u^a - u^-a)(u^b - u^-b) * (u^2 - u^-2) * Vt^2
        D_u = sp.expand((u**a - u**-a) * (u**b - u**-b) * (u**2 - u**-2) * Vt**2)
        D_hfk = sp.cancel(D_u / Vt)
        print(f"  M=N=1 (a={a}, b={b}):")
        print(f"    D(u)    = {sp.factor(D_u)}")
        print(f"    D(u)/Vt = {sp.factor(D_hfk)}")
        if a == 2 and b == 1:
            print(f"    In t: D(u)/Vt = {sp.factor(D_hfk.subs(u, sp.sqrt(t)))}")
            assert sp.simplify(D_hfk.subs(u, sp.sqrt(t)) - (t - t**-1)**3) == 0
            print("    ASSERTED: M=N=1 (a=2, b=1) gives D_HFK(t) = (t - t^-1)^3 = (t-1)^3 (t+1)^3 / t^3!")

    print("\n=== 2. Real SnapPy test: P(2,-3) [V] x D-tangles carrying 0/1 curves! ===")
    p2m3 = pretzel_tangle(2, -3)
    p2m3_v1 = vsum(p2m3, vtwist(1))
    p2m3_vm1 = vsum(p2m3, vtwist(-1))
    p2m5 = pretzel_tangle(2, -5)
    p2m5_v1 = vsum(p2m5, vtwist(1))
    p4m3_v1 = vsum(pretzel_tangle(4, -3), vtwist(1))
    p2m3_h1 = hsum(p2m3, vtwist(1))

    print(f"  matchings: p2m3={p2m3.matching()}, p2m3_v1={p2m3_v1.matching()}, p2m3_h1={p2m3_h1.matching()}")
    eval_pair("P(2,-3) x P(2,-3)*v1", p2m3, p2m3_v1)
    eval_pair("P(2,-3) x P(2,-3)*v(-1)", p2m3, p2m3_vm1)
    eval_pair("P(2,-3) x P(2,-5)*v1", p2m3, p2m5_v1)
    eval_pair("P(2,-3) x P(4,-3)*v1", p2m3, p4m3_v1)
    eval_pair("P(2,-3) x P(2,-3)*h1", p2m3, p2m3_h1)
    # Also test rot90 of V x D = H x D (v_w = V)
    eval_pair("P(2,-3)*v1 x P(2,-5)*v1", p2m3_v1, p2m5_v1)
    eval_pair("P(2,-3)*v1 x P(2,-3)", p2m3_v1, p2m3)


if __name__ == "__main__":
    main()
