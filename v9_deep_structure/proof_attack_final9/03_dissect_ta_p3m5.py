"""Dissect the simplest family found in final9: T_a | P(3, -(2k+1))
and compute exact per-delta HFK(A), HFK(B), D_delta(t), Q_delta(t),
plus second/third derivatives at t = -1.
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
from hunt_lemma_d import numerator_glue, pretzel_tangle
from test_t_ckmc import div_once, mult_at, parse_kht_morse, poly_vec

TA_WORD = "r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2"


def format_laurent(d: dict[int, int]) -> str:
    if not d:
        return "0"
    parts = []
    for a in sorted(d):
        c = d[a]
        if c == 0:
            continue
        if a == 0:
            parts.append(f"{c:+d}")
        elif a == 1:
            parts.append(f"{c:+d}t")
        else:
            parts.append(f"{c:+d}t^{a}")
    return " ".join(parts)


def eval_derivs_at_m1(poly_dict: dict[int, int]) -> list[int]:
    """Return [P(-1), P'(-1), P''(-1)/2, P'''(-1)/6] using centered Laurent exponents."""
    # Shift so min exp >= 0 for safe integer arithmetic (multiplicity at -1 is shift-invariant)
    if not poly_dict:
        return [0, 0, 0, 0]
    m = min(poly_dict)
    vals = []
    for r in range(4):
        s = 0
        for a, c in poly_dict.items():
            e = a - m
            if e < r:
                continue
            # binomial(e, r)
            b = 1
            for j in range(1, r + 1):
                b = b * (e - j + 1) // j
            s += c * b * ((-1) ** (e - r))
        vals.append(s)
    return vals


def main() -> None:
    ta = parse_kht_morse(TA_WORD, n_top=2)
    print(f"T_a matching: {ta.matching()}, crossings: {len(ta.pd)}", flush=True)

    for q in (1, 3, 5, 7, 9):
        t0 = time.time()
        pr = pretzel_tangle(3, -q)
        A = numerator_glue(ta, pr)
        B = numerator_glue(ta, pr.mutate("R_y"))
        if len(A.link_components) != 1 or len(B.link_components) != 1:
            print(f"P(3,-{q}): link ({len(A.link_components)}, {len(B.link_components)})", flush=True)
            continue
        A.backtrack(15)
        B.backtrack(15)
        A.simplify("global")
        B.simplify("global")
        a, _ = P.hfk_laurent(A)
        b, _ = P.hfk_laurent(B)

        per = collections.defaultdict(dict)
        per_a = collections.defaultdict(dict)
        per_b = collections.defaultdict(dict)
        for k in set(a) | set(b):
            aa = a.get(k, 0)
            bb = b.get(k, 0)
            if aa:
                per_a[k[1]][k[0]] = aa
            if bb:
                per_b[k[1]][k[0]] = bb
            if aa - bb:
                per[k[1]][k[0]] = aa - bb

        print(f"\n=== T_a | P(3,-{q})  c={[len(A.crossings), len(B.crossings)]}  ({time.time()-t0:.1f}s) ===", flush=True)
        if not per:
            print("  D = 0", flush=True)
            continue
        for delta in sorted(per):
            dd = per[delta]
            dv = poly_vec(dd)
            km1 = mult_at(dv, -1)
            kp1 = mult_at(dv, 1)
            qv = list(dv)
            if km1 >= 4 and kp1 >= 2:
                for _ in range(4):
                    qv = div_once(qv, -1)
                for _ in range(2):
                    qv = div_once(qv, 1)
                if qv[0] < 0:
                    qv = [-x for x in qv]
            # Divide by (t-1)^2 (t+1)^2 to see the residual R(t) whose vanishing at -1 gives (t+1)^4!
            rv = list(dv)
            if km1 >= 2 and kp1 >= 2:
                for _ in range(2):
                    rv = div_once(rv, -1)
                for _ in range(2):
                    rv = div_once(rv, 1)
                if rv[0] < 0:
                    rv = [-x for x in rv]
            else:
                rv = []
            print(f"  delta={delta}: mult(-1)={km1}, mult(+1)={kp1}", flush=True)
            print(f"    D_delta(t) = {format_laurent(dd)}", flush=True)
            print(f"    D_delta/(t-1)^2(t+1)^2 = {rv}", flush=True)
            print(f"    Q_delta = D_delta/(t-1)^2(t+1)^4 = {qv}", flush=True)
            print(f"    derivs at -1 [D, D', D''/2, D'''/6] = {eval_derivs_at_m1(dd)}", flush=True)


if __name__ == "__main__":
    main()
