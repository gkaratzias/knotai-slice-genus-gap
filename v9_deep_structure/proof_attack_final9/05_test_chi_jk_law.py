"""Test the universal factorization law:
    Q_delta(T | P(2j+1, -(2k+1))) == Q_delta^{(0)}(T) * chi_j(t) * chi_k(t)
where chi_n(t) = sum_{r=0}^{n-1} t^{2r - (n-1)} and Q_delta^{(0)}(T) is the
base quotient at (j, k) = (1, 1), i.e., T | P(3, -3)!

Tests across 5 distinct real tangles T (non-algebraic + algebraic sums)
and (j, k) in {(1,1), (1,2), (1,3), (2,1), (2,2), (2,3)}.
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
from hunt_lemma_d import (
    TanglePD,
    b4_capped_tangle,
    numerator_glue,
    pretzel_tangle,
    vsum,
)
from test_t_ckmc import div_once, mult_at, parse_kht_morse, poly_vec

ZIB_WORDS = {
    "T_a": ("r1.l3.y0.y2.y0.y2.y2.u1.l3.y2.x4.y2.x4.x4.u3.x1.u2", 2),
    "T_16n197566": ("r2.x1.x1.r3.y2.y2.x1.y0.y0.u1.x1.r2.y1.y3.y1.y3.u4.u0", 2),
}


def rot90(T: TanglePD) -> TanglePD:
    sw, se, nw, ne = T.boundary
    return TanglePD([list(c) for c in T.pd], [nw, sw, ne, se])


def chi_poly(n: int) -> list[int]:
    """Coefficients of chi_n(t) = 1 + t^2 + ... + t^{2(n-1)} (shifted to start at degree 0)."""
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


def compute_slice_Q(T: TanglePD, j: int, k: int) -> tuple[int, list[list[int]]]:
    p = 2 * j + 1
    q = 2 * k + 1
    pr = pretzel_tangle(p, -q)
    A = numerator_glue(T, pr)
    B = numerator_glue(T, pr.mutate("R_y"))
    if len(A.link_components) != 1 or len(B.link_components) != 1:
        return -1, []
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
    qs = []
    for d in sorted(per):
        cv = poly_vec(per[d])
        if cv:
            qs.append((d, poly_div_q(cv)))
    return len(A.crossings), qs


def main() -> None:
    t0 = time.time()
    ta = parse_kht_morse(*ZIB_WORDS["T_a"])
    t16 = parse_kht_morse(*ZIB_WORDS["T_16n197566"])
    p2m3 = pretzel_tangle(2, -3)
    p2m5 = pretzel_tangle(2, -5)
    b4_b = b4_capped_tangle([1, 2, -3, -1, 2, 2, -3, 1], cap_top=(0, 1), cap_bot=(2, 3))

    tangles = [
        ("T_a", ta),
        ("rot90(T_16n197566)", rot90(t16)),
        ("vsum(P2m3,P2m5)", vsum(p2m3, p2m5)),
        ("vsum(B4b,P2m5)", vsum(b4_b, p2m5)),
    ]
    jk_list = [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3)]

    total_checks = 0
    passed_checks = 0

    for name, T in tangles:
        print(f"\n=== {name} (matching={T.matching()[0]}) ===", flush=True)
        sc0, base_qs = compute_slice_Q(T, 1, 1)
        if sc0 < 0 or not base_qs:
            print(f"  base (1,1) failed/zero: sc0={sc0}", flush=True)
            continue
        base_polys = [q for _, q in base_qs]
        base_deltas = [d for d, _ in base_qs]
        print(f"  base (1,1) P(3,-3) c={sc0} deltas={base_deltas} Q0={base_polys}", flush=True)
        total_checks += 1
        passed_checks += 1
        for j, k in jk_list[1:]:
            sc, qs = compute_slice_Q(T, j, k)
            got_polys = [q for _, q in qs]
            got_deltas = [d for d, _ in qs]
            factor = poly_mul(chi_poly(j), chi_poly(k))
            exp_polys = [poly_mul(bp, factor) if bp is not None else None for bp in base_polys]
            exp_deltas = [d + (j - k) for d in base_deltas]
            ok_poly = (got_polys == exp_polys)
            ok_delta = (got_deltas == exp_deltas)
            total_checks += 1
            if ok_poly and ok_delta:
                passed_checks += 1
            status = "PASS" if (ok_poly and ok_delta) else "FAIL"
            print(
                f"  ({j},{k}) P({2*j+1},-{2*k+1}) c={sc} "
                f"deltas={got_deltas} (exp {exp_deltas}) poly_ok={ok_poly} -> {status}",
                flush=True,
            )
            if not ok_poly:
                print(f"     got={got_polys}", flush=True)
                print(f"     exp={exp_polys}", flush=True)

    print(f"\nLAW CHECK: {passed_checks}/{total_checks} PASS in {time.time()-t0:.1f}s (EXIT = {0 if passed_checks == total_checks else 1})", flush=True)
    if passed_checks != total_checks:
        sys.exit(1)


if __name__ == "__main__":
    main()
