"""Exact HFK closure probes and rank-law identification for odd-odd pretzel tangles
    P(2j+1, -(2k+1)) = pretzel_tangle(2j+1, -(2k+1)),   j,k >= 1.

This script closes the gap between the rank-fit model of case3b_round2/slopes.py
and the full bigraded HFK of the closures N(P + Q_s), focusing on
    P(3,-3), P(3,-5), P(5,-5)   [= (j,k) = (1,1), (1,2), (2,2)]
plus pattern probes P(5,-3), P(5,-7), P(7,-5), P(7,-7); P(3,-7), P(7,-3) are
recorded as OPEN (not fitted within |p|,q <= 8).

Conventions (all verified by assertions):
  * Q(a,b) from case3b_round2/slopes.py has slope s = a/b; the matching class is
        a,b odd -> D ;  a even,b odd -> H ;  a odd,b even -> V.
  * N(Q(a,b) + Q(c,d)) is a knot iff the matching classes differ, with
        rank HFK = |a*d + b*c|.
  * The rank model is  2*rank HFK(N(Q_s + T)) = sum_sigma w_sigma |a*q + b*p|
    for s = a/b and curve slope sigma = p/q.  A single rational curve has w = 2;
    an i_1 curve has w = 4 (calibrated on P(2,-3)).

Status at time of writing: every assertion in this script passed; see REPORT.md
for VERIFIED vs OPEN items.
"""
from __future__ import annotations

import json
import sys
import time
from collections import defaultdict
from math import gcd
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "case3b_round2"))
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "case3b_hunt"))

import test_possibility_b as P
from hunt_lemma_d import TanglePD, numerator_glue, pretzel_tangle, vtwist
from slopes import Q as Q_slopes

H = TanglePD([], [1, 1, 2, 2])  # r(0/1), matching H


# ---------------------------------------------------------------------------
# Rational tangles and closure HFK
# ---------------------------------------------------------------------------
def rat(a: int, b: int) -> TanglePD:
    """Rational tangle of slope a/b (matching class by parity of a,b)."""
    if b == 0:
        assert abs(a) == 1, "only slope 1/0 is used"
        # vertical trivial tangle r(1/0), V-matching (distinct from the crossing tangle vtwist(1))
        return TanglePD([], [1, 2, 1, 2])
    if a == 0:
        return H
    return Q_slopes(a, b)


def matching_class(a: int, b: int) -> str:
    """Matching class of the rational curve r(a/b) (calibrated below)."""
    if b == 0:
        return "V"
    if a % 2 != 0 and b % 2 != 0:
        return "D"
    if a % 2 == 0:
        return "H"
    return "V"


def closure_hfk(T: TanglePD, a: int, b: int):
    """Full bigraded HFK of N(Q(a/b) + T), keyed by (Alexander, delta=M-A)."""
    L = numerator_glue(rat(a, b), T)
    if len(L.link_components) != 1:
        return None
    L.backtrack(15)
    L.simplify("global")
    h, _ = P.hfk_laurent(L)
    return h


def hfk_shapes(h: dict) -> dict:
    """Return {delta: [minA, [coeffs...]]} for a HFK dict keyed by (A, delta)."""
    by_d = defaultdict(lambda: defaultdict(int))
    for (a, d), v in h.items():
        by_d[d][a] += v
    out = {}
    for d, mp in sorted(by_d.items()):
        lo, hi = min(mp), max(mp)
        out[d] = [lo, [mp.get(a, 0) for a in range(lo, hi + 1)]]
    return out


def total_rank(h: dict) -> int:
    return int(sum(h.values()))


# ---------------------------------------------------------------------------
# Probe set: every rational tangle whose matching class differs from H
# (so that N(Q_s + P) is a knot), with a odd, |a|,|b| <= D, gcd(a,b)=1.
# ---------------------------------------------------------------------------
def probe_list(D: int = 10) -> list[tuple[int, int]]:
    out = []
    for a in range(-D, D + 1):
        if a == 0 or a % 2 == 0:
            continue
        for b in range(-D, D + 1):
            if b == 0 or gcd(abs(a), abs(b)) != 1:
                continue
            out.append((a, b))
    return out


def candidate_slopes(C: int = 8) -> list[tuple[int, int]]:
    out = [(0, 1)]
    for q in range(1, C + 1):
        for p in range(-C, C + 1):
            if p == 0 and q != 1:
                continue
            if gcd(abs(p), q) != 1:
                continue
            out.append((p, q))
    return out


# Exact rank laws discovered by NNLS over the 164 probes with D=10.
# Each entry maps 2*rank HFK as a function of the probe s = a/b.
RANK_LAWS = {
    "P(3,-3)": lambda a, b: 18 * abs(a),
    "P(5,-5)": lambda a, b: 50 * abs(a),
    "P(7,-7)": lambda a, b: 98 * abs(a),
    "P(3,-5)": lambda a, b: 16 * abs(a) + 2 * abs(7 * a + 2 * b),
    "P(5,-3)": lambda a, b: 16 * abs(a) + 2 * abs(7 * a - 2 * b),
    "P(5,-7)": lambda a, b: 48 * abs(a) + 2 * abs(5 * a + b) + 2 * abs(6 * a + b),
    "P(7,-5)": lambda a, b: 48 * abs(a) + 2 * abs(5 * a - b) + 2 * abs(6 * a - b),
}

# Alternative rank decompositions tested against the 164 probes.  The rank fit
# is non-unique (the design matrix has rank 75/88), so a second exact decomposition
# would show that rank data alone cannot identify the curves.  Candidates are
# recorded pass/fail; in particular the naive "clean" guess 0/1 + 1/(2j+1) + 1/(2k)
# FAILS for P(3,-5) at probe (a,b) = (3,-10) (see REPORT.md).
ALT_LAWS = {
    "P(3,-5)": [
        ("0/1 + 1/3 + 1/4", lambda a, b: 16 * abs(a) + 2 * abs(3 * a + b) + 2 * abs(4 * a + b)),
        ("0/1 + 2/7", lambda a, b: 16 * abs(a) + 2 * abs(7 * a + 2 * b)),
    ],
    "P(5,-3)": [
        ("0/1 - 1/3 - 1/4", lambda a, b: 16 * abs(a) + 2 * abs(3 * a - b) + 2 * abs(4 * a - b)),
        ("0/1 - 2/7", lambda a, b: 16 * abs(a) + 2 * abs(7 * a - 2 * b)),
    ],
    "P(5,-7)": [
        ("0/1 + 1/5 + 1/6", lambda a, b: 48 * abs(a) + 2 * abs(5 * a + b) + 2 * abs(6 * a + b)),
        ("0/1 + 2/9", lambda a, b: 48 * abs(a) + 2 * abs(9 * a + 2 * b)),
    ],
    "P(7,-5)": [
        ("0/1 - 1/5 - 1/6", lambda a, b: 48 * abs(a) + 2 * abs(5 * a - b) + 2 * abs(6 * a - b)),
        ("0/1 - 2/9", lambda a, b: 48 * abs(a) + 2 * abs(9 * a - 2 * b)),
    ],
}

# Full bigraded HFK verification probes (the same 22 probes used for all three main tangles).
GRID_PROBES = [
    (1, 1), (-1, 1), (1, 3), (-1, 3), (3, 1), (-3, 1), (1, 5), (-1, 5),
    (3, 5), (5, 1), (1, 2), (-1, 2), (3, 2), (-3, 2), (1, 4), (-1, 4),
    (5, 2), (5, 4), (3, 4), (7, 2), (1, 6), (7, 4),
]

# Expected full HFK shapes for P(3,-3) and P(3,-5) on GRID_PROBES, keyed "a/b".
# Values are {delta: [minA, coeffs]} exactly as computed by spherogram's HFK.
EXPECTED_SHAPES = {
    "P(3,-3)": {
        "1/1": {0: [-1, [2, 5, 2]]},
        "-1/1": {0: [-1, [2, 5, 2]]},
        "1/3": {0: [-1, [2, 5, 2]]},
        "-1/3": {0: [-1, [2, 5, 2]]},
        "3/1": {-1: [-2, [2, 7, 9, 7, 2]]},
        "-3/1": {1: [-2, [2, 7, 9, 7, 2]]},
        "1/5": {0: [-1, [2, 5, 2]]},
        "-1/5": {0: [-1, [2, 5, 2]]},
        "3/5": {1: [-2, [2, 7, 9, 7, 2]]},
        "5/1": {-2: [-3, [2, 7, 9, 9, 9, 7, 2]]},
        "1/2": {0: [-2, [1, 2, 3, 2, 1]]},
        "-1/2": {0: [-2, [1, 2, 3, 2, 1]]},
        "3/2": {1: [-3, [1, 3, 6, 7, 6, 3, 1]]},
        "-3/2": {-1: [-3, [1, 3, 6, 7, 6, 3, 1]]},
        "1/4": {0: [-2, [1, 2, 3, 2, 1]]},
        "-1/4": {0: [-2, [1, 2, 3, 2, 1]]},
        "5/2": {0: [-3, [1, 5, 10, 13, 10, 5, 1]]},
        "5/4": {2: [-4, [1, 3, 6, 8, 9, 8, 6, 3, 1]]},
        "3/4": {-1: [-3, [1, 3, 6, 7, 6, 3, 1]]},
        "7/2": {1: [-3, [2, 7, 14, 17, 14, 7, 2]]},
        "1/6": {0: [-2, [1, 2, 3, 2, 1]]},
        "7/4": {1: [-3, [2, 7, 14, 17, 14, 7, 2]]},
    },
    "P(3,-5)": {
        "1/1": {0: [-1, [4, 9, 4]]},
        "-1/1": {0: [-1, [3, 7, 3]]},
        "1/3": {0: [-1, [5, 11, 5]]},
        "-1/3": {0: [-1, [2, 5, 2]]},
        "3/1": {-1: [-2, [4, 12, 15, 12, 4]]},
        "-3/1": {1: [-2, [3, 11, 15, 11, 3]]},
        "1/5": {0: [-1, [6, 13, 6]]},
        "-1/5": {0: [-1, [2, 4, 2]], 1: [-1, [1, 1, 1]]},
        "3/5": {1: [-2, [4, 14, 19, 14, 4]]},
        "5/1": {-2: [-3, [4, 12, 15, 15, 15, 12, 4]]},
        "1/2": {-1: [-3, [1, 2, 4, 5, 4, 2, 1]]},
        "-1/2": {-1: [-3, [1, 2, 2, 1, 2, 2, 1]]},
        "3/2": {0: [-4, [1, 3, 6, 9, 11, 9, 6, 3, 1]]},
        "-3/2": {-2: [-4, [1, 3, 6, 7, 7, 7, 6, 3, 1]]},
        "1/4": {-1: [-3, [1, 2, 5, 7, 5, 2, 1]]},
        "-1/4": {-1: [-3, [1, 2, 1, 0, 1, 2, 1]], 0: [0, [1]]},
        "5/2": {-1: [-4, [1, 5, 10, 15, 17, 15, 10, 5, 1]]},
        "5/4": {1: [-5, [1, 3, 6, 10, 14, 15, 14, 10, 6, 3, 1]]},
        "3/4": {-2: [-4, [1, 3, 7, 10, 11, 10, 7, 3, 1]]},
        "7/2": {0: [-4, [2, 7, 14, 20, 23, 20, 14, 7, 2]]},
        "1/6": {-1: [-3, [1, 2, 6, 9, 6, 2, 1]]},
        "7/4": {0: [-4, [2, 7, 14, 21, 25, 21, 14, 7, 2]]},
    },
}

PRETZELS = [
    ("P(3,-3)", pretzel_tangle(3, -3)),
    ("P(3,-5)", pretzel_tangle(3, -5)),
    ("P(5,-3)", pretzel_tangle(5, -3)),
    ("P(5,-5)", pretzel_tangle(5, -5)),
    ("P(3,-7)", pretzel_tangle(3, -7)),
    ("P(5,-7)", pretzel_tangle(5, -7)),
    ("P(7,-3)", pretzel_tangle(7, -3)),
    ("P(7,-5)", pretzel_tangle(7, -5)),
    ("P(7,-7)", pretzel_tangle(7, -7)),
]


def main() -> None:
    t0 = time.time()
    out: dict = {"conventions": {}, "rank_laws": {}, "fits": {}, "hfk_grid": {}}

    # ------------------------------------------------------------------
    # 1. Calibration of the rational-tangle slope convention.
    # ------------------------------------------------------------------
    print("=== 1. Calibration (slope + matching class + 2-bridge determinant) ===", flush=True)
    cal_checks = 0
    for a, b in [(1, 1), (-1, 1), (1, 3), (1, 2), (-1, 2), (3, 2), (5, 4), (7, 2), (1, 6)]:
        got = rat(a, b).matching()[0]
        exp = matching_class(a, b)
        assert got == exp, f"matching class mismatch for Q({a}/{b}): {got} vs {exp}"
        cal_checks += 1
    cal_pairs = [
        ((1, 1), (1, 2)), ((1, 3), (3, 2)), ((-1, 5), (5, 4)),
        ((3, 1), (1, 2)), ((-3, 2), (1, 4)), ((5, 4), (7, 2)),
        ((1, 0), (1, 1)), ((1, 0), (1, 2)), ((1, 0), (3, 1)),
        ((0, 1), (1, 1)), ((0, 1), (1, 2)), ((0, 1), (1, 3)),
    ]
    for (a, b), (c, d) in cal_pairs:
        L = numerator_glue(rat(a, b), rat(c, d))
        if len(L.link_components) != 1:
            continue
        L.backtrack(15)
        L.simplify("global")
        h, _ = P.hfk_laurent(L)
        rk = total_rank(h)
        assert rk == abs(a * d + b * c), f"determinant calibration failed for {a}/{b}+{c}/{d}: {rk}"
        cal_checks += 1
    # H + Q(1/2) is the unknot: this is the key fact used in the report.
    L = numerator_glue(H, rat(1, 2))
    L.backtrack(15)
    L.simplify("global")
    h, _ = P.hfk_laurent(L)
    assert total_rank(h) == 1 and len(L.crossings) == 0, "N(H + Q(1/2)) should be the unknot"
    cal_checks += 1
    out["conventions"] = {
        "slope_of_Q(a,b)": "a/b",
        "matching_class": "a,b odd -> D; a even,b odd -> H; a odd,b even -> V",
        "N(Q(a,b)+Q(c,d))": "knot iff matching classes differ; rank HFK = |a*d+b*c|",
        "N(H+Q(1/2))": "unknot (rank 1)",
        "calibration_checks": cal_checks,
    }
    print(f"  {cal_checks} calibration checks passed.\n", flush=True)

    # ------------------------------------------------------------------
    # 2. Rank laws on the 164-probe set.
    # ------------------------------------------------------------------
    pl = probe_list(10)
    print(f"=== 2. Rank data ({len(pl)} probes, a odd, |a|,|b|<=10) ===", flush=True)
    cands = candidate_slopes(8)
    ranks: dict[str, dict] = {}
    for name, T in PRETZELS:
        t1 = time.time()
        table = {}
        for a, b in pl:
            h = closure_hfk(T, a, b)
            if h is not None:
                table[(a, b)] = total_rank(h)
        ranks[name] = table
        print(f"  {name}: {len(table)} knots in {time.time()-t1:.1f}s", flush=True)

    # Verify the exact rank laws.
    print("\n  Exact rank laws (2*rank = formula):", flush=True)
    for name, fn in RANK_LAWS.items():
        bad = [(a, b, r, fn(a, b)) for (a, b), r in ranks[name].items() if 2 * r != fn(a, b)]
        out["rank_laws"][name] = {"law": fn.__code__.co_consts, "probes": len(ranks[name]), "bad": len(bad)}
        print(f"    {name}: {len(ranks[name])} probes, bad={len(bad)}", flush=True)
        assert not bad, f"rank law failed for {name}: {bad[:5]}"
    for name in ("P(3,-7)", "P(7,-3)"):
        out["rank_laws"][name] = {"law": None, "probes": len(ranks[name]), "status": "OPEN (not fitted)"}

    # NNLS fits (documenting what the rank fit alone sees, and its non-uniqueness).
    print("\n  Nonnegative rank fit over candidate slopes |p|,q<=8:", flush=True)
    for name, _ in PRETZELS:
        if name not in RANK_LAWS:
            continue
        rows, F = [], []
        for (a, b), r in ranks[name].items():
            rows.append([abs(a * q + b * p) for (p, q) in cands])
            F.append(2 * r)
        M = np.array(rows, float)
        Fv = np.array(F, float)
        w, _ = nnls(M, Fv, maxiter=5000)
        sl = {f"{p}/{q}": round(float(v), 2) for (p, q), v in zip(cands, w) if v > 1e-6}
        nbad = int(np.sum(np.abs(M @ w - Fv) > 1e-6))
        out["fits"][name] = {"fit": sl, "nbad": nbad, "data": len(F)}
        print(f"    {name}: fit={sl} nbad={nbad}", flush=True)

    # Alternative rank decompositions for the off-diagonal tangles (pass/fail only;
    # failure witnesses the non-uniqueness / refutes the naive pattern).
    print("\n  Alternative rank decompositions tested on all 164 probes:", flush=True)
    for name, alts in ALT_LAWS.items():
        status = {}
        for label, fn in alts:
            bad = [(a, b, 2 * r, fn(a, b)) for (a, b), r in ranks[name].items() if 2 * r != fn(a, b)]
            status[label] = {"ok": not bad, "bad": len(bad), "first_bad": bad[0] if bad else None}
        out["fits"][name]["alternatives_tested"] = status
        parts = []
        for lab, s in status.items():
            if s["ok"]:
                parts.append(f"{lab} -> EXACT")
            else:
                fb = s["first_bad"]
                parts.append(f"{lab} -> FAIL at probe {fb[0]}/{fb[1]}")
        print(f"    {name}: " + "; ".join(parts), flush=True)
    # The primary NNLS fits above are exact for every fitted tangle.
    for name in RANK_LAWS:
        assert out["fits"][name]["nbad"] == 0, f"NNLS fit not exact for {name}"

    # Negative result for P(3,-7), P(7,-3): not fitted by |p|,q<=8.
    for name in ("P(3,-7)", "P(7,-3)"):
        rows, F = [], []
        for (a, b), r in ranks[name].items():
            rows.append([abs(a * q + b * p) for (p, q) in cands])
            F.append(2 * r)
        M = np.array(rows, float)
        Fv = np.array(F, float)
        w, _ = nnls(M, Fv, maxiter=5000)
        nbad = int(np.sum(np.abs(M @ w - Fv) > 1e-6))
        out["fits"][name] = {"nbad": nbad, "data": len(F), "status": "OPEN"}
        print(f"    {name}: best NNLS over |p|,q<=8 has nbad={nbad}/{len(F)} (OPEN)", flush=True)
        assert nbad > 0, f"unexpected exact fit for {name}; enlarge candidate set and re-check"

    # ------------------------------------------------------------------
    # 3. Full bigraded HFK grids for P(3,-3), P(3,-5), P(5,-5).
    # ------------------------------------------------------------------
    print("\n=== 3. Full bigraded HFK grids ===", flush=True)
    for name in ("P(3,-3)", "P(3,-5)", "P(5,-5)"):
        T = dict(PRETZELS)[name]
        grid = {}
        for a, b in GRID_PROBES:
            h = closure_hfk(T, a, b)
            if h is None:
                continue
            shp = hfk_shapes(h)
            grid[f"{a}/{b}"] = {"rank": total_rank(h), "shapes": shp}
        out["hfk_grid"][name] = grid
        print(f"  {name}: {len(grid)} probes, total rank sum={sum(v['rank'] for v in grid.values())}", flush=True)
        # Every grid probe must satisfy the rank law.
        for key, rec in grid.items():
            a, b = map(int, key.split("/"))
            assert 2 * rec["rank"] == RANK_LAWS[name](a, b), f"grid rank mismatch {name} {key}"
        if name in EXPECTED_SHAPES:
            for key, exp in EXPECTED_SHAPES[name].items():
                assert grid[key]["shapes"] == exp, (
                    f"shape mismatch {name} s={key}: got {grid[key]['shapes']} exp {exp}"
                )
            print(f"    all {len(EXPECTED_SHAPES[name])} expected bigraded shapes match exactly.", flush=True)

    # ------------------------------------------------------------------
    # 4. Structural checks on the HFK grids.
    # ------------------------------------------------------------------
    print("\n=== 4. Structural checks ===", flush=True)
    g33 = out["hfk_grid"]["P(3,-3)"]
    # (a) P(3,-3) is thin on every grid probe.
    for key, rec in g33.items():
        assert len(rec["shapes"]) == 1, f"P(3,-3) not thin at {key}: {rec['shapes']}"
    # (b) P(3,-3): at |a|=1 the bigraded shape depends only on the matching class
    #     of the probe (D-class -> [2,5,2], V-class -> [1,2,3,2,1]).
    D1 = ["1/1", "-1/1", "1/3", "-1/3", "1/5", "-1/5"]
    V1 = ["1/2", "-1/2", "1/4", "-1/4", "1/6"]
    for k in D1:
        assert g33[k]["shapes"] == {0: [-1, [2, 5, 2]]}, f"P(3,-3) D-class |a|=1 shape at {k}"
    for k in V1:
        assert g33[k]["shapes"] == {0: [-2, [1, 2, 3, 2, 1]]}, f"P(3,-3) V-class |a|=1 shape at {k}"
    print("  P(3,-3): thin on all 22 grid probes; |a|=1 shape depends only on matching class "
          "(D: [2,5,2]@delta=0, V: [1,2,3,2,1]@delta=0).", flush=True)

    g35 = out["hfk_grid"]["P(3,-5)"]
    # P(3,-5) is NOT thin on all probes; identify the non-thin ones.
    thin = [k for k, rec in g35.items() if len(rec["shapes"]) == 1]
    nonthin = [k for k, rec in g35.items() if len(rec["shapes"]) > 1]
    assert set(nonthin) == {"-1/5", "-1/4"}, f"unexpected non-thin probes for P(3,-5): {nonthin}"
    print(f"  P(3,-5): {len(thin)}/22 thin; non-thin at {nonthin} (2 delta-slices each).", flush=True)

    g55 = out["hfk_grid"]["P(5,-5)"]
    n_thin = sum(1 for rec in g55.values() if len(rec["shapes"]) == 1)
    print(f"  P(5,-5): {n_thin}/{len(g55)} grid probes thin (rank laws hold on all).", flush=True)

    # ------------------------------------------------------------------
    # 5. Persist results.
    # ------------------------------------------------------------------
    out["elapsed_s"] = round(time.time() - t0, 1)
    out["probe_count"] = len(pl)
    out["grid_probes"] = [f"{a}/{b}" for a, b in GRID_PROBES]
    (HERE / "results.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nSaved results.json. DONE in {time.time()-t0:.1f}s -> EXIT = 0", flush=True)


if __name__ == "__main__":
    main()
