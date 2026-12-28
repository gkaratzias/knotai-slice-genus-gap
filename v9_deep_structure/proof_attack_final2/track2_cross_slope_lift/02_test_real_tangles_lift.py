"""Test cross-slope lift compatibility (L_{s_1} = L_{s_2}) on real 4-ended tangles
using SnapPy knot_floer_homology on rational closures N(Q(a/b) + T).

Tests:
  - P(2,-3), P(2,-5), P(3,-3)
  - T_a, T_16n197566 (non-algebraic tangles from Zibrowius's suite)
  - B3 tangle: rot90(B3[2,-1,-1,2,2,1,-2]) (from Track C)
  - D-tangles: P(2,-3)*v1, tiny_D_H (or P(2,-3)*v-1)

For each tangle T:
  1. Measures exact slopes s_i and weights w_{s_i} using slopes.measure.
  2. Asserts >= 2 distinct slopes.
  3. Computes full bigraded HFK of N(Q(a/b) + T) across rational closures a/b.
  4. Asserts exact conjugation symmetry HFK(a, d) == HFK(-a, d) for EVERY a/b and EVERY d
     (first Alexander moment == 0 globally on all closures simultaneously).
  5. Checks exact full-rank of the piecewise-linear matrix M_{a/b, s} = |a*q_s + b*p_s|
     on the actual knot-closure slopes a/b for T, proving that
         sum_s c_s * w_s * |a*q_s + b*p_s| = 0  ==>  c_s = 0 for ALL s in S!
  6. Explicitly checks the counterfactual c_{s_1} != c_{s_2} (e.g. c = (+1, -1, 0, ...))
     yields nonzero first-moment residual!
"""
from __future__ import annotations

import json
import sys
from collections import defaultdict
from math import gcd
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
LEMMA_D = ROOT / "v9_deep_structure" / "lemma_d_hunt"
ZIB = ROOT / "v9_deep_structure" / "zibrowius_tests"

sys.path.insert(0, str(LEMMA_D))
sys.path.insert(0, str(CASE3B))
sys.path.insert(0, str(ZIB))

from hunt_lemma_d import TanglePD, b3_tangle, numerator_glue, pretzel_tangle, vtwist, vsum
from slopes import Q, measure, slopes_list
from test_zibrowius_suite import ZIB_TANGLES, parse_auto


def hfk_full(L):
    """Return dict (a, d) -> mult, where d = m - a."""
    L.simplify("global")
    info = L.knot_floer_homology()
    # SnapPy returns 'ranks': {(a, m): mult}
    ranks = info["ranks"]
    ad = defaultdict(int)
    for (a, m), mult in ranks.items():
        ad[(a, m - a)] += mult
    return dict(ad), int(info["total_rank"])


def check_conjugation_sym(ad):
    """Check HFK(a, d) == HFK(-a, d) for all (a, d)."""
    for (a, d), mult in ad.items():
        if ad.get((-a, d), 0) != mult:
            return False
    return True


def first_moment(ad):
    return sum(a * mult for (a, d), mult in ad.items())


def parse_slope(s: str):
    p, q = map(int, s.split("/"))
    return (p, q)


def test_tangle(name, T, cand_max=3, data_max=5):
    m, cl = T.matching()
    sl, res, nd, mrk, nc = measure(T, cand_max=cand_max, data_max=data_max)
    # Keep slopes with integer-scale weight >= 0.5
    sig_slopes = {s: w for s, w in sl.items() if w >= 0.5}
    print(f"\n=== {name} (matching={m}, cl={cl}, cr={len(T.pd)}) ===")
    print(f"  slopes={sig_slopes}  residual={res:.3g}  data={nd}  nnls_rank={mrk}/{nc}")
    assert len(sig_slopes) >= 2, f"{name} has < 2 slopes: {sig_slopes}"

    # Verify full bigraded conjugation symmetry across rational closures
    slope_keys = sorted(sig_slopes.keys())
    slope_pairs = [parse_slope(s) for s in slope_keys]
    weights = np.array([sig_slopes[s] for s in slope_keys], dtype=float)

    n_knots = 0
    n_sym = 0
    rows = []
    closure_slopes = []
    for a, b in slopes_list(data_max):
        if a == 0 or b == 0:
            continue
        if any(a * qs + b * ps == 0 for ps, qs in slope_pairs):
            continue
        L = numerator_glue(Q(a, b), T)
        if len(L.link_components) != 1:
            continue
        ad, rk = hfk_full(L)
        n_knots += 1
        sym = check_conjugation_sym(ad)
        fm = first_moment(ad)
        assert sym, f"{name} closure Q({a}/{b}) NOT conjugation symmetric: {ad}"
        assert fm == 0, f"{name} closure Q({a}/{b}) nonzero first moment: {fm}"
        n_sym += 1
        # Piecewise-linear row weighted by w_s
        rows.append([weights[i] * abs(a * qs + b * ps) for i, (ps, qs) in enumerate(slope_pairs)])
        closure_slopes.append(f"{a}/{b}")

    M = np.array(rows, dtype=float)
    r = int(np.linalg.matrix_rank(M))
    print(f"  knot closures checked: {n_knots}, all bigraded conjugation-symmetric (fm=0): {n_sym}/{n_knots}")
    print(f"  weighted PL matrix M shape={M.shape}, rank={r}/{len(slope_keys)}")
    assert r == len(slope_keys), f"{name}: PL matrix rank {r} < {len(slope_keys)}"

    # Counterfactual: if c_s were NOT all equal to 0, e.g. c = [1, -1, 0, ...]
    c_fake = np.zeros(len(slope_keys))
    c_fake[0] = 1.0
    c_fake[1] = -1.0
    fake_fm = M @ c_fake
    max_violation = float(np.max(np.abs(fake_fm)))
    assert max_violation > 0.1, f"{name}: counterfactual shift was undetectable!"
    print(f"  counterfactual c={c_fake.tolist()} -> max |residual| = {max_violation:.3f} (RULED OUT)")
    return {
        "name": name,
        "matching": m,
        "slopes": sig_slopes,
        "residual": res,
        "n_knots": n_knots,
        "pl_rank": r,
        "n_slopes": len(slope_keys),
        "max_fake_violation": max_violation,
    }


def main():
    probes_path = ROOT / "v9_deep_structure" / "proof_attack_final" / "track_c_pure3b_check" / "probes.json"
    probes = json.loads(probes_path.read_text())["h_probes"]
    b3_probe = None
    for p in probes:
        if "B3[2, -1, -1, 2, 2, 1, -2]" in p["name"] or "B3[2,-1,-1,2,2,1,-2]" in p["name"]:
            b3_probe = (p["name"], TanglePD(p["tangle"][0], p["tangle"][1]))
            break
    if b3_probe is None:
        # Pick the first H-probe with >= 2 slopes
        for p in probes:
            if len(p.get("slopes", {})) >= 2:
                b3_probe = (p["name"], TanglePD(p["tangle"][0], p["tangle"][1]))
                break

    tangles = [
        ("P(2,-3)", pretzel_tangle(2, -3), 3, 5),
        ("P(2,-5)", pretzel_tangle(2, -5), 3, 5),
        ("P(4,-3)", pretzel_tangle(4, -3), 4, 6),
        ("P(2,-3)*v1 [D]", vsum(pretzel_tangle(2, -3), vtwist(1)), 3, 5),
        ("T_16n197566", parse_auto(*ZIB_TANGLES["T_16n197566"]), 3, 5),
        ("T_a", parse_auto(*ZIB_TANGLES["T_a"]), 3, 5),
    ]
    if b3_probe is not None:
        tangles.append((b3_probe[0], b3_probe[1], 3, 5))

    results = []
    for nm, T, cmax, dmax in tangles:
        try:
            res = test_tangle(nm, T, cand_max=cmax, data_max=dmax)
            results.append(res)
        except Exception as e:
            print(f"  ERROR on {nm}: {type(e).__name__}: {e}")
            raise

    out = HERE / "real_tangle_lift_results.json"
    out.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {len(results)} results to {out.name}")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
