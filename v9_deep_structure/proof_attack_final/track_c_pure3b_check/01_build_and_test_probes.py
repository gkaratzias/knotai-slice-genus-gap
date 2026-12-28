"""Build and verify non-rational H-matching and V-matching probe tangles with 0/1 curves.

Goal: Find real 4-ended tangles with matching() == 'H' (and matching() == 'V')
that contain 0/1 curves (and other H-class curves) with large weight,
to probe pure3b D-tangles (and V-tangles) for f_{s,n} != f_{s,n}bar.
"""
from __future__ import annotations

import collections
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(CASE3B))

from fix_slopes import cls, fix, neg
from hunt_lemma_d import TanglePD, hsum, numerator_glue, pretzel_tangle, vsum, vtwist
from slopes import Q, measure

# Check available V and D tangles from case3b_round2
def load_pure3b_pools():
    H = json.load(open(CASE3B / "all_hits.json"))
    R = json.load(open(CASE3B / "vd_slopes.json"))["pairs"]
    V = {}
    D = {}
    for r in R:
        x = H[r["hit_index"]]
        V[json.dumps([x["t1"]["pd"], x["t1"]["boundary"]])] = (r["t1_slopes"], x["t1"]["name"])
        D[json.dumps([x["t2"]["pd"], x["t2"]["boundary"]])] = (r["t2_slopes"], x["t2"]["name"])
    for w in json.load(open(CASE3B / "d_tangles_with_H_slope.json")):
        D.setdefault(json.dumps(w["tangle"]), (w["slopes"], "pool"))

    V_H = {k: v for k, v in V.items() if any(cls(s) == "H" for s in v[0])}
    D_H = {k: v for k, v in D.items() if any(cls(s) == "H" for s in v[0])}
    return V, D, V_H, D_H


def rotate_slope_ccw(s: str) -> str:
    """Under T.rotate_ccw(1), slope p/q becomes -q/p (with normalized denom >= 0)."""
    p, q = map(int, s.split("/"))
    np_, nq_ = -q, p
    if nq_ < 0:
        np_, nq_ = -np_, -nq_
    if nq_ == 0:
        np_ = 1
    return f"{np_}/{nq_}"


def main():
    V, D, V_H, D_H = load_pure3b_pools()
    print(f"Loaded pools: |V|={len(V)}, |V_H|={len(V_H)}, |D|={len(D)}, |D_H|={len(D_H)}")

    # 1. Check V tangles with 1/0 slope (rotating CCW by 90 deg turns V -> H and 1/0 -> 0/1!)
    V_with_inf = []
    for k, (sl, nm) in V.items():
        if "1/0" in sl:
            T = TanglePD(*json.loads(k))
            m, cl = T.matching()
            if m == "V" and cl == 0:
                V_with_inf.append((sl["1/0"], len(T.pd), nm, k, sl))
    V_with_inf.sort(key=lambda x: (-x[0], x[1]))
    print(f"\nFound {len(V_with_inf)} V-tangles with 1/0 slope (top 15):")
    for w, nc, nm, k, sl in V_with_inf[:15]:
        print(f"  w(1/0)={w:3d}  cr={nc:2d}  {nm:28s}  slopes={sl}")

    # 2. Build rotated H-matching probes from top V-tangles with 1/0 slope,
    #    and verify their slopes directly with slopes.measure!
    h_probes = []
    seen = set()
    candidates = []

    # Candidate A: rotated V-tangles with 1/0 slope (highest weight and small crossing count)
    # Pick diverse weights: 2, 6, 10, 16, 18, 32, 54
    for w, nc, nm, k, sl in V_with_inf:
        if nc <= 14:
            T_rot = TanglePD(*json.loads(k)).rotate_ccw(1)
            m, cl = T_rot.matching()
            assert m == "H" and cl == 0
            key_rot = json.dumps([T_rot.pd, T_rot.boundary])
            if key_rot not in seen:
                seen.add(key_rot)
                candidates.append((f"rot90({nm})", T_rot, {rotate_slope_ccw(s): wt for s, wt in sl.items()}))

    # Candidate B: classic twisted/pretzel tangles rotated to H
    for a, b in [(2, -3), (2, -5), (4, -3), (3, -3), (3, -5)]:
        P_ab = pretzel_tangle(a, b)
        m, cl = P_ab.matching()
        if m == "V" and cl == 0:
            T_rot = P_ab.rotate_ccw(1)
            if T_rot.matching() == ("H", 0):
                key_rot = json.dumps([T_rot.pd, T_rot.boundary])
                if key_rot not in seen:
                    seen.add(key_rot)
                    candidates.append((f"rot90(P({a},{b}))", T_rot, None))

    # Candidate C: P(2,-3) + P(2,-3) vertical sum (both matching V -> still V, or rotated -> H!)
    for (a1, b1), (a2, b2) in [
        ((2, -3), (2, -3)),
        ((2, -3), (2, -5)),
        ((2, -3), (3, -3)),
        ((2, -3), (-2, 3)),
    ]:
        try:
            T = vsum(pretzel_tangle(a1, b1), pretzel_tangle(a2, b2))
            if T.matching() == ("V", 0):
                T_rot = T.rotate_ccw(1)
                if T_rot.matching() == ("H", 0):
                    candidates.append((f"rot90(P({a1},{b1})*P({a2},{b2}))", T_rot, None))
        except Exception:
            pass

    # Candidate D: D tangles with 1/0 slope? (Note: matching D stays D under rotate_ccw(1).)
    # Useful for V_H x D_H!

    print(f"\nMeasuring slopes for a subset of {len(candidates)} H-matching candidates...")
    for nm, T, expected_sl in candidates[:18]:
        sl_raw, res, nd, rk, nc = measure(T, cand_max=3, data_max=6)
        sl_fixed, ok = fix(sl_raw, "H")
        has_01 = "0/1" in sl_fixed
        print(f"  {nm:32s} cr={len(T.pd):2d} ok={ok} res={res:.2g} data={nd:2d} rk={rk}/{nc} fixed={sl_fixed} exp={expected_sl}")
        if ok and has_01:
            h_probes.append({
                "name": nm,
                "tangle": [T.pd, T.boundary],
                "matching": "H",
                "slopes": sl_fixed,
                "residual": res,
                "expected_from_rot": expected_sl,
            })

    # Also build a summary of D_H and V_H slope structure
    d_h_summary = []
    for k, (sl, nm) in D_H.items():
        T = TanglePD(*json.loads(k))
        d_h_summary.append({
            "name": nm,
            "cr": len(T.pd),
            "h_slopes": {s: w for s, w in sl.items() if cls(s) == "H"},
            "all_slopes": sl,
        })
    d_h_summary.sort(key=lambda x: (-sum(x["h_slopes"].values()), x["cr"]))

    print(f"\nVerified {len(h_probes)} H-matching probes with genuine 0/1 curves.")
    print(f"Top 10 D_H tangles by H-slope weight:")
    for item in d_h_summary[:10]:
        print(f"  cr={item['cr']:2d} {item['name']:10s} H={item['h_slopes']} all={item['all_slopes']}")

    out = HERE / "probes.json"
    json.dump({"h_probes": h_probes, "v_with_inf_count": len(V_with_inf)}, open(out, "w"), indent=2)
    print(f"\nSaved {out}")


if __name__ == "__main__":
    main()
