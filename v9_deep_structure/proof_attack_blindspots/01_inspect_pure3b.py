"""Inspect the V and D tangles used in case3b_round2/pure3b_general.json.

Goals:
1. Count distinct V and D tangles, inspect their names, slopes, and parallel H-slopes.
2. Check directly using SnapPy whether N(T_1 + Q_s) and N(mut_k(T_1) + Q_s) differ
   for D-class rational tangles Q_s (e.g. Q(1/1), Q(-1/1))!
   Since Q_s has ONLY a single rational curve r(s), ANY difference
   HFK(N(T_1 + Q_s)) - HFK(N(mut_k(T_1) + Q_s)) proves directly that:
     - T_1's HFT contains a non-symmetric curve pair under mut_k, OR
     - C(2) Case A (v_2 = v_w) is actually triggered by a REAL tangle T_1!
3. Same check for D-tangles T_2 paired with V-class rational tangles Q(1/0), Q(1/2), Q(3/2).
"""
from __future__ import annotations

import collections
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[2]
CASE3B = ROOT / "v9_deep_structure" / "case3b_round2"
sys.path.insert(0, str(ROOT / "v9_deep_structure" / "lemma_d_hunt"))
sys.path.insert(0, str(CASE3B))

from fix_slopes import cls, neg
from hunt_lemma_d import TanglePD, numerator_glue
from slopes import Q
import test_possibility_b as P


def check_rational_probe(name: str, tangles_dict: dict, probe_slopes: list[tuple[int, int]], max_tangles: int = 30):
    print(f"\n=== Probing {name} tangles (up to {max_tangles}) with rational tangles {probe_slopes} ===")
    counts = collections.Counter()
    examples = []
    items = list(tangles_dict.items())[:max_tangles]
    for key, (slopes, tname) in items:
        T = TanglePD(*json.loads(key))
        h_slopes = [s for s in slopes if cls(s) == "H"]
        if not h_slopes:
            continue
        counts["tested_tangles"] += 1
        for a, b in probe_slopes:
            Qp = Q(a, b) if b != 0 else Q(1, 1)  # caller only passes valid non-zero slopes
            A = numerator_glue(T, Qp)
            if len(A.link_components) != 1:
                counts["link_skip"] += 1
                continue
            A.simplify("global")
            if len(A.crossings) > 30:
                counts["large_skip"] += 1
                continue
            h, _ = P.hfk_laurent(A)
            for k in ("R_x", "R_y", "R_z"):
                B = numerator_glue(T.mutate(k), Qp)
                B.simplify("global")
                g, _ = P.hfk_laurent(B)
                diff = {q: h.get(q, 0) - g.get(q, 0) for q in set(h) | set(g) if h.get(q, 0) != g.get(q, 0)}
                counts["mut_pairs"] += 1
                if diff:
                    counts["nonzero_diff"] += 1
                    examples.append({
                        "tangle_name": tname,
                        "slopes": slopes,
                        "probe": f"{a}/{b}",
                        "mutation": k,
                        "diff": sorted([(x, y, v) for (x, y), v in diff.items()]),
                    })
                    print(f"  *** HIT! {tname} slopes={slopes} probe={a}/{b} mut={k} diff_terms={len(diff)}")
    print(f"  Summary {name}: {dict(counts)}")
    return examples


def main():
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
    print(f"Distinct V: {len(V)} (with H-slope: {len(V_H)})")
    print(f"Distinct D: {len(D)} (with H-slope: {len(D_H)})")

    # Show sample V_H and D_H
    print("\nSample V tangles with H-slope:")
    for i, (k, (sl, nm)) in enumerate(list(V_H.items())[:10]):
        print(f"  V[{i}] {nm:24s} slopes={sl}")
    print("\nSample D tangles with H-slope:")
    for i, (k, (sl, nm)) in enumerate(list(D_H.items())[:10]):
        print(f"  D[{i}] {nm:24s} slopes={sl}")

    # Distribution of H-slope weights
    vh_weights = collections.Counter(w for _, (sl, _) in V_H.items() for s, w in sl.items() if cls(s) == "H")
    dh_weights = collections.Counter(w for _, (sl, _) in D_H.items() for s, w in sl.items() if cls(s) == "H")
    print("\nH-slope weights in V_H:", sorted(vh_weights.items()))
    print("H-slope weights in D_H:", sorted(dh_weights.items()))

    # Distribution of H-slopes themselves
    vh_slopes = collections.Counter(s for _, (sl, _) in V_H.items() for s in sl if cls(s) == "H")
    dh_slopes = collections.Counter(s for _, (sl, _) in D_H.items() for s in sl if cls(s) == "H")
    print("H-slopes in V_H:", vh_slopes.most_common(10))
    print("H-slopes in D_H:", dh_slopes.most_common(10))

    # For V tangles (matching V), probe with D-class rational tangles Q(1/1), Q(-1/1), Q(1/3), Q(3/1)
    # Wait: N(T1 + Q(1/1)) is a knot iff T1 has matching V and Q has matching D!
    v_hits = check_rational_probe("V_H", V_H, [(1, 1), (-1, 1), (3, 1), (-3, 1), (1, 3), (-1, 3)], max_tangles=30)
    # For D tangles (matching D), probe with V-class rational tangles Q(1/2), Q(-1/2), Q(3/2), Q(-3/2)
    d_hits = check_rational_probe("D_H", D_H, [(1, 2), (-1, 2), (3, 2), (-3, 2), (1, 4), (-1, 4)], max_tangles=30)

    out = Path(__file__).resolve().parent / "01_pure3b_probe.json"
    json.dump({"v_hits": v_hits, "d_hits": d_hits}, open(out, "w"), indent=2)
    print(f"\nSaved {out} (v_hits={len(v_hits)}, d_hits={len(d_hits)})")


if __name__ == "__main__":
    main()
