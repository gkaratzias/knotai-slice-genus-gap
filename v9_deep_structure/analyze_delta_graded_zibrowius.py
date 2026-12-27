"""Analyzes HFK(K1) - HFK(K2) in (A, delta) coordinates (where delta = M - A)
across:
  1. All 541 constructively verified <=14c 4-strand Conway mutants (Zibrowius check!)
  2. The genus-2 mutant pair 14n22185 / 14n22589

If Zibrowius's theorem holds (delta-graded HFK is invariant under Conway mutation),
then every delta-row sums to 0 for ALL 541 Conway mutants — and we can READ OFF
the exact algebraic polynomial P_delta(t) on each delta-grading directly!
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import snappy
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
C13 = ROOT / "v7_open_problems" / "results" / "mutant_hfk_law_corrected.json"
C14 = ROOT / "v8_livingston_hunt" / "results" / "census_14c_verified_mutants.json"
OUT = ROOT / "v9_deep_structure" / "results" / "zibrowius_delta_analysis.json"


def mult_of_t_plus_1(coeffs_by_a: dict[int, int]) -> int:
    if not any(v != 0 for v in coeffs_by_a.values()):
        return 999
    min_a = min(a for a, v in coeffs_by_a.items() if v != 0)
    t = sp.Symbol("t")
    poly = sp.Poly(sum(v * t ** (a - min_a) for a, v in coeffs_by_a.items() if v != 0), t, domain="ZZ")
    q = sp.Poly(t + 1, t, domain="ZZ")
    k = 0
    while True:
        quo, rem = sp.div(poly, q, domain="ZZ")
        if rem.is_zero:
            k += 1
            poly = quo
        else:
            return k


def delta_slice_analysis(ra: dict, rb: dict) -> dict:
    # Convert (A, M) -> (A, delta = M - A)
    da = {}
    db = {}
    for (a, m), v in ra.items():
        da[(a, m - a)] = da.get((a, m - a), 0) + v
    for (a, m), v in rb.items():
        db[(a, m - a)] = db.get((a, m - a), 0) + v

    deltas = sorted({d for (_, d) in da} | {d for (_, d) in db})
    row_sums = {}
    per_delta = {}
    for d in deltas:
        as_ = sorted({a for (a, dd) in set(da) | set(db) if dd == d})
        diffs = {a: da.get((a, d), 0) - db.get((a, d), 0) for a in as_}
        nz = {a: v for a, v in diffs.items() if v != 0}
        row_sums[d] = sum(diffs.values())
        if nz:
            lo, hi = min(nz), max(nz)
            per_delta[d] = {
                "range": [lo, hi],
                "vec": [diffs.get(a, 0) for a in range(lo, hi + 1)],
                "mult_t_plus_1": mult_of_t_plus_1(nz),
            }
    delta_invariant = all(s == 0 for s in row_sums.values())
    return {"delta_invariant": delta_invariant, "per_delta": per_delta}


def main() -> None:
    c13 = json.loads(C13.read_text(encoding="utf-8"))
    c14 = json.loads(C14.read_text(encoding="utf-8"))
    pairs_13 = [(p["hi"], p["lo"]) for p in c13["dg4_pos_pairs"] + c13["dg4_zero_pairs"]]
    pairs_14 = [(p["hi"], p["lo"]) for p in c14["dg3_pos_pairs"] if (p["hi"], p["lo"]) != ("K14n22185", "K14n22589")]
    all_conway = pairs_13 + pairs_14
    print(f"Analyzing (A, delta) structure on {len(all_conway)} Conway mutants + 1 genus-2 mutant...")

    cache = {}
    def get_hfk(nm: str) -> dict:
        if nm not in cache:
            h = snappy.Link(nm.replace("_", "")).knot_floer_homology()
            cache[nm] = {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()}
        return cache[nm]

    zib_ok = 0
    slice_mults = Counter()
    delta_vec_counts = Counter()

    for na, nb in all_conway:
        res = delta_slice_analysis(get_hfk(na), get_hfk(nb))
        if res["delta_invariant"]:
            zib_ok += 1
        for d, info in res["per_delta"].items():
            slice_mults[info["mult_t_plus_1"]] += 1
            delta_vec_counts[tuple(info["vec"])] += 1

    print(f"\n=== ZIBROWIUS CHECK (541 Conway mutants) ===")
    print(f"  delta-graded HFK invariant (every delta-row sum == 0): {zib_ok} / {len(all_conway)}")
    print(f"  Per-delta-slice mult(t+1) distribution:                {dict(sorted(slice_mults.items()))}")
    print(f"  Distinct nonzero single-delta-slice D_delta(t) vectors: {len(delta_vec_counts)}")
    for vec, cnt in delta_vec_counts.most_common(10):
        print(f"    x{cnt:4d} : {' '.join(f'{x:+d}' for x in vec)}")

    # Print exact (A, delta) grid for Conway/KT
    print("\n=== Exact (A, delta) diff for Conway (11n_34) vs KT (11n_42) ===")
    c_res = delta_slice_analysis(get_hfk("11n_34"), get_hfk("11n_42"))
    print("  delta_invariant:", c_res["delta_invariant"])
    for d, info in sorted(c_res["per_delta"].items()):
        print(f"  delta={d:+d} | A in {info['range']} | vec={info['vec']} | mult(t+1)={info['mult_t_plus_1']}")

    # Check the genus-2 mutant pair 14n22185 / 14n22589!
    print("\n=== Genus-2 mutant pair: K14n22185 vs K14n22589 ===")
    g2_res = delta_slice_analysis(get_hfk("K14n22185"), get_hfk("K14n22589"))
    print("  delta_invariant:", g2_res["delta_invariant"])
    for d, info in sorted(g2_res["per_delta"].items()):
        print(f"  delta={d:+d} | A in {info['range']} | vec={info['vec']} | mult(t+1)={info['mult_t_plus_1']}")

    OUT.write_text(json.dumps({
        "conway_count": len(all_conway),
        "zibrowius_delta_invariant_count": zib_ok,
        "per_delta_mult_t_plus_1": dict(sorted(slice_mults.items())),
        "distinct_delta_slice_vectors": len(delta_vec_counts),
        "top_delta_slice_vectors": [{"vec": list(v), "count": c} for v, c in delta_vec_counts.most_common(12)],
        "conway_kt_delta": c_res,
        "genus2_14n22185_delta": g2_res,
    }, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT}")


if __name__ == "__main__":
    main()
