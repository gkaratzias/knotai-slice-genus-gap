"""Tests the exact HFK difference template phenomenon on:
  1. ALL 436 verified 14-crossing dg3 > 0 mutant pairs (census_14c_verified_mutants.json).
  2. Exact divisibility of every Delta-HFK(A) Laurent polynomial by (t-1)^2, (t+1)^2, etc.
  3. The 7 <=13c Livingston-type pairs (dg3 == 0, dg4 = 1 vs 0) whose HFK STILL differs,
     highlighted by det=1 pair 13n_743 (g4=1, fib=False) vs 13n_955 (g4=0, fib=True).
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import snappy
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
CENSUS_14C = ROOT / "v8_livingston_hunt" / "results" / "census_14c_verified_mutants.json"
STRUCT_13C = ROOT / "v9_deep_structure" / "results" / "mutant_structure_scan.json"
OUT_JSON = ROOT / "v9_deep_structure" / "results" / "hfk_templates_14c.json"


def alex_diff_vec(ra: dict, rb: dict) -> tuple[tuple[int, int], ...]:
    as_ = sorted({k[0] for k in ra} | {k[0] for k in rb})
    if not as_:
        return ()
    raw = {
        a: sum(v for (x, _), v in ra.items() if x == a) - sum(v for (x, _), v in rb.items() if x == a)
        for a in range(as_[0], as_[-1] + 1)
    }
    nz = [a for a, dv in raw.items() if dv != 0]
    if not nz:
        return ()
    lo, hi = min(nz), max(nz)
    # Preserve internal zero coefficients so printed vectors match polynomial degrees.
    return tuple((a, raw[a]) for a in range(lo, hi + 1))


def check_divisibility(vec: tuple[tuple[int, int], ...]) -> dict:
    """Checks exact divisibility of the shifted polynomial P(t) = sum dv * t^(a - min_a)."""
    t = sp.Symbol("t")
    min_a = min(a for a, _ in vec)
    poly = sp.Poly(sum(dv * t ** (a - min_a) for a, dv in vec), t, domain="ZZ")
    all_even = all(dv % 2 == 0 for _, dv in vec)

    def div_by(q_expr):
        q = sp.Poly(q_expr, t, domain="ZZ")
        quot, rem = sp.div(poly, q, domain="ZZ")
        return rem.is_zero, quot

    d_m1, q1 = div_by((t - 1) ** 2)
    d_p1, _ = div_by((t + 1) ** 2)
    d_both, qboth = div_by(((t - 1) ** 2) * ((t + 1) ** 2))
    d_conway_factor, qcon = div_by(((t - 1) ** 2) * ((t + 1) ** 2) * (t ** 2 + 2 * t + 1))
    return {
        "all_even": all_even,
        "div_t_minus_1_sq": d_m1,
        "div_t_plus_1_sq": d_p1,
        "div_t2_minus_1_sq": d_both,
        "div_conway_template": d_conway_factor,
        "quot_after_t2_minus_1_sq": str(qboth.as_expr()) if d_both else None,
    }


def print_hfk_diff(na: str, nb: str) -> None:
    ha = snappy.Link(na.replace("_", "")).knot_floer_homology()
    hb = snappy.Link(nb.replace("_", "")).knot_floer_homology()
    ra = {(int(a), int(m)): int(v) for (a, m), v in ha["ranks"].items()}
    rb = {(int(a), int(m)): int(v) for (a, m), v in hb["ranks"].items()}
    keys = set(ra) | set(rb)
    as_ = sorted({k[0] for k in keys})
    ms_ = sorted({k[1] for k in keys})
    print(f"\n=== Bigraded diff HFK({na}) - HFK({nb}) [dg3=0, dg4=+1] ===")
    print(f"    {na}: g3={ha['seifert_genus']} fib={ha['fibered']} rk={ha['total_rank']} | {nb}: g3={hb['seifert_genus']} fib={hb['fibered']} rk={hb['total_rank']}")
    hdr = "  A\\M | " + " ".join(f"{m:>4d}" for m in ms_) + " |  sum"
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for a in reversed(as_):
        row_diffs = [ra.get((a, m), 0) - rb.get((a, m), 0) for m in ms_]
        if any(d != 0 for d in row_diffs):
            print(f"  {a:>3d} | " + " ".join(f"{d:>+4d}" if d else "   ." for d in row_diffs) + f" | {sum(row_diffs):>+4d}")
    print("  " + "-" * (len(hdr) - 2))
    col_sums = [sum(ra.get((a, m), 0) - rb.get((a, m), 0) for a in as_) for m in ms_]
    print("  sum | " + " ".join(f"{s:>+4d}" if s else "   ." for s in col_sums) + f" | {sum(col_sums):>+4d}")


def main() -> None:
    d14 = json.loads(CENSUS_14C.read_text(encoding="utf-8"))
    pairs = d14["dg3_pos_pairs"]
    print(f"Loading HFK for {len(pairs)} verified 14c dg3 > 0 mutant pairs...")

    cache: dict[str, dict] = {}
    alex_pats = Counter()
    da0_mod4 = Counter()
    div_stats = Counter()
    thk_stats = Counter()

    for p in pairs:
        for nm in (p["hi"], p["lo"]):
            if nm not in cache:
                h = snappy.Link(nm.replace("_", "")).knot_floer_homology()
                cache[nm] = {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()}
        ra, rb = cache[p["hi"]], cache[p["lo"]]
        vec = alex_diff_vec(ra, rb)
        alex_pats[vec] += 1
        da0_mod4[p["da0"] % 4] += 1
        ds_hi = max(m - a for a, m in ra) - min(m - a for a, m in ra)
        ds_lo = max(m - a for a, m in rb) - min(m - a for a, m in rb)
        thk_stats[(ds_hi, ds_lo)] += 1

    # Check polynomial divisibility on every unique vector
    vec_details = []
    for vec, cnt in alex_pats.most_common():
        info = check_divisibility(vec)
        if info["all_even"]:
            div_stats["all_even"] += cnt
        if info["div_t_minus_1_sq"]:
            div_stats["div_t_minus_1_sq"] += cnt
        if info["div_t_plus_1_sq"]:
            div_stats["div_t_plus_1_sq"] += cnt
        if info["div_t2_minus_1_sq"]:
            div_stats["div_t2_minus_1_sq"] += cnt
        if info["div_conway_template"]:
            div_stats["div_conway_template"] += cnt
        vec_details.append({
            "count": cnt,
            "range": [vec[0][0], vec[-1][0]],
            "vec": [dv for _, dv in vec],
            **info,
        })

    n = len(pairs)
    print(f"\n=== 14-CROSSING TEMPLATE TEST (n={n} verified dg3 > 0 mutant pairs) ===")
    print(f"  da0 mod 4:               {dict(da0_mod4)}")
    print(f"  delta-thickness (hi,lo): {dict(thk_stats)}")
    print(f"  all coeffs even:         {div_stats['all_even']}/{n}")
    print(f"  div by (t-1)^2:          {div_stats['div_t_minus_1_sq']}/{n}")
    print(f"  div by (t+1)^2:          {div_stats['div_t_plus_1_sq']}/{n}")
    print(f"  div by (t^2-1)^2:        {div_stats['div_t2_minus_1_sq']}/{n}")
    print(f"  div by Conway template:  {div_stats['div_conway_template']}/{n}")
    print(f"  Distinct Delta-HFK(A) vectors: {len(alex_pats)}")
    for vd in vec_details[:12]:
        vs = " ".join(f"{x:+d}" for x in vd["vec"])
        print(
            f"    x{vd['count']:3d}  A in {str(vd['range']):8s}  t2-1^2={int(vd['div_t2_minus_1_sq'])} "
            f"conway={int(vd['div_conway_template'])}  : {vs}"
        )

    # Now inspect the 7 <=13c Livingston-type pairs with dg3 == 0, dg4 = 1 vs 0, HFK differs
    s13 = json.loads(STRUCT_13C.read_text(encoding="utf-8"))
    diff_7 = [x for x in s13["same_g3_diff_g4"] if not x["same_hfk_ranks"]]
    print(f"\n=== <=13c LIVINGSTON PAIRS (dg3==0, dg4=+1) WHERE HFK DIFFERS (n={len(diff_7)}) ===")
    for x in diff_7:
        if x["hi"] == "13n_743" or x["det"] == 1:
            print_hfk_diff(x["hi"], x["lo"])
        else:
            ha = snappy.Link(x["hi"].replace("_", "")).knot_floer_homology()
            hb = snappy.Link(x["lo"].replace("_", "")).knot_floer_homology()
            ra = {(int(a), int(m)): int(v) for (a, m), v in ha["ranks"].items()}
            rb = {(int(a), int(m)): int(v) for (a, m), v in hb["ranks"].items()}
            vec = alex_diff_vec(ra, rb)
            print(f"  {x['hi']:9s} vs {x['lo']:9s} (g3={x['g3']} det={x['det']:>2d} fib={x['fib_hi']}/{x['fib_lo']}): {vec}")

    OUT_JSON.write_text(json.dumps({
        "n_pairs_14c": n,
        "da0_mod4": dict(da0_mod4),
        "thk_stats": {str(k): v for k, v in thk_stats.items()},
        "div_stats": dict(div_stats),
        "n_distinct_vectors": len(alex_pats),
        "top_vectors": vec_details,
    }, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT_JSON}")


if __name__ == "__main__":
    main()
