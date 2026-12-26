"""Fast exploratory scan of <=13c prime mutant-candidate pairs in database_knotinfo:
1. Full HFK(K1) - HFK(K2) bigraded difference grid for Conway 11n_34 vs 11n_42.
2. Exact breakdown of the 19 dg3>0, dg4>0 pairs (g4_hi, g4_lo, g3_hi, g3_lo, fibered, det, delta-thickness).
3. HUNT for dg3 == 0 AND dg4 != 0 pairs in <=13c (Livingston's phenomenon: same g3, different g4)!
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

import snappy
from database_knotinfo import link_list

OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def delta_thickness(ranks: dict) -> int:
    ds = [int(m) - int(a) for (a, m) in ranks.keys()]
    return max(ds) - min(ds)


def print_hfk_diff(na: str, nb: str) -> None:
    ha = snappy.Link(na.replace("_", "")).knot_floer_homology()
    hb = snappy.Link(nb.replace("_", "")).knot_floer_homology()
    ra = {(int(a), int(m)): int(v) for (a, m), v in ha["ranks"].items()}
    rb = {(int(a), int(m)): int(v) for (a, m), v in hb["ranks"].items()}
    keys = set(ra) | set(rb)
    as_ = sorted({k[0] for k in keys})
    ms_ = sorted({k[1] for k in keys})
    print(f"\n=== Bigraded diff HFK({na}) - HFK({nb}) [rows=A, cols=M] ===")
    print(f"    {na}: g3={ha['seifert_genus']} fib={ha['fibered']} rk={ha['total_rank']} thk={delta_thickness(ra)}")
    print(f"    {nb}: g3={hb['seifert_genus']} fib={hb['fibered']} rk={hb['total_rank']} thk={delta_thickness(rb)}")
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
    # 1. Print exact bigraded HFK diff for Conway vs KT and 11n_45 vs 11n_39
    print_hfk_diff("11n_34", "11n_42")
    print_hfk_diff("11n_45", "11n_39")

    # 2. Load all exact-g4 hyperbolic knots in KnotInfo <=13c
    ks = [r for r in link_list() if r.get("name") not in (None, "", "Name", "name", "0_1")]
    ki = {r["name"]: r for r in ks}

    groups: dict[int, list[dict]] = defaultdict(list)
    for r in ks:
        g4s = str(r.get("smooth_four_genus", "")).strip()
        if not re.fullmatch(r"\d+", g4s):
            continue
        try:
            v = float(r["volume"])
            g3 = int(r["three_genus"])
            det = int(r["determinant"])
        except Exception:
            continue
        groups[round(v * 1e5)].append({
            "name": r["name"],
            "vol": v,
            "g3": g3,
            "g4": int(g4s),
            "det": det,
            "alex": str(r.get("alexander_polynomial", "")),
            "sig": str(r.get("signature", "")),
            "tau": str(r.get("ozsvath_szabo_tau_invariant", "")),
            "s": str(r.get("rasmussen_invariant", "")),
            "fib": str(r.get("fibered", "")),
            "alt": str(r.get("alternating", "")),
        })

    # 3. Hunt for dg3 == 0 AND dg4 != 0 (Livingston phenomenon in <=13c!)
    same_g3_diff_g4 = []
    same_g3_same_g4 = 0
    for g in groups.values():
        if len(g) < 2:
            continue
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                a, b = g[i], g[j]
                if a["det"] != b["det"] or a["alex"] != b["alex"]:
                    continue
                if abs(a["vol"] - b["vol"]) > 1e-5:
                    continue
                if a["g3"] == b["g3"]:
                    if a["g4"] != b["g4"]:
                        hi, lo = (a, b) if a["g4"] > b["g4"] else (b, a)
                        same_g3_diff_g4.append((hi, lo))
                    else:
                        same_g3_same_g4 += 1

    print(f"\n=== LIVINGSTON PHENOMENON IN <=13c (same vol, det, alex, g3) ===")
    print(f"  dg3 == 0 AND dg4 == 0: {same_g3_same_g4}")
    print(f"  dg3 == 0 AND dg4 != 0: {len(same_g3_diff_g4)}")

    dg3_zero_hfk_diff = []
    for hi, lo in same_g3_diff_g4:
        ha = snappy.Link(hi["name"].replace("_", "")).knot_floer_homology()
        hb = snappy.Link(lo["name"].replace("_", "")).knot_floer_homology()
        same_hfk = (ha["ranks"] == hb["ranks"])
        ra = {(int(a), int(m)): int(v) for (a, m), v in ha["ranks"].items()}
        rb = {(int(a), int(m)): int(v) for (a, m), v in hb["ranks"].items()}
        rec = {
            "hi": hi["name"], "lo": lo["name"],
            "g3": hi["g3"], "g4_hi": hi["g4"], "g4_lo": lo["g4"],
            "det": hi["det"], "vol": round(hi["vol"], 6),
            "same_total_rank": ha["total_rank"] == hb["total_rank"],
            "same_hfk_ranks": same_hfk,
            "tau_hi": ha["tau"], "tau_lo": hb["tau"],
            "nu_hi": ha["nu"], "nu_lo": hb["nu"],
            "eps_hi": ha["epsilon"], "eps_lo": hb["epsilon"],
            "thk_hi": delta_thickness(ra), "thk_lo": delta_thickness(rb),
            "fib_hi": ha["fibered"], "fib_lo": hb["fibered"],
        }
        dg3_zero_hfk_diff.append(rec)
        print(
            f"  {rec['hi']:10s} (g4={rec['g4_hi']}) vs {rec['lo']:10s} (g4={rec['g4_lo']}) | "
            f"g3={rec['g3']} det={rec['det']:>3d} same_rk={rec['same_total_rank']} same_HFK={same_hfk} "
            f"| tau={rec['tau_hi']}/{rec['tau_lo']} thk={rec['thk_hi']}/{rec['thk_lo']} fib={rec['fib_hi']}/{rec['fib_lo']}"
        )

    # 4. Also check the 19 dg3>0, dg4>0 pairs from mutant_hfk_law_corrected.json
    corr_path = Path(__file__).resolve().parents[1] / "v7_open_problems" / "results" / "mutant_hfk_law_corrected.json"
    corr = json.loads(corr_path.read_text(encoding="utf-8"))
    print(f"\n=== ANATOMY OF ALL {len(corr['dg4_pos_pairs'])} (dg3>0, dg4>0) PAIRS ===")
    for p in corr["dg4_pos_pairs"]:
        r1, r2 = ki[p["hi"]], ki[p["lo"]]
        h1 = snappy.Link(p["hi"].replace("_", "")).knot_floer_homology()
        h2 = snappy.Link(p["lo"].replace("_", "")).knot_floer_homology()
        ra = {(int(a), int(m)): int(v) for (a, m), v in h1["ranks"].items()}
        rb = {(int(a), int(m)): int(v) for (a, m), v in h2["ranks"].items()}
        print(
            f"  {p['hi']:9s} vs {p['lo']:9s} | g3={r1['three_genus']}/{r2['three_genus']} "
            f"g4={r1['smooth_four_genus']}/{r2['smooth_four_genus']} det={r1['determinant']:>3s} "
            f"tau={h1['tau']}/{h2['tau']} thk={delta_thickness(ra)}/{delta_thickness(rb)} "
            f"fib={h1['fibered']}/{h2['fibered']} da0={p['da0']:+d} dm0={p['dm0']:+d}"
        )

    out_path = OUT_DIR / "mutant_structure_scan.json"
    out_path.write_text(json.dumps({
        "same_g3_same_g4_count": same_g3_same_g4,
        "same_g3_diff_g4_count": len(same_g3_diff_g4),
        "same_g3_diff_g4": dg3_zero_hfk_diff,
    }, indent=2), encoding="utf-8")
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
