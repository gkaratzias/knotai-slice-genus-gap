"""Inspects the rare 14-crossing Delta-HFK(A) templates:
  - The unique pair with A in [-2, 2]: +2 -4 +2  (2*(t^2 - 1)^2)
  - The 2 pairs with 3x Conway template: +6 +12 -6 -24 -6 +12 +6
"""
from __future__ import annotations

import json
from pathlib import Path

import snappy

ROOT = Path(__file__).resolve().parents[1]
CENSUS = ROOT / "v8_livingston_hunt" / "results" / "census_14c_verified_mutants.json"
OUT = ROOT / "v9_deep_structure" / "results" / "special_14c_pairs.json"


def alex_diff_vec(ra: dict, rb: dict) -> list[int]:
    as_ = sorted({k[0] for k in ra} | {k[0] for k in rb})
    out = []
    for a in as_:
        dv = sum(v for (x, _), v in ra.items() if x == a) - sum(v for (x, _), v in rb.items() if x == a)
        if dv != 0:
            out.append(dv)
    return out


def print_bigraded(na: str, nb: str, ra: dict, rb: dict) -> None:
    keys = set(ra) | set(rb)
    as_ = sorted({k[0] for k in keys})
    ms_ = sorted({k[1] for k in keys})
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
    d = json.loads(CENSUS.read_text(encoding="utf-8"))
    pairs = d["dg3_pos_pairs"]
    cache = {}
    special = {"deg4_2_m4_2": [], "conway_3x": []}

    for p in pairs:
        for nm in (p["hi"], p["lo"]):
            if nm not in cache:
                h = snappy.Link(nm.replace("_", "")).knot_floer_homology()
                cache[nm] = (h, {(int(a), int(m)): int(v) for (a, m), v in h["ranks"].items()})
        ha, ra = cache[p["hi"]]
        hb, rb = cache[p["lo"]]
        vec = alex_diff_vec(ra, rb)
        if vec == [2, -4, 2]:
            special["deg4_2_m4_2"].append((p, ha, hb, ra, rb, vec))
        elif vec == [6, 12, -6, -24, -6, 12, 6]:
            special["conway_3x"].append((p, ha, hb, ra, rb, vec))

    out_json = {}
    for label, items in special.items():
        print(f"\n=== {label} (count={len(items)}) ===")
        out_json[label] = []
        for p, ha, hb, ra, rb, vec in items:
            print(
                f"  {p['hi']} vs {p['lo']} | vol={p['vol']} det={p['det']} "
                f"g3={p['g3_hi']}/{p['g3_lo']} tau={p['tau_hi']}/{p['tau_lo']} "
                f"nu={ha['nu']}/{hb['nu']} eps={ha['epsilon']}/{hb['epsilon']} "
                f"fib={ha['fibered']}/{hb['fibered']} rk={ha['total_rank']} "
                f"da0={p['da0']:+d} dm0={p['dm0']:+d}"
            )
            print_bigraded(p["hi"], p["lo"], ra, rb)
            out_json[label].append({
                "pair": [p["hi"], p["lo"]],
                "vol": p["vol"],
                "det": p["det"],
                "g3": [p["g3_hi"], p["g3_lo"]],
                "tau": [p["tau_hi"], p["tau_lo"]],
                "nu": [int(ha["nu"]), int(hb["nu"])],
                "eps": [int(ha["epsilon"]), int(hb["epsilon"])],
                "fibered": [bool(ha["fibered"]), bool(hb["fibered"])],
                "total_rank": int(ha["total_rank"]),
                "da0": p["da0"],
                "dm0": p["dm0"],
                "vec": vec,
            })

    OUT.write_text(json.dumps(out_json, indent=2), encoding="utf-8")
    print(f"\nSaved: {OUT}")


if __name__ == "__main__":
    main()
