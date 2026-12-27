"""Inspects the 43/541 Conway mutant pairs where Zibrowius's delta-graded HFK
invariance appeared False under raw (delta = M - A) comparison.
Checks if mirroring one knot (M -> -M, A -> -A, so delta -> -delta) OR shifting
delta by a constant restores invariance!
"""
from __future__ import annotations

import json
from pathlib import Path

import snappy

ROOT = Path(__file__).resolve().parents[1]
C13 = ROOT / "v7_open_problems" / "results" / "mutant_hfk_law_corrected.json"
C14 = ROOT / "v8_livingston_hunt" / "results" / "census_14c_verified_mutants.json"


def delta_counts(L: snappy.Link, mirror: bool = False) -> dict[int, int]:
    h = L.knot_floer_homology()
    out: dict[int, int] = {}
    for (a, m), v in h["ranks"].items():
        ai, mi, vi = int(a), int(m), int(v)
        d = (-mi + ai) if mirror else (mi - ai)
        out[d] = out.get(d, 0) + vi
    return out


def delta_slice_diff(ra: dict, rb: dict) -> dict:
    da, db = {}, {}
    for (a, m), v in ra.items():
        da[(a, m - a)] = da.get((a, m - a), 0) + v
    for (a, m), v in rb.items():
        db[(a, m - a)] = db.get((a, m - a), 0) + v
    out = {}
    for d in sorted({dd for _, dd in da} | {dd for _, dd in db}):
        as_ = sorted({a for a, dd in set(da) | set(db) if dd == d})
        diffs = {a: da.get((a, d), 0) - db.get((a, d), 0) for a in as_}
        nz = {a: v for a, v in diffs.items() if v != 0}
        if nz:
            lo, hi = min(nz), max(nz)
            out[d] = {"sum": sum(nz.values()), "range": [lo, hi], "vec": [diffs.get(a, 0) for a in range(lo, hi + 1)]}
    return out


def main() -> None:
    c13 = json.loads(C13.read_text(encoding="utf-8"))
    c14 = json.loads(C14.read_text(encoding="utf-8"))
    all_p = [(p["hi"], p["lo"]) for p in c13["dg4_pos_pairs"] + c13["dg4_zero_pairs"]] + [
        (p["hi"], p["lo"]) for p in c14["dg3_pos_pairs"] if (p["hi"], p["lo"]) != ("K14n22185", "K14n22589")
    ]
    bad = []
    shift_ok = 0
    mirror_ok = 0
    for na, nb in all_p:
        La, Lb = snappy.Link(na.replace("_", "")), snappy.Link(nb.replace("_", ""))
        da, db = delta_counts(La), delta_counts(Lb)
        if da != db:
            bad.append((na, nb, da, db))
            # Check constant delta shift or mirror
            da_vals = sorted(da.items())
            db_vals = sorted(db.items())
            if len(da_vals) == len(db_vals) and [v for _, v in da_vals] == [v for _, v in db_vals]:
                shift_ok += 1
            elif delta_counts(La) == delta_counts(Lb, mirror=True):
                mirror_ok += 1

    print(f"Total Conway pairs: {len(all_p)} | raw delta-graded mismatches: {len(bad)}")
    print(f"  Exact match up to constant delta shift: {shift_ok}/{len(bad)}")
    print(f"  Exact match after mirroring Lb:         {mirror_ok}/{len(bad)}")
    for na, nb, da, db in bad[:6]:
        print(f"\n  {na} vs {nb}:")
        print(f"    delta({na}) = {dict(sorted(da.items()))}")
        print(f"    delta({nb}) = {dict(sorted(db.items()))}")
        ha = {(int(a), int(m)): int(v) for (a, m), v in snappy.Link(na.replace("_", "")).knot_floer_homology()["ranks"].items()}
        hb = {(int(a), int(m)): int(v) for (a, m), v in snappy.Link(nb.replace("_", "")).knot_floer_homology()["ranks"].items()}
        ds = delta_slice_diff(ha, hb)
        for d, info in sorted(ds.items()):
            print(f"      d={d:+d} sum={info['sum']:+d} A in {info['range']} vec={info['vec']}")


if __name__ == "__main__":
    main()
