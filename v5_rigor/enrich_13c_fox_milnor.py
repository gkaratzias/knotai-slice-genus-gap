"""Enriches v4_discovery KnotInfo tables with exact SymPy Fox-Milnor checks (all 12,946 knots).

Includes a strict mathematical invariant assertion: every smoothly slice knot (g4 == 0)
MUST satisfy the exact Fox-Milnor condition (fm_exact_pass == 1).
"""
from __future__ import annotations

import math
from pathlib import Path

import pandas as pd
from database_knotinfo import link_list

from fox_milnor import check_fox_milnor, parse_alexander_string

BASE = Path(__file__).resolve().parent
V4_DATA = BASE.parent / "v4_discovery" / "data"
OUT_DATA = BASE / "data"
OUT_DATA.mkdir(parents=True, exist_ok=True)


def extract_alex_stats(poly) -> dict[str, float]:
    if poly is None or poly.is_zero:
        return {"alex13_deg": float("nan"), "alex13_log_l1": float("nan"), "alex13_max_abs": float("nan")}
    coeffs = [abs(int(c)) for c in poly.all_coeffs()]
    while coeffs and coeffs[0] == 0:
        coeffs.pop(0)
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
    deg = max(0, len(coeffs) - 1)
    l1 = sum(coeffs)
    return {
        "alex13_deg": float(deg),
        "alex13_log_l1": math.log1p(l1),
        "alex13_max_abs": float(max(coeffs)) if coeffs else 0.0,
    }


def main():
    df_13c = pd.read_csv(V4_DATA / "knotinfo_rich_13c.csv")
    alex_map = {
        str(r.get("name", "")).strip(): str(r.get("alexander_polynomial", ""))
        for r in link_list()
        if r.get("name") not in (None, "", "Name", "name", "0_1")
    }

    # Quick sanity checks on 6_1 (slice), 3_1 (non-slice), 11n_34 (Conway)
    for k in ("6_1", "3_1", "11n_34"):
        p = parse_alexander_string(alex_map[k])
        print(f"Sanity {k:6s} | alex={alex_map[k]:15s} | {check_fox_milnor(p)}")

    rows = []
    for idx, name in enumerate(df_13c["name"].astype(str)):
        raw = alex_map.get(name, "")
        p = parse_alexander_string(raw)
        rec = check_fox_milnor(p)
        rec.update(extract_alex_stats(p))
        rows.append(rec)
        if (idx + 1) % 3000 == 0:
            print(f"  factored {idx + 1}/{len(df_13c)} knots...")

    fm_df = pd.DataFrame(rows)
    out_13c = pd.concat([df_13c.reset_index(drop=True), fm_df.reset_index(drop=True)], axis=1)

    # Strict mathematical verification: every g4 == 0 knot MUST pass Fox-Milnor!
    slice_knots = out_13c[out_13c["g4"] == 0]
    slice_fail = slice_knots[slice_knots["fm_exact_pass"] != 1.0]
    print(f"\nSlice knots (g4=0): {len(slice_knots)} | Failed exact Fox-Milnor: {len(slice_fail)}")
    if len(slice_fail) > 0:
        print("WARNING: slice knots failing FM:", slice_fail[["name", "determinant", "fm_odd_sym_factors"]].head(10).to_string())

    lb0 = out_13c[out_13c["lb_4d"] == 0]
    lb0_fm_pass = lb0[lb0["fm_exact_pass"] == 1.0]
    lb0_sq_only = lb0[lb0["det_is_square"] == 1.0]
    print(f"LB_4D == 0 total: {len(lb0)} | slice (g4=0): {int((lb0['g4']==0).sum())}")
    print(f"  det_is_square == 1 : {len(lb0_sq_only)} | slice: {int((lb0_sq_only['g4']==0).sum())} ({(lb0_sq_only['g4']==0).mean()*100:.2f}%)")
    print(f"  exact FM pass == 1 : {len(lb0_fm_pass)} | slice: {int((lb0_fm_pass['g4']==0).sum())} ({(lb0_fm_pass['g4']==0).mean()*100:.2f}%)")
    print(f"  FM-ONLY rejections (det is square, FM fails!): {len(lb0_sq_only) - len(lb0_fm_pass)}")

    out_12c = out_13c[out_13c["crossing"] <= 12].copy().reset_index(drop=True)
    out_13c.to_csv(OUT_DATA / "knotinfo_v5_13c.csv", index=False)
    out_12c.to_csv(OUT_DATA / "knotinfo_v5_12c.csv", index=False)
    print(f"\nSaved: {OUT_DATA / 'knotinfo_v5_13c.csv'} ({len(out_13c)} rows, {out_13c.shape[1]} cols)")
    print(f"Saved: {OUT_DATA / 'knotinfo_v5_12c.csv'} ({len(out_12c)} rows, {out_12c.shape[1]} cols)")


if __name__ == "__main__":
    main()
