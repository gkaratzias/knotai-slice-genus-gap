"""Checks whether ANY of the 19 unsolved prime knots (<=13c) share their exact hyperbolic
volume with another knot (known slice/non-slice or another unsolved knot) across all
12,965 prime knots in database_knotinfo 2026.12.16.
"""
from __future__ import annotations

import re

from database_knotinfo import link_list


def main():
    ks = [r for r in link_list() if r.get("name") not in (None, "", "Name", "name", "0_1")]
    unk = [r for r in ks if not re.fullmatch(r"\d+", str(r.get("smooth_four_genus", "")).strip())]

    vol_index = []
    for r in ks:
        try:
            vol_index.append((float(r["volume"]), r["name"], str(r["smooth_four_genus"]).strip(), r["three_genus"], r["determinant"]))
        except (ValueError, TypeError):
            pass

    print("=== Exact Same-Volume Twins for ALL 19 Unsolved Prime Knots (<=13c) ===")
    for tr in unk:
        v = float(tr["volume"])
        twins = [
            (nm, g4, g3, det)
            for (rv, nm, g4, g3, det) in vol_index
            if nm != tr["name"] and abs(rv - v) < 1e-5
        ]
        if twins:
            print(f"  {tr['name']:10s} ({tr['smooth_four_genus']:5s}) vol={v:.6f} | twins={twins}")
        else:
            print(f"  {tr['name']:10s} ({tr['smooth_four_genus']:5s}) vol={v:.6f} | NO same-vol twin")


if __name__ == "__main__":
    main()
