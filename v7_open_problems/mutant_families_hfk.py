"""Compares HFK bigraded rank structure across ALL 5 unsolved 13-crossing same-volume
mutant families vs. the famous Conway/Kinoshita-Terasaka (11n_34 / 11n_42) pair.
"""
from __future__ import annotations

import snappy
from database_knotinfo import link_list


def main():
    ki = {r["name"]: r for r in link_list() if r.get("name") not in (None, "", "Name", "name", "0_1")}
    families = [
        ("Conway/KT (11c)", ["11n_34", "11n_42"]),
        ("13n_65 family ([0,1] vs slice)", ["13n_65", "13n_71"]),
        ("13n_3871 6-family ([0,1] vs slice)", ["13n_3871", "13n_3872", "13n_3897", "13n_3936", "13n_3934", "13n_3938"]),
        ("13n_459 family ([1,2] vs g4=1)", ["13n_459", "13n_487"]),
        ("13n_863 family ([1,2] vs g4=1)", ["13n_863", "13n_1016"]),
        ("13n_3842 family ([1,2] vs g4=1)", ["13n_3842", "13n_3856"]),
    ]
    for title, names in families:
        print(f"=== {title} ===")
        for nm in names:
            r = ki[nm]
            L = snappy.Link(nm.replace("_", ""))
            h = L.knot_floer_homology()
            ranks = h["ranks"]
            # TRUE knot_floer_homology key order: (alexander_grading, maslov_grading)
            a0 = sum(v for (a, m), v in ranks.items() if int(a) == 0)
            m0 = sum(v for (a, m), v in ranks.items() if int(m) == 0)
            ms = max(int(k[1]) for k in ranks) - min(int(k[1]) for k in ranks)
            g4s = r["smooth_four_genus"]
            g3s = r["three_genus"]
            det = r["determinant"]
            rk = h["total_rank"]
            print(f"  {nm:10s} | g4={g4s:6s} | g3={g3s} | det={det:>3s} | HFK_rk={rk:>3d} | a0={a0:>2d} | m0={m0:>2d} | #gr={len(ranks):>2d} | Msp={ms}")


if __name__ == "__main__":
    main()
