"""Extracts real SnapPy 3-manifold / 0-surgery geometry + exact Knot Floer Homology (HFK)
for all 605 Fox-Milnor-passing LB_4D==0 knots (including 11n_34, 11n_42, 11n_45).

Strictly non-destructive: lives inside v6_conway_frontier/.
"""
from __future__ import annotations

import math
from pathlib import Path

import pandas as pd
import snappy

BASE = Path(__file__).resolve().parent
V5_DATA = BASE.parent / "v5_rigor" / "data" / "knotinfo_v5_13c.csv"
OUT_DATA = BASE / "data"
OUT_DATA.mkdir(parents=True, exist_ok=True)


def knotinfo_to_snappy_name(name: str) -> str:
    """Convert '11n_34' -> '11n34', '12a_123' -> '12a123', '6_1' -> '6_1'."""
    if "a_" in name or "n_" in name:
        return name.replace("_", "")
    return name


def extract_one(ki_name: str) -> dict[str, float]:
    sn = knotinfo_to_snappy_name(ki_name)
    out = {
        "sp_ok": 0.0,
        "vol_0surg": float("nan"),
        "vol_drop": float("nan"),
        "vol_0surg_ratio": float("nan"),
        "cusp_re": float("nan"),
        "cusp_im": float("nan"),
        "sym_order": float("nan"),
        "is_amphicheiral": float("nan"),
        "systole": float("nan"),
        "num_tets": float("nan"),
        "hfk_ok": 0.0,
        "hfk_total_rank": float("nan"),
        "hfk_nu": float("nan"),
        "hfk_epsilon": float("nan"),
        "hfk_top_rank": float("nan"),
        "hfk_alex0_rank": float("nan"),
        "hfk_maslov_span": float("nan"),
        "hfk_delta_thickness": float("nan"),
        "hfk_num_gradings": float("nan"),
    }
    try:
        M = snappy.Manifold(sn)
        vol = float(M.volume())
        cs = M.cusp_info("shape")
        if cs:
            c0 = complex(cs[0])
            out["cusp_re"] = c0.real
            out["cusp_im"] = c0.imag
        try:
            sg = M.symmetry_group()
            out["sym_order"] = float(sg.order())
            out["is_amphicheiral"] = float(int(sg.is_amphicheiral()))
        except Exception:
            pass
        try:
            ls = M.length_spectrum(1.8)
            if ls:
                out["systole"] = float(min(complex(d["length"]).real for d in ls))
        except Exception:
            pass
        out["num_tets"] = float(M.num_tetrahedra())
        M0 = M.copy()
        M0.dehn_fill((0, 1))
        try:
            v0 = float(M0.volume())
            out["vol_0surg"] = v0
            if vol > 0:
                out["vol_drop"] = vol - v0
                out["vol_0surg_ratio"] = v0 / vol
        except Exception:
            pass
        out["sp_ok"] = 1.0
    except Exception:
        pass

    try:
        L = snappy.Link(sn)
        hfk = L.knot_floer_homology()
        out["hfk_total_rank"] = float(hfk.get("total_rank", float("nan")))
        out["hfk_nu"] = float(hfk.get("nu", float("nan")))
        out["hfk_epsilon"] = float(hfk.get("epsilon", float("nan")))
        ranks = hfk.get("ranks", {})
        if ranks:
            # TRUE knot_floer_homology key order: (alexander_grading, maslov_grading)
            a_vals = [int(k[0]) for k in ranks.keys()]
            m_vals = [int(k[1]) for k in ranks.keys()]
            d_vals = [int(k[1]) - int(k[0]) for k in ranks.keys()]
            max_a = max(a_vals)
            out["hfk_top_rank"] = float(sum(v for (a, m), v in ranks.items() if int(a) == max_a))
            out["hfk_alex0_rank"] = float(sum(v for (a, m), v in ranks.items() if int(a) == 0))
            out["hfk_maslov_span"] = float(max(m_vals) - min(m_vals))
            out["hfk_delta_thickness"] = float(max(d_vals) - min(d_vals))
            out["hfk_num_gradings"] = float(len(ranks))
        out["hfk_ok"] = 1.0
    except Exception:
        pass

    return out


def main():
    df = pd.read_csv(V5_DATA)
    sub = df[(df["lb_4d"] == 0) & (df["fm_exact_pass"] == 1.0)].copy().reset_index(drop=True)
    print(f"Extracting SnapPy + HFK for {len(sub)} Fox-Milnor-passing LB_4D==0 knots...")

    rows = []
    for i, nm in enumerate(sub["name"].astype(str)):
        rows.append(extract_one(nm))
        if (i + 1) % 100 == 0:
            print(f"  done {i + 1}/{len(sub)}...")

    extra = pd.DataFrame(rows)
    out = pd.concat([sub, extra], axis=1)
    out_path = OUT_DATA / "fm_pass_605_snappy_hfk.csv"
    out.to_csv(out_path, index=False)
    print(f"\nSaved: {out_path} ({len(out)} rows, {out.shape[1]} cols)")
    print(f"SnapPy ok: {int(out['sp_ok'].sum())}/{len(out)} | HFK ok: {int(out['hfk_ok'].sum())}/{len(out)}")

    # Print exact comparison for Conway 11n_34, mutant 11n_42, and 11n_45
    show = ["name", "g4", "genus_3d", "volume", "vol_0surg", "vol_drop", "cusp_re", "cusp_im",
            "sym_order", "is_amphicheiral", "systole", "hfk_total_rank", "hfk_top_rank",
            "hfk_alex0_rank", "hfk_maslov_span", "hfk_delta_thickness"]
    print("\n=== Conway 11n_34 vs. Mutant 11n_42 vs. 11n_45 ===")
    print(out[out["name"].isin(["11n_34", "11n_42", "11n_45"])][show].T.to_string())


if __name__ == "__main__":
    main()
