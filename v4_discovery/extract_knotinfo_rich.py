"""Extracts rich non-4D invariant tables from database_knotinfo (<=13 crossings).

Produces:
  - v4_discovery/data/knotinfo_rich_13c.csv (all exact-g4 prime knots <=13 crossings)
  - v4_discovery/data/knotinfo_rich_12c.csv (<=12 crossings with poly/hyperbolic/Turaev)
"""
from __future__ import annotations

import math
from pathlib import Path

import pandas as pd
from database_knotinfo import link_list

from features_rich import (
    is_perfect_square,
    parse_poly_vector,
    parse_signature_function,
    parse_torsion_numbers,
    prime_odd_exp_count,
)

OUT_DIR = Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _to_float(val) -> float:
    if val in (None, "", "Not Hyperbolic", "Unknown", "unknown"):
        return float("nan")
    try:
        return float(val)
    except (ValueError, TypeError):
        return float("nan")


def _to_bool01(val) -> float:
    s = str(val).strip().upper()
    if s in ("Y", "YES", "TRUE", "1"):
        return 1.0
    if s in ("N", "NO", "FALSE", "0"):
        return 0.0
    return float("nan")


def build_rich_dataset() -> tuple[pd.DataFrame, pd.DataFrame]:
    raw_rows = [
        r for r in link_list()
        if r.get("name") not in (None, "", "Name", "name", "0_1")
    ]
    records: list[dict] = []

    for r in raw_rows:
        g4 = _to_float(r.get("smooth_four_genus"))
        if math.isnan(g4):
            continue  # drop uncertain intervals like '[1, 2]'

        crossing = _to_float(r.get("crossing_number"))
        g3 = _to_float(r.get("three_genus"))
        sig = _to_float(r.get("signature"))
        det = _to_float(r.get("determinant"))
        s_inv = _to_float(r.get("rasmussen_invariant"))
        tau = _to_float(r.get("ozsvath_szabo_tau_invariant"))
        vol = _to_float(r.get("volume"))

        det_int = int(round(det)) if not math.isnan(det) else -1
        rec: dict = {
            "name": str(r.get("name", "")).strip(),
            "g4": int(round(g4)),
            "crossing": int(round(crossing)) if not math.isnan(crossing) else -1,
            "genus_3d": g3,
            "signature": sig,
            "abs_signature": abs(sig) if not math.isnan(sig) else float("nan"),
            "determinant": det,
            "log_det": math.log1p(det) if (not math.isnan(det) and det >= 0) else float("nan"),
            "det_is_square": float(is_perfect_square(det_int)) if det_int > 0 else float("nan"),
            "det_odd_primes": float(prime_odd_exp_count(det_int)) if det_int > 0 else float("nan"),
            "bridge_index": _to_float(r.get("bridge_index")),
            "arc_index": _to_float(r.get("arc_index")),
            "volume": vol,
            "vol_per_crossing": (vol / crossing) if (not math.isnan(vol) and crossing > 0) else float("nan"),
            "alternating": _to_bool01(r.get("alternating")),
            "fibered": _to_bool01(r.get("fibered")),
            "chern_simons": _to_float(r.get("chern_simons_invariant")),
            "max_cusp_vol": _to_float(r.get("maximum_cusp_volume")),
            "turaev_genus": _to_float(r.get("turaev_genus")),
            "braid_index": _to_float(r.get("braid_index")),
            "rasmussen_s": s_inv,
            "abs_s_half": abs(s_inv) / 2.0 if not math.isnan(s_inv) else float("nan"),
            "tau": tau,
            "abs_tau": abs(tau) if not math.isnan(tau) else float("nan"),
        }

        rec["lb_3d"] = abs(sig) / 2.0 if not math.isnan(sig) else 0.0
        bounds_4d = [rec["lb_3d"]]
        if not math.isnan(rec["abs_s_half"]):
            bounds_4d.append(rec["abs_s_half"])
        if not math.isnan(rec["abs_tau"]):
            bounds_4d.append(rec["abs_tau"])
        rec["lb_4d"] = max(bounds_4d)
        rec["s_minus_tau_gap"] = (
            abs(s_inv / 2.0 - tau)
            if (not math.isnan(s_inv) and not math.isnan(tau))
            else float("nan")
        )
        rec["s_minus_sig_gap"] = (
            abs(abs(s_inv) / 2.0 - abs(sig) / 2.0)
            if (not math.isnan(s_inv) and not math.isnan(sig))
            else float("nan")
        )
        rec["gap_g3_minus_lb3d"] = g3 - rec["lb_3d"]
        rec["gap_g3_minus_lb4d"] = g3 - rec["lb_4d"]

        rec.update(parse_signature_function(r.get("signature_function", "")))
        rec.update(parse_torsion_numbers(r.get("torsion_numbers", "")))
        rec.update(parse_poly_vector(r.get("alexander_polynomial_vector", ""), "alex", has_min_max_deg=True))
        rec.update(parse_poly_vector(r.get("jones_polynomial_vector", ""), "jones", has_min_max_deg=True))
        rec.update(parse_poly_vector(r.get("conway_polynomial_vector", ""), "conway", has_min_max_deg=False))

        records.append(rec)

    df_13c = pd.DataFrame(records)
    df_13c["delta_3d"] = (df_13c["g4"] - df_13c["lb_3d"]).round().astype(int)
    df_13c["delta_4d"] = (df_13c["g4"] - df_13c["lb_4d"]).round().astype(int)
    df_13c["sigfn_gap_above_sig"] = df_13c["sigfn_max_abs_half"] - df_13c["lb_3d"]

    df_12c = df_13c[df_13c["crossing"] <= 12].copy().reset_index(drop=True)
    df_13c.to_csv(OUT_DIR / "knotinfo_rich_13c.csv", index=False)
    df_12c.to_csv(OUT_DIR / "knotinfo_rich_12c.csv", index=False)
    print(f"Saved 13c table: {len(df_13c)} rows, {df_13c.shape[1]} cols")
    print(f"Saved 12c table: {len(df_12c)} rows, {df_12c.shape[1]} cols")
    print("delta_4d distribution (13c):", df_13c["delta_4d"].value_counts().sort_index().to_dict())
    print("delta_3d distribution (13c):", df_13c["delta_3d"].value_counts().sort_index().to_dict())
    print("LB_4D == 0 count (13c):", int((df_13c["lb_4d"] == 0).sum()),
          "| slice (g4=0):", int(((df_13c["lb_4d"] == 0) & (df_13c["g4"] == 0)).sum()))
    return df_13c, df_12c


if __name__ == "__main__":
    build_rich_dataset()
