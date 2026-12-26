"""Deep SnapPy + HFK + exact Fox-Milnor audit of all 19 prime knots (<=13c)
whose smooth slice genus g4(K) is still listed as uncertain in database_knotinfo 2026.12.16.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import snappy
from database_knotinfo import link_list
from xgboost import XGBClassifier

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "v5_rigor"))
from fox_milnor import check_fox_milnor, parse_alexander_string  # noqa: E402
sys.path.insert(0, str(BASE.parent / "v4_discovery"))
from features_rich import (  # noqa: E402
    is_perfect_square,
    parse_signature_function,
    parse_torsion_numbers,
    prime_odd_exp_count,
)


def main():
    ks = [r for r in link_list() if r.get("name") not in (None, "", "Name", "name", "0_1")]
    unk = [r for r in ks if not re.fullmatch(r"\d+", str(r.get("smooth_four_genus", "")).strip())]

    print(f"=== Deep Audit of ALL {len(unk)} Unsolved Prime Knots (<=13c) ===")
    hdr = f"{'Name':10s} {'g4':6s} {'g3':>2s} {'sig':>3s} {'s':>3s} {'tau':>3s} {'det':>4s} {'FM':>2s} {'alex=1':>6s} {'nu':>3s} {'eps':>3s} {'HFK_rk':>6s} {'a0':>3s} {'#gr':>3s} {'Msp':>3s} {'vol0':>7s} {'sym':>3s}"
    print(hdr)
    print("-" * len(hdr))

    records = []
    for r in unk:
        nm = r["name"]
        sn = nm.replace("_", "")
        p = parse_alexander_string(r.get("alexander_polynomial", ""))
        fm = check_fox_milnor(p)
        L = snappy.Link(sn)
        hfk = L.knot_floer_homology()
        ranks = hfk.get("ranks", {})
        # TRUE knot_floer_homology key order: (alexander_grading, maslov_grading)
        a0 = sum(v for (a, m), v in ranks.items() if int(a) == 0)
        m_vals = [int(k[1]) for k in ranks.keys()]
        mspan = max(m_vals) - min(m_vals) if m_vals else -1
        M = snappy.Manifold(sn)
        M0 = M.copy()
        M0.dehn_fill((0, 1))
        v0 = float(M0.volume())
        sym = M.symmetry_group().order()
        print(
            f"{nm:10s} {r['smooth_four_genus']:6s} {r['three_genus']:>2s} "
            f"{r['signature']:>3s} {r['rasmussen_invariant']:>3s} {r['ozsvath_szabo_tau_invariant']:>3s} "
            f"{r['determinant']:>4s} {int(fm['fm_exact_pass']):>2d} {int(fm['fm_is_trivial_alex']):>6d} "
            f"{hfk['nu']:>3d} {hfk['epsilon']:>3d} {hfk['total_rank']:>6d} {a0:>3d} "
            f"{len(ranks):>3d} {mspan:>3d} {v0:>7.3f} {sym:>3d}"
        )

        # Build feature row for residual prediction
        sig = float(r["signature"])
        g3 = float(r["three_genus"])
        det = float(r["determinant"])
        s_inv = float(r["rasmussen_invariant"])
        tau = float(r["ozsvath_szabo_tau_invariant"])
        vol = float(r["volume"])
        lb_4d = max(abs(sig) / 2.0, abs(s_inv) / 2.0, abs(tau))
        def _sf(v):
            try:
                return float(v)
            except (ValueError, TypeError):
                return float("nan")

        rec = {
            "name": nm,
            "uncertain_g4": r["smooth_four_genus"],
            "crossing": 13,
            "genus_3d": g3,
            "abs_signature": abs(sig),
            "determinant": det,
            "log_det": float(np.log1p(det)),
            "det_is_square": float(is_perfect_square(int(det))),
            "det_odd_primes": float(prime_odd_exp_count(int(det))),
            "bridge_index": _sf(r["bridge_index"]),
            "arc_index": _sf(r["arc_index"]),
            "volume": vol,
            "vol_per_crossing": vol / 13.0,
            "alternating": 1.0 if str(r["alternating"]).upper() == "Y" else 0.0,
            "fibered": 1.0 if str(r["fibered"]).upper() == "Y" else 0.0,
            "rasmussen_s": s_inv,
            "abs_s_half": abs(s_inv) / 2.0,
            "tau": tau,
            "abs_tau": abs(tau),
            "s_minus_tau_gap": abs(s_inv / 2.0 - tau),
            "s_minus_sig_gap": abs(abs(s_inv) / 2.0 - abs(sig) / 2.0),
            "gap_g3_minus_lb3d": g3 - abs(sig) / 2.0,
            "gap_g3_minus_lb4d": g3 - lb_4d,
            "lb_4d": lb_4d,
            "fm_exact_pass": fm["fm_exact_pass"],
            "fm_odd_sym_factors": fm["fm_odd_sym_factors"],
            "fm_n_irred_factors": fm["fm_n_irred_factors"],
            "fm_max_factor_deg": fm["fm_max_factor_deg"],
            "fm_is_trivial_alex": fm["fm_is_trivial_alex"],
            "hfk_total_rank": float(hfk["total_rank"]),
            "hfk_nu": float(hfk["nu"]),
            "hfk_epsilon": float(hfk["epsilon"]),
            "hfk_alex0_rank": float(a0),
            "hfk_num_gradings": float(len(ranks)),
            "hfk_maslov_span": float(mspan),
            "vol_0surg": v0,
            "sym_order": float(sym),
        }
        rec.update(parse_signature_function(r.get("signature_function", "")))
        rec.update(parse_torsion_numbers(r.get("torsion_numbers", "")))
        rec["sigfn_gap_above_sig"] = rec["sigfn_max_abs_half"] - abs(sig) / 2.0
        records.append(rec)

    df_unk = pd.DataFrame(records)

    # Train full 12,946-knot residual model (delta_4d >= 1 vs 0) to get calibrated P(g4 > LB_4D)
    df_train = pd.read_csv(BASE.parent / "v5_rigor" / "data" / "knotinfo_v5_13c.csv")
    feats = [
        "abs_signature", "genus_3d", "gap_g3_minus_lb3d", "determinant", "log_det",
        "bridge_index", "arc_index", "volume", "vol_per_crossing", "crossing",
        "alternating", "fibered", "det_is_square", "det_odd_primes",
        "sigfn_max_abs", "sigfn_max_abs_half", "sigfn_gap_above_sig",
        "sigfn_num_jumps", "sigfn_first_jump", "sigfn_last_jump", "sigfn_mean_abs_jump_pos",
        "tor2_rank", "tor2_log_order", "tor2_is_square", "tor2_odd_primes",
        "tor3_rank", "tor3_log_order", "tor3_is_square", "tor3_odd_primes",
        "tor4_rank", "tor4_log_order", "tor4_is_square", "tor4_odd_primes",
        "tor5_rank", "tor5_log_order", "tor5_is_square", "tor5_odd_primes",
        "fm_exact_pass", "fm_odd_sym_factors", "fm_n_irred_factors", "fm_max_factor_deg", "fm_is_trivial_alex",
        "rasmussen_s", "abs_s_half", "tau", "abs_tau", "s_minus_tau_gap", "s_minus_sig_gap", "gap_g3_minus_lb4d",
    ]
    y_bin = (df_train["delta_4d"].values >= 1).astype(int)
    model = XGBClassifier(
        n_estimators=300, max_depth=5, learning_rate=0.05,
        subsample=0.9, colsample_bytree=0.85, eval_metric="logloss",
        random_state=42, n_jobs=-1,
    )
    model.fit(df_train[feats].values, y_bin)
    df_unk["p_g4_gt_lb"] = model.predict_proba(df_unk[feats].values)[:, 1]
    df_unk["pred_g4"] = df_unk["lb_4d"].astype(int) + (df_unk["p_g4_gt_lb"] >= 0.5).astype(int)

    out_dir = BASE / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    df_unk.to_csv(out_dir / "unsolved_19_predictions.csv", index=False)

    print("\n=== Calibrated Predictions on ALL 19 Unsolved Prime Knots (<=13c) ===")
    for _, row in df_unk.sort_values("p_g4_gt_lb", ascending=False).iterrows():
        print(
            f"  {row['name']:10s} | range={row['uncertain_g4']:6s} | LB={int(row['lb_4d'])} | "
            f"P(g4>LB)={row['p_g4_gt_lb']:.4f} | pred_g4={int(row['pred_g4'])}"
        )


if __name__ == "__main__":
    main()
