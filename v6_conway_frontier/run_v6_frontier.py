"""Phase 6 (v6_conway_frontier): Testing real SnapPy 0-surgery geometry & Knot Floer Homology
on the 605 hardest Fox-Milnor-passing LB_4D==0 knots (including 11n_34, 11n_42, 11n_45).
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from xgboost import XGBClassifier

warnings.filterwarnings("ignore")

try:
    import shap
    HAS_SHAP = True
except ImportError:
    HAS_SHAP = False

BASE = Path(__file__).resolve().parent
DATA = BASE / "data" / "fm_pass_605_snappy_hfk.csv"
OUT = BASE / "results"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
N_SPLITS = 5
N_REPEATS = 5

FEATS_V5 = [
    "genus_3d", "determinant", "log_det", "bridge_index", "arc_index",
    "volume", "vol_per_crossing", "crossing", "alternating", "fibered",
    "sigfn_max_abs", "sigfn_num_jumps", "sigfn_first_jump", "sigfn_last_jump",
    "tor2_rank", "tor2_log_order", "tor3_rank", "tor3_log_order",
    "tor4_rank", "tor4_log_order", "tor5_rank", "tor5_log_order",
    "fm_n_irred_factors", "fm_max_factor_deg", "fm_is_trivial_alex",
    "alex13_deg", "alex13_log_l1", "alex13_max_abs",
]
FEATS_SNAPPY = [
    "vol_0surg", "vol_drop", "vol_0surg_ratio",
    "cusp_re", "cusp_im", "sym_order", "is_amphicheiral", "systole", "num_tets",
]
FEATS_HFK = [
    "hfk_total_rank", "hfk_nu", "hfk_epsilon", "hfk_top_rank",
    "hfk_alex0_rank", "hfk_maslov_span", "hfk_delta_thickness", "hfk_num_gradings",
]


def eval_probe(df: pd.DataFrame, features: list[str], label: str, save_shap: bool = False) -> dict:
    sub = df.copy().reset_index(drop=True)
    y = (sub["g4"].values == 0).astype(int)
    X = sub[features].values
    rskf = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=SEED)
    splits = list(rskf.split(X, y))

    rocs, prs, bals = [], [], []
    oof_p_sum = np.zeros(len(sub))
    last_m = None
    for r in range(N_REPEATS):
        oof_p = np.zeros(len(sub))
        for s in range(N_SPLITS):
            fi = r * N_SPLITS + s
            tr, te = splits[fi]
            spw = float((y[tr] == 0).sum() / max((y[tr] == 1).sum(), 1))
            m = XGBClassifier(
                n_estimators=220, max_depth=4, learning_rate=0.05,
                subsample=0.9, colsample_bytree=0.85, scale_pos_weight=spw,
                eval_metric="logloss", random_state=SEED + fi, n_jobs=-1,
            )
            m.fit(X[tr], y[tr])
            oof_p[te] = m.predict_proba(X[te])[:, 1]
            last_m = m
        oof_p_sum += oof_p / N_REPEATS
        rocs.append(float(roc_auc_score(y, oof_p)))
        prs.append(float(average_precision_score(y, oof_p)))
        bals.append(float(balanced_accuracy_score(y, (oof_p >= 0.5).astype(int))))

    watch = {}
    for nm in ("11n_34", "11n_42", "11n_45"):
        m = sub["name"].values == nm
        if m.any():
            i = int(np.where(m)[0][0])
            watch[nm] = {"true_g4": int(sub.loc[i, "g4"]), "p_slice_oof_mean": float(oof_p_sum[i])}

    res = {
        "n": int(len(sub)),
        "roc_mean": float(np.mean(rocs)), "roc_std": float(np.std(rocs, ddof=1)),
        "pr_mean": float(np.mean(prs)), "pr_std": float(np.std(prs, ddof=1)),
        "bal_mean": float(np.mean(bals)), "bal_std": float(np.std(bals, ddof=1)),
        "watch_knots": watch,
    }
    print(f"[{label:22s}] ROC={res['roc_mean']:.4f}±{res['roc_std']:.4f} | PR={res['pr_mean']:.4f}±{res['pr_std']:.4f} | BalAcc={res['bal_mean']:.4f}±{res['bal_std']:.4f}")
    if watch:
        print("  watch P(slice):", {k: f"{v['p_slice_oof_mean']:.3f} (g4={v['true_g4']})" for k, v in watch.items()})

    if save_shap and HAS_SHAP and last_m is not None:
        exp = shap.TreeExplainer(last_m)
        sv = exp.shap_values(X)
        imp = np.mean(np.abs(sv), axis=0)
        order = np.argsort(imp)[-15:]
        plt.figure(figsize=(7.6, 5.2))
        plt.barh([features[i] for i in order], imp[order])
        plt.title(f"v6 Frontier SHAP ({label}) — 605 FM-passing knots")
        plt.tight_layout()
        plt.savefig(OUT / f"shap_v6_{label}.png", dpi=180)
        plt.close()
    return res


def main():
    df = pd.read_csv(DATA)
    results = {
        "n_total": int(len(df)),
        "n_slice": int((df["g4"] == 0).sum()),
        "snappy_ok": int(df["sp_ok"].sum()),
        "hfk_ok": int(df["hfk_ok"].sum()),
        "probes": {},
    }
    results["probes"]["v5_base"] = eval_probe(df, FEATS_V5, "v5_base")
    results["probes"]["plus_SnapPy"] = eval_probe(df, FEATS_V5 + FEATS_SNAPPY, "plus_SnapPy")
    results["probes"]["plus_HFK"] = eval_probe(df, FEATS_V5 + FEATS_HFK, "plus_HFK")
    results["probes"]["plus_SnapPy_and_HFK"] = eval_probe(df, FEATS_V5 + FEATS_SNAPPY + FEATS_HFK, "plus_SnapPy_and_HFK", save_shap=True)

    # Check exact HFK nu/epsilon non-zero obstructions among the 94 non-slice ghosts!
    ghosts = df[df["g4"] > 0]
    nu_nz = ghosts[ghosts["hfk_nu"].fillna(0).abs() > 0]
    eps_nz = ghosts[ghosts["hfk_epsilon"].fillna(0).abs() > 0]
    print(f"\n=== Exact HFK Obstruction Check on 94 FM-passing Non-Slice Ghosts ===")
    print(f"  |nu| > 0      : {len(nu_nz)}/{len(ghosts)} {list(nu_nz['name'])[:10]}")
    print(f"  |epsilon| > 0 : {len(eps_nz)}/{len(ghosts)} {list(eps_nz['name'])[:10]}")
    results["hfk_ghost_nu_nonzero"] = list(nu_nz["name"].astype(str))
    results["hfk_ghost_epsilon_nonzero"] = list(eps_nz["name"].astype(str))

    with open(OUT / "metrics_v6.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"Saved: {OUT / 'metrics_v6.json'}")


if __name__ == "__main__":
    main()
