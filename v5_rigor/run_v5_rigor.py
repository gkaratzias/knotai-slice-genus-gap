"""Phase 5 (v5_rigor): 5x5 CV + Nadeau-Bengio tests, exact Fox-Milnor frontier probe & conjectures.

Strictly non-destructive: leaves v1.0 and v4_discovery untouched.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.tree import DecisionTreeClassifier, export_text
from xgboost import XGBClassifier

warnings.filterwarnings("ignore")

try:
    import shap
    HAS_SHAP = True
except ImportError:
    HAS_SHAP = False

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
OUT = BASE / "results"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
N_SPLITS = 5
N_REPEATS = 5

FEATS_3D_BASE = [
    "abs_signature", "genus_3d", "gap_g3_minus_lb3d", "determinant", "log_det",
    "bridge_index", "arc_index", "volume", "vol_per_crossing", "crossing",
    "alternating", "fibered",
]
FEATS_3D_RICH = FEATS_3D_BASE + [
    "det_is_square", "det_odd_primes",
    "sigfn_max_abs", "sigfn_max_abs_half", "sigfn_gap_above_sig",
    "sigfn_num_jumps", "sigfn_first_jump", "sigfn_last_jump", "sigfn_mean_abs_jump_pos",
    "tor2_rank", "tor2_log_order", "tor2_is_square", "tor2_odd_primes",
    "tor3_rank", "tor3_log_order", "tor3_is_square", "tor3_odd_primes",
    "tor4_rank", "tor4_log_order", "tor4_is_square", "tor4_odd_primes",
    "tor5_rank", "tor5_log_order", "tor5_is_square", "tor5_odd_primes",
]
FEATS_FM = ["fm_exact_pass", "fm_odd_sym_factors", "fm_n_irred_factors", "fm_max_factor_deg", "fm_is_trivial_alex", "alex13_deg", "alex13_log_l1", "alex13_max_abs"]
FEATS_4D = ["rasmussen_s", "abs_s_half", "tau", "abs_tau", "s_minus_tau_gap", "s_minus_sig_gap", "gap_g3_minus_lb4d"]
FEATS_12C_POLY_GEOM = [
    "braid_index", "chern_simons", "max_cusp_vol", "turaev_genus",
    "alex_span", "alex_log_l1", "alex_l2", "alex_max_abs", "alex_nnz_frac", "alex_alt_sign_frac",
    "jones_span", "jones_log_l1", "jones_l2", "jones_max_abs", "jones_nnz_frac", "jones_alt_sign_frac",
    "conway_span", "conway_log_l1", "conway_l2", "conway_max_abs", "conway_nnz_frac", "conway_alt_sign_frac",
]


def nadeau_bengio_ttest(a: np.ndarray, b: np.ndarray, n_splits: int = N_SPLITS) -> dict:
    diff = np.asarray(a) - np.asarray(b)
    k = len(diff)
    mean_d = float(np.mean(diff))
    var_d = float(np.var(diff, ddof=1))
    corr_var = (1.0 / k + 1.0 / (n_splits - 1)) * var_d
    if corr_var <= 0:
        return {"mean_diff": mean_d, "t_stat": 0.0, "p_value": 1.0}
    t_stat = float(mean_d / np.sqrt(corr_var))
    p_val = float(2.0 * (1.0 - stats.t.cdf(abs(t_stat), df=k - 1)))
    return {"mean_diff": mean_d, "t_stat": t_stat, "p_value": p_val}


def run_repeated_cv(df: pd.DataFrame, features: list[str], lb_col: str, delta_col: str, label: str):
    sub = df.dropna(subset=[lb_col, delta_col, "g4"]).copy()
    sub = sub[sub[delta_col] >= 0].copy().reset_index(drop=True)
    vc = sub[delta_col].value_counts()
    sub = sub[sub[delta_col].isin(vc[vc >= N_SPLITS].index)].copy().reset_index(drop=True)

    X = sub[features].values
    lb = np.rint(sub[lb_col].values).astype(int)
    delta = sub[delta_col].values.astype(int)
    g4 = sub["g4"].values.astype(int)
    g4_labels = sorted(np.unique(g4).tolist())

    rskf = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=SEED)
    splits = list(rskf.split(X, delta))

    rep_acc, rep_f1 = [], []
    fold_f1 = []
    for r in range(N_REPEATS):
        oof_d = np.zeros(len(sub), dtype=int)
        for s in range(N_SPLITS):
            fi = r * N_SPLITS + s
            tr, te = splits[fi]
            cls = sorted(np.unique(delta[tr]).tolist())
            l2i = {c: i for i, c in enumerate(cls)}
            i2l = {i: c for i, c in enumerate(cls)}
            m = XGBClassifier(
                n_estimators=220, max_depth=5, learning_rate=0.05,
                subsample=0.9, colsample_bytree=0.85,
                objective="multi:softprob" if len(cls) > 2 else "binary:logistic",
                eval_metric="mlogloss" if len(cls) > 2 else "logloss",
                random_state=SEED + fi, n_jobs=-1,
            )
            m.fit(X[tr], np.array([l2i[c] for c in delta[tr]], dtype=int))
            p_d = np.array([i2l[int(i)] for i in m.predict(X[te])], dtype=int)
            oof_d[te] = p_d
            fold_f1.append(float(f1_score(g4[te], lb[te] + p_d, labels=g4_labels, average="macro", zero_division=0)))
        rep_acc.append(float(accuracy_score(g4, lb + oof_d)))
        rep_f1.append(float(f1_score(g4, lb + oof_d, labels=g4_labels, average="macro", zero_division=0)))

    res = {
        "n_knots": int(len(sub)),
        "oof_acc_mean": float(np.mean(rep_acc)),
        "oof_acc_std": float(np.std(rep_acc, ddof=1)),
        "oof_f1_mean": float(np.mean(rep_f1)),
        "oof_f1_std": float(np.std(rep_f1, ddof=1)),
    }
    print(f"[5x5 CV {label:28s}] N={len(sub):5d} | Acc={res['oof_acc_mean']:.4f}±{res['oof_acc_std']:.4f} | F1={res['oof_f1_mean']:.4f}±{res['oof_f1_std']:.4f}")
    return res, np.array(fold_f1)


def run_binary_probe(df: pd.DataFrame, features: list[str], label: str, save_shap_name: str | None = None) -> dict:
    sub = df.copy().reset_index(drop=True)
    y = (sub["g4"].values == 0).astype(int)
    X = sub[features].values
    skf = StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED)
    oof_p = np.zeros(len(sub))
    last_m = None
    for fi, (tr, te) in enumerate(skf.split(X, y)):
        spw = float((y[tr] == 0).sum() / max((y[tr] == 1).sum(), 1))
        m = XGBClassifier(
            n_estimators=220, max_depth=4, learning_rate=0.05,
            subsample=0.9, colsample_bytree=0.85, scale_pos_weight=spw,
            eval_metric="logloss", random_state=SEED + fi, n_jobs=-1,
        )
        m.fit(X[tr], y[tr])
        oof_p[te] = m.predict_proba(X[te])[:, 1]
        last_m = m
    pred = (oof_p >= 0.5).astype(int)
    res = {
        "n": int(len(sub)),
        "n_slice": int(y.sum()),
        "slice_rate": float(y.mean()),
        "roc_auc": float(roc_auc_score(y, oof_p)),
        "pr_auc": float(average_precision_score(y, oof_p)),
        "balanced_acc": float(balanced_accuracy_score(y, pred)),
    }
    print(f"[PROBE {label:34s}] N={len(sub):4d} (slice={int(y.sum()):3d}, {y.mean()*100:5.2f}%) | ROC={res['roc_auc']:.4f} | PR={res['pr_auc']:.4f} | BalAcc={res['balanced_acc']:.4f}")
    if save_shap_name and HAS_SHAP and last_m is not None:
        exp = shap.TreeExplainer(last_m)
        sv = exp.shap_values(X)
        imp = np.mean(np.abs(sv), axis=0)
        order = np.argsort(imp)[-15:]
        plt.figure(figsize=(7.5, 5.0))
        plt.barh([features[i] for i in order], imp[order])
        plt.title(save_shap_name)
        plt.tight_layout()
        plt.savefig(OUT / f"{save_shap_name}.png", dpi=180)
        plt.close()
    return res


def extract_conjectures(df_fm: pd.DataFrame, features: list[str]) -> str:
    """Shallow decision tree on Fox-Milnor-passing LB_4D==0 knots to extract explicit rules."""
    sub = df_fm.copy().reset_index(drop=True)
    y = (sub["g4"].values == 0).astype(int)
    # Use clean non-NaN subset for sklearn DecisionTree
    X_df = sub[features].copy()
    valid_cols = [c for c in features if X_df[c].notna().mean() > 0.99]
    X_df = X_df[valid_cols].fillna(X_df[valid_cols].median())

    # Train <= 12c, Test == 13c for honest out-of-sample conjecture check!
    tr_m = sub["crossing"].values <= 12
    te_m = sub["crossing"].values == 13
    clf = DecisionTreeClassifier(max_depth=3, min_samples_leaf=20, class_weight="balanced", random_state=SEED)
    clf.fit(X_df.loc[tr_m], y[tr_m])
    rules = export_text(clf, feature_names=valid_cols)

    p_te = clf.predict(X_df.loc[te_m])
    y_te = y[te_m]
    base_rate = float(y_te.mean())
    acc_te = float(accuracy_score(y_te, p_te))
    bal_te = float(balanced_accuracy_score(y_te, p_te))
    prec_slice = float(((p_te == 1) & (y_te == 1)).sum() / max((p_te == 1).sum(), 1))
    rec_slice = float(((p_te == 1) & (y_te == 1)).sum() / max((y_te == 1).sum(), 1))

    txt = (
        "=== Explicit Decision-Tree Rules on Fox-Milnor-Passing LB_4D==0 Knots ===\n"
        f"Train (<=12c): n={int(tr_m.sum())} (slice={int(y[tr_m].sum())}, {y[tr_m].mean()*100:.2f}%)\n"
        f"Test  (==13c): n={int(te_m.sum())} (slice={int(y_te.sum())}, {base_rate*100:.2f}%)\n"
        f"Held-out 13c: Acc={acc_te:.4f} | BalAcc={bal_te:.4f} | Slice Precision={prec_slice:.4f} (lift={prec_slice/max(base_rate,1e-9):.2f}x) | Slice Recall={rec_slice:.4f}\n\n"
        f"{rules}\n"
    )
    (OUT / "conjectures_v5.txt").write_text(txt, encoding="utf-8")
    print("\n" + txt)
    return txt


def main():
    df_13c = pd.read_csv(DATA / "knotinfo_v5_13c.csv")
    df_12c = pd.read_csv(DATA / "knotinfo_v5_12c.csv")

    cv_res, fold_f1 = {}, {}
    for label, df, feats, lb, dl in [
        ("13c_3D_base", df_13c, FEATS_3D_BASE, "lb_3d", "delta_3d"),
        ("13c_3D_rich", df_13c, FEATS_3D_RICH, "lb_3d", "delta_3d"),
        ("13c_3D_rich_plus_FM", df_13c, FEATS_3D_RICH + FEATS_FM, "lb_3d", "delta_3d"),
        ("13c_4D_rich", df_13c, FEATS_3D_RICH + FEATS_4D, "lb_4d", "delta_4d"),
        ("13c_4D_rich_plus_FM", df_13c, FEATS_3D_RICH + FEATS_FM + FEATS_4D, "lb_4d", "delta_4d"),
        ("12c_4D_no_poly", df_12c, FEATS_3D_RICH + FEATS_FM + FEATS_4D, "lb_4d", "delta_4d"),
        ("12c_4D_with_poly_geom", df_12c, FEATS_3D_RICH + FEATS_FM + FEATS_4D + FEATS_12C_POLY_GEOM, "lb_4d", "delta_4d"),
    ]:
        r, f1s = run_repeated_cv(df, feats, lb, dl, label)
        cv_res[label] = r
        fold_f1[label] = f1s

    stat_tests = {}
    for a, b in [
        ("13c_3D_rich", "13c_3D_base"),
        ("13c_3D_rich_plus_FM", "13c_3D_rich"),
        ("13c_4D_rich", "13c_3D_rich"),
        ("13c_4D_rich_plus_FM", "13c_4D_rich"),
        ("12c_4D_with_poly_geom", "12c_4D_no_poly"),
    ]:
        stat_tests[f"{a}_vs_{b}_MacroF1"] = nadeau_bengio_ttest(fold_f1[a], fold_f1[b], N_SPLITS)

    print("\n=== Nadeau-Bengio Corrected Resampled t-tests (5x5 CV Macro-F1) ===")
    for k, v in stat_tests.items():
        print(f"  {k:48s} | diff={v['mean_diff']:+.4f} | t={v['t_stat']:+.3f} | p={v['p_value']:.4g}")

    # Frontier slice-vs-nonslice probes
    lb0 = df_13c[df_13c["lb_4d"] == 0]
    lb0_fm = lb0[lb0["fm_exact_pass"] == 1.0]
    lb0_fm_12c = df_12c[(df_12c["lb_4d"] == 0) & (df_12c["fm_exact_pass"] == 1.0)]

    probes = {
        "all_LB0_base": run_binary_probe(lb0, FEATS_3D_BASE, "all_LB0_base"),
        "all_LB0_rich_plus_FM": run_binary_probe(lb0, FEATS_3D_RICH + FEATS_FM, "all_LB0_rich_plus_FM"),
        "FM_PASS_ONLY_13c_rich": run_binary_probe(
            lb0_fm, [f for f in FEATS_3D_RICH + FEATS_FM if f not in ("det_is_square", "det_odd_primes", "fm_exact_pass", "fm_odd_sym_factors")],
            "FM_PASS_ONLY_13c_rich", save_shap_name="shap_fm_pass_slice_probe"
        ),
        "FM_PASS_ONLY_12c_poly_geom": run_binary_probe(
            lb0_fm_12c, [f for f in FEATS_3D_RICH + FEATS_FM + FEATS_12C_POLY_GEOM if f not in ("det_is_square", "det_odd_primes", "fm_exact_pass", "fm_odd_sym_factors")],
            "FM_PASS_ONLY_12c_poly_geom"
        ),
    }

    conj_feats = [f for f in FEATS_3D_RICH + FEATS_FM if f not in ("det_is_square", "det_odd_primes", "fm_exact_pass", "fm_odd_sym_factors")]
    extract_conjectures(lb0_fm, conj_feats)

    with open(OUT / "metrics_v5.json", "w", encoding="utf-8") as f:
        json.dump({"cv_5x5": cv_res, "nadeau_bengio_tests": stat_tests, "probes": probes}, f, indent=2)
    print(f"Saved: {OUT / 'metrics_v5.json'}")


if __name__ == "__main__":
    main()
