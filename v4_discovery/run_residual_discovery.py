"""Residual ML discovery pipeline for smooth slice genus gap Delta(K) = g4(K) - LB(K).

Runs completely independently inside v4_discovery/ without modifying v1.0 files.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    mean_absolute_error,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedKFold
from xgboost import XGBClassifier

warnings.filterwarnings("ignore")

try:
    import shap
    HAS_SHAP = True
except ImportError:
    HAS_SHAP = False

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
N_SPLITS = 5

FEATS_3D_BASE_13C = [
    "abs_signature", "genus_3d", "gap_g3_minus_lb3d", "determinant", "log_det",
    "bridge_index", "arc_index", "volume", "vol_per_crossing", "crossing",
    "alternating", "fibered",
]
FEATS_3D_RICH_13C = FEATS_3D_BASE_13C + [
    "det_is_square", "det_odd_primes",
    "sigfn_max_abs", "sigfn_max_abs_half", "sigfn_gap_above_sig",
    "sigfn_num_jumps", "sigfn_first_jump", "sigfn_last_jump", "sigfn_mean_abs_jump_pos",
    "tor2_rank", "tor2_log_order", "tor2_is_square", "tor2_odd_primes",
    "tor3_rank", "tor3_log_order", "tor3_is_square", "tor3_odd_primes",
    "tor4_rank", "tor4_log_order", "tor4_is_square", "tor4_odd_primes",
    "tor5_rank", "tor5_log_order", "tor5_is_square", "tor5_odd_primes",
]
FEATS_4D_EXTRAS = ["rasmussen_s", "abs_s_half", "tau", "abs_tau", "s_minus_tau_gap", "s_minus_sig_gap", "gap_g3_minus_lb4d"]
FEATS_12C_EXTRA = [
    "braid_index", "chern_simons", "max_cusp_vol", "turaev_genus",
    "alex_span", "alex_log_l1", "alex_l2", "alex_max_abs", "alex_nnz_frac", "alex_alt_sign_frac",
    "jones_span", "jones_log_l1", "jones_l2", "jones_max_abs", "jones_nnz_frac", "jones_alt_sign_frac",
    "conway_span", "conway_log_l1", "conway_l2", "conway_max_abs", "conway_nnz_frac", "conway_alt_sign_frac",
]

BENCHMARK_KNOTS = [
    "10_139", "11n_9", "11n_34", "11n_45", "11n_80",
    "12a_187", "12a_230", "12a_787", "12a_908", "12a_1118",
    "12a_1142", "12a_1185", "12n_52", "12n_63",
    "12n_269", "12n_505", "12n_598", "12n_602", "12n_756",
]


def eval_g4(y_true: np.ndarray, y_pred: np.ndarray, labels: list[int]) -> dict:
    return {
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "macro_f1": float(f1_score(y_true, y_pred, labels=labels, average="macro", zero_division=0)),
        "mae": float(mean_absolute_error(y_true, y_pred)),
    }


def make_xgb(n_classes: int, seed: int = SEED) -> XGBClassifier:
    return XGBClassifier(
        n_estimators=300,
        max_depth=5,
        learning_rate=0.05,
        subsample=0.9,
        colsample_bytree=0.85,
        objective="multi:softprob" if n_classes > 2 else "binary:logistic",
        eval_metric="mlogloss" if n_classes > 2 else "logloss",
        random_state=seed,
        n_jobs=-1,
    )


def fit_predict_delta(X_tr, d_tr, X_te, seed: int = SEED):
    classes = sorted(np.unique(d_tr).tolist())
    l2i = {c: i for i, c in enumerate(classes)}
    i2l = {i: c for i, c in enumerate(classes)}
    y_idx = np.array([l2i[c] for c in d_tr], dtype=int)
    model = make_xgb(len(classes), seed=seed)
    model.fit(X_tr, y_idx)
    pred_idx = model.predict(X_te)
    pred_delta = np.array([i2l[int(i)] for i in pred_idx], dtype=int)
    return pred_delta, model, classes


def run_residual_suite(df: pd.DataFrame, features: list[str], lb_col: str, delta_col: str,
                       ood_cutoff: int, label: str, save_shap: bool = False) -> dict:
    sub = df.dropna(subset=[lb_col, delta_col, "g4", "crossing"]).copy()
    sub = sub[sub[delta_col] >= 0].copy().reset_index(drop=True)
    # Keep rare delta >= 3 grouped inside CV only via valid stratification
    vc = sub[delta_col].value_counts()
    valid = vc[vc >= N_SPLITS].index
    sub = sub[sub[delta_col].isin(valid)].copy().reset_index(drop=True)

    X = sub[features].values
    lb = np.rint(sub[lb_col].values).astype(int)
    delta = sub[delta_col].values.astype(int)
    g4 = sub["g4"].values.astype(int)
    g4_labels = sorted(np.unique(g4).tolist())

    # Baselines: LB (delta=0) and Dummy Prior (delta=1 if LB==0 else 0)
    pred_lb = lb.copy()
    pred_dummy = np.where(lb == 0, 1, lb)

    skf = StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED)
    oof_delta = np.zeros(len(sub), dtype=int)
    for fi, (tr, te) in enumerate(skf.split(X, delta)):
        pd_te, _, _ = fit_predict_delta(X[tr], delta[tr], X[te], seed=SEED + fi)
        oof_delta[te] = pd_te
    oof_g4 = lb + oof_delta

    # OOD split: train <= ood_cutoff, test > ood_cutoff
    tr_m = sub["crossing"].values <= ood_cutoff
    te_m = sub["crossing"].values > ood_cutoff
    ood_labels = sorted(np.unique(g4[te_m]).tolist())
    ood_d, ood_model, ood_classes = fit_predict_delta(X[tr_m], delta[tr_m], X[te_m], seed=SEED)
    ood_g4_pred = lb[te_m] + ood_d

    res = {
        "n_knots": int(len(sub)),
        "ood_cutoff": ood_cutoff,
        "ood_train_n": int(tr_m.sum()),
        "ood_test_n": int(te_m.sum()),
        "cv_baselines": {
            "lower_bound": eval_g4(g4, pred_lb, g4_labels),
            "dummy_prior_lb0_to_1": eval_g4(g4, pred_dummy, g4_labels),
        },
        "cv_residual_xgb": eval_g4(g4, oof_g4, g4_labels),
        "cv_delta_exact_acc": float(accuracy_score(delta, oof_delta)),
        "ood_baselines": {
            "lower_bound": eval_g4(g4[te_m], pred_lb[te_m], ood_labels),
            "dummy_prior_lb0_to_1": eval_g4(g4[te_m], pred_dummy[te_m], ood_labels),
        },
        "ood_residual_xgb": eval_g4(g4[te_m], ood_g4_pred, ood_labels),
        "ood_unseen_g4_accuracy": {
            str(cls): float((ood_g4_pred[g4[te_m] == cls] == cls).mean())
            for cls in sorted(set(g4[te_m]) - set(g4[tr_m]))
        },
    }

    # Check benchmark knots on OOF predictions
    bench = {}
    for bname in BENCHMARK_KNOTS:
        m = sub["name"].values == bname
        if m.any():
            i = int(np.where(m)[0][0])
            bench[bname] = {
                "g4": int(g4[i]), "lb": int(lb[i]),
                "delta_true": int(delta[i]), "delta_pred_oof": int(oof_delta[i]),
                "g4_pred_oof": int(oof_g4[i]),
                "correct": bool(oof_g4[i] == g4[i]),
                "beats_lb": bool((oof_g4[i] == g4[i]) and (lb[i] < g4[i])),
            }
    res["benchmarks_oof"] = bench

    print(
        f"[{label}] N={len(sub)} | CV Acc={res['cv_residual_xgb']['accuracy']:.4f} "
        f"F1={res['cv_residual_xgb']['macro_f1']:.4f} (LB={res['cv_baselines']['lower_bound']['accuracy']:.4f}, "
        f"Dummy={res['cv_baselines']['dummy_prior_lb0_to_1']['accuracy']:.4f}) | "
        f"OOD Acc={res['ood_residual_xgb']['accuracy']:.4f} F1={res['ood_residual_xgb']['macro_f1']:.4f} "
        f"(LB F1={res['ood_baselines']['lower_bound']['macro_f1']:.4f}, "
        f"Dummy F1={res['ood_baselines']['dummy_prior_lb0_to_1']['macro_f1']:.4f})"
    )

    if save_shap and HAS_SHAP:
        save_shap_top(ood_model, X[te_m], features, f"shap_residual_{label}")
    return res


def run_slice_discovery_probe(df: pd.DataFrame, features: list[str], label: str) -> dict:
    """Hardest binary problem: distinguish slice (g4=0) vs non-slice (g4>=1) when LB_4D == 0."""
    sub = df[df["lb_4d"] == 0].copy().reset_index(drop=True)
    y = (sub["g4"].values == 0).astype(int)  # 1 = smoothly slice, 0 = non-slice despite s=tau=sigma=0
    X = sub[features].values

    skf = StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED)
    oof_prob = np.zeros(len(sub), dtype=float)
    last_model = None
    for fi, (tr, te) in enumerate(skf.split(X, y)):
        model = XGBClassifier(
            n_estimators=250, max_depth=4, learning_rate=0.05,
            subsample=0.9, colsample_bytree=0.85,
            scale_pos_weight=float((y[tr] == 0).sum() / max((y[tr] == 1).sum(), 1)),
            eval_metric="logloss", random_state=SEED + fi, n_jobs=-1,
        )
        model.fit(X[tr], y[tr])
        oof_prob[te] = model.predict_proba(X[te])[:, 1]
        last_model = model

    oof_pred = (oof_prob >= 0.5).astype(int)
    res = {
        "n_lb0": int(len(sub)),
        "n_slice_g4_0": int(y.sum()),
        "slice_rate": float(y.mean()),
        "roc_auc": float(roc_auc_score(y, oof_prob)),
        "pr_auc": float(average_precision_score(y, oof_prob)),
        "balanced_acc": float(balanced_accuracy_score(y, oof_pred)),
        "accuracy": float(accuracy_score(y, oof_pred)),
    }
    print(
        f"[SLICE PROBE {label}] N={len(sub)} (slice={int(y.sum())}, {y.mean()*100:.2f}%) | "
        f"ROC-AUC={res['roc_auc']:.4f} | PR-AUC={res['pr_auc']:.4f} | BalAcc={res['balanced_acc']:.4f}"
    )

    if HAS_SHAP and last_model is not None:
        save_shap_top(last_model, X[:min(len(X), 1500)], features, f"shap_slice_probe_{label}")
    return res


def save_shap_top(model, X_eval: np.ndarray, features: list[str], fname: str) -> None:
    explainer = shap.TreeExplainer(model)
    sv = explainer.shap_values(X_eval)
    if isinstance(sv, list):
        arr = np.mean([np.abs(a) for a in sv], axis=0)
    elif sv.ndim == 3:
        arr = np.mean(np.abs(sv), axis=2)
    else:
        arr = np.abs(sv)
    mean_imp = np.mean(arr, axis=0)
    order = np.argsort(mean_imp)[-15:]
    plt.figure(figsize=(7.5, 5.0))
    plt.barh([features[i] for i in order], mean_imp[order])
    plt.title(fname)
    plt.tight_layout()
    plt.savefig(OUT_DIR / f"{fname}.png", dpi=180)
    plt.close()


def main():
    df_13c = pd.read_csv(DATA_DIR / "knotinfo_rich_13c.csv")
    df_12c = pd.read_csv(DATA_DIR / "knotinfo_rich_12c.csv")

    results: dict = {
        "n_13c": int(len(df_13c)),
        "n_12c": int(len(df_12c)),
        "experiments": {},
        "slice_probes": {},
    }

    # 1. Pure 3D residual (<=13c, train <=11 -> test 12-13)
    results["experiments"]["13c_3D_base_delta3d"] = run_residual_suite(
        df_13c, FEATS_3D_BASE_13C, "lb_3d", "delta_3d", 11, "13c_3D_base_delta3d"
    )
    results["experiments"]["13c_3D_rich_delta3d"] = run_residual_suite(
        df_13c, FEATS_3D_RICH_13C, "lb_3d", "delta_3d", 11, "13c_3D_rich_delta3d", save_shap=True
    )
    # 2. 3D + 4D residual (<=13c, train <=11 -> test 12-13)
    results["experiments"]["13c_4D_rich_delta4d"] = run_residual_suite(
        df_13c, FEATS_3D_RICH_13C + FEATS_4D_EXTRAS, "lb_4d", "delta_4d", 11, "13c_4D_rich_delta4d", save_shap=True
    )
    # 3. Rich 12c with polynomials + Chern-Simons + cusp volume + Turaev genus
    results["experiments"]["12c_poly_geom_4D_delta4d"] = run_residual_suite(
        df_12c, FEATS_3D_RICH_13C + FEATS_4D_EXTRAS + FEATS_12C_EXTRA, "lb_4d", "delta_4d", 10,
        "12c_poly_geom_4D_delta4d", save_shap=True
    )
    # 4. Slice vs Non-Slice Discovery Probe on sigma = s = tau = 0
    results["slice_probes"]["13c_base_no_foxmilnor"] = run_slice_discovery_probe(
        df_13c, FEATS_3D_BASE_13C, "13c_base_no_foxmilnor"
    )
    results["slice_probes"]["13c_rich_with_foxmilnor_torsion_sigfn"] = run_slice_discovery_probe(
        df_13c, FEATS_3D_RICH_13C, "13c_rich_with_foxmilnor_torsion_sigfn"
    )
    results["slice_probes"]["12c_poly_geom_torsion_sigfn"] = run_slice_discovery_probe(
        df_12c, FEATS_3D_RICH_13C + FEATS_12C_EXTRA, "12c_poly_geom_torsion_sigfn"
    )

    with open(OUT_DIR / "metrics_v4.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone! Saved v4 metrics to {OUT_DIR / 'metrics_v4.json'}")


if __name__ == "__main__":
    main()
