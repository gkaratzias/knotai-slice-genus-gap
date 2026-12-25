import json
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    ConfusionMatrixDisplay,
    accuracy_score,
    confusion_matrix,
    f1_score,
    mean_absolute_error,
)
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier, XGBRegressor

warnings.filterwarnings("ignore")

try:
    import shap
    HAS_SHAP = True
except ImportError:
    HAS_SHAP = False


# =========================================================
# 1. CONFIGURATION
# =========================================================
DATA_PATH = "data/knotinfo_data.csv"
OUT_DIR = Path("results_v3")
OUT_DIR.mkdir(parents=True, exist_ok=True)

RANDOM_SEED = 42
N_SPLITS = 5
N_REPEATS = 5
OOD_CUTOFF_CROSSINGS = 10  # Train <= 10, Test > 10
SHAP_TARGET_CLASSES = (1, 2, 3)

COL_MAP = {
    "name": "Name",
    "target": "Genus-4D",
    "crossing": "Crossing Number",
    "signature": "Signature",
    "genus_3d": "Genus-3D",
    "determinant": "Determinant",
    "braid_index": "Braid Index",
    "volume": "Volume",
    "alternating": "Alternating",
    "rasmussen_s": "Rasmussen-s",
    "tau": "Tau",
}

SET_A_FULL = ["signature", "abs_signature", "genus_3d", "determinant", "braid_index", "volume", "crossing"]
SET_A_LOW_COLLIN = ["abs_signature", "genus_3d", "determinant", "braid_index", "volume", "crossing"]
SET_A_NO_G3 = ["abs_signature", "determinant", "braid_index", "volume", "crossing"]
SET_A_NO_VOL = ["abs_signature", "genus_3d", "determinant", "braid_index", "crossing"]
SET_B_EXTRAS = ["rasmussen_s", "tau"]


# =========================================================
# 2. DATA LOADING & AUDIT
# =========================================================
def load_and_audit(path: str) -> tuple[pd.DataFrame, dict]:
    df_raw = pd.read_csv(path, low_memory=False)
    df = pd.DataFrame()

    for internal, orig in COL_MAP.items():
        if orig in df_raw.columns:
            df[internal] = df_raw[orig]
        else:
            matches = [c for c in df_raw.columns if c.strip().lower() == orig.strip().lower()]
            if matches:
                df[internal] = df_raw[matches[0]]

    required = ["name", "target", "crossing", "signature", "genus_3d"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"Missing required columns: {missing}\n"
            f"First 30 columns in CSV: {list(df_raw.columns[:30])}"
        )

    num_cols = [c for c in df.columns if c not in ["name", "alternating"]]
    for c in num_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    if "alternating" in df.columns:
        df["is_alt"] = (
            df["alternating"].astype(str).str.strip().str.upper().isin(["Y", "YES", "TRUE", "1"])
        )

    df["abs_signature"] = df["signature"].abs()

    audit = {
        "raw_rows": int(len(df)),
        "missing_counts": {c: int(df[c].isna().sum()) for c in df.columns if c != "is_alt"},
    }
    if "volume" in df.columns:
        core = df.dropna(subset=["target", "signature", "genus_3d", "crossing"])
        audit["dropped_due_to_missing_volume_approx"] = int(core["volume"].isna().sum())

    with open(OUT_DIR / "data_audit.json", "w", encoding="utf-8") as f:
        json.dump(audit, f, indent=2)

    return df.reset_index(drop=True), audit


def prepare_subset(df: pd.DataFrame, features: list[str], extra_needed: list[str] | None = None):
    needed = list(dict.fromkeys(["target", "crossing"] + features + (extra_needed or [])))
    sub = df.dropna(subset=needed).copy()
    sub["target"] = sub["target"].astype(int)
    sub["crossing"] = sub["crossing"].astype(int)

    vc = sub["target"].value_counts()
    valid_classes = vc[vc >= N_SPLITS].index
    dropped_rare = int(len(sub) - sub["target"].isin(valid_classes).sum())
    sub = sub[sub["target"].isin(valid_classes)].copy().reset_index(drop=True)
    classes = sorted(sub["target"].unique().tolist())

    return sub, classes, dropped_rare


# =========================================================
# 3. METRICS, BASELINES & STATISTICAL TESTS
# =========================================================
def eval_metrics(y_true_raw: np.ndarray, y_pred_raw: np.ndarray, labels: list[int]) -> dict:
    return {
        "accuracy": float(accuracy_score(y_true_raw, y_pred_raw)),
        "macro_f1": float(f1_score(y_true_raw, y_pred_raw, labels=labels, average="macro", zero_division=0)),
        "mae": float(mean_absolute_error(y_true_raw, y_pred_raw)),
    }


def compute_bound_predictions(sub_df: pd.DataFrame) -> dict:
    murasugi = np.rint(sub_df["abs_signature"].values / 2.0).astype(int)
    g3 = np.rint(sub_df["genus_3d"].values).astype(int)

    bounds = [sub_df["abs_signature"].values / 2.0]
    used_4d = ["|sigma|/2"]

    if "rasmussen_s" in sub_df.columns and sub_df["rasmussen_s"].notna().all():
        bounds.append(np.abs(sub_df["rasmussen_s"].values) / 2.0)
        used_4d.append("|s|/2")
    if "tau" in sub_df.columns and sub_df["tau"].notna().all():
        bounds.append(np.abs(sub_df["tau"].values))
        used_4d.append("|tau|")

    combined = np.rint(np.maximum.reduce(bounds)).astype(int)
    return {"murasugi": murasugi, "g3": g3, "combined": combined, "used_4d": used_4d}


def compute_math_baselines(sub_df: pd.DataFrame, labels: list[int]) -> dict:
    y_true = sub_df["target"].values.astype(int)
    bp = compute_bound_predictions(sub_df)
    return {
        "murasugi_bound": eval_metrics(y_true, bp["murasugi"], labels),
        "g3_upper_bound": eval_metrics(y_true, bp["g3"], labels),
        "combined_lower_bound": {
            "bounds_used": bp["used_4d"],
            **eval_metrics(y_true, bp["combined"], labels),
        },
        "pinch_sig_half_eq_g3_fraction": float((bp["murasugi"] == bp["g3"]).mean()),
    }


def nadeau_bengio_ttest(scores_a: np.ndarray, scores_b: np.ndarray, n_splits: int) -> dict:
    diff = np.asarray(scores_a) - np.asarray(scores_b)
    k = len(diff)
    mean_d = float(np.mean(diff))
    var_d = float(np.var(diff, ddof=1))
    corr_var = (1.0 / k + 1.0 / (n_splits - 1)) * var_d

    if corr_var <= 0:
        return {"mean_diff": mean_d, "t_stat": 0.0, "p_value": 1.0}

    t_stat = float(mean_d / np.sqrt(corr_var))
    p_val = float(2.0 * (1.0 - stats.t.cdf(abs(t_stat), df=k - 1)))
    return {"mean_diff": mean_d, "t_stat": t_stat, "p_value": p_val}


# =========================================================
# 4. MODELS (TRAIN-ONLY LABEL ENCODING)
# =========================================================
def build_models(num_classes: int, seed: int = RANDOM_SEED):
    return {
        "XGBClassifier": XGBClassifier(
            n_estimators=250,
            max_depth=5,
            learning_rate=0.05,
            subsample=0.9,
            colsample_bytree=0.9,
            objective="multi:softprob" if num_classes > 2 else "binary:logistic",
            eval_metric="mlogloss" if num_classes > 2 else "logloss",
            random_state=seed,
            n_jobs=-1,
        ),
        "XGBRegressor_Rounded": XGBRegressor(
            n_estimators=250,
            max_depth=5,
            learning_rate=0.05,
            subsample=0.9,
            colsample_bytree=0.9,
            objective="reg:squarederror",
            random_state=seed,
            n_jobs=-1,
        ),
        "RandomForest": RandomForestClassifier(
            n_estimators=300,
            random_state=seed,
            n_jobs=-1,
        ),
        "MLP": make_pipeline(
            StandardScaler(),
            MLPClassifier(
                hidden_layer_sizes=(128, 64),
                max_iter=500,
                early_stopping=True,
                random_state=seed,
            ),
        ),
    }


def fit_predict_safe(m_name: str, X_tr, y_tr_raw, X_te, seed: int) -> tuple[np.ndarray, object, list[int]]:
    tr_classes = sorted(np.unique(y_tr_raw).tolist())
    l2i = {c: i for i, c in enumerate(tr_classes)}
    i2l = {i: c for i, c in enumerate(tr_classes)}
    model = build_models(len(tr_classes), seed=seed)[m_name]

    if m_name == "XGBRegressor_Rounded":
        model.fit(X_tr, y_tr_raw)
        preds_raw = np.clip(np.rint(model.predict(X_te)), 0, None).astype(int)
    else:
        y_tr_idx = np.array([l2i[c] for c in y_tr_raw], dtype=int)
        model.fit(X_tr, y_tr_idx)
        preds_idx = model.predict(X_te)
        preds_raw = np.array([i2l[int(i)] for i in preds_idx], dtype=int)

    return preds_raw, model, tr_classes


# =========================================================
# 5. REPEATED STRATIFIED CV (OOF AGGREGATION)
# =========================================================
def run_cv_experiment(sub_df: pd.DataFrame, features: list[str], classes: list[int], label: str):
    X = sub_df[features].values
    y_raw = sub_df["target"].values.astype(int)

    rskf = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=RANDOM_SEED)
    splits = list(rskf.split(X, y_raw))

    base_metrics = compute_math_baselines(sub_df, classes)
    model_names = ["XGBClassifier", "XGBRegressor_Rounded", "RandomForest", "MLP"]
    summary = {"math_baselines_same_data": base_metrics}

    xgb_fold_f1s = []
    xgb_hard_records = []
    alt_records = []

    for m_name in model_names:
        rep_accs, rep_f1s, rep_maes = [], [], []
        fold_f1s = []

        for r in range(N_REPEATS):
            oof_preds = np.full(len(sub_df), -1, dtype=int)
            for s in range(N_SPLITS):
                fold_i = r * N_SPLITS + s
                tr, te = splits[fold_i]
                preds_raw, _, _ = fit_predict_safe(m_name, X[tr], y_raw[tr], X[te], seed=RANDOM_SEED + fold_i)
                oof_preds[te] = preds_raw
                fold_f1s.append(eval_metrics(y_raw[te], preds_raw, classes)["macro_f1"])

            met_rep = eval_metrics(y_raw, oof_preds, classes)
            rep_accs.append(met_rep["accuracy"])
            rep_f1s.append(met_rep["macro_f1"])
            rep_maes.append(met_rep["mae"])

            if m_name == "XGBClassifier":
                if "is_alt" in sub_df.columns:
                    alt_mask = sub_df["is_alt"].values
                    for grp, mask in [("alternating", alt_mask), ("non_alternating", ~alt_mask)]:
                        if mask.sum() > 0:
                            gm = eval_metrics(y_raw[mask], oof_preds[mask], classes)
                            alt_records.append({"set": label, "repeat": r, "group": grp, **gm})

                if r == 0:
                    bp = compute_bound_predictions(sub_df)
                    hard_classic = (bp["murasugi"] < y_raw) & (y_raw < bp["g3"])
                    hard_combined = bp["combined"] < y_raw
                    for idx in np.where(hard_classic | hard_combined)[0]:
                        xgb_hard_records.append({
                            "set": label,
                            "name": sub_df.iloc[idx]["name"],
                            "crossing": int(sub_df.iloc[idx]["crossing"]),
                            "sigma": float(sub_df.iloc[idx]["signature"]),
                            "g3": int(sub_df.iloc[idx]["genus_3d"]),
                            "true_g4": int(y_raw[idx]),
                            "murasugi_pred": int(bp["murasugi"][idx]),
                            "combined_pred": int(bp["combined"][idx]),
                            "xgb_oof_pred": int(oof_preds[idx]),
                            "hard_classic": bool(hard_classic[idx]),
                            "hard_combined": bool(hard_combined[idx]),
                            "xgb_beats_combined": bool(
                                (oof_preds[idx] == y_raw[idx]) and (bp["combined"][idx] != y_raw[idx])
                            ),
                        })

        if m_name == "XGBClassifier":
            xgb_fold_f1s = fold_f1s

        summary[m_name] = {
            "oof_acc_mean": float(np.mean(rep_accs)),
            "oof_acc_std_repeats": float(np.std(rep_accs, ddof=1)) if N_REPEATS > 1 else 0.0,
            "oof_f1_mean": float(np.mean(rep_f1s)),
            "oof_f1_std_repeats": float(np.std(rep_f1s, ddof=1)) if N_REPEATS > 1 else 0.0,
            "oof_mae_mean": float(np.mean(rep_maes)),
            "oof_mae_std_repeats": float(np.std(rep_maes, ddof=1)) if N_REPEATS > 1 else 0.0,
        }
        print(
            f"[{label}] {m_name:20s} | "
            f"OOF Acc: {np.mean(rep_accs):.4f} ± {np.std(rep_accs, ddof=1):.4f} | "
            f"OOF F1: {np.mean(rep_f1s):.4f} ± {np.std(rep_f1s, ddof=1):.4f} | "
            f"MAE: {np.mean(rep_maes):.4f}"
        )

    return summary, alt_records, xgb_hard_records, np.array(xgb_fold_f1s)


# =========================================================
# 6. OOD SPLIT & PER-CLASS SHAP (g_4 = 1, 2, 3)
# =========================================================
def run_ood_and_explain(sub_df: pd.DataFrame, features: list[str], label: str, save_plots: bool = False):
    tr_mask = sub_df["crossing"] <= OOD_CUTOFF_CROSSINGS
    te_mask = sub_df["crossing"] > OOD_CUTOFF_CROSSINGS
    if tr_mask.sum() < 20 or te_mask.sum() < 10:
        print(f"[{label}] OOD skipped (train={tr_mask.sum()}, test={te_mask.sum()}).")
        return {}

    X_tr = sub_df.loc[tr_mask, features].values
    X_te = sub_df.loc[te_mask, features].values
    y_tr_raw = sub_df.loc[tr_mask, "target"].values.astype(int)
    y_te_raw = sub_df.loc[te_mask, "target"].values.astype(int)
    all_eval_classes = sorted(set(y_tr_raw.tolist()) | set(y_te_raw.tolist()))

    ood_baselines = compute_math_baselines(sub_df.loc[te_mask], all_eval_classes)
    print(
        f"\n--- OOD ({label}): Train <= {OOD_CUTOFF_CROSSINGS} (n={tr_mask.sum()}), "
        f"Test > {OOD_CUTOFF_CROSSINGS} (n={te_mask.sum()}) ---"
    )
    print(f"  Unseen g_4 classes in test: {sorted(set(y_te_raw) - set(y_tr_raw))}")
    for bk in ["murasugi_bound", "g3_upper_bound", "combined_lower_bound"]:
        bm = ood_baselines[bk]
        print(f"  Baseline {bk:22s} | Acc: {bm['accuracy']:.4f} | F1: {bm['macro_f1']:.4f} | MAE: {bm['mae']:.4f}")
    print(f"  Pinch |sigma|/2 == g_3 on OOD | {ood_baselines['pinch_sig_half_eq_g3_fraction']:.4f}")

    ood_res = {"math_baselines_ood": ood_baselines}
    for m_name in ["XGBClassifier", "XGBRegressor_Rounded", "RandomForest", "MLP"]:
        preds_raw, model, tr_classes = fit_predict_safe(m_name, X_tr, y_tr_raw, X_te, seed=RANDOM_SEED)
        met = eval_metrics(y_te_raw, preds_raw, all_eval_classes)
        ood_res[m_name] = met
        print(f"  [{label} OOD] {m_name:20s} | Acc: {met['accuracy']:.4f} | F1: {met['macro_f1']:.4f} | MAE: {met['mae']:.4f}")

        if save_plots and m_name == "XGBClassifier":
            cm = confusion_matrix(y_te_raw, preds_raw, labels=all_eval_classes)
            fig, ax = plt.subplots(figsize=(5.5, 4.5))
            disp = ConfusionMatrixDisplay(confusion_matrix=cm, display_labels=all_eval_classes)
            disp.plot(ax=ax, cmap="Blues", colorbar=False)
            ax.set_title(f"OOD Confusion Matrix ({label})")
            plt.tight_layout()
            plt.savefig(OUT_DIR / f"fig_cm_ood_{label}.png", dpi=200)
            plt.close()

            err_df = sub_df.loc[te_mask, ["name", "crossing", "signature", "genus_3d", "target"]].copy()
            err_df["pred_g4"] = preds_raw
            err_df[preds_raw != y_te_raw].to_csv(OUT_DIR / f"ood_errors_{label}.csv", index=False)

            save_per_class_shap(model, X_te, features, tr_classes, label)

    return ood_res


def save_per_class_shap(model, X_eval: np.ndarray, features: list[str], tr_classes: list[int], label: str):
    if not HAS_SHAP:
        imp = model.feature_importances_
        order = np.argsort(imp)
        plt.figure(figsize=(7, 4.2))
        plt.barh([features[i] for i in order], imp[order])
        plt.title(f"XGBoost Importance ({label}; install shap for per-class beeswarm)")
        plt.tight_layout()
        plt.savefig(OUT_DIR / f"fig_imp_{label}.png", dpi=200)
        plt.close()
        return

    explainer = shap.TreeExplainer(model)
    sv = explainer.shap_values(X_eval)
    X_df = pd.DataFrame(X_eval, columns=features)

    if isinstance(sv, list):
        per_class_sv = sv
    elif sv.ndim == 3:
        per_class_sv = [sv[:, :, i] for i in range(sv.shape[2])]
    else:
        per_class_sv = [sv]

    for idx, cls_sv in enumerate(per_class_sv):
        if idx >= len(tr_classes):
            break
        cls_val = tr_classes[idx]
        if cls_val not in SHAP_TARGET_CLASSES:
            continue
        plt.figure(figsize=(7.2, 4.5))
        shap.summary_plot(cls_sv, X_df, show=False)
        plt.title(f"SHAP Beeswarm — class g_4 = {cls_val} ({label})")
        plt.tight_layout()
        plt.savefig(OUT_DIR / f"fig_shap_beeswarm_{label}_g4_{cls_val}.png", dpi=180, bbox_inches="tight")
        plt.close()


# =========================================================
# 7. MAIN
# =========================================================
def main():
    df_raw, audit = load_and_audit(DATA_PATH)

    avail_a_full = [c for c in SET_A_FULL if c in df_raw.columns]
    avail_a_low_collin = [c for c in SET_A_LOW_COLLIN if c in df_raw.columns]
    avail_a_no_g3 = [c for c in SET_A_NO_G3 if c in df_raw.columns]
    avail_a_no_vol = [c for c in SET_A_NO_VOL if c in df_raw.columns]
    avail_b_extras = [c for c in SET_B_EXTRAS if c in df_raw.columns]

    configs = [
        ("SetA_no_g3", avail_a_no_g3, avail_b_extras, False),
        ("SetA_low_collinearity", avail_a_low_collin, avail_b_extras, True),
        ("SetA_3D_hyperbolic_full", avail_a_full, avail_b_extras, False),
        ("SetA_no_volume_incl_nonhyp", avail_a_no_vol, avail_b_extras, False),
    ]
    if avail_b_extras:
        configs.append(("SetB_3D_plus_4D", avail_a_low_collin + avail_b_extras, [], True))

    all_cv = {}
    all_ood = {}
    all_alt = []
    all_hard = []
    xgb_fold_f1_store = {}

    for label, feats, extra_req, do_plot in configs:
        sub, classes, dropped_rare = prepare_subset(df_raw, feats, extra_needed=extra_req)
        print(f"\n================ {label} (N={len(sub)}, dropped_rare={dropped_rare}) ================")
        cv_res, alt_rec, hard_rec, xgb_f1s = run_cv_experiment(sub, feats, classes, label)
        all_cv[label] = {"n_knots": int(len(sub)), "dropped_rare": dropped_rare, **cv_res}
        all_alt.extend(alt_rec)
        all_hard.extend(hard_rec)
        xgb_fold_f1_store[label] = xgb_f1s
        all_ood[label] = run_ood_and_explain(sub, feats, label, save_plots=do_plot)

    stat_tests = {}
    for a, b in [
        ("SetA_low_collinearity", "SetA_no_g3"),
        ("SetB_3D_plus_4D", "SetA_low_collinearity"),
    ]:
        if a in xgb_fold_f1_store and b in xgb_fold_f1_store:
            if len(xgb_fold_f1_store[a]) == len(xgb_fold_f1_store[b]):
                stat_tests[f"{a}_vs_{b}_MacroF1"] = nadeau_bengio_ttest(
                    xgb_fold_f1_store[a], xgb_fold_f1_store[b], N_SPLITS
                )

    if all_hard:
        hard_df = pd.DataFrame(all_hard)
        hard_df.to_csv(OUT_DIR / "hard_regime_all.csv", index=False)
        wins_df = hard_df[hard_df["xgb_beats_combined"]]
        wins_df.to_csv(OUT_DIR / "hard_regime_wins.csv", index=False)
        print("\n=== Hard-Regime Summary ===")
        print(f"Total hard-regime entries logged : {len(hard_df)}")
        print(f"Times XGBoost BEAT combined bound: {len(wins_df)}")

    if all_alt:
        alt_df = pd.DataFrame(all_alt)
        alt_sum = alt_df.groupby(["set", "group"])[["accuracy", "macro_f1", "mae"]].agg(["mean", "std"])
        alt_sum.to_csv(OUT_DIR / "alternating_gap_v3.csv")

    summary = {
        "random_seed": RANDOM_SEED,
        "cv_config": {"n_splits": N_SPLITS, "n_repeats": N_REPEATS},
        "ood_cutoff_crossings": OOD_CUTOFF_CROSSINGS,
        "shap_available": HAS_SHAP,
        "audit": audit,
        "nadeau_bengio_tests": stat_tests,
        "cv_results": all_cv,
        "ood_results": all_ood,
    }
    with open(OUT_DIR / "metrics_summary_v3.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== Nadeau–Bengio Corrected Resampled t-tests (XGBClassifier Macro-F1) ===")
    print(json.dumps(stat_tests, indent=2))
    print(f"\nDone! All v3 outputs saved in: {OUT_DIR.resolve()}")


if __name__ == "__main__":
    main()
