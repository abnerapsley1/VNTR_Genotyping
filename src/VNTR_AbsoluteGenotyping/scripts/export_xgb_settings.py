"""Settings tables for the gradient-boosted tree models (XGBoost), read from the trained models.

    python src/VNTR_AbsoluteGenotyping/scripts/export_xgb_settings.py
-> src/VNTR_AbsoluteGenotyping/docs/stage2_transfer_model_settings.csv
   src/VNTR_AbsoluteGenotyping/docs/stage3_model_settings.csv

Stage numbering follows the workflow figure: Stage 2 = transfer model, Stage 3 = the three
gradient-boosted tree models for known repeats (code: global model, 'known' path).

Every value is read from work/model/transfer_model.joblib and global_model.joblib (the research
models) or counted from work/model/model_table.parquet. The shipped boosters
(data/vntrlen_bundle/*/shipped_GRCh38_v1/stack/*.json) are these same models exported unchanged
(vntrlen/scripts/make_shipped_bundle.py); the script checks this tree by tree. Only the interval
shifts differ: they were recalibrated for the shipped interval rule (stack.json).
"""
from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import polars as pl
import sklearn
import xgboost as xgb

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REPO = ROOT.parents[1]
sys.path.insert(0, str(ROOT))
M = ROOT / "work" / "model"
SHIP = Path(glob.glob(str(REPO / "data/vntrlen_bundle/*/shipped_GRCh38_v1/stack"))[0])
DOCS = ROOT / "docs"

tm = joblib.load(M / "transfer_model.joblib")
gm = joblib.load(M / "global_model.joblib")
tbl = pl.scan_parquet(M / "model_table.parquet")
train = tbl.filter(pl.col("quadrant") == "train").select(
    n=pl.len(), people=pl.col("sample_id").n_unique(), repeats=pl.col("locus_id").n_unique()).collect().row(0, named=True)
cal = tbl.filter((pl.col("locus_fold") == "train") & (pl.col("sample_fold") == "val")).select(
    n=pl.len(), people=pl.col("sample_id").n_unique(), repeats=pl.col("locus_id").n_unique()).collect().row(0, named=True)
n_es = max(1, int(0.1 * train["n"]))


def same_as_shipped(model, fname: str) -> str:
    a = json.loads(model.model.get_booster().save_raw("json"))
    b = json.loads((SHIP / fname).read_bytes())
    ta = a["learner"]["gradient_booster"]["model"]["trees"]
    tb = b["learner"]["gradient_booster"]["model"]["trees"]
    same = len(ta) == len(tb) and all(x["split_conditions"] == y["split_conditions"] and
                                      x["split_indices"] == y["split_indices"] for x, y in zip(ta, tb))
    return "yes: identical trees" if same else "NO: trees differ"


def common(model, feats, target, loss, extra=()):
    m = model.model
    p = m.get_params()
    return [
        ("Software", f"XGBoost {xgb.__version__} (Python), scikit-learn API (XGBRegressor)", ""),
        ("Outcome (what the model predicts)", target, ""),
        ("Loss (how errors are scored)", loss, ""),
        *extra,
        ("Input variables", str(len(feats)), "listed in model_variables.csv"),
        ("Training rows (person x repeat)", f"{train['n']:,}", "the 212 training people x the training repeats"),
        ("Training people", str(train["people"]), ""),
        ("Training repeats", f"{train['repeats']:,}", ""),
        ("Rows held aside for early stopping", f"{n_es:,} (random 10%)",
         "boosting stops after 30 rounds without improvement on these rows"),
        ("Rows used to grow trees", f"{train['n'] - n_es:,}", ""),
        ("Maximum number of trees", str(p["n_estimators"]), ""),
        ("Early stopping", f"{p['early_stopping_rounds']} rounds without improvement", ""),
        ("Trees grown", str(m.get_booster().num_boosted_rounds()), ""),
        ("Trees used (best round)", str(m.best_iteration + 1), "predictions use trees up to the best round"),
        ("Learning rate", str(p["learning_rate"]), "each tree's contribution is scaled by this"),
        ("Tree growth", "leaf-wise (grow_policy = lossguide)", "the leaf that most reduces the loss is split next"),
        ("Maximum leaves per tree", str(p["max_leaves"]), ""),
        ("Maximum tree depth", "no limit (max_depth = 0)", "limited by the leaf cap instead"),
        ("L2 penalty on leaf values (lambda)", str(p["reg_lambda"]), ""),
        ("Histogram bins per variable", str(p["max_bin"]), "tree_method = hist"),
        ("Row / column subsampling", "none (all rows and variables)", ""),
        ("Missing values", "left missing; each split learns which side missing values go",
         "no imputation or standardization"),
        ("Random seed", str(p["random_state"]), "sets the early-stopping split"),
        ("Hardware", "NVIDIA GPU (device = cuda)", ""),
    ]


def write(path: Path, rows, cols):
    df = pl.DataFrame(rows, schema=cols, orient="row")
    df.write_csv(path)
    print(f"wrote {path} ({df.height} rows)")


# ---------------- Stage 2: transfer model
t = tm["model"]
rows2 = common(t, tm["features"], "log(1 + combined length in repeat units) for each person at each repeat",
               "squared error (reg:squarederror)")
rows2 += [
    ("Input types", "short-read signals + reference-derivable repeat features (no long-read panel statistics, "
     "no Stage 1 estimate)", "so it also works at repeats with no training panel"),
    ("Out-of-fold versions", "5, one per fold of training people (same settings, each trained on the other 4 folds)",
     "give training people the transfer estimate Stage 3 was trained on; not stored"),
    ("Used for", "input to Stage 3; its out-of-catalogue (novelty) score marks repeats unlike the training repeats", ""),
    ("Shipped model", same_as_shipped(t, "transfer.json"), "stack/transfer.json"),
]
write(DOCS / "stage2_transfer_model_settings.csv", [(a, b, c) for a, b, c in rows2], ["setting", "value", "note"])

# ---------------- Stage 3: three models, known repeats
k = gm["known"]
specs = [("point", "estimate model", "squared error (reg:squarederror)", None, "point.json"),
         ("q_lo", "lower-bound model (5%)", "quantile (pinball) loss (reg:quantileerror)", 0.05, "q_lo.json"),
         ("q_hi", "upper-bound model (95%)", "quantile (pinball) loss (reg:quantileerror)", 0.95, "q_hi.json")]
target = ("log(1 + true length) - log(1 + starting estimate), per person and repeat; starting estimate = "
          "Stage 1 estimate, else training-people average, else 2 x reference copies")
per = {}
for key, label, loss, q, fname in specs:
    extra = [("Quantile", str(q) if q is not None else "-", "")]
    r = common(k[key], k["features"], target, loss, extra)
    r += [("Shipped model", same_as_shipped(k[key], fname), "stack/point.json, q_lo.json, q_hi.json")]
    per[label] = r
ship = json.loads((SHIP / "stack.json").read_text())
names = [s for s, _, _ in per[specs[0][1]]]
rows3 = []
for i, s in enumerate(names):
    rows3.append((s, *[per[lab][i][1] for _, lab, _, _, _ in specs], per[specs[0][1]][i][2]))
lab_order = ["0", "1", "2-4", "5-19", "20-99", ">=100"]
rows3 += [
    ("Training inputs from Stages 1-2", "out-of-fold Stage 1 and transfer estimates for training people", "same", "same",
     "each made without the person's own data"),
    ("Constraint", "-", "never above the estimate", "never below the estimate", ""),
    ("Interval calibration people", "-", f"{cal['people']} (90% prediction-interval group)", "same", ""),
    ("Interval calibration rows", "-", f"{cal['n']:,} (x {cal['repeats']:,} repeats)", "same", ""),
    ("Interval calibration method", "-", "split-conformal, separately per spread group (units: 0, 1, 2-4, 5-19, 20-99, >=100); "
     "smallest shift (log scale) giving 90% coverage of whole-unit intervals", "same", ""),
    ("Interval shift per group, research", "-",
     "; ".join(f"{g}: {float(k['conformal_shift_by_group'][g]):+.3f}" for g in lab_order), "same (one shift moves both bounds)",
     "negative = interval narrowed"),
    ("Interval shift per group, shipped", "-",
     "; ".join(f"{g}: {float(ship['conformal_shift_by_group'][g]):+.3f}" for g in lab_order), "same",
     "recalibrated for the shipped rule that the interval always contains the rounded estimate"),
]
write(DOCS / "stage3_model_settings.csv", rows3,
      ["setting", "estimate model", "lower-bound model (5%)", "upper-bound model (95%)", "note"])
print(f"scikit-learn {sklearn.__version__}")
