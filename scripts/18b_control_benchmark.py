#!/usr/bin/env python
# ============================================================================
# 18b_control_benchmark.py   (env: g4sp)   --- Stage D, topology calibration ---
#
# Does G4ShapePredictor get the canonical answers right? Score a curated set of
# literature G4s whose topology is known from structural work
# (data/known_g4_controls.tsv) through the SAME inference path as rule 16.
#
# This is the positive control for the whole topology layer. c-MYC Pu27 and the
# c-KIT promoter G4s are parallel; the thrombin-binding aptamer is antiparallel;
# human telomeric repeats in K+ are hybrid. A classifier that misses those is not
# one whose genome-wide composition is worth interpreting, however confident its
# probabilities look.
#
# Two tables, because they answer two questions:
#   g4sp_control_benchmark.csv        per control, at the CONFIGURED precision
#   control_benchmark_by_precision.csv  accuracy across the whole precision grid,
#                                       so the gate is not evaluated at one point
#
# Inputs:   calibration.controls_tsv; g4sp.model / threshold_file / precision
# Outputs:  results/tables/g4sp_control_benchmark.csv
#           results/tables/control_benchmark_by_precision.csv
# ============================================================================
import os
import sys
import pickle
import argparse

import numpy as np
import pandas as pd

try:
    import yaml
except ImportError:
    yaml = None

PAD_LEN = 100
ENC = {"A": 1, "T": 2, "C": 3, "G": 4, "N": 0}
CLASS_LABEL = {0: "parallel", 1: "antiparallel", 2: "hybrid", -1: "mixed", -2: "invalid"}
PROBA_COL = {0: "p_parallel", 1: "p_antiparallel", 2: "p_hybrid"}
PINNED_SKLEARN = "1.0.2"


def load_config(path):
    with open(path) as fh:
        return yaml.safe_load(fh)


def encode_sequence(seq, pad_length=PAD_LEN):
    seq = str(seq).upper()
    v = [ENC[c] for c in seq]
    while len(v) < pad_length:
        v.insert(0, 0)
        v.append(0)
    return v[:pad_length]


def valid_sequence(seq):
    return isinstance(seq, str) and len(seq) > 0 and all(c in "ATCGN" for c in seq.upper())


def resolve_precision(precision):
    if isinstance(precision, bool):
        return None
    if isinstance(precision, (int, float)):
        return float(precision)
    if isinstance(precision, str) and precision.strip().lower() not in ("", "default", "none"):
        try:
            return float(precision)
        except ValueError:
            return None
    return None


def per_class_thresholds(thr_file, model_key, precision, classes):
    per_class = thr_file[model_key]
    thr_by_label = {}
    for top in range(3):
        d = per_class[top]
        key = min(d.keys(), key=lambda x: abs(x - precision))
        thr_by_label[top] = float(d[key]["threshold"])
    return np.array([thr_by_label[int(c)] for c in classes], dtype=float)


def classify(proba, thresholds, classes):
    if thresholds is None or np.any(proba > thresholds):
        return int(classes[int(np.argmax(proba))])
    return -1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--out", default="results/tables/g4sp_control_benchmark.csv")
    ap.add_argument("--out-sweep", default="results/tables/control_benchmark_by_precision.csv")
    args = ap.parse_args()

    cfg = load_config(args.config)
    g4sp_cfg = cfg.get("g4sp", {})
    calib = cfg.get("calibration", {})
    model_dir = os.path.join(cfg["paths"]["g4sp_repo"], "g4sp application code")
    model_name = g4sp_cfg.get("model", "RandomForest (default).pkl")
    thr_name = g4sp_cfg.get("threshold_file", "(precision)optimized_threshold.pkl")
    precision = resolve_precision(g4sp_cfg.get("precision", "default"))
    controls_tsv = calib.get("controls_tsv", "data/known_g4_controls.tsv")
    min_correct = int(calib.get("min_controls_correct", 8))

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    ctrls = pd.read_csv(controls_tsv, sep="\t")
    sys.stderr.write("Benchmark: %d literature controls from %s\n" % (len(ctrls), controls_tsv))

    import sklearn
    if sklearn.__version__ != PINNED_SKLEARN:
        sys.stderr.write("WARNING: scikit-learn %s != pinned %s; probabilities may be "
                         "wrong.\n" % (sklearn.__version__, PINNED_SKLEARN))

    try:
        with open(os.path.join(model_dir, model_name), "rb") as fh:
            model = pickle.load(fh)
    except Exception as exc:
        sys.stderr.write("ERROR: could not load the G4SP model (%s). Writing empty "
                         "benchmark tables; the topology layer has NO positive control "
                         "and rule 24's output must not be interpreted.\n" % exc)
        ctrls.assign(predicted_topology=np.nan, correct=False).to_csv(args.out, index=False)
        pd.DataFrame(columns=["precision", "n", "n_correct", "accuracy"]).to_csv(
            args.out_sweep, index=False)
        return

    classes = list(getattr(model, "classes_", [0, 1, 2]))

    thr_file = None
    try:
        with open(os.path.join(model_dir, thr_name), "rb") as fh:
            thr_file = pickle.load(fh)
    except Exception as exc:
        sys.stderr.write("WARNING: threshold file unloadable (%s); argmax only.\n" % exc)

    model_key = os.path.splitext(os.path.basename(model_name))[0]
    valid = ctrls["sequence"].map(valid_sequence).values
    X = np.array([encode_sequence(s) for s in ctrls["sequence"][valid]])
    proba = np.asarray(model.predict_proba(X)) if len(X) else np.empty((0, len(classes)))

    # --- the configured precision, per control ---------------------------
    thr_vec = None
    if precision is not None and thr_file is not None:
        thr_vec = per_class_thresholds(thr_file, model_key, precision, classes)

    recs = []
    k = 0
    for i, r in ctrls.iterrows():
        rec = {"name": r["name"], "reported_topology": r["topology"],
               "note": r.get("note", "")}
        if not valid[i]:
            rec.update({"predicted_topology": "invalid", "p_parallel": np.nan,
                        "p_antiparallel": np.nan, "p_hybrid": np.nan,
                        "confidence": np.nan, "correct": False})
        else:
            row = proba[k]; k += 1
            pred = CLASS_LABEL.get(classify(row, thr_vec, classes), "mixed")
            for c_pos, c_lbl in enumerate(classes):
                if int(c_lbl) in PROBA_COL:
                    rec[PROBA_COL[int(c_lbl)]] = float(row[c_pos])
            rec.update({"predicted_topology": pred, "confidence": float(np.max(row)),
                        "correct": bool(pred == str(r["topology"]))})
        recs.append(rec)

    out = pd.DataFrame(recs)[["name", "reported_topology", "predicted_topology",
                              "p_parallel", "p_antiparallel", "p_hybrid",
                              "confidence", "correct", "note"]]
    out.to_csv(args.out, index=False)
    n_correct = int(out["correct"].sum())
    sys.stderr.write("Benchmark at precision=%s: %d / %d correct.\n"
                     % (precision if precision is not None else "default", n_correct, len(out)))
    for _, r in out.iterrows():
        sys.stderr.write("  %-14s reported %-13s predicted %-13s %s\n"
                         % (r["name"], r["reported_topology"], r["predicted_topology"],
                            "OK" if r["correct"] else "MISS"))

    # --- the whole grid --------------------------------------------------
    grid = ["default"] + list(calib.get("precision_grid", [0.50, 0.70, 0.80, 0.90]))
    rows = []
    for prec in grid:
        is_default = isinstance(prec, str)
        tv = None
        if not is_default:
            if thr_file is None:
                continue
            tv = per_class_thresholds(thr_file, model_key, float(prec), classes)
        preds, n_mixed = [], 0
        kk = 0
        for i in range(len(ctrls)):
            if not valid[i]:
                preds.append(False); continue
            c = classify(proba[kk], tv, classes); kk += 1
            lbl = CLASS_LABEL.get(c, "mixed")
            n_mixed += int(lbl == "mixed")
            preds.append(lbl == str(ctrls["topology"].iloc[i]))
        rows.append({"precision": "default" if is_default else "%.2f" % float(prec),
                     "n": len(ctrls), "n_correct": int(np.sum(preds)),
                     "accuracy": float(np.mean(preds)), "n_mixed": n_mixed})
    pd.DataFrame(rows).to_csv(args.out_sweep, index=False)

    if n_correct < min_correct:
        sys.stderr.write(
            "\nWARNING: G4ShapePredictor reproduced only %d of %d literature controls, "
            "below the %d required by calibration.min_controls_correct.\n"
            "         The topology layer is not calibrated on canonical references, so "
            "the genome-wide composition in rule 24 should be reported as exploratory\n"
            "         and any topology-specific activity claim withheld. Check\n"
            "         results/tables/control_benchmark_by_precision.csv — if accuracy is "
            "higher elsewhere on the grid, g4sp.precision is the wrong setting, not the\n"
            "         classifier.\n" % (n_correct, len(out), min_correct))


if __name__ == "__main__":
    main()
