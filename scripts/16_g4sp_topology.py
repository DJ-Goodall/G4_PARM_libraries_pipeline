#!/usr/bin/env python
# ============================================================================
# 16_g4sp_topology.py   (env: g4sp)   --- Stage D ---
#
# Headless batch topology prediction with G4ShapePredictor (Liew et al. 2024).
# The upstream tool ships a GUI; this reproduces its exact inference path, read
# from "g4sp application code/G4ShapePredictor.py" (seqs_converter + predict_G4 +
# get_threshold), so the whole PQS catalogue can be scored at once.
#
#   encode: {'A':1,'T':2,'C':3,'G':4,'N':0}; symmetric-pad to 100; trim from end.
#   model.predict_proba(X) on the cloned .pkl classifier (RandomForest default).
#   Topology call, set by g4sp.precision:
#     "default"    plain argmax — every valid PQS gets a class, no abstention.
#     0.50..0.95   per-class precision-optimised thresholds from
#                  (precision)optimized_threshold.pkl. A PQS keeps its argmax only
#                  if some class probability exceeds that class's threshold;
#                  otherwise the call is -1 "mixed", i.e. judgment suspended.
#                  Higher precision => stricter => more "mixed".
#   Labels: 0 parallel, 1 antiparallel, 2 hybrid, -1 mixed, -2 invalid.
#
# "MIXED" IS A STRATUM AND STAYS ONE. It is tempting to fill those abstentions in
# from pqsfinder's loop lengths so every PQS gets a topology. Do not. In a sibling
# pipeline that back-fill silently supplied ~85% of the "hybrid" and ~70% of the
# "antiparallel" stratum, while agreeing with G4SP at Cohen's kappa = -0.0098 —
# worse than chance. config g4sp.backfill_abstentions exists only to be false, and
# rule 24 reports "mixed" as its own visible level.
#
# THE SKLEARN PIN IS LOAD-BEARING. These pickles were written by scikit-learn
# 1.0.2. Unpickling an estimator under a different version can succeed silently and
# return wrong probabilities, so the version is asserted before pickle.load rather
# than left to chance.
#
# Inputs:   results/tables/pqs_catalog.tsv.gz   (rule 13: pqs_id, motif_sequence)
# Output:   results/tables/g4sp_topology.csv
#             pqs_id, motif_sequence, g4sp_class, p_parallel, p_antiparallel,
#             p_hybrid, g4sp_confidence
#
# If the model cannot be loaded, the CSV is still written with empty calls and the
# script exits 0: rule 24 then reports that the topology layer is unavailable
# rather than the workflow dying halfway through.
# ============================================================================
import os
import sys
import gzip
import pickle
import argparse

import numpy as np
import pandas as pd

try:
    import yaml
except ImportError:
    yaml = None

CLASS_LABEL = {0: "parallel", 1: "antiparallel", 2: "hybrid",
               -1: "mixed", -2: "invalid"}
PROBA_COL = {0: "p_parallel", 1: "p_antiparallel", 2: "p_hybrid"}
PAD_LEN = 100
ENC = {"A": 1, "T": 2, "C": 3, "G": 4, "N": 0}
PINNED_SKLEARN = "1.0.2"


def load_config(path):
    if yaml is None:
        raise RuntimeError("pyyaml is not available in this env; cannot read the config")
    with open(path) as fh:
        return yaml.safe_load(fh)


def encode_sequence(seq, pad_length=PAD_LEN):
    """Replicate G4SP's seqs_converter: integer encode, symmetric pad, trim end."""
    seq = str(seq).upper()
    v = [ENC[c] for c in seq]
    while len(v) < pad_length:
        v.insert(0, 0)
        v.append(0)
    return v[:pad_length]


def valid_sequence(seq):
    return isinstance(seq, str) and len(seq) > 0 and all(c in "ATCGN" for c in seq.upper())


def resolve_precision(precision):
    """A float in [0,1], or None meaning plain-argmax 'default' mode."""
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
    """G4SP get_threshold(): per class, the precision key closest to `precision`.
    Returned aligned to predict_proba's column order (model.classes_)."""
    per_class = thr_file[model_key]
    thr_by_label = {}
    for top in range(3):
        d = per_class[top]
        key = min(d.keys(), key=lambda x: abs(x - precision))
        thr_by_label[top] = float(d[key]["threshold"])
    return np.array([thr_by_label[int(c)] for c in classes], dtype=float)


def check_sklearn(strict):
    import sklearn
    v = sklearn.__version__
    if v != PINNED_SKLEARN:
        msg = ("scikit-learn is %s but the G4ShapePredictor pickles were written by "
               "%s. Unpickling across versions can succeed and still return wrong "
               "probabilities. Recreate the env with:  conda env create -f envs/g4sp.yaml"
               % (v, PINNED_SKLEARN))
        if strict:
            raise RuntimeError(msg)
        sys.stderr.write("WARNING: %s\n" % msg)
    else:
        sys.stderr.write("G4SP: scikit-learn %s matches the pinned version.\n" % v)
    return v


def read_pqs(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return pd.read_csv(fh, sep="\t")


def write_empty(out_path, df, reason):
    sys.stderr.write(
        "WARNING: G4ShapePredictor unavailable (%s).\n"
        "         Writing empty topology calls and exiting 0. Rule 24 will report the\n"
        "         topology layer as unavailable. NOTHING back-fills these — see header.\n"
        % reason)
    out = df[["pqs_id", "motif_sequence"]].copy()
    out["g4sp_class"] = np.array([np.nan] * len(out), dtype=object)
    for col in PROBA_COL.values():
        out[col] = np.nan
    out["g4sp_confidence"] = np.nan
    out.to_csv(out_path, index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--pqs", default="results/tables/pqs_catalog.tsv.gz")
    ap.add_argument("--out", default="results/tables/g4sp_topology.csv")
    args = ap.parse_args()

    cfg = load_config(args.config)
    g4sp_cfg = cfg.get("g4sp", {})
    repo = cfg["paths"]["g4sp_repo"]
    model_dir = os.path.join(repo, "g4sp application code")
    model_name = g4sp_cfg.get("model", "RandomForest (default).pkl")
    thr_name = g4sp_cfg.get("threshold_file", "(precision)optimized_threshold.pkl")
    precision = resolve_precision(g4sp_cfg.get("precision", "default"))

    if g4sp_cfg.get("backfill_abstentions", False):
        raise RuntimeError(
            "g4sp.backfill_abstentions is true. This workflow does not implement a "
            "back-fill and will not: substituting a loop-length heuristic for G4SP's "
            "abstentions produced a topology stratum that agreed with the classifier "
            "at kappa = -0.0098 in a sibling pipeline. Set it back to false.")

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    df = read_pqs(args.pqs)
    if "motif_sequence" not in df.columns:
        raise RuntimeError("pqs catalogue has no motif_sequence column: %s" % args.pqs)
    sys.stderr.write("G4SP: %d PQS read from %s\n" % (len(df), args.pqs))

    check_sklearn(strict=bool(g4sp_cfg.get("strict_sklearn_pin", True)))

    model_path = os.path.join(model_dir, model_name)
    if not os.path.exists(model_path):
        write_empty(args.out, df, "model not found at %s" % model_path)
        return
    try:
        with open(model_path, "rb") as fh:
            model = pickle.load(fh)
    except Exception as exc:
        write_empty(args.out, df, "could not unpickle model: %s" % exc)
        return

    classes = list(getattr(model, "classes_", [0, 1, 2]))

    threshold_vec = None
    if precision is not None:
        try:
            with open(os.path.join(model_dir, thr_name), "rb") as fh:
                thr_file = pickle.load(fh)
            model_key = os.path.splitext(os.path.basename(model_name))[0]
            threshold_vec = per_class_thresholds(thr_file, model_key, precision, classes)
            sys.stderr.write("G4SP: precision=%.2f -> per-class thresholds (classes %s) = %s\n"
                             % (precision, list(map(int, classes)),
                                np.round(threshold_vec, 4).tolist()))
        except Exception as exc:
            sys.stderr.write("WARNING: could not apply precision thresholds (%s); "
                             "falling back to argmax. Every PQS will get a class and "
                             "the 'mixed' stratum will be empty — say so if you report it.\n" % exc)
    else:
        sys.stderr.write("G4SP: precision=default -> plain argmax, no 'mixed' class.\n")

    seqs = df["motif_sequence"].astype(str)
    is_valid = seqs.map(valid_sequence).values
    pred_idx = np.where(is_valid)[0]
    if len(pred_idx) < len(df):
        sys.stderr.write("G4SP: %d of %d motif sequences are not pure ATCGN and are "
                         "left uncalled.\n" % (len(df) - len(pred_idx), len(df)))

    df["g4sp_class"] = np.array([np.nan] * len(df), dtype=object)
    for col in PROBA_COL.values():
        df[col] = np.nan
    df["g4sp_confidence"] = np.nan

    if len(pred_idx):
        X = np.array([encode_sequence(seqs.iloc[i]) for i in pred_idx])
        proba = np.asarray(model.predict_proba(X))
        if threshold_vec is None:
            cls_pos = np.argmax(proba, axis=1)
            calls = np.array([int(classes[c]) for c in cls_pos])
        else:
            clears = (proba > threshold_vec).any(axis=1)
            cls_pos = np.argmax(proba, axis=1)
            calls = np.where(clears, [int(classes[c]) for c in cls_pos], -1)
        df.loc[df.index[pred_idx], "g4sp_class"] = [CLASS_LABEL.get(int(c), "mixed") for c in calls]
        for c_pos, c_lbl in enumerate(classes):
            if int(c_lbl) in PROBA_COL:
                df.loc[df.index[pred_idx], PROBA_COL[int(c_lbl)]] = proba[:, c_pos]
        df.loc[df.index[pred_idx], "g4sp_confidence"] = proba.max(axis=1)

    out = df[["pqs_id", "motif_sequence", "g4sp_class", "p_parallel",
              "p_antiparallel", "p_hybrid", "g4sp_confidence"]]
    out.to_csv(args.out, index=False)

    n_called = int(out["g4sp_class"].notna().sum())
    counts = out["g4sp_class"].value_counts(dropna=True).to_dict()
    sys.stderr.write("G4SP done. %d / %d PQS classified: %s\n"
                     % (n_called, len(out),
                        ", ".join("%s=%d" % (k, v) for k, v in sorted(counts.items()))))
    if n_called and counts.get("parallel", 0) / n_called > 0.99:
        sys.stderr.write(
            "WARNING: over 99%% of PQS are called parallel. Genuine parallel dominance "
            "is expected in promoters, but a single-class table is also what a "
            "mis-encoded input produces. Check the precision sweep in\n"
            "         results/tables/topology_precision_sweep.csv before reporting it.\n")


if __name__ == "__main__":
    main()
