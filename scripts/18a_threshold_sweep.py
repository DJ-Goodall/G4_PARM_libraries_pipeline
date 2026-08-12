#!/usr/bin/env python
# ============================================================================
# 18a_threshold_sweep.py   (env: g4sp)   --- Stage D, topology calibration ---
#
# Is the topology composition a property of the sequences or of one threshold
# setting? Sweep g4sp.precision across the configured grid and record how the
# parallel / antiparallel / hybrid / mixed fractions move.
#
# Works entirely from the per-class probabilities already in g4sp_topology.csv —
# no model reload — by reproducing G4SP's get_threshold + thresholded-argmax rule.
# That means the sweep is guaranteed to be consistent with rule 16's own call at
# the configured precision, which is the point: it is a sensitivity analysis of
# THIS pipeline's output, not a re-run of the tool.
#
# Read it as: a composition that barely moves across the grid is a property of the
# motifs; one that swings is a property of the threshold, and any topology claim
# has to be stated with the precision it was made at.
#
# Inputs:   results/tables/g4sp_topology.csv   (rule 16)
#           config: g4sp.model, g4sp.threshold_file; calibration.precision_grid
# Output:   results/tables/topology_precision_sweep.csv
#             precision, n, n_*, frac_* for parallel/antiparallel/hybrid/mixed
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

PROBA_COLS = ["p_parallel", "p_antiparallel", "p_hybrid"]   # classes 0, 1, 2


def load_config(path):
    with open(path) as fh:
        return yaml.safe_load(fh)


def per_class_thresholds(thr_file, model_key, precision):
    per_class = thr_file[model_key]
    out = []
    for top in range(3):
        d = per_class[top]
        key = min(d.keys(), key=lambda x: abs(x - precision))
        out.append(float(d[key]["threshold"]))
    return np.array(out, dtype=float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--g4sp", default="results/tables/g4sp_topology.csv")
    ap.add_argument("--out", default="results/tables/topology_precision_sweep.csv")
    args = ap.parse_args()

    cfg = load_config(args.config)
    g4sp_cfg = cfg.get("g4sp", {})
    model_dir = os.path.join(cfg["paths"]["g4sp_repo"], "g4sp application code")
    model_key = os.path.splitext(os.path.basename(
        g4sp_cfg.get("model", "RandomForest (default).pkl")))[0]
    thr_name = g4sp_cfg.get("threshold_file", "(precision)optimized_threshold.pkl")
    grid = cfg.get("calibration", {}).get("precision_grid",
                                          [0.50, 0.60, 0.70, 0.80, 0.90, 0.95])
    grid = ["default"] + list(grid)

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    df = pd.read_csv(args.g4sp)
    missing = [c for c in PROBA_COLS if c not in df.columns]
    if missing or df.empty:
        sys.stderr.write("WARNING: %s has no usable probabilities (%s); writing an "
                         "empty sweep.\n" % (args.g4sp, missing or "empty table"))
        pd.DataFrame(columns=["precision", "n"]).to_csv(args.out, index=False)
        return

    P = df[PROBA_COLS].to_numpy(dtype=float)
    P = P[~np.isnan(P).any(axis=1)]
    n = len(P)
    if n == 0:
        sys.stderr.write("WARNING: no PQS carries probabilities; writing an empty sweep.\n")
        pd.DataFrame(columns=["precision", "n"]).to_csv(args.out, index=False)
        return

    thr_file = None
    try:
        with open(os.path.join(model_dir, thr_name), "rb") as fh:
            thr_file = pickle.load(fh)
    except Exception as exc:
        sys.stderr.write("WARNING: threshold file unloadable (%s); only the 'default' "
                         "argmax row will be produced and the sweep cannot answer the "
                         "sensitivity question.\n" % exc)

    argmax = np.argmax(P, axis=1)
    rows = []
    for prec in grid:
        is_default = isinstance(prec, str) and prec.strip().lower() in ("default", "none", "")
        if is_default:
            calls = argmax.copy()
            prec_label = "default"
        else:
            if thr_file is None:
                continue
            thresholds = per_class_thresholds(thr_file, model_key, float(prec))
            clears = (P > thresholds).any(axis=1)
            calls = np.where(clears, argmax, -1)
            prec_label = "%.2f" % float(prec)
        row = {"precision": prec_label, "n": n}
        for name, code in (("parallel", 0), ("antiparallel", 1),
                           ("hybrid", 2), ("mixed", -1)):
            c = int(np.sum(calls == code))
            row["n_" + name] = c
            row["frac_" + name] = c / n
        rows.append(row)

    out = pd.DataFrame(rows)
    out.to_csv(args.out, index=False)

    if len(out) > 1:
        span = out["frac_parallel"].max() - out["frac_parallel"].min()
        sys.stderr.write("Sweep: %d precisions over %d PQS. The parallel fraction moves "
                         "by %.3f across the grid.\n" % (len(out), n, span))
        if span > 0.25:
            sys.stderr.write(
                "WARNING: the parallel fraction moves by more than 0.25 across the "
                "precision grid, so the topology composition is largely a threshold\n"
                "         choice. Report it with the precision named, and prefer the "
                "sweep table to any single row.\n")
    else:
        sys.stderr.write("Sweep: %d row over %d PQS.\n" % (len(out), n))


if __name__ == "__main__":
    main()
