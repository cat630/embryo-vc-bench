#!/usr/bin/env python3
"""Versioned v0.2.0 correction for constant training-mean DES/PDS nulls.

The frozen W5 files are read-only inputs and are never overwritten. For an
exactly constant-row prediction, true-row permutation cannot change DES or PDS;
the theoretical permutation p-value is therefore 1. This script sets the 20
training-mean raw p-value pairs to 1 and recomputes the existing four-method BH
family within each of the 20 evaluation blocks. All other raw permutation
p-values and every MAE/MAE_z/DES/PDS value remain unchanged.

Outputs
-------
results/w5_scores_permutation_corrected_v0_2_0.csv
    Complete corrected 80-row copy; the original w5_scores.csv remains intact.
results/w5_permutation_correction_v0_2_0.json
    Input/output hashes, changed-cell counts and row-level correction audit.

Run ``python w5_permutation_correction.py`` to write the two outputs, or add
``--check`` to verify existing outputs without modifying them.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from embryo_vc_bench import bh_adjust

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
SOURCE = RESULTS / "w5_scores.csv"
SOURCE_SUMMARY = RESULTS / "w5_score_summary.json"
CORRECTED = RESULTS / "w5_scores_permutation_corrected_v0_2_0.csv"
AUDIT = RESULTS / "w5_permutation_correction_v0_2_0.json"

FROZEN_SHA256 = {
    "results/w5_scores.csv": "397ce31864631c1868a1dfb2ed7421578fb1bd6558c47b81e1b3bd8dbfbf2ed9",
    "results/w5_score_summary.json": "253104d49fc0d58d1fec2298e81b397c38946b850efecf5e26b64896e921a913",
}
BLOCK_KEYS = ["task", "seed", "test_atlas"]
METHODS = {"no_change", "train_mean", "scGPT", "Geneformer"}
METRICS = ["MAE", "MAE_z", "DES", "PDS"]
P_PAIRS = [("p_perm_DES", "p_adj_DES"), ("p_perm_PDS", "p_adj_PDS")]
P_COLUMNS = [c for pair in P_PAIRS for c in pair]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def corrected_frame(source: pd.DataFrame) -> pd.DataFrame:
    if len(source) != 80:
        raise ValueError(f"Expected 80 frozen W5 rows, found {len(source)}")
    if source.duplicated(BLOCK_KEYS + ["method"]).any():
        raise ValueError("Duplicate block/method key in frozen W5 input")
    blocks = list(source.groupby(BLOCK_KEYS, sort=False, dropna=False))
    if len(blocks) != 20:
        raise ValueError(f"Expected 20 evaluation blocks, found {len(blocks)}")
    for key, group in blocks:
        if set(group["method"]) != METHODS or len(group) != 4:
            raise ValueError(f"Block {key} does not contain exactly the four W5 methods")

    out = source.copy(deep=True)
    train = out["method"].eq("train_mean")
    if int(train.sum()) != 20:
        raise ValueError("Expected exactly 20 training-mean rows")
    out.loc[train, ["p_perm_DES", "p_perm_PDS"]] = 1.0

    # BH families remain the original four methods within each evaluation block.
    # Adjusted values for other methods are recomputed because BH uses the whole
    # family; their raw p-values are not changed.
    for _, group in out.groupby(BLOCK_KEYS, sort=False, dropna=False):
        idx = group.index
        for raw, adjusted in P_PAIRS:
            out.loc[idx, adjusted] = bh_adjust(out.loc[idx, raw].to_numpy(dtype=float))
    return out


def changed_counts(before: pd.DataFrame, after: pd.DataFrame) -> dict[str, int]:
    return {
        col: int((before[col].to_numpy(dtype=float)
                  != after[col].to_numpy(dtype=float)).sum())
        for col in P_COLUMNS
    }


def run(write: bool) -> dict:
    for rel, expected in FROZEN_SHA256.items():
        actual = sha256(ROOT / rel)
        if actual != expected:
            raise RuntimeError(f"Frozen input hash mismatch for {rel}: {actual}")

    source = pd.read_csv(SOURCE)
    corrected = corrected_frame(source)
    for col in BLOCK_KEYS + ["train_atlases", "n_train", "n_test", "method"] + METRICS:
        if not source[col].equals(corrected[col]):
            raise RuntimeError(f"Correction unexpectedly changed protected column {col}")
    non_train = source["method"].ne("train_mean")
    for raw, _ in P_PAIRS:
        if not source.loc[non_train, raw].equals(corrected.loc[non_train, raw]):
            raise RuntimeError(f"Correction unexpectedly changed non-training-mean {raw}")

    train = source["method"].eq("train_mean")
    if not (corrected.loc[train, ["p_perm_DES", "p_perm_PDS"]].to_numpy() == 1.0).all():
        raise RuntimeError("Not every corrected training-mean raw p-value equals 1")
    if not np.isfinite(corrected[P_COLUMNS].to_numpy(dtype=float)).all():
        raise RuntimeError("Non-finite corrected p-value")
    if not ((corrected[P_COLUMNS] >= 0) & (corrected[P_COLUMNS] <= 1)).all().all():
        raise RuntimeError("Corrected p-value outside [0, 1]")

    changes = changed_counts(source, corrected)
    rows = []
    for idx in source.index[train]:
        rows.append({
            **{key: (int(source.at[idx, key]) if key == "seed" else source.at[idx, key])
               for key in BLOCK_KEYS},
            **{f"original_{col}": float(source.at[idx, col]) for col in P_COLUMNS},
            **{f"corrected_{col}": float(corrected.at[idx, col]) for col in P_COLUMNS},
        })

    result = {
        "status": "VERSIONED NUMERICAL CORRECTION; FROZEN W5 INPUTS UNCHANGED",
        "correction_version": "0.2.0",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "reason": (
            "Constant-row training-mean predictions are invariant under true-row "
            "permutation for the implemented DES and PDS. Their theoretical raw "
            "permutation p-value is 1; legacy non-unit values arose from "
            "floating-point summation order and are not evidence."
        ),
        "method": (
            "Set all 20 training-mean p_perm_DES/p_perm_PDS values to 1; recompute "
            "BH separately within each original four-method block. Do not recompute "
            "or overwrite any model score, metric value, other raw p-value or H2 decision."
        ),
        "frozen_inputs": {
            rel: {"sha256": expected, "verified": True}
            for rel, expected in FROZEN_SHA256.items()
        },
        "corrected_output": "results/w5_scores_permutation_corrected_v0_2_0.csv",
        "n_rows": int(len(corrected)),
        "n_blocks": 20,
        "n_train_mean_rows": 20,
        "changed_value_counts": changes,
        "protected_metric_columns_unchanged": True,
        "other_methods_raw_permutation_pvalues_unchanged": True,
        "H2_adjudication_changed": False,
        "W8_W9_post_hoc_results_changed": False,
        "train_mean_corrections": rows,
    }

    if write:
        corrected.to_csv(CORRECTED, index=False, lineterminator="\n")
        result["corrected_output_sha256"] = sha256(CORRECTED)
        AUDIT.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n",
                         encoding="utf-8")
    else:
        if not CORRECTED.exists() or not AUDIT.exists():
            raise FileNotFoundError("Corrected CSV or audit JSON is missing")
        saved = pd.read_csv(CORRECTED)
        pd.testing.assert_frame_equal(saved, corrected, check_exact=True)
        audit = json.loads(AUDIT.read_text(encoding="utf-8"))
        if audit.get("corrected_output_sha256") != sha256(CORRECTED):
            raise RuntimeError("Corrected CSV hash does not match its audit JSON")
        if audit.get("changed_value_counts") != changes:
            raise RuntimeError("Changed-cell counts do not match the audit JSON")
        result = audit
        result["verification"] = "PASS: existing corrected outputs reproduced exactly"
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="verify existing corrected outputs without writing files")
    args = parser.parse_args()
    result = run(write=not args.check)
    compact = {k: v for k, v in result.items() if k != "train_mean_corrections"}
    print(json.dumps(compact, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
