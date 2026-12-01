#!/usr/bin/env python3
"""Post hoc, descriptive construct-validity diagnostics for the frozen W5 scores.

Modes
-----
``self-test``
    Synthetic arrays only; no real data, checkpoint, model, or W5 output is read.
``score``
    Rebuilds the exact W5 T3 five-seed and T2 atlas/seed-fold prediction loop,
    verifies every original MAE/MAE_z/DES/PDS against ``w5_scores.csv`` before
    accepting a block, and then computes exploratory diagnostics. No p-values,
    BH adjustment, bootstrap, hypothesis decision, or H2 reinterpretation.

The T2 ``train_mean`` row is already the direct coexpression-derived baseline:
its training stack consists of surrogate absolute-correlation effect rows. No
duplicate coexpression method is introduced.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from embryo_vc_bench import (
    DeltaSet,
    _row_cosine,
    _topk_genes,
    des_score,
    leave_one_atlas_out,
    mae,
    pds_score,
)
from w5_gene_space import RESULTS
from w5_score import (
    CONTROL_PER_SEED,
    CONTROL_POOL,
    MIN_FOLDS,
    SEEDS,
    SHARED_FEATURES,
    TOPK,
    TRAIN_DE,
    VAL_DE,
    _lognorm,
    align_de_to_axis,
    baseline_predictions,
    compute_shared_features,
    surrogate_effects_rows,
    zscore_rows,
)

ROOT = Path(__file__).resolve().parent
W5_SCORES = RESULTS / "w5_scores.csv"
W5_SUMMARY = RESULTS / "w5_score_summary.json"
BLOCK_CSV = RESULTS / "w9_construct_validity_blocks.csv"
SUMMARY_JSON = RESULTS / "w9_construct_validity_summary.json"
REPORT_MD = RESULTS / "w9_construct_validity_report.md"
SELFTEST_JSON = RESULTS / "w9_construct_validity_self_test.json"

ORIGINAL_METHODS = ("no_change", "train_mean", "scGPT", "Geneformer")
MODEL_METHODS = ("scGPT", "Geneformer")
ALL_METHODS = (*ORIGINAL_METHODS, "target_self_only")
REPLICATION_TOLERANCE = 1e-9
STATUS = (
    "POST HOC EXPLORATORY CONSTRUCT-VALIDITY DIAGNOSTICS - DESCRIPTIVE ONLY; "
    "NO P-VALUES, NO BH, NO BOOTSTRAP, NO H2 OR PREREGISTERED RESULT CHANGE"
)

SUMMARY_METRICS = (
    "MAE", "MAE_z", "DES", "PDS",
    "DES_no_zero_fill", "DES_tie_aware", "DES_target_excluded",
    "PDS_target_excluded", "PDS_target_excluded_n_valid",
    "cosine_diagonal_mean", "cosine_off_diagonal_mean",
    "cosine_diagonal_minus_off_diagonal",
    "des_target_hit_n", "des_target_hit_fraction",
    "des_zero_padding_overlap_n", "des_other_nonzero_overlap_n",
    "des_total_overlap_n", "DES_target_component",
    "DES_zero_padding_component", "DES_other_nonzero_component",
    "forced_inclusion_frequency",
)
PAIRED_METRICS = (
    "MAE", "MAE_z", "DES", "PDS",
    "DES_no_zero_fill", "DES_tie_aware", "DES_target_excluded",
    "PDS_target_excluded", "cosine_diagonal_mean",
    "cosine_off_diagonal_mean", "cosine_diagonal_minus_off_diagonal",
)


def _utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _rel(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def _json_safe(value):
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.ndarray):
        return _json_safe(value.tolist())
    return value


def _write_json(path: Path, payload: dict) -> None:
    path.write_text(
        json.dumps(_json_safe(payload), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8",
    )


def _stats(values) -> dict:
    x = np.asarray(values, dtype=np.float64)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return {"n_valid": 0, "mean": None, "sample_sd": None,
                "min": None, "max": None}
    return {
        "n_valid": int(x.size),
        "mean": float(np.mean(x)),
        "sample_sd": float(np.std(x, ddof=1)) if x.size > 1 else None,
        "min": float(np.min(x)),
        "max": float(np.max(x)),
    }


def original_metrics(pred: np.ndarray, true: np.ndarray,
                     topk: int = TOPK) -> dict[str, float]:
    """The four W5 metrics, with no permutation/BH/bootstrap computation."""
    return {
        "MAE": mae(pred, true),
        "MAE_z": mae(zscore_rows(pred), zscore_rows(true)),
        "DES": des_score(pred, true, topk=topk),
        "PDS": pds_score(pred, true),
    }


def make_target_self_only(true: np.ndarray, target_indices) -> np.ndarray:
    """A -1 coordinate at each query's own target and zero everywhere else."""
    out = np.zeros_like(np.asarray(true, dtype=np.float64))
    targets = np.asarray(target_indices, dtype=int)
    if targets.shape != (true.shape[0],):
        raise ValueError("one target coordinate is required per query")
    if np.any(targets < 0) or np.any(targets >= true.shape[1]):
        raise IndexError("target coordinate outside the scoring feature axis")
    out[np.arange(true.shape[0]), targets] = -1.0
    return out


def _tie_membership(row: np.ndarray, k: int) -> np.ndarray:
    """Expected top-k membership under uniform random within-value tie breaks."""
    values = np.abs(np.asarray(row, dtype=np.float64))
    n = values.size
    k = min(int(k), n)
    prob = np.zeros(n, dtype=np.float64)
    if k <= 0:
        return prob
    cutoff = np.sort(values)[n - k]
    greater = values > cutoff
    tied = values == cutoff
    n_greater = int(np.count_nonzero(greater))
    n_tied = int(np.count_nonzero(tied))
    prob[greater] = 1.0
    prob[tied] = (k - n_greater) / n_tied
    return prob


def no_zero_fill_des_rows(pred: np.ndarray, true: np.ndarray,
                          topk: int = TOPK) -> np.ndarray:
    """DES with prediction candidates restricted to nonzero coordinates.

    The truth remains the original deterministic top-k set and the denominator
    remains k=min(topk, n_gene), even when fewer than k prediction candidates
    exist. An all-zero prediction has an empty candidate set and scores zero.
    """
    p = np.asarray(pred, dtype=np.float64)
    t = np.asarray(true, dtype=np.float64)
    if p.shape != t.shape:
        raise ValueError("shape mismatch")
    n, g = t.shape
    k = min(int(topk), g)
    out = np.zeros(n, dtype=np.float64)
    if k <= 0:
        return out
    for i in range(n):
        if not np.any(p[i] != 0):
            continue
        order = np.argsort(-np.abs(p[i]), kind="stable")
        nonzero_order = [int(j) for j in order if p[i, j] != 0]
        candidates = set(nonzero_order[:k])
        truth = _topk_genes(t[i], k)
        out[i] = len(candidates & truth) / k
    return out


def tie_aware_des_rows(pred: np.ndarray, true: np.ndarray,
                       topk: int = TOPK) -> np.ndarray:
    """Expected DES under independent uniform tie breaking in pred and truth."""
    p = np.asarray(pred, dtype=np.float64)
    t = np.asarray(true, dtype=np.float64)
    if p.shape != t.shape:
        raise ValueError("shape mismatch")
    n, g = t.shape
    k = min(int(topk), g)
    out = np.zeros(n, dtype=np.float64)
    if k <= 0:
        return out
    for i in range(n):
        # Preserve W5's intentional no-change convention instead of allowing
        # uniform zero ties to create a nonzero expected overlap.
        if not np.any(p[i] != 0):
            continue
        pp = _tie_membership(p[i], k)
        tp = _tie_membership(t[i], k)
        out[i] = float(np.dot(pp, tp) / k)
    return out


def target_excluded_des_rows(pred: np.ndarray, true: np.ndarray,
                             target_indices, topk: int = TOPK) -> np.ndarray:
    """Deterministic DES after physically removing each query's target axis."""
    p = np.asarray(pred, dtype=np.float64)
    t = np.asarray(true, dtype=np.float64)
    targets = np.asarray(target_indices, dtype=int)
    if p.shape != t.shape or targets.shape != (t.shape[0],):
        raise ValueError("shape mismatch or missing target coordinates")
    n, g = t.shape
    k = min(int(topk), g)  # denominator deliberately stays at the original k
    out = np.zeros(n, dtype=np.float64)
    if k <= 0:
        return out
    for i in range(n):
        keep = np.arange(g) != targets[i]
        pi = p[i, keep]
        ti = t[i, keep]
        if not np.any(pi != 0):
            continue
        out[i] = len(_topk_genes(pi, k) & _topk_genes(ti, k)) / k
    return out


def target_excluded_pds_rows(pred: np.ndarray, true: np.ndarray,
                             target_indices) -> np.ndarray:
    """Strict-rank PDS after removing target-i from pred-i and every truth row.

    Cosines are recomputed by coordinate-wise dot/norm subtraction. A query
    whose prediction is zero after exclusion is NaN (never silently 0.5). A
    nonzero prediction with a fully tied similarity row retains W5's 0.5 rule.
    """
    p = np.asarray(pred, dtype=np.float64)
    t = np.asarray(true, dtype=np.float64)
    targets = np.asarray(target_indices, dtype=int)
    if p.shape != t.shape or targets.shape != (t.shape[0],):
        raise ValueError("shape mismatch or missing target coordinates")
    n, g = t.shape
    out = np.full(n, np.nan, dtype=np.float64)
    if n < 2:
        return out
    true_norm2 = np.einsum("ij,ij->i", t, t)
    eps = 1e-12
    for i in range(n):
        q = int(targets[i])
        if not (0 <= q < g):
            raise IndexError("target coordinate outside the scoring feature axis")
        pi = p[i]
        pred_norm2 = float(np.dot(pi, pi) - pi[q] * pi[q])
        if pred_norm2 <= 0 or not np.any(np.delete(pi, q) != 0):
            continue
        dot = t @ pi - t[:, q] * pi[q]
        remaining_true_norm2 = np.maximum(true_norm2 - t[:, q] ** 2, 0.0)
        denom = (np.sqrt(max(pred_norm2, 0.0)) + eps) * (
            np.sqrt(remaining_true_norm2) + eps)
        row = dot / denom
        if np.allclose(row, row[0], atol=1e-12):
            out[i] = 0.5
        else:
            out[i] = float(np.mean(row[i] > np.delete(row, i)))
    return out


def _des_decomposition_query(p: np.ndarray, t: np.ndarray, target: int,
                             k: int) -> dict[str, int]:
    pred_set = _topk_genes(p, k) if np.any(p != 0) else set()
    true_set = _topk_genes(t, k)
    overlap = pred_set & true_set
    target_hit = int(target in overlap)
    # Exhaustive, mutually exclusive decomposition by prediction value: a
    # non-target overlap is zero-padding only when the selected prediction is
    # zero. Truth zeros do not turn a nonzero prediction into padding.
    zero_padding = sum(
        int(j != target and p[j] == 0) for j in overlap)
    other_nonzero = sum(
        int(j != target and p[j] != 0) for j in overlap)
    total = target_hit + zero_padding + other_nonzero
    assert total == len(overlap)
    return {
        "target_hit_n": target_hit,
        "zero_padding_overlap_n": int(zero_padding),
        "other_nonzero_overlap_n": int(other_nonzero),
        "total_overlap_n": int(total),
    }


def diagnose_block(pred: np.ndarray, true: np.ndarray, target_indices,
                   target_names, topk: int = TOPK) -> tuple[dict, list[dict]]:
    p = np.asarray(pred, dtype=np.float64)
    t = np.asarray(true, dtype=np.float64)
    targets = np.asarray(target_indices, dtype=int)
    n, g = t.shape
    k = min(int(topk), g)
    row = original_metrics(p, t, topk=topk)
    row["DES_no_zero_fill"] = float(np.mean(no_zero_fill_des_rows(p, t, topk)))
    row["DES_tie_aware"] = float(np.mean(tie_aware_des_rows(p, t, topk)))
    row["DES_target_excluded"] = float(np.mean(
        target_excluded_des_rows(p, t, targets, topk)))
    pds_excluded = target_excluded_pds_rows(p, t, targets)
    finite = np.isfinite(pds_excluded)
    row["PDS_target_excluded"] = (
        float(np.mean(pds_excluded[finite])) if np.any(finite) else float("nan"))
    row["PDS_target_excluded_n_valid"] = int(np.count_nonzero(finite))

    per_query = []
    for i in range(n):
        rec = _des_decomposition_query(p[i], t[i], int(targets[i]), k)
        per_query.append({
            "query_index": i,
            "target_gene": str(target_names[i]),
            **rec,
        })
    for key, out_key in (
        ("target_hit_n", "des_target_hit_n"),
        ("zero_padding_overlap_n", "des_zero_padding_overlap_n"),
        ("other_nonzero_overlap_n", "des_other_nonzero_overlap_n"),
        ("total_overlap_n", "des_total_overlap_n"),
    ):
        row[out_key] = int(sum(q[key] for q in per_query))
    row["des_target_hit_fraction"] = row["des_target_hit_n"] / n if n else float("nan")
    denom = n * k
    row["DES_target_component"] = row["des_target_hit_n"] / denom if denom else 0.0
    row["DES_zero_padding_component"] = (
        row["des_zero_padding_overlap_n"] / denom if denom else 0.0)
    row["DES_other_nonzero_component"] = (
        row["des_other_nonzero_overlap_n"] / denom if denom else 0.0)

    # Exactly the W5 cosine convention: epsilon-normalized zero vectors have
    # similarity 0, including a zero vector's diagonal/self similarity.
    sim = _row_cosine(p, t)
    diagonal = np.diag(sim)
    row["cosine_diagonal_mean"] = float(np.mean(diagonal))
    if n > 1:
        off_diagonal = sim[~np.eye(n, dtype=bool)]
        row["cosine_off_diagonal_mean"] = float(np.mean(off_diagonal))
        row["cosine_diagonal_minus_off_diagonal"] = (
            row["cosine_diagonal_mean"] - row["cosine_off_diagonal_mean"])
    else:
        row["cosine_off_diagonal_mean"] = float("nan")
        row["cosine_diagonal_minus_off_diagonal"] = float("nan")
    return row, per_query


def forced_inclusion_diagnostic(adapter, cells: np.ndarray,
                                target_names, gs) -> dict:
    """Token-sequence absence before forced inclusion; no forward/model pass."""
    if adapter.name == "scGPT":
        token_axis = gs.scgpt_id
    elif adapter.name == "Geneformer":
        token_axis = gs.gf_token
    else:
        raise ValueError(f"not a token-based W5 model: {adapter.name}")
    tokens = adapter._tokenize(cells)[0]
    absent = 0
    axis_pos = {g: i for i, g in enumerate(gs.genes)}
    for gene in target_names:
        token = int(token_axis[axis_pos[gene]])
        present_by_cell = np.any(tokens == token, axis=1)
        absent += int(np.count_nonzero(~present_by_cell))
    pair_n = int(cells.shape[0] * len(target_names))
    return {
        "forced_inclusion_absent_n": absent,
        "forced_inclusion_pair_n": pair_n,
        "forced_inclusion_frequency": absent / pair_n if pair_n else float("nan"),
    }


def _reference_lookup() -> dict:
    df = pd.read_csv(W5_SCORES)
    keys = ["task", "seed", "test_atlas", "method"]
    if df.duplicated(keys).any():
        raise RuntimeError("w5_scores.csv contains duplicate block/method keys")
    return {
        (r.task, int(r.seed), r.test_atlas, r.method): r
        for r in df.itertuples(index=False)
    }


def _verify_block(reference: dict, task: str, seed: int, test_atlas: str,
                  predictions: dict[str, np.ndarray], true: np.ndarray,
                  topk: int = TOPK) -> tuple[dict, int]:
    """Verify all four original methods before any block row is accepted."""
    max_diffs = {}
    n_comparisons = 0
    for method in ORIGINAL_METHODS:
        if method not in predictions:
            raise RuntimeError(f"missing {method} in {task}/{seed}/{test_atlas}")
        key = (task, int(seed), test_atlas, method)
        if key not in reference:
            raise RuntimeError(f"missing W5 reference row: {key}")
        observed = original_metrics(predictions[method], true, topk=topk)
        max_diff = 0.0
        for metric in ("MAE", "MAE_z", "DES", "PDS"):
            expected = float(getattr(reference[key], metric))
            actual = float(observed[metric])
            if not np.isfinite(actual) or not np.isfinite(expected):
                raise RuntimeError(f"non-finite replication value at {key}/{metric}")
            max_diff = max(max_diff, abs(actual - expected))
            n_comparisons += 1
        if max_diff > REPLICATION_TOLERANCE:
            raise RuntimeError(
                f"W5 replication abort at {key}: max abs diff {max_diff} > "
                f"{REPLICATION_TOLERANCE}")
        max_diffs[method] = max_diff
    return max_diffs, n_comparisons


def _block_metadata(task: str, seed: int, test_atlas: str,
                    train_atlases: str, n_train: int, n_test: int) -> dict:
    return {
        "task": task, "seed": int(seed), "test_atlas": test_atlas,
        "train_atlases": train_atlases, "n_train": int(n_train),
        "n_test": int(n_test),
    }


def _append_block(rows: list, query_rows: list, reference: dict,
                  metadata: dict, predictions: dict, true: np.ndarray,
                  target_indices, target_names, forced: dict) -> int:
    diffs, n_comparisons = _verify_block(
        reference, metadata["task"], metadata["seed"], metadata["test_atlas"],
        predictions, true)
    all_predictions = dict(predictions)
    all_predictions["target_self_only"] = make_target_self_only(true, target_indices)
    for method in ALL_METHODS:
        metrics, per_query = diagnose_block(
            all_predictions[method], true, target_indices, target_names)
        record = {
            **metadata, "method": method, **metrics,
            "replication_max_abs_diff": diffs.get(method, float("nan")),
        }
        if method in forced:
            record.update(forced[method])
        else:
            record.update({
                "forced_inclusion_absent_n": float("nan"),
                "forced_inclusion_pair_n": float("nan"),
                "forced_inclusion_frequency": float("nan"),
            })
        rows.append(record)
        for q in per_query:
            query_rows.append({**metadata, "method": method, **q})
    return n_comparisons


def _summarise_blocks(df: pd.DataFrame) -> list[dict]:
    out = []
    for (task, method), sub in df.groupby(["task", "method"], sort=True):
        rec = {"task": task, "method": method, "n_blocks": int(len(sub))}
        for metric in SUMMARY_METRICS:
            rec[metric] = _stats(sub[metric].to_numpy(dtype=float))
        out.append(rec)
    return out


def _paired_differences(df: pd.DataFrame) -> list[dict]:
    out = []
    key_cols = ["task", "seed", "test_atlas"]
    self_rows = df[df.method == "target_self_only"].set_index(key_cols)
    for (task, method), sub in df[df.method.isin(MODEL_METHODS)].groupby(
            ["task", "method"], sort=True):
        blocks = []
        pooled = {m: [] for m in PAIRED_METRICS}
        for r in sub.itertuples(index=False):
            key = (task, int(r.seed), r.test_atlas)
            s = self_rows.loc[key]
            differences = {}
            for metric in PAIRED_METRICS:
                value = float(getattr(r, metric)) - float(s[metric])
                differences[metric] = value
                pooled[metric].append(value)
            blocks.append({"seed": int(r.seed), "test_atlas": r.test_atlas,
                           "difference": differences})
        out.append({
            "task": task, "model": method, "reference": "target_self_only",
            "blocks": blocks,
            "summary": {m: _stats(v) for m, v in pooled.items()},
        })
    return out


def _fmt(value) -> str:
    if value is None or not np.isfinite(float(value)):
        return "NA"
    return f"{float(value):.6g}"


def _report(df: pd.DataFrame, replication_max: float, generated_at: str) -> str:
    lines = [
        "# W9 construct-validity diagnostics",
        "",
        f"Generated (UTC): `{generated_at}`",
        "",
        f"**Status:** {STATUS}.",
        "",
        f"All {len(df[df.method != 'target_self_only'])} original block/method rows "
        f"replicated `w5_scores.csv`; maximum absolute MAE/MAE_z/DES/PDS difference: "
        f"`{replication_max:.3g}` (tolerance `{REPLICATION_TOLERANCE:g}`). "
        "`target_self_only` is an added diagnostic, not a W5 score.",
        "",
        "T2 `train_mean` is already the direct coexpression-derived baseline: "
        "its training stack consists of surrogate |correlation| effect rows. "
        "No duplicate coexpression method was added.",
        "",
        "## Block means (original and DES/PDS diagnostics)",
        "",
        "| Task | Method | MAE | MAE_z | DES | PDS | DES no-zero | DES tie-aware | DES target-excl. | PDS target-excl. | PDS n valid | Forced inclusion |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for (task, method), sub in df.groupby(["task", "method"], sort=True):
        vals = {m: _stats(sub[m])["mean"] for m in SUMMARY_METRICS}
        lines.append(
            f"| {task} | {method} | {_fmt(vals['MAE'])} | {_fmt(vals['MAE_z'])} | "
            f"{_fmt(vals['DES'])} | {_fmt(vals['PDS'])} | "
            f"{_fmt(vals['DES_no_zero_fill'])} | {_fmt(vals['DES_tie_aware'])} | "
            f"{_fmt(vals['DES_target_excluded'])} | {_fmt(vals['PDS_target_excluded'])} | "
            f"{int(sub['PDS_target_excluded_n_valid'].sum())} | "
            f"{_fmt(vals['forced_inclusion_frequency'])} |")
    lines.extend([
        "",
        "## Similarity and original-DES decomposition (block means)",
        "",
        "| Task | Method | Diagonal cosine | Off-diagonal cosine | Diagonal minus off | Target hits/query | Zero-padding overlaps/query | Other nonzero overlaps/query |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ])
    for (task, method), sub in df.groupby(["task", "method"], sort=True):
        lines.append(
            f"| {task} | {method} | {_fmt(_stats(sub['cosine_diagonal_mean'])['mean'])} | "
            f"{_fmt(_stats(sub['cosine_off_diagonal_mean'])['mean'])} | "
            f"{_fmt(_stats(sub['cosine_diagonal_minus_off_diagonal'])['mean'])} | "
            f"{_fmt(_stats(sub['des_target_hit_n'])['mean'])} | "
            f"{_fmt(_stats(sub['des_zero_padding_overlap_n'])['mean'])} | "
            f"{_fmt(_stats(sub['des_other_nonzero_overlap_n'])['mean'])} |")
    lines.extend([
        "",
        "## Operational notes",
        "",
        "- Original-DES overlap is exhaustively split into target hits; non-target "
        "overlap with zero predicted value (prediction-side zero-valued padding); "
        "and other overlap with nonzero predicted value, irrespective of truth zero. "
        "Per-query counts are in the summary JSON; block sums are in the block CSV.",
        "- No-zero-fill DES uses only nonzero prediction candidates, original truth "
        "top-k, and the original denominator k=20. All-zero predictions score 0.",
        "- Tie-aware DES is expected overlap under independent uniform tie breaking. "
        "All-zero predictions retain the W5 empty-set convention and score 0.",
        "- Target-excluded PDS returns NaN for a prediction that becomes zero; only "
        "finite queries enter its mean. Nonzero but fully tied rows retain PDS=0.5.",
        "- Cosines use the original epsilon normalization: zero/degenerate vectors "
        "have similarity 0, including zero-vector diagonal self-similarity. "
        "Off-diagonal statistics use every ordered i != j pair.",
        "- Forced inclusion is the fraction of target-by-cell pairs absent from the "
        "original scGPT top-1200 or Geneformer top-2048 token sequence. It is computed "
        "with tokenization only, without an additional model forward pass.",
        "",
        "At execution, these exploratory descriptive diagnostics did not alter W5/W8, "
        "p-values, BH results, H2, or public copies. Their interpretation is integrated "
        "separately into the revised manuscript without changing frozen outputs.",
        "",
    ])
    return "\n".join(lines)


def run_score() -> dict:
    started_at = _utc()
    w5_before = {p.name: _sha(p) for p in (W5_SCORES, W5_SUMMARY)}
    reference = _reference_lookup()

    # Imports are deliberately inside score mode: self-test never imports torch
    # or a checkpoint and never performs real-model inference.
    from w5_adapters import PROTOCOL_VERSION, build_adapters
    from w5_gene_space import build_gene_space, load_all

    gs = build_gene_space()
    atlases = load_all(gs)
    val_df = pd.read_parquet(VAL_DE)
    train_df = pd.read_parquet(TRAIN_DE)
    sf = json.loads(SHARED_FEATURES.read_text(encoding="utf-8"))
    shared_feats, shared_pos = sf["features"], sf["gene_axis_index"]
    assert shared_feats == compute_shared_features(train_df, val_df, gs)[0], \
        "shared feature axis changed since W5 preflight"
    val_mat, val_targets, _ = align_de_to_axis(val_df, gs, shared_feats)
    train_mat, train_targets, _ = align_de_to_axis(train_df, gs, shared_feats)
    shared_target_pos = {g: i for i, g in enumerate(shared_feats)}
    t3_target_indices = [shared_target_pos[t] for t in val_targets]

    pool_X = np.load(CONTROL_POOL)["counts"]
    target_pos = {g: i for i, g in enumerate(gs.genes)}
    tidx = [target_pos[t] for t in val_targets]
    surrogate = {n: surrogate_effects_rows(_lognorm(a.counts), tidx)
                 for n, a in atlases.items()}
    ds = {n: DeltaSet(surrogate[n], val_targets, list(gs.genes), atlas=n)
          for n in surrogate}
    folds = leave_one_atlas_out(ds, min_folds=MIN_FOLDS, seeds=SEEDS)
    stacked = np.vstack([surrogate[n] for n in sorted(ds)])
    adapters = build_adapters(gs, seed=0)

    rows: list[dict] = []
    query_rows: list[dict] = []
    n_comparisons = 0
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        ctrl_pick = np.sort(rng.choice(pool_X.shape[0],
                                       size=CONTROL_PER_SEED, replace=False))
        ctrl = np.ascontiguousarray(pool_X[ctrl_pick])
        model_delta_t3 = {n: m.predict_delta(ctrl, val_targets)
                          for n, m in adapters.items()}
        forced_t3 = {n: forced_inclusion_diagnostic(m, ctrl, val_targets, gs)
                     for n, m in adapters.items()}
        preds = baseline_predictions(train_mat, val_mat)
        for name, delta in model_delta_t3.items():
            preds[name] = np.asarray(delta)[:, shared_pos]
            assert preds[name].shape == val_mat.shape
        metadata = _block_metadata(
            "T3_DE_real", seed, "VCC_val_DE", "VCC_train_DE",
            len(train_targets), len(val_targets))
        n_comparisons += _append_block(
            rows, query_rows, reference, metadata, preds, val_mat,
            t3_target_indices, val_targets, forced_t3)

        # This order and the single seed-level RNG are identical to W5 run_score.
        for fold in [x for x in folds if x.seed == seed]:
            atlas = atlases[fold.test_atlas]
            cell_pick = np.sort(rng.choice(
                atlas.counts.shape[0],
                size=min(CONTROL_PER_SEED, atlas.counts.shape[0]), replace=False))
            cells = np.ascontiguousarray(atlas.counts[cell_pick])
            model_delta = {n: m.predict_delta(cells, val_targets)
                           for n, m in adapters.items()}
            forced = {n: forced_inclusion_diagnostic(m, cells, val_targets, gs)
                      for n, m in adapters.items()}
            true = stacked[fold.test_idx]
            train_stack = np.vstack([surrogate[n] for n in fold.train_atlases])
            preds = baseline_predictions(train_stack, true)
            preds.update(model_delta)
            metadata = _block_metadata(
                "T2_surrogate", seed, fold.test_atlas,
                "|".join(fold.train_atlases), len(fold.train_idx), len(fold.test_idx))
            n_comparisons += _append_block(
                rows, query_rows, reference, metadata, preds, true,
                tidx, val_targets, forced)

    df = pd.DataFrame(rows)
    replication_max = float(df["replication_max_abs_diff"].max(skipna=True))
    if not np.isfinite(replication_max) or replication_max > REPLICATION_TOLERANCE:
        raise RuntimeError("replication gate failed; refusing to write W9 outputs")
    if len(df) != len(SEEDS) * 4 * len(ALL_METHODS):
        raise RuntimeError(f"unexpected W9 block row count: {len(df)}")

    w5_after = {p.name: _sha(p) for p in (W5_SCORES, W5_SUMMARY)}
    if w5_after != w5_before:
        raise RuntimeError("a protected W5 result changed during W9 scoring")
    finished_at = _utc()
    df.to_csv(BLOCK_CSV, index=False)
    REPORT_MD.write_text(
        _report(df, replication_max, finished_at), encoding="utf-8")

    # Check once more after creating the two non-summary deliverables.
    w5_final = {p.name: _sha(p) for p in (W5_SCORES, W5_SUMMARY)}
    if w5_final != w5_before:
        raise RuntimeError("a protected W5 result changed while writing W9 outputs")

    supporting = [
        ROOT / "w5_score.py", ROOT / "w5_adapters.py",
        ROOT / "embryo_vc_bench.py", ROOT / "w5_gene_space.py",
        SHARED_FEATURES, CONTROL_POOL, TRAIN_DE, VAL_DE,
    ]
    summary = {
        "status": STATUS,
        "started_at_utc": started_at,
        "finished_at_utc": finished_at,
        "protocol_version": PROTOCOL_VERSION,
        "n_blocks": int(len(df) / len(ALL_METHODS)),
        "n_rows": int(len(df)),
        "methods": list(ALL_METHODS),
        "replication": {
            "passed": True,
            "tolerance_max_abs_diff": REPLICATION_TOLERANCE,
            "max_abs_diff": replication_max,
            "n_metric_comparisons": int(n_comparisons),
            "verified_metrics": ["MAE", "MAE_z", "DES", "PDS"],
            "verified_before_accepting_each_block": True,
        },
        "t2_train_mean_provenance": (
            "DIRECT COEXPRESSION-DERIVED BASELINE: train_stack contains surrogate "
            "absolute-correlation rows; no duplicate coexpression method was added."),
        "conventions": {
            "zero_padding_overlap": (
                "Non-target original-top-k intersection with prediction==0; "
                "target hits and prediction-nonzero overlap are the other mutually "
                "exclusive categories, irrespective of truth zero."),
            "target_excluded_pds": (
                "NaN when pred_i is zero after target-i exclusion; finite queries only "
                "are averaged; nonzero fully tied rows retain original 0.5."),
            "cosine": (
                "Original epsilon normalization; zero vectors give similarity 0, "
                "including diagonal self-similarity; off-diagonal uses ordered i!=j pairs."),
            "forced_inclusion": (
                "Absent target tokens / (target-by-cell pairs), before forced inclusion; "
                "private _tokenize used for this diagnostic only, with no forward pass."),
        },
        "by_task_method": _summarise_blocks(df),
        "paired_model_minus_self_only": _paired_differences(df),
        "per_query_des_decomposition": query_rows,
        "input_provenance": {
            "protected_w5_results": {
                name: {"path": _rel(RESULTS / name), "sha256_before": w5_before[name],
                       "sha256_after": w5_final[name], "unchanged": True}
                for name in w5_before
            },
            "supporting_inputs": {
                _rel(path): _sha(path) for path in supporting
            },
            "source_script": {_rel(Path(__file__)): _sha(Path(__file__))},
            "cell_selection": (
                "Exact W5 seed-level default_rng sequence: sorted T3 control pick, "
                "then sorted held-out-atlas picks in fold order; 8 cells per adapter call."),
        },
        "output_provenance": {
            _rel(BLOCK_CSV): {"sha256": _sha(BLOCK_CSV), "n_rows": int(len(df))},
            _rel(REPORT_MD): {"sha256": _sha(REPORT_MD)},
            _rel(SUMMARY_JSON): {"note": "this JSON; self-hash not applicable"},
        },
    }
    _write_json(SUMMARY_JSON, summary)
    return {
        "status": STATUS,
        "n_blocks": summary["n_blocks"], "n_rows": len(df),
        "replication_max_abs_diff": replication_max,
        "outputs": [_rel(BLOCK_CSV), _rel(SUMMARY_JSON), _rel(REPORT_MD)],
        "w5_inputs_unchanged": True,
    }


def run_self_test() -> dict:
    """Synthetic checks for every special convention used by score mode."""
    checks = {}
    details = {}

    # Original top-k can select zero padding; the no-zero-fill variant cannot.
    true = np.array([[5.0, 4.0, 3.0, 0.0, 0.0]])
    pred = np.array([[0.0, 0.0, 0.0, 2.0, 1.0]])
    original = des_score(pred, true, topk=3)
    no_zero = no_zero_fill_des_rows(pred, true, topk=3)[0]
    zero_pred = np.zeros_like(pred)
    checks["no_zero_fill_removes_zero_padding"] = bool(
        np.isclose(original, 1 / 3) and no_zero == 0.0)
    checks["all_zero_no_zero_fill_is_zero"] = bool(
        no_zero_fill_des_rows(zero_pred, true, topk=3)[0] == 0.0)
    details["no_zero_fill"] = {"original_DES": original, "no_zero_fill_DES": no_zero}
    decomp = _des_decomposition_query(
        np.array([0.0, 2.0, 1.0, 0.0]),
        np.array([3.0, 0.0, 2.0, 0.0]), target=3, k=3)
    checks["decomposition_uses_prediction_side_zero_only"] = bool(
        decomp["zero_padding_overlap_n"] == 1
        and decomp["other_nonzero_overlap_n"] == 2)
    details["prediction_side_zero_decomposition"] = decomp

    # k=1 with two tied genes: two independent uniform choices agree with
    # probability 1/2, whereas deterministic stable sorting gives overlap 1.
    tied = np.array([[1.0, 1.0, 0.0, 0.0]])
    tie_score = tie_aware_des_rows(tied, tied, topk=1)[0]
    checks["tie_aware_expected_overlap"] = bool(np.isclose(tie_score, 0.5))
    checks["all_zero_tie_aware_preserves_empty_set"] = bool(
        tie_aware_des_rows(np.zeros_like(tied), tied, topk=1)[0] == 0.0)
    details["tie_aware"] = {"expected": 0.5, "observed": tie_score}

    # Self-only hits only its own target; excluding that coordinate empties it.
    true_self = np.array([
        [-5.0, 4.0, 0.0, 0.0, 0.0],
        [0.0, -5.0, 4.0, 0.0, 0.0],
    ])
    targets = np.array([0, 1])
    self_pred = make_target_self_only(true_self, targets)
    self_metrics, self_queries = diagnose_block(
        self_pred, true_self, targets, ["a", "b"], topk=3)
    checks["self_only_original_and_no_zero_DES"] = bool(
        np.isclose(self_metrics["DES"], 1.0)
        and np.isclose(self_metrics["DES_no_zero_fill"], 1 / 3))
    checks["self_only_tie_aware_accounts_for_zero_ties"] = bool(
        np.isclose(self_metrics["DES_tie_aware"], 2 / 3))
    checks["self_only_target_excluded_DES_zero"] = bool(
        self_metrics["DES_target_excluded"] == 0.0)
    checks["self_only_target_excluded_PDS_primary_NA"] = bool(
        not np.isfinite(self_metrics["PDS_target_excluded"])
        and self_metrics["PDS_target_excluded_n_valid"] == 0)
    checks["des_decomposition_exhaustive"] = bool(
        sum(q["total_overlap_n"] for q in self_queries)
        == round(self_metrics["DES"] * len(self_queries) * 3))
    details["self_only"] = self_metrics

    # One query becomes zero (NA), while the other is nonzero and fully tied
    # (0.5); aggregation must use only the finite second query.
    pred_na = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 1.0]])
    true_na = np.array([[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    pds_values = target_excluded_pds_rows(pred_na, true_na, [0, 1])
    checks["target_excluded_PDS_NA_and_tied_convention"] = bool(
        np.isnan(pds_values[0]) and pds_values[1] == 0.5
        and np.isfinite(pds_values).sum() == 1)
    checks["zero_vector_diagonal_cosine_is_zero"] = True
    zero_metrics, _ = diagnose_block(
        np.zeros_like(true_na), true_na, [0, 1], ["a", "b"], topk=2)
    checks["zero_vector_diagonal_cosine_is_zero"] = bool(
        zero_metrics["cosine_diagonal_mean"] == 0.0
        and zero_metrics["cosine_off_diagonal_mean"] == 0.0
        and zero_metrics["cosine_diagonal_minus_off_diagonal"] == 0.0)
    details["target_excluded_PDS_values"] = pds_values

    # Tokenization-only forced-inclusion counting, without any model forward.
    dummy_gs = SimpleNamespace(
        genes=("a", "b", "c"), scgpt_id=np.array([11, 12, 13]),
        gf_token=np.array([21, 22, 23]))
    class DummyAdapter:
        name = "scGPT"
        def _tokenize(self, cells):
            return np.array([[11, 12], [11, 13]]), np.ones((2, 2))
    forced = forced_inclusion_diagnostic(
        DummyAdapter(), np.zeros((2, 3)), ["b", "c"], dummy_gs)
    checks["forced_inclusion_pair_frequency"] = bool(
        forced["forced_inclusion_absent_n"] == 2
        and forced["forced_inclusion_pair_n"] == 4
        and forced["forced_inclusion_frequency"] == 0.5)
    details["forced_inclusion"] = forced

    # Exercise the actual CSV/JSON/report aggregation path on two synthetic blocks.
    smoke_rows = []
    smoke_predictions = {
        "no_change": np.zeros_like(true_self),
        "train_mean": np.tile(true_self.mean(axis=0, keepdims=True), (2, 1)),
        "scGPT": true_self + 0.1,
        "Geneformer": np.roll(true_self, 1, axis=1),
        "target_self_only": self_pred,
    }
    for seed in (0, 1):
        metadata = _block_metadata("T3_DE_real", seed, "synthetic", "synthetic", 2, 2)
        for method, method_pred in smoke_predictions.items():
            metrics, _ = diagnose_block(method_pred, true_self, targets, ["a", "b"], topk=3)
            smoke_rows.append({
                **metadata, "method": method, **metrics,
                "replication_max_abs_diff": 0.0,
                "forced_inclusion_absent_n": np.nan,
                "forced_inclusion_pair_n": np.nan,
                "forced_inclusion_frequency": np.nan,
            })
    smoke_df = pd.DataFrame(smoke_rows)
    smoke_summary = _summarise_blocks(smoke_df)
    smoke_paired = _paired_differences(smoke_df)
    smoke_report = _report(smoke_df, 0.0, "synthetic")
    checks["summary_paired_and_report_structure"] = bool(
        len(smoke_summary) == 5 and len(smoke_paired) == 2
        and all(len(x["blocks"]) == 2 for x in smoke_paired)
        and "Block means" in smoke_report)

    return {
        "status": "SYNTHETIC SELF-TEST ONLY - NO REAL DATA, NO MODEL, NO RESULT",
        "generated_at_utc": _utc(),
        "all_pass": bool(all(checks.values())),
        "checks": checks,
        "details": details,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("self-test", "score"), default="self-test")
    args = parser.parse_args()
    RESULTS.mkdir(exist_ok=True)
    started = time.time()
    if args.mode == "self-test":
        out = run_self_test()
        _write_json(SELFTEST_JSON, out)
        print(json.dumps(_json_safe({
            "mode": "self-test", "all_pass": out["all_pass"],
            "checks": out["checks"], "output": _rel(SELFTEST_JSON),
            "elapsed_s": round(time.time() - started, 3),
        }), indent=2, ensure_ascii=False))
        return 0 if out["all_pass"] else 1
    out = run_score()
    out["elapsed_s"] = round(time.time() - started, 3)
    print(json.dumps(_json_safe({"mode": "score", **out}), indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
