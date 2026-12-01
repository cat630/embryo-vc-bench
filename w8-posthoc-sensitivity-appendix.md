# W8 post hoc sensitivity analysis — submission-ready supplement

> **Status: POST HOC SUPPLEMENT — wording narrowed on 24 November 2026.**
> The source manuscript is `virtual-cell-benchmark-manuscript-v0.md`. Its current
> revision integrates the limited W8 interpretation below; the historical W6
> wording-audit hash does not apply to the revised manuscript.

## What this file is for

W8 addresses a narrow methodological question: *do the original T3 scores depend on preserved target-to-truth pairing and feature ordering in one frozen evaluation block?* It does not exclude target-set selection bias or a trivial self-target shortcut.

It is an **exploratory, descriptive, post hoc** analysis executed after the
preregistered scoring run (2026-11-18T06:36:10Z). It is **not** part of the
registered hypothesis family. It produces **no p-value, no inferential test and
no BH correction**, does **not** change H2 adjudication, does **not** modify any
published score or registered criterion. Any further registration update would
need its own timestamp and explicit post hoc labelling; none is required merely
to report these diagnostics. If reported, the analysis must be explicitly
labelled post hoc and placed **separately from the preregistered Results**.

## Design (one frozen evaluation block: T3_DE_real / seed 0)

| Condition | Manipulation | Replicates |
|---|---|---|
| A Replication anchor | Real 44 targets, real delta; must reproduce `w5_scores.csv` bit-for-bit | 1 |
| B Random target | 44 expression-quartile-matched random genes excluding the 44 validation targets, drawn from the same 17,555-gene axis; training targets are not excluded | scGPT 3, Geneformer 1 |
| C Target shuffle | Real delta, 44 rows permuted (pairing broken) | 20 per model |
| D Feature shuffle | Real delta, 11,502 feature columns permuted (gene identity broken) | 20 per model |

Replication anchor: **PASS**, maximum absolute difference from the published
scores = `0.000e+00` across all four methods and all four metrics. All conditions
use the same inputs, top-k = 20 and `score_all_scaled` implementation as the
preregistered run.

## Descriptive results (scGPT, mean over replicates)

| Condition | DES | PDS | MAE | MAE_z |
|---|---|---|---|---|
| A Real targets (replication) | 0.0534 | 0.8636 | 0.096454 | 0.5549 |
| B Expression-matched random targets | 0.0015 | 0.4693 | 0.096558 | 0.5857 |
| C Target-to-truth pairing shuffled | 0.0050 | 0.5035 | 0.096554 | 0.5593 |
| D Gene identity shuffled | 0.0018 | 0.5090 | 0.096577 | 0.5576 |
| `no_change` mandatory baseline | 0.0000 | 0.5000 | 0.096489 | 0.5073 |

Ranges across replicates: B DES 0.0011–0.0023, PDS 0.4218–0.5095; C DES
0.0023–0.0091, PDS 0.4334–0.5714; D DES 0.0000–0.0057, PDS 0.4313–0.5930.
Geneformer at A: DES 0.0102, PDS 0.5063; B: DES 0.0045, PDS 0.4382.

**Interpretation, stated conservatively:** the original DES/PDS values depend on preserved target-to-truth pairing and feature ordering in this frozen block. The random-gene condition excludes the 44 validation targets only; it does not establish independence from training targets. MAE and MAE_z are listed descriptively under the scale restrictions of the main manuscript; no equivalence claim is made. This analysis **does not** exclude a trivial self-target shortcut, address selection bias in how the 44 targets were originally chosen by VCC, turn T2 into an independent real dataset, or supply the ">=2 independent real datasets" precondition missing from the H2 falsification rule.

## Integration status

The limited interpretation above and the evaluation-object distinction have been integrated into the revised manuscript. The object of evaluation is *model-specific zero-shot adapter responses to target-gene token ablation*, not the models' native perturbation-prediction task. This supplement retains the condition-level values and provenance; it contains no pending manuscript-merge instructions.

## Provenance

- Script: `w8_negative_controls.py` (W8, 395 lines), run in `.venv-models`.
- Outputs: `results/w8_negative_controls.csv` (88 data rows; 89 physical lines including the header),
  `results/w8_negative_controls.json`, `results/w8_negative_controls_report.md`.
- Input hashes are recorded in `w8_negative_controls.json`. At the original W8
  execution, the preregistered score table, summary, manuscript, proposal,
  engineering README and OSF draft were left untouched (verified by timestamp
  and hash). The 24 November manuscript revision separately integrates the
  narrowed interpretation without changing W8 outputs.
- Generated 2026-11-20T07:04:24Z, elapsed 915.8 s.
