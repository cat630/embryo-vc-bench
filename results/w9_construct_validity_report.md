# W9 construct-validity diagnostics

Generated (UTC): `2026-11-24T03:33:38Z`

**Status:** POST HOC EXPLORATORY CONSTRUCT-VALIDITY DIAGNOSTICS - DESCRIPTIVE ONLY; NO P-VALUES, NO BH, NO BOOTSTRAP, NO H2 OR PREREGISTERED RESULT CHANGE.

All 80 original block/method rows replicated `w5_scores.csv`; maximum absolute MAE/MAE_z/DES/PDS difference: `0` (tolerance `1e-09`). `target_self_only` is an added diagnostic, not a W5 score.

T2 `train_mean` is already the direct coexpression-derived baseline: its training stack consists of surrogate |correlation| effect rows. No duplicate coexpression method was added.

## Block means (original and DES/PDS diagnostics)

| Task | Method | MAE | MAE_z | DES | PDS | DES no-zero | DES tie-aware | DES target-excl. | PDS target-excl. | PDS n valid | Forced inclusion |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| T2_surrogate | Geneformer | 0.161901 | 1.0877 | 0.00151515 | 0.493728 | 0.00151515 | 0.00149364 | 0.00151515 | 0.493305 | 660 | 0.644318 |
| T2_surrogate | no_change | 0.0746113 | 0.752403 | 0 | 0.5 | 0 | 0 | 0 | NA | 0 | NA |
| T2_surrogate | scGPT | 0.0748021 | 0.843612 | 0.0525 | 0.860712 | 0.0525 | 0.0525173 | 0.00416667 | 0.484355 | 660 | 0.7375 |
| T2_surrogate | target_self_only | 0.0746071 | 0.757153 | 0.0651515 | 0.992424 | 0.0492424 | 0.0502724 | 0 | NA | 0 | NA |
| T2_surrogate | train_mean | 0.082626 | 0.956249 | 0.0212121 | 0.5 | 0.0212121 | 0.0212294 | 0.0200758 | 0.520965 | 660 | NA |
| T3_DE_real | Geneformer | 0.178499 | 0.979432 | 0.0109091 | 0.513108 | 0.0109091 | 0.0109091 | 0.0120455 | 0.519027 | 220 | 0.611364 |
| T3_DE_real | no_change | 0.096489 | 0.507285 | 0 | 0.5 | 0 | 0 | 0 | NA | 0 | NA |
| T3_DE_real | scGPT | 0.0964544 | 0.564074 | 0.0515909 | 0.853805 | 0.0515909 | 0.0515909 | 0.00363636 | 0.527907 | 220 | 0.673295 |
| T3_DE_real | target_self_only | 0.096402 | 0.508022 | 0.0522727 | 1 | 0.0488636 | 0.0504349 | 0 | NA | 0 | NA |
| T3_DE_real | train_mean | 0.10323 | 0.820161 | 0.0840909 | 0.5 | 0.0840909 | 0.0840909 | 0.0852273 | 0.533827 | 220 | NA |

## Similarity and original-DES decomposition (block means)

| Task | Method | Diagonal cosine | Off-diagonal cosine | Diagonal minus off | Target hits/query | Zero-padding overlaps/query | Other nonzero overlaps/query |
|---|---|---:|---:|---:|---:|---:|---:|
| T2_surrogate | Geneformer | -0.0430548 | -0.0415826 | -0.00147213 | 0 | 0 | 1.33333 |
| T2_surrogate | no_change | 0 | 0 | 0 | 0 | 0 | 0 |
| T2_surrogate | scGPT | -0.016938 | -0.0577988 | 0.0408608 | 42.8 | 0 | 3.4 |
| T2_surrogate | target_self_only | 0.0656396 | 0.00743519 | 0.0582044 | 43.3333 | 14 | 0 |
| T2_surrogate | train_mean | 0.704566 | 0.704566 | 7.40149e-17 | 2 | 0 | 16.6667 |
| T3_DE_real | Geneformer | -0.00967727 | -0.0100232 | 0.000345955 | 0 | 0 | 9.6 |
| T3_DE_real | no_change | 0 | 0 | 0 | 0 | 0 | 0 |
| T3_DE_real | scGPT | 0.274134 | -0.00113961 | 0.275273 | 42.4 | 0 | 3 |
| T3_DE_real | target_self_only | 0.463659 | 0.000372023 | 0.463287 | 43 | 3 | 0 |
| T3_DE_real | train_mean | 0.138857 | 0.138857 | 0 | 0 | 0 | 74 |

## Operational notes

- Original-DES overlap is exhaustively split into target hits; non-target overlap with zero predicted value (prediction-side zero-valued padding); and other overlap with nonzero predicted value, irrespective of truth zero. Per-query counts are in the summary JSON; block sums are in the block CSV.
- No-zero-fill DES uses only nonzero prediction candidates, original truth top-k, and the original denominator k=20. All-zero predictions score 0.
- Tie-aware DES is expected overlap under independent uniform tie breaking. All-zero predictions retain the W5 empty-set convention and score 0.
- Target-excluded PDS returns NaN for a prediction that becomes zero; only finite queries enter its mean. Nonzero but fully tied rows retain PDS=0.5.
- Cosines use the original epsilon normalization: zero/degenerate vectors have similarity 0, including zero-vector diagonal self-similarity. Off-diagonal statistics use every ordered i != j pair.
- Forced inclusion is the fraction of target-by-cell pairs absent from the original scGPT top-1200 or Geneformer top-2048 token sequence. It is computed with tokenization only, without an additional model forward pass.

At execution, these exploratory descriptive diagnostics did not alter W5/W8, p-values, BH results, H2, or public copies. Their interpretation is integrated separately into the revised manuscript without changing frozen outputs.
