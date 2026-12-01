# embryo-vc-bench — v0.2.0

Release date: **1 December 2026**.

This package preserves the frozen preregistered W5 analysis and adds the W8/W9
post hoc construct-validity diagnostics, revised scientific metadata and a
separately versioned correction for constant training-mean permutation p-values.

> **Archive status:** public source release `v0.2.0`. The Zenodo concept DOI is
> `10.5281/zenodo.24433661` and resolves to the latest archived version;
> version-specific DOIs are assigned and listed by Zenodo. The public repository
> is https://github.com/cat630/embryo-vc-bench. The code licence is MIT;
> restrictions on non-academic use are **none**.

## What is new in v0.2.0

1. **W9 construct-validity diagnostics:** `w9_construct_validity.py`, 100
   method-by-block rows, a machine-readable summary, report and 14 synthetic
   self-tests. W9 is post hoc, exploratory and descriptive; it adds no p-values,
   BH adjustment or bootstrap and does not change W5/W8 or H2.
2. **Versioned W5 numerical correction:** constant-row training-mean predictions
   are invariant under true-row permutation for the implemented DES and PDS.
   Their theoretical raw permutation p-value is 1. The correction is implemented
   in both the core and accelerated scoring functions.
3. **Frozen evidence retained:** `results/w5_scores.csv` and
   `results/w5_score_summary.json` remain byte-identical to v0.1.1. A complete
   corrected 80-row copy and a row-level audit are written separately as:
   - `results/w5_scores_permutation_corrected_v0_2_0.csv`
   - `results/w5_permutation_correction_v0_2_0.json`
4. **Current author metadata:** Long NGUYEN-HOANG, Qiao CHEN and Mingpeng ZHAO
   are listed in CFF, JSON-LD and Zenodo release metadata. Author approval and
   submission-system ORCID checks remain outside this technical release.
5. **Narrowed interpretation:** T2 uses surrogate truth; T3 is a same-dataset
   transductive evaluation. The current evidence supports a target-identity and
   metric-implementation caution, not a claim of model-derived directional
   response information.

## Scope of the permutation correction

Across the 20 training-mean rows, 18 `p_perm_DES` and 20 `p_perm_PDS` values are
set to 1. BH is recomputed within each original four-method evaluation block;
this changes no `p_adj_DES` value and one `p_adj_PDS` value. Every
MAE/MAE_z/DES/PDS value, every other method's raw permutation p-value and the H2
adjudication remain unchanged. The corrected CSV SHA256 is recorded in its audit
JSON and in the release manifest.

## Layout

```text
release/
├── README.md                       this file
├── environment/                    two pinned Python environments + platform record
├── figure_source_data/             frozen table/figure source data + provenance
├── metadata.jsonld                 schema.org SoftwareSourceCode + Dataset
├── CITATION.cff                    CFF 1.2.0 citation metadata
├── LICENSE.md                      MIT and upstream-licence boundaries
├── FAIR_selfcheck.md               current FAIR and journal checklist
├── reproduce.py / reproduce.ipynb  read-only replay of frozen source tables
└── RELEASE_MANIFEST.json           SHA256 of release-directory files

results/
├── w5_scores.csv                           frozen original W5 output; do not edit
├── w5_score_summary.json                   frozen original summary; do not edit
├── w5_scores_permutation_corrected_v0_2_0.csv  separate corrected 80-row copy
├── w5_permutation_correction_v0_2_0.json       correction provenance and audit
├── w8_negative_controls.*                  88-row post hoc sensitivity package
└── w9_construct_validity_*                 100-row W9 package and self-test record
```

## Verify the release without models or large source data

From the repository root:

```bash
python test_embryo_vc_bench.py
python w5_permutation_correction.py --check
python release/reproduce.py
```

Run the synthetic W5 and W9 self-tests without overwriting their historical
output files:

```bash
python -c "import w5_score as w; r=w.run_self_test(); assert r['all_pass']; print(r['checks'])"
python -c "import w9_construct_validity as w; r=w.run_self_test(); assert r['all_pass']; print(r['checks'])"
```

The complete W9 score mode reconstructs model predictions and therefore needs
the pinned data/model environments. It is not part of the dependency-light
release replay. Full scoring instructions remain in the root `README.md`.

## Integrity and interpretation rules

- H1/H3 were not executed because the developmental-time axis was never fitted;
  no values may be imputed.
- Seeds are technical/cell-subsampling repeats, not independent biological
  replicates.
- W8/W9 do not retroactively change preregistered scores, p-values, H2 or the
  registered falsification rule.
- Framework-internal DES/PDS/MAE are not on a log2FC scale and are not
  numerically interchangeable with Virtual Cell Challenge leaderboard values.
- The W6 ceiling is a deterministic subsample-depth descriptive estimate, not a
  strict full-data bound or a hypothesis test.
- Public-distribution/reuse evidence for third-party data is not represented as
  institutional legal clearance; upstream terms remain separate from the MIT
  licence for original project code.

## Public archive and citation

The GitHub tag is `v0.2.0`. The Zenodo concept DOI `10.5281/zenodo.24433661`
resolves to the latest archived version; use the version-specific DOI displayed
by Zenodo when citing this exact release. Author CRediT, ORCID verification and
journal submission remain separate author actions.
