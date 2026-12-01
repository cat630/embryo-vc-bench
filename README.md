# embryo-vc-bench

Runnable, dependency-light core of the benchmark proposed in
`../virtual-cell-benchmark-proposal-v1.md` (方案 B) and drafted in
`../virtual-cell-benchmark-manuscript-v0.md`.

> **Current status (1 December 2026): v0.2.0 public source release.**
> The v0.2.0 version DOI is `10.5281/zenodo.24707969`; the concept DOI is
> `10.5281/zenodo.24433661` and resolves to the latest archived version. This
> release adds W9 target-identity/construct-validity diagnostics, three-author metadata and a
> separately versioned correction for constant training-mean DES/PDS permutation
> p-values. Frozen W5/W8 files are preserved.
> See `RELEASE_NOTES_v0.2.0.md` and `release/README.md` before use or citation.
> The dated W1–W7 narrative below is retained as a historical engineering log;
> where its old pending-identifier wording conflicts with this note, this current
> note and the v0.2.0 release documents govern.

> **Historical status (2026-11-18, midday):** framework skeleton + W1 provenance +
> W1b content-integrity gate + W2 audit + W3 feasibility prototype +
> W4 baseline-only calibration with official DE-metric alignment +
> W5 model-artifact freeze + W5 adapters + **W5 Stage 2 scoring harness**,
> NOT a published result. `w5_score.py` implements the complete H2-relevant T2/T3
> scoring loop (T1 label transfer and H3 tau-distance are NOT executable here)
> and passes synthetic self-tests, real-data preflight,
> a full synthetic-adapter smoke run and real-adapter engineering verification
> (§3.9). **The gated preregistered score run FINISHED at 2026-11-18 06:36 UTC
> (exit code 0, 0 errors), producing `results/w5_scores.csv` (80 rows, 0
> nulls) and `results/w5_score_summary.json`.** The compliance gate was
> satisfied beforehand: the registrant filed one consolidated OSF update,
> approved 2026-11-18 05:18:50 UTC (schema response
> `6afd34e3f6fa83248e43d68e`, only field 72-49 changed), and
> `results/w5_amendment_decision.json` records it. The summary deliberately
> carries `status: draft, not yet released` (release is a separate decision).
> **H2 has been adjudicated** (§3.10): not confirmed as a uniform null, partial
> evidence against, NOT formally falsified; `[[R4]]` is filled in the manuscript
> (§3.3, §4.1, §4.6). **W6 orthogonal validation and the W7 local release are
> complete** (§3.11, §3.12): `[[R6]]`, `[[R8]]` and `[[R7]]` are FILLED. Only
> `[[R1]]` (Table 1 licence audit) and `[[R9]]` (GitHub URL, Zenodo DOI, code
> licence, author declarations) remain placeholders. `[[R2]]`, `[[R3]]`,
> `[[R5]]` are permanent placeholders (τ never fitted).
> W4/preflight numbers are baseline calibration, W3
> numbers are a technical prototype, and smoke numbers come from synthetic
> stand-ins; none may be reported as a biological or benchmark finding.
>
> **Two preflight deviations were disclosed prospectively and are now settled
> in a filed, approved OSF update** (§3.9, `../osf-preregistration-draft.md`
> §11): only **3**
> licence-verified independent atlases exist, so leave-one-atlas-out yields 3
> distinct held-out atlases, fewer than the preregistered 5 — the registered
> rule demotes **H1 to exploratory**; and the shared latent developmental time
> axis **τ has never been fitted** (W3 is a CPU prototype only), so the H1
> macro-F1 label-transfer test and the entire **H3 τ-distance correlation
> cannot be executed**. `[[R3]]` and `[[R5]]` therefore stay placeholders and
> must not be imputed. Downloading, hashing and format auditing are not
> analysis. The OSF registration timestamp (8tzrq, 2026-11-17 10:15:47 UTC;
> model-set update 14:23:25 UTC) precedes every real-data action in this
> repository, and the model versions were pinned in `model_manifest.csv`
> before any model score existed.
>
> **Manuscript scope reconciled (2026-11-18):** the author/editor chose to
> narrow the contribution to the H2 null-result benchmark. The manuscript's
> Abstract, Introduction, Methods, Results slots, Discussion and appendices
> now mark tau, H1 label transfer and H3 tau-distance as NOT EXECUTABLE, with
> `[[R2]]`, `[[R3]]`, `[[R5]]` as permanent placeholders; `additive` is
> NOT APPLICABLE throughout. `[[R4]]` (§3.10), `[[R6]]` and `[[R8]]` (§3.11)
> have been filled; the H2 outcome is mixed rather than the predicted
> uniform null. `[[R1]]` and `[[R9]]` remain unfilled; `[[R7]]` is FILLED in
> manuscript §3.6 and `[[R6]]` / `[[R8]]` in §3.5.

## 0. Current v0.2.0 release and versioned correction

The current release contains W8/W9 post hoc diagnostics and a corrected copy
of the W5 permutation fields. It does not overwrite `results/w5_scores.csv` or
`results/w5_score_summary.json`. Constant-row training-mean predictions are
mathematically invariant under true-row permutation for the implemented DES and
PDS, so their raw permutation p-values are 1. The correction sets 18 DES and 20
PDS raw values to 1 and recomputes each original four-method BH family; no model
metric or H2 adjudication changes.

```bash
python test_embryo_vc_bench.py                    # 24 synthetic unit tests
python w5_permutation_correction.py --check       # verify corrected 80-row copy
python -c "import w5_score as w; r=w.run_self_test(); assert r['all_pass']; print(r['checks'])"
python -c "import w9_construct_validity as w; r=w.run_self_test(); assert r['all_pass']; print(r['checks'])"
python release/reproduce.py                       # frozen table/hash replay
```

Corrected outputs are `results/w5_scores_permutation_corrected_v0_2_0.csv` and
`results/w5_permutation_correction_v0_2_0.json`. W9 remains post hoc,
exploratory and descriptive, with no new p-values, BH, bootstrap or H2 change.
Cite version DOI `10.5281/zenodo.24707969` for this exact v0.2.0 archive or
concept DOI `10.5281/zenodo.24433661` for the software project.

## 1. What is implemented now

| Component | Status | Location |
|---|---|---|
| Mandatory naive baselines (no-change, training-mean; additive implemented but NOT APPLICABLE in W5, no combinatorial perturbations) | implemented + tested | `embryo_vc_bench.py` |
| MAE, DES, PDS as explicit operational definitions | implemented + tested | same |
| Permutation null, bootstrap CI, Benjamini–Hochberg | implemented + tested | same |
| T1 leave-one-atlas-out folds + leakage check | implemented + tested | same |
| T2 surrogate in-silico perturbation constructor | implemented + tested | same |
| Fold-level scorer enforcing "no model score without baselines" | implemented + tested | same |
| W1 data download / manifest / SHA256 / licence audit | **implemented + executed**: 42 rows, 27 files on disk, **27/27 pass SHA + content gate** | `w1_fetch.py`, `w1_fetch_large.py`, `w1_validate.py`, `data_manifest.csv`, `data/` |
| W1b deep content-integrity gate (HDF5 / parquet / gzip / tar / text) | **implemented + executed**, 1 corrupt 6.9 GB h5ad quarantined; **selective-resume repair completed and re-verified** (§3.7) | `w1_validate.py`, `w1_repair_large.py`, `results/w1_integrity_*`, `w1_repair_log.json` |
| W2 data-readiness audit (format, shape, ID type, hash) | **implemented + executed**: 23 files, 0 mismatches | `w2_qc.py`, `results/w2_qc_*.{json,csv}` |
| W3 scVI/scANVI latent time axis τ | **CPU feasibility verified** on a real 26,178 × 1,529 matrix; full preregistered τ run **not done** | `w3_prototype.py`, `results/w3_prototype.json` |
| W4 baseline calibration + official VCC DE-metric alignment | **executed (baseline-only)**: two preregistered baselines, official DE-type metrics, `score_agg_metrics` upstream bug worked around | `w4_baseline_calibration.py`, `results/w4_*`, §3.4 |
| W5 model-artifact freeze | **executed**: 37 artifacts pinned by repo + commit + SHA256; model inference **not run** | `w5_fetch_models.py`, `model_manifest.csv`, `results/w5_model_freeze.json`, §3.5 |
| W5 foundation-model adapters | **implemented + verified on real cells**: both preregistered models embed E-MTAB-3929 cells and return finite, deterministic embeddings and deltas; **engineering verification only; preregistered scores in §3.10** | `w5_gene_space.py`, `w5_adapters.py`, `w5_adapter_test.py`, `results/w5_adapter_test.json`, §3.8 |
| W5 H2-relevant T2/T3 scoring harness | **implemented + fully pre-verified**: synthetic self-tests pass, real-data preflight pass, synthetic-adapter smoke run (80 rows, 0 nulls, 0 errors), both real adapters verified on all 44 frozen targets; **pre-scoring state; the gated score is in §3.10** | `w5_score.py`, `results/w5_scoring_plan.json`, `results/w5_preflight.json`, `results/w5_smoke_*`, `results/w5_verify_real_adapters.json`, §3.9 |
| W5 H2-relevant T2/T3 preregistered scoring | **COMPLETED 2026-11-18 06:36 UTC; H2 ADJUDICATED** — 80 rows / 0 nulls / 0 errors, `status: draft, not yet released`; H2 = *not confirmed as a uniform null, partial evidence against, NOT formally falsified* (§3.10). `[[R4]]` FILLED in manuscript §3.3 / §4.1 / §4.6; `[[R2]]`/`[[R3]]`/`[[R5]]` permanent placeholders | `results/w5_scores.csv`, `results/w5_score_summary.json`, §3.10, OSF draft §11–12 |
| W6 orthogonal validation | **executed**: cross-atlas stratification, null/zero-anchor audit, wording audit PASS, preregistered `cell-eval --ceiling` | `w6_orthogonal.py`, `w6_ceiling.py`, `results/w6_*`, §3.11 |
| W7 local release (locks, Dockerfile, metadata, 7 source-data CSVs, replay notebook/script, FAIR self-check, SHA256 manifest) | **local artefacts COMPLETE 2026-11-18; public identifiers PENDING** — `[[R7]]` FILLED in §3.6; `[[R9]]` still unfilled | `w7_release.py`, `release/`, `results/w7_release_summary.json`, §3.12 |

## 2. Environment actually tested

Three Python contexts exist. The **base interpreter** (Python 3.13.14) has
numpy / pandas / scipy / scikit-learn / matplotlib and runs the dependency-light
core and W1/W2 scripts. The project **analysis environment** `.venv` was created
on 2026-11-17 and holds the W1–W4 stack; exact pinned versions are in
`requirements.txt` (110 lines, generated by `pip freeze`). The **isolated model
environment** `.venv-models` was created on 2026-11-18 for W5, because the
models' dependency pins conflict with `.venv` (§3.6); its lock is
`requirements-models.txt` (102 lines) with torch 2.15.0, transformers 4.46.3,
datasets 2.21.0 and safetensors 0.8.0. Both venvs must remain separate.

```
Python 3.13.14    Windows-11-10.0.26200-SP0
numpy 2.5.5       pandas 3.1.1       scipy 1.18.1      scikit-learn 1.9.1
anndata 0.13.4    scanpy 1.13.0      scvi-tools 1.5.2  torch 2.15.0+cpu
cell-eval 0.8.2   h5py 3.16.0        pyarrow 26.0.1
```

Installation notes, stated honestly:

- The default PyPI endpoint delivered **12.4 kB/s** on this machine (a 3.2 MB
  wheel took 5 min). Switching to the TUNA mirror
  (`-i https://pypi.tuna.tsinghua.edu.cn/simple`) gave **1.8–4.4 MB/s** and the
  install completed. The mirror is a download endpoint, not a different package
  set; `pip freeze` is the authoritative lock.
- `torch 2.15.0+cpu` is the CPU build. No GPU has been assessed; zero-shot
  embeddings are the default and fine-tuning is optional and must be
  cost-reported.
- Self-tests use `unittest` from the standard library.
- Foundation-model **weights are downloaded, hash-verified and version-pinned**
  (§3.5), but the models are **not yet run**. Their Python dependencies conflict
  with this `.venv` (§3.6), so inference needs a separate `.venv-models`. The
  preregistered model set must not be silently dropped (pre-registered rule).

## 3. Reproduce

```bash
cd embryo-vc-bench
python test_embryo_vc_bench.py
# 24 tests in v0.2.0, all synthetic, expected: OK
```

```python
import numpy as np
import embryo_vc_bench as b

rng = np.random.default_rng(0)
true = rng.normal(size=(8, 30))
train = rng.normal(size=(20, 30))
preds = b.all_baselines(train, true)
{name: b.score_all(p, true) for name, p in preds.items()}
```

W1 provenance (standard library only, no extra packages):

```bash
python w1_fetch.py init
python w1_fetch.py probe
python w1_fetch.py fetch                 # provenance-only metadata
python w1_fetch.py fetch --allow-data    # policy-verified expression files
python w1_fetch.py clean                # remove files no longer in the manifest
python w1_fetch.py verify               # recompute SHA256 vs manifest
python w1_fetch.py status               # licence / download summary
python w1_fetch_large.py --all          # resumable multi-GB CC0 downloads
```

W2 / W3 (W2 is stdlib-only; W3 needs `.venv`):

```bash
python w2_qc.py --max-lines 20000
./.venv/Scripts/python.exe w3_prototype.py
```

### 3.1 W1 licence gate (the binding constraint)

Every row of `data_manifest.csv` carries the six preregistered fields:
accession, version, download date, SHA256, licence status, citation requirement.

| Policy evidence (checked 2026-11-17) | Rows | Status |
|---|---|---|
| NCBI GEO SOFT + supplementary: "archives and freely distributes" + cite accession ([GEO Overview](https://www.ncbi.nlm.nih.gov/geo/info/overview.html)); exact supplementary filenames read from each Series record | 13 | `VERIFIED_POLICY` |
| EMBL-EBI BioStudies / ENA study records + deposited files: "Please include your dataset accession number..." ([About](https://www.ebi.ac.uk/biostudies/about)) | 8 | `VERIFIED_POLICY` |
| [Arc Virtual Cell Atlas](https://arcinstitute.org/tools/virtualcellatlas) official GCS + ModelScope DE parquet derived from it, under *Virtual Cell Challenge 2025*: "© 2025. This work is openly licensed via CC0 1.0" | 8 | `VERIFIED_CC0` — explicit public-domain dedication; CC0 also covers derivative DE tables |
| KI curated mirror — no licence statement on the download page | 13 | `UNVERIFIED`, blocked |

The two ModelScope DE parquet files carry platform metadata `License: other`;
the governing dedication is the **upstream CC0 1.0** statement, which permits
redistribution and derivative tables. Both the platform value and the upstream
quote are recorded in `data_manifest.csv` for transparency.

Consequences, applied by code rather than by promise:

- Third-party mirrors are **deliberately bypassed**; expression files come from
  the official GEO / BioStudies endpoints instead.
- Ordinary downloads are capped at 256 MiB, so `GSE36552_RAW.tar` (26.4 GB) is
  excluded. Multi-GB CC0 files (6.9 GB / 15.5 GB h5ad) are handled separately by
  `w1_fetch_large.py` with HTTP Range resume and an explicit CC0 licence check;
  the KI integrated RDS (231.6 MB) is blocked by **licence**, not by size.
- `VERIFIED_POLICY` is **citation / free-distribution evidence, not an explicit
  CC licence**. Institution-level confirmation is still required before
  submission, and the phrase must not be upgraded to "licensed" in the paper.
  `VERIFIED_CC0` is different: an explicit public-domain dedication.
- **T3 ground truth is downloaded and hash-verified**: two CC0 DE parquet tables
  (1,566,978 train rows / 472,187 validation rows; columns `target, feature,
  target_mean, ref_mean, target_ncells, ref_ncells, log2_fold_change, p_value,
  Ueffect, p_adj`). `cell-eval run -dr/--de-real` accepts exactly this input, so
  **no multi-GB h5ad is required** for the DE-level benchmark. The earlier
  ModelScope licence blocker is resolved by the upstream CC0 dedication, not by
  weakening the preregistered exclusion rule.

### 3.2 Large-file decision (not "download everything")

| File | Size | Decision | Reason |
|---|---|---|---|
| `validation/adata_Validation.h5ad` (Arc GCS, CC0) | 6.9 GB | **REPAIRED 2026-11-18**; `DOWNLOADED_DATA` (§3.7) | originally quarantined as `CORRUPT_INCOMPLETE`: full byte length + valid HDF5 magic + self-consistent SHA256, but only 44/826 chunks written and `h5py` failed. All 782 missing chunks were re-fetched; now opens as 98,927 × 18,080 with 27/27 integrity PASS. **Still optional**: DE-level T3 does not use it (§3.4) |
| `train/adata_Training.h5ad` (Arc GCS, CC0) | 15.5 GB | **not downloaded**; `REQUIRES_LARGE_FETCH` | this is a **zero-shot** benchmark: no training step; DE-level T3 uses the parquet truth tables |
| `test/adata_Test.h5ad` (Arc GCS) | 12.0 GB | excluded | held-out challenge test set; ground truth not released |
| `GSE36552_RAW.tar` | 26.4 GB | excluded | raw sequencing reads; processed count matrices are already available from official repositories |
| `GSE150578_RAW.tar` | 119.9 MB | download | late-τ anchor (gastrulating embryo), modest size |

Disk available on the project drive at decision time: **161 GB**. Size alone is
therefore not the constraint — relevance is. Downloading 42 GB of unused raw
reads would slow the "quick placeholder" timeline without adding evidence.

### 3.3 Verified `cell-eval` 0.8.2 CLI (installed and inspected 2026-11-17)

Commands below were read from `cell-eval --help` and each subcommand's `--help`
inside the installed `.venv` (cell-eval 0.8.2, scvi-tools 1.5.2, scanpy 1.13.0,
anndata 0.13.4, torch 2.15.0+cpu, Python 3.13.14). Earlier notes that mentioned
only `run` and `score` were incomplete.

```bash
cell-eval prep -i <input.h5ad> -g data/ARC_gene_names__gene_names.csv -o <out.vcc>
cell-eval baseline -a <adata> -o baseline.h5ad -O baseline_de.csv
cell-eval run -ap pred.h5ad -ar real.h5ad --profile full
cell-eval run -ar real.h5ad --ceiling          # ceiling-only: -ap omitted
cell-eval score -i <model_agg.csv> -I <baseline_agg.csv> -o baseline_diff.csv
```

Consequences for W4:

- `prep` requires the exact 18,080-gene list; `ARC_gene_names` (18,080 rows,
  hash-verified by W2) is that file and was downloaded for this reason.
- `baseline` generates the **official naive baseline**, so the framework's own
  no-change / train-mean / additive baselines can be compared against an
  official implementation rather than only against each other. This partially
  resolves the naming caveat in §4.2 and must be reported in `[[R8]]`.
- `--ceiling` works either with `-ap` (combined run) or without `-ap`
  (ceiling-only, writes no results.csv and no DE tables). The ceiling-only form
  is the correct way to quantify "data information limit" independently of any
  model.

### 3.4 W4 baseline calibration (executed, baseline-only)

```bash
./.venv/Scripts/python.exe w4_baseline_calibration.py
# -> results/w4_baseline_calibration.json, w4_framework_metrics.csv,
#    w4_official_de_metrics.csv, w4_agg_{no_change,train_mean}.csv,
#    w4_official_baseline_diff.csv, w4_alignment_map.csv, w4_run_log.txt
```

This is the executable version of "no model score without baselines" on the
preregistered CC0 VCC 2025 DE ground truth. **No foundation model was run.**
Inputs are the two hash-verified DE parquet tables plus the 18,080-gene
universe; train 1,566,978 rows / 146 perturbations, validation 472,187 rows /
44 perturbations, **0 shared perturbation targets** (held-out design, no
target-level leakage), 11,557 shared features (63.9% of the gene universe),
matrix density 0.928, absent `(target, feature)` cells filled with 0.0 and the
density reported rather than hidden.

| Baseline | Framework MAE (95% CI) | Framework DES (95% CI) | Framework PDS |
|---|---|---|---|
| `no_change` | 0.096575 (0.072233–0.123565) | 0.000000 (0–0) | 0.500000 |
| `train_mean` | 0.103321 (0.080900–0.128108) | 0.082955 (0.063636–0.103437) | 0.500000 |

Official `cell-eval` DE-type metrics (`initialize_de_comparison`, no h5ad
needed): `no_change` returned finite means for 9/11 metrics, `train_mean` for
11/11. Selected means: `overlap_at_N` 0 → 0.225016, `de_direction_match` 0 →
0.612714, `de_sig_genes_recall` 0 → 0.414133, `roc_auc` 0.500 → 0.528092,
`pr_auc` 0.269 → 0.289530. The equivalent official-normalisation comparison
(`train_mean` vs `no_change`) gives `avg_score = 0.218918`.

Caveats that are enforced in the output files, not just promised here:

- `additive` is **NOT APPLICABLE**: the VCC 2025 DE tables contain zero
  combinatorial perturbations. The absence is recorded, never imputed.
- ANNDATA_PAIR metrics (`mae`, `mae_delta`, `discrimination_score_cosine`) and
  `--ceiling` require a valid h5ad. The quarantined 6.9 GB file made them
  **UNAVAILABLE at the time of W4**; that h5ad has since been repaired and
  passes the W1b content gate (§3.7), so they are now technically computable.
  `[[R8]]` nevertheless stays a placeholder until the preregistered W4/W6 run
  is executed — no value is estimated in the meantime.
- Framework MAE/DES/PDS are **not numerically interchangeable** with official
  metrics (`w4_alignment_map.csv` documents the conceptual counterparts).
- `train_mean`'s p-values/FDR are training-derived one-sample t + BH ranking
  statistics, **not** validation labels and not a significance claim.
- `score_agg_metrics` in cell-eval 0.8.2 raises `IndexError: arrays used as
  indices must be of integer (or boolean) type` when every metric has
  `MetricBestValue.ONE` (empty `np.array([])` is float64). All DE-type metrics
  do. The identical formulas from `_score.py` were reimplemented in this script
  using the registry's own `best_value`; **site-packages was not modified** and
  both the upstream error and the equivalent result are logged in the JSON.
- Every permutation p and bootstrap CI is recorded; BH-adjusted permutation
  p-values are all 1.0 in this baseline-only calibration. These are not H2
  tests: H2 concerns model-vs-baseline, which was later run under the gated W5 score (§3.10); this W4 block stayed baseline-only.
- These are DE-level hESC-domain calibration numbers. They are **not embryo
  results**, not biological findings, and imply no functional validation.

### 3.5 W5 model-artifact freeze (executed before any model score)

```bash
python w5_fetch_models.py fetch
python w5_fetch_models.py verify   # 37/37 OK, 0 bad
python w5_fetch_models.py status
```

`model_manifest.csv` pins 37 artifacts (259.4 MB) across the two preregistered
models, each with canonical HF URL, mirror download URL, immutable commit,
byte size, SHA256, licence status and evidence URL:

| Model | Repository | Pinned commit | Licence | Checkpoint |
|---|---|---|---|---|
| scGPT | `perturblab/scgpt-human` | `571a0445d68fa48381f863ff75dd4f6d0eae3dfc` | MIT (`cardData`, official `bowang-lab/scGPT` MIT) | `best_model.pt` (205.4 MB) + `vocab.json` + `args.json` |
| Geneformer | `ctheodoris/Geneformer` | `1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5` | Apache-2.0 (`cardData`) | `Geneformer-V1-10M/model.safetensors` (41.2 MB, vocab 25,426) + Genecorpus-30M dictionaries + importable package source |

Pinning happens **before** any model score exists; `results/w5_model_freeze.json`
records the policy that changing a revision or adding a V2 checkpoint after
seeing results would be a preregistration violation requiring a timestamped OSF
update. The unlabelled `VirtualCell2025/scGPT_human` mirror and the
`wanglab/scGPT-human` repo (no licence field) were deliberately excluded. The
primary `huggingface.co` host times out on this machine, so downloads went
through `hf-mirror.com` at pinned commits; canonical URLs remain in the
manifest for portability. **Nothing here runs a model.**

### 3.6 Separate `.venv-models` (created and verified)

`pip install --dry-run scgpt==0.2.4` shows it requires `scvi-tools<1.0`
(would downgrade the main environment's 1.5.2 → 0.20.3) and pulls
`torchtext 0.6.0`, `jax`, `flax` and `scib`; Geneformer's own requirements pin
`transformers==4.46`. Installing either into `.venv` would break W1–W4
reproducibility, so a **separate `.venv-models`** was created with its own
102-line lock file `requirements-models.txt`. The main `.venv` was re-checked
afterwards and is unchanged (scvi-tools 1.5.2, cell-eval 0.8.2, torch 2.15.0).

```bash
python -m venv .venv-models
./.venv-models/Scripts/python.exe -m pip install -U \
  -i https://mirrors.aliyun.com/pypi/simple \
  "torch==2.15.0" "transformers==4.46.3" "datasets==2.21.0" \
  anndata scanpy huggingface_hub safetensors pyarrow tqdm \
  numpy pandas scipy scikit-learn
./.venv-models/Scripts/python.exe -m pip freeze > requirements-models.txt
./.venv-models/Scripts/python.exe w5_smoke_test.py
```

The TUNA mirror that worked for the W1–W4 stack returned *"from versions:
none"* for both `torch` and `transformers` on the new environment (pip 26.1.2);
the Aliyun PyPI mirror served the pinned versions and completed the install.
Both endpoints are recorded for reproducibility; the **package versions**, not
the mirror, are the authoritative lock.

`w5_smoke_test.py` confirms both pinned checkpoints can be opened by their
native readers in the isolated environment — and nothing else:

| Model | Reader | Result |
|---|---|---|
| scGPT | `torch.load(..., weights_only=True)` | `OrderedDict`, **163 tensors**, hash matches manifest; `vocab.json` has 60,697 entries |
| Geneformer | `BertForMaskedLM.from_pretrained(..., local_files_only=True)` | **10,288,722 parameters**, hidden 256 / 6 layers / 2,048 positions / vocab 25,426; gc30M dictionaries deserialise (25,426 / 40,248 / 25,424 entries) |

`results/w5_smoke_test.json` carries the full audit. **No cell was embedded, no
score computed, no model run.** The adapters are now implemented (§3.8), but
the preregistered models are still **not scored**; the next step is the T1/T2/T3
run itself, and the model set must not be silently reduced.

### 3.7 Repairing the quarantined h5ad (selective resume, not HDF5 surgery)

An HDF5 file with **missing payload bytes** cannot be fixed by `h5clear` or
`h5repack`: those address locks and layout, not absent data. The only correct
repair is to fetch the missing byte ranges and keep the chunks that are already
byte-identical to the remote object. `w1_repair_large.py` makes that reproducible
and refuses to guess:

1. **Version anchor.** `HEAD` records `Content-Length` 6,928,967,541, `ETag`
   `"-CKnE7O/MwpEDEAE="`, `x-goog-generation` `1765905029341737`,
   `Last-Modified` 2025-12-16, `x-goog-hash: crc32c=EendZg==` and
   `x-goog-component-count: 32`. The CRC32C is a *composite* checksum and is
   deliberately **not** treated as a locally comparable digest.
2. **Ledger proof.** A fixed-seed sample of 5 of the 44 completed 8 MiB chunks
   is compared byte-for-byte with fresh `Range` responses; one uncompleted
   chunk must be locally all-zero while the remote is non-zero. If either test
   fails the script aborts, rather than mixing stale and fresh bytes.
3. **Selective resume.** The quarantined payload is restored as
   `data/…h5ad.part` plus its `.part.progress` ledger; `w1_fetch_large.py`
   fetches the 782 remaining chunks with 8 parallel connections (measured
   ~2.8 MB/s aggregate, i.e. roughly 40 min for 6.56 GB).
4. **Acceptance.** The object fingerprint is re-checked after transfer — a
   changed ETag/generation invalidates the assembly — and `h5py` + AnnData
   backed read must succeed before the manifest row is promoted to
   `DOWNLOADED_DATA`. Every step is logged in `results/w1_repair_log.json`.

```bash
./.venv/Scripts/python.exe w1_repair_large.py --verify-only
./.venv/Scripts/python.exe w1_repair_large.py --workers 8
```

Use the project virtualenv: the strong HDF5 content gate needs `h5py`.

**Outcome (2026-11-18 01:31 UTC): REPAIRED.** 782 chunks fetched in 9m38s;
the finished file opens with `h5py` and AnnData backed mode at
**shape [98,927 cells × 18,080 genes]**; root keys `X / layers / obs / obsm /
obsp / uns / var / varm / varp`; local SHA256
`376f0bab27d9f22e00dfd888668d3602006d035edc182721c378f4802c77bfe1`. The remote
ETag/generation were unchanged across the transfer. Re-running `w1_validate.py`
and `w1_fetch.py verify` gives **27/27 PASS, 0 FAIL** and **27/27 hashes
match**; `data/_quarantine/` is now empty. This file remains **optional** —
the DE-level T3 benchmark is complete without it; a valid h5ad only unlocks
ANNDATA_PAIR metrics and `--ceiling`, which have **not** been computed.

### 3.8 W5 adapters: fixed gene axis and the two preregistered models

`w5_gene_space.py` defines the single axis used by every W5 computation:
**17,555 gene symbols** = intersection of Arc's 18,080 `gene_names`, scGPT's
60,697-entry vocabulary and Geneformer V1's 25,424 Ensembl tokens (mapped via
its own `gene_name_id_dict_gc30M.pkl`). Genes outside it are dropped, never
imputed. Three real atlases are projected onto it, with their real labels:

| Atlas | Cells | Labels recovered |
|---|---|---|
| E-MTAB-3929 (Petropoulos 2016) | 1,529 | developmental stage E3–E7, inferred lineage (TE/EPI/PE) from the sdrf |
| GSE66507 (Blakeley 2015) | 30 | TE / EPI / PE from column names |
| GSE136447 (Xiang 2020) | 555 | day D6–D14 from column names |

Per-atlas counts, label histograms and hashes: `results/w5_gene_space.json`.

`w5_adapters.py` implements `ModelAdapter.embed` / `predict_delta` for **both**
preregistered models, zero-shot, CPU, deterministic:

| Model | Encoder | Embedding | `predict_delta` |
|---|---|---|---|
| scGPT `perturblab/scgpt-human` @ `571a0445…` | 12-layer continuous transformer | 512-d `cell_emb` | target token → `<pad>`; `mlm_output` difference scattered onto the gene axis |
| Geneformer V1-10M `ctheodoris/Geneformer` @ `1f7fbae4…` | 6-layer BertForMaskedLM | 256-d mean-pooled hidden state | target token → `<mask>`; cell-embedding shift projected onto the model's gene-token embedding matrix |

Three engineering obstacles were solved and are disclosed in
`results/w5_protocol.json`: (i) `scgpt/__init__.py` hard-imports `torchtext`,
which has no Python 3.13 wheel — only `model.py` is loaded via namespace stubs;
(ii) the checkpoint was trained with `fast_transformer=True` (`Wqkv` tensor
names), so a pure-PyTorch `_PureTorchFlashMHA` with identical parameter names
loads all 144 transformer tensors on CPU without compiled flash-attn — the
10 unused `cls_decoder` tensors and one unused `flag_encoder` tensor are
recorded, not hidden; (iii) Geneformer's own package requires `tdigest` → a
C extension that will not build on Python 3.13, so V1 tokenization is
implemented directly from the frozen Genecorpus-30M dictionaries.

**Protocol v1 → v2 (before any model score existed).** v1 set the target gene's
binned value to 0. On real E-MTAB-3929 cells both adapters then returned an
identically zero delta, because a low/zero-expressed target outside the top-L
sequence has nothing to change. v2 ablates the target **token** (`<pad>` /
`<mask>`) and forces every target into the sequence by replacing the
lowest-expression token, keeping the gene's true value. This matches the
preregistered T2 wording *"masking a target gene"*. The failed v1 run is kept as
evidence in `results/w5_adapter_test_protocol1_FAILED.json`. Whether this
implementation-level revision requires a timestamped OSF amendment is a
decision for the author/editor and must be recorded either way.

**Scale warning (binding).** Neither adapter delta is on a log2FC scale, and the
two are not on a common scale with each other or with the CRISPRi ground truth.
DES (top-k overlap) and PDS (cosine rank) are scale-free; MAE is only
interpretable after per-perturbation z-scoring and must be labelled as such.

`w5_adapter_test.py` embeds a fixed 4-cell subset of E-MTAB-3929 and checks
shape, finiteness, non-degeneracy and determinism: **both PASS** (scGPT 512-d /
Geneformer 256-d; delta 2 × 17,555; max repeat difference 0).
`results/w5_adapter_test.json` records only SHA256 fingerprints of those
arrays, not values. This is engineering verification: **no baseline comparison,
no DES/PDS/MAE score, no permutation test, no p-value and no `[[R#]]` slot
filled**. The preregistered T1/T2/T3 scoring is still to run.

### 3.9 W5 Stage 2: the scoring harness, preflight and the compliance gate

`w5_score.py` is the single entry point for the preregistered run. It has five
modes, deliberately separated:

```
./.venv/Scripts/python.exe w5_score.py --mode self-test   # synthetic algebra only
./.venv/Scripts/python.exe w5_score.py --mode preflight   # real data, BASELINES only
./.venv/Scripts/python.exe w5_score.py --mode verify      # real adapters, no scores
./.venv/Scripts/python.exe w5_score.py --mode smoke       # synthetic adapters, whole loop
./.venv-models/Scripts/python.exe w5_score.py --mode score  # gate satisfied; produced w5_scores.csv 2026-11-18 06:36 UTC
```

**Three engineering problems solved without changing any preregistered design
value.**

1. `make_surrogate_effects` computes `np.corrcoef(x, rowvar=False)`: on the
   fixed 17,555-gene axis that would allocate a ~2.5 GB matrix (and more in
   temporaries) while only `n_target` rows are ever read. `w5_score.py`
   computes those rows directly as `corr[g, j] = (c_g · c_j)/(‖c_g‖‖c_j‖)`,
   which is algebraically identical to `np.corrcoef` (its `ddof` cancels in the
   ratio). `--mode self-test` asserts `np.allclose` against the preregistered
   core function on three synthetic matrices including a zero-variance column.
   **Consequence:** the ~2,000-gene evaluation subspace originally contemplated
   is NOT needed, so no new design decision had to be introduced.
2. The naive permutation loop recomputes top-k sets and cosine matrices B
   times. A permutation of the ROWS of the true matrix only reorders those
   objects, so `fast_permutation_pvalues` precomputes them once and reorders
   indices. `--mode self-test` asserts **bit-exact** equality with two
   `permutation_pvalue` calls from the core (same RNG, same B, same `(B+1)`
   correction).
3. Train and validation DE tables have different feature sets. Both are
   reindexed onto ONE frozen shared axis (train ∩ val DE features ∩ gene axis =
   **11,502 genes**, `results/w5_shared_features.json`). Adapter deltas live on
   the full 17,555 axis and are projected onto that axis before scoring.

**Preflight results (real data, baselines only, 44.1 s).** 146 train / 44
validation perturbations; 11,502 shared features; observed density 0.928 for
both tables (absent cells filled 0.0 and reported, never silently dropped).
T1 folds: **15 fold instances over 3 distinct held-out atlases, all
leakage-free**. A 64-cell `non-targeting` hESC control pool was exported from
the repaired 6.9 GB h5ad onto the fixed gene axis (`w5_t3_control_cells.npz`,
raw counts, 17,555/17,555 genes mapped, seed-0 deterministic draw) for T3
model input. Baseline calibration produced 40 rows; these are **not model
scores**.

**Real-adapter verification.** Both preregistered models ran
`predict_delta` on the full frozen 44-target set with 8 hESC control cells:
scGPT 44 × 17,555 in 274.9 s, Geneformer 44 × 17,555 in 136.1 s; both finite,
**44/44 non-zero rows**, determinism difference exactly 0. Only array SHA256
fingerprints are stored. No metric, no baseline comparison, no p-value.

**Synthetic-adapter smoke run.** The entire scoring loop (5 seeds × T2 folds
and T3, baselines + 2 stand-in models, projection, permutation, BH, bootstrap
CIs, summary) ran to completion with **0 errors, 80 rows, 0 nulls**. It writes
only `w5_smoke_*` outputs and never `w5_scores.csv`; the gate is untouched.

**The compliance gate (hard, in code).** `--mode score` calls `read_decision()`
and refuses to load a model unless `results/w5_amendment_decision.json` exists
with a valid `decision`, `decided_by`, `recorded_at` and `rationale` (and an OSF
`date_submitted` for the `amendment_filed` branch). Preflight surfaced four
deviations from the frozen OSF plan that make this decision substantive —
**3 < 5 independent atlases → H1 demoted to exploratory; τ never fitted → H1
macro-F1 and the whole H3 cannot be executed; `additive` NOT APPLICABLE (no
combinatorial perturbations); official `cell-eval` ANNDATA_PAIR metrics are not
applicable to adapter representation shifts**. Full register and paste-ready
OSF update text: `../osf-preregistration-draft.md` §11.

**Binding consequence.** Because τ was never fitted, `[[R3]]` and `[[R5]]`
remain placeholders and H1/H3 must not be described as supported or falsified.
Only H2 can be decided from the eventual score table. Raw MAE is always
reported separately alongside `MAE_z` (per-perturbation z-scored), DES and PDS.


### 3.10 Gated score run: audit and the H2 adjudication problem (2026-11-18)

`--mode score` started 05:23:34 UTC and finished 06:36:10 UTC (exit code 0).
Audit: **`results/w5_scores.csv` 80 rows, 0 nulls, 0 errors**; 60 T2 rows
(15 fold instances × 4 methods over 3 distinct held-out atlases) and 20 T3
rows (5 seeds × 4 methods); seeds 0–4; models scGPT and Geneformer; mandatory
baselines `no_change` and `train_mean` enforced in every block; `additive`
NOT APPLICABLE. `results/w5_score_summary.json` reports mean, SD and 2000-draw
bootstrap 95% CIs for MAE, MAE_z, DES and PDS, plus BH-adjusted permutation
p-values. Its `status` is deliberately `draft, not yet released` and its
`h2_status` now records the adjudication below. `[[R4]]` has been filled in
the manuscript; `[[R1]]`, `[[R6]]`–`[[R9]]` and the permanent
`[[R2]]`/`[[R3]]`/`[[R5]]` remain unfilled.

Aggregate result (mean; full CIs in the summary file):

| Task | Method | MAE | MAE_z | DES | PDS |
|---|---|---|---|---|---|
| T2 surrogate | no_change | 0.0746 | 0.7524 | 0.0000 | 0.5000 |
| T2 surrogate | train_mean | 0.0826 | 0.9562 | 0.0212 | 0.5000 |
| T2 surrogate | scGPT | 0.0748 | 0.8436 | 0.0525 | 0.8607 |
| T2 surrogate | Geneformer | 0.1619 | 1.0877 | 0.0015 | 0.4937 |
| T3 real DE | no_change | 0.0965 | 0.5073 | 0.0000 | 0.5000 |
| T3 real DE | train_mean | 0.1032 | 0.8202 | 0.0841 | 0.5000 |
| T3 real DE | scGPT | 0.0965 | 0.5641 | 0.0516 | 0.8538 |
| T3 real DE | Geneformer | 0.1785 | 0.9794 | 0.0109 | 0.5131 |

**Why the H2 outcome was not immediately determinable (pre-adjudication
record, retained for provenance; the recorded decision follows below).**
The frozen registration states: "*Falsification*:
any model stably outperforms the baselines on ≥2 independent datasets with
adjusted significance and effect size > δ₂ = 0.05", with DES, PDS **and** MAE
as the registered primary criteria. scGPT splits those criteria. Paired
differences versus `no_change` are +0.0525 (T2) and +0.0516 (T3) for DES,
+0.3607 and +0.3538 for PDS, both with `p_adj = 0.004` on every row — but MAE
is +0.00019 / −0.00003 (i.e. indistinguishable) and MAE_z is **worse** by
+0.0912 / +0.0568; versus `train_mean`, DES is +0.0313 on T2 but **−0.0325**
on T3. Geneformer is worse than both baselines on every metric. Two further
complications: (i) `p_perm_DES` / `p_perm_PDS` test each method's score
against a **permuted-row null**, not the model-versus-baseline contrast, so
"adjusted significance" is not literally a paired test; (ii) T2 is a surrogate built on three independent atlases but keyed to the
same 44 VCC validation target genes as T3, so whether the two tasks
constitute "≥2 independent datasets" is an interpretive call that must be
disclosed. W6 (§3.11) later verified this construction directly from the
scoring code; the adjudication reason was corrected accordingly, with no
change to the outcome.

**Stability against δ₂, checked on paired differences (bootstrap, 2000 draws).**
scGPT minus `no_change` on DES is +0.05250 with CI95 [+0.05098, +0.05424] on
T2 (wholly above 0.05) but **+0.05159 with CI95 [+0.04977, +0.05341] on T3,
whose lower bound falls below δ₂ = 0.05**; the per-instance range on T3 is
[+0.04886, +0.05455]. PDS is far above the threshold on both tasks
(+0.36071 [+0.33989, +0.38178] and +0.35381 [+0.34144, +0.36892]). Against
`train_mean`, scGPT's DES is +0.03129 [+0.02788, +0.03455] on T2 but
**−0.03250 [−0.03432, −0.03068] on T3**, i.e. on the real CRISPRi DE task its
top-k overlap is *worse* than the trivial training-mean baseline. MAE versus
`no_change` is +0.00019 [+0.00015, +0.00024] on T2 and −0.00003 on T3,
numerically negligible in both directions. Thus "stably outperforms … with
effect size > δ₂" is not uniformly satisfied even for the scale-free criteria.

Reading (a) applies the rule literally to the scale-free criteria: H2 is
**partially falsified** and must be reported under its original wording, as the
registration explicitly requires ("*If H2 is falsified (a model genuinely
wins), that outcome will be reported under the original wording and will not
be rewritten as an expected success*"). Reading (b) requires "stably
outperforms the baselines" to hold across all registered primary metrics and
against both baselines: H2 **stands as an a priori null result**. Both readings
must disclose scGPT's DES/PDS advantage, the near-zero MAE gain (which implies
the adapter delta carries directional information but almost no magnitude),
and the fact that these framework-internal metrics are not on a log2FC scale.
**ADJUDICATION RECORDED (18 November 2026, author/editor).** The mixed-outcome
reading was chosen: H2 is reported as **not confirmed as a uniform null, with
partial evidence against, and NOT formally falsified**, because T2 is a surrogate task and both tasks share the 44 VCC
validation target genes, rather than constituting ≥2 independent
perturbational datasets, and because "stably outperforms" does not hold across all registered
primary metrics or both baselines. scGPT's directional advantage and its
magnitude failure are reported with equal prominence, avoiding both selective
reporting of a null and overclaiming of a success. No post-scoring test was
added, no preregistered criterion was changed, and no third OSF update was
filed. `[[R4]]` is filled in manuscript §3.3, §4.1 and §4.6; `[[R2]]`,
`[[R3]]` and `[[R5]]` remain permanent placeholders. Recorded in
`../osf-preregistration-draft.md` §12.


### 3.11 W6 orthogonal validation (executed 18 November 2026)

**Strict boundary.** Every W6 computation is a descriptive re-stratification of
the ALREADY RELEASED preregistered score table, or an audit of artefacts that
already existed, or a preregistered model-free measurement. No model loaded,
no new model score, no new inferential test, no new p-value, no changed
criterion/metric/fold/seed/dataset. H2's adjudication is unchanged; **no third
OSF update was required**.

**Outputs** (`results/`): `w6_atlas_replication.json`,
`w6_t2_by_heldout_atlas.csv`, `w6_null_audit.json`, `w6_wording_audit.json`,
`w6_validation_table3.md`, `w6_orthogonal_summary.json`, `w6_ceiling.json`,
`w6_ceiling_out/ceiling_results.csv`, `w6_ceiling_out/agg_ceiling_results.csv`,
`w6_ceiling_smoke.json`, and the two scripts `w6_orthogonal.py` /
`w6_ceiling.py`. The manuscript's `[[R6]]` and `[[R8]]` are filled from these.

**Independent atlases / cross-platform replication.** Three licence-verified
independent atlases with three different gene-identifier systems (symbols,
Ensembl, Ensembl|SYMBOL), gene-axis coverage 0.838 / 0.941 / 0.959, all
projected onto the frozen 17,555-gene axis; 3 distinct held-out atlases,
15 fold instances, all leakage-free. Descriptive stratification of the released
T2 scores shows scGPT's DES and PDS advantage on ALL THREE held-out atlases
(DES +0.0561 / +0.0520 / +0.0493; PDS +0.368 / +0.398 / +0.316) while raw
MAE is worse than `no_change` on all three (+0.000102 / +0.000300 / +0.000170).
This is *externally replicable across independent atlases*; it does not turn T2
into an independent real perturbation dataset.

**Permutation null / exact anchors.** B = 1,000 recovered exactly from the
minimum released p (0.000999); BH across the 4-method block gives min
p_adj 0.003996. `no_change` is exactly DES = 0, PDS = 0.5 on all 20 T2/T3
instances. `w6_null_audit.json` also restates the paired direction-magnitude
deltas already reported in §3.10; no new test was added.

**Wording audit: PASS (snapshot at 2026-11-18 08:03 UTC, before the W7 landing).** 42 exact-phrase hits across four source documents, all
classified as negations, prohibited-example columns, internal audit checklists
or the preserved design-stage table; **0 unresolved assertions**; all three
permitted phrasings present in the manuscript. Note the audit deliberately does
NOT match bare "implantation" (a substring of "preimplantation"). Document
SHA256 values inside `w6_wording_audit.json` are **snapshots taken at audit
time**: the four source documents are subsequently edited to embed the audit
result, so those hashes are provenance evidence, not claims about the final
files. This is also why the manuscript cites that JSON by path only. The W7
landing changed the four documents again: the audit was deliberately **not**
re-run, because `results/w6_wording_audit.json` is one of the hash-pinned
evidence files in `results/w7_release_summary.json` cited by manuscript §3.6.
Re-run `w6_orthogonal.py --mode wording` on the **final** submission text before
submission, then re-sync Table 3 and the §3.6 hash citation.

**Preregistered `cell-eval --ceiling` (RQ4).** W4 never executed it; the
corrupt 6.9 GB h5ad blocked it then, and the W1b repair made it possible now.
Full-data ceiling is NOT executable on this host: X is CSR with 864,793,017
non-zeros (~6.9 GB) and `compute_ceiling` needs ~3x that in RAM, against 4.9 GB
available. A deterministic seed-0 subsample of the SAME registered dataset
(50 perturbations x 200 cells + 2,000 control = 11,961 cells) was used, with
source/subset SHA256 recorded. `cell-eval 0.8.2 run --ceiling --profile de
--allow-discrete --ceiling-seed 0` completed in 28 s (exit 0) and gave
Spearman-Brown-corrected official DE-type ceilings: overlap_at_N 0.523,
precision_at_N 0.541, de_direction_match 0.858, de_spearman_sig 0.969,
pr_auc 0.636, roc_auc 0.879. These bound OFFICIAL metrics at SUBSET depth
only; they are not on the framework-internal DES/PDS/MAE scale, are not a
paired comparison with the W4 DE-table baseline calibration, and adjudicate
no hypothesis.

**Factual correction (logged, outcome unchanged).** Reading `w5_score.py`
showed T2's ground truth is a surrogate constructed from three independent
atlases, NOT a VCC train/validation DE split, but T2/T3 share the same 44 VCC
validation target genes. The H2 adjudication REASON was corrected in the
manuscript, OSF draft, proposal, `w5_score_summary.json` and this README; the
adjudication OUTCOME, all scores and all preregistered criteria are unchanged.
`w5_score_summary.json` carries a `w6_factual_correction` record.

### 3.12 W7 local release (18 November 2026)

**Scope.** W7's locally completable half is done. `w7_release.py --build`
produced `release/` from already released, hash-verified artefacts only: **no
model was loaded, no preregistered score was recomputed, and no W6 generator was
re-run**. Re-running `w6_orthogonal.py --mode all` is still forbidden because
its `generated_at` field and `w6_orthogonal_summary.json` are cited by SHA256 in
manuscript §3.5.

**Artefacts (20 files indexed in `release/RELEASE_MANIFEST.json`).**

| Item | Content |
|---|---|
| `environment/requirements-main.lock.txt` | 110 pinned distributions, `pip freeze` of `.venv` |
| `environment/requirements-models.lock.txt` | 102 pinned distributions, `pip freeze` of `.venv-models` |
| `environment/environment.yml`, `Dockerfile` | Conda skeleton embedding the main lock; Linux interoperability aid, **NOT executed or CI-tested** |
| `environment/platform.json` | Windows 11 10.0.26200 / AMD64 / CPython 3.13.14 / 12 logical CPUs / 15.70 GiB RAM / no GPU |
| `figure_source_data/` | 7 CSVs + `SOURCE_INDEX.md`: the 8-row mean table, all 80 fold-level rows, paired contrasts with bootstrap CIs, cross-atlas stratification, Table 1 provenance, Table 3 validation layers and the W6 ceiling |
| `metadata.jsonld`, `CITATION.cff` | schema.org `SoftwareSourceCode` + `Dataset`; CFF 1.2.0 |
| `LICENSE.md`, `FAIR_selfcheck.md` | explicit decision placeholder (NOT a licence); FAIR = **PARTIAL**, Findable/Accessible blocked on public identifiers |
| `reproduce.py`, `reproduce.ipynb` | read-only replay of every main table and the Fig 4 source data |

`python release/reproduce.py` was executed successfully: the 8-row mean table
matched all 32 cells of the released source-data CSV, all 20 manifest SHA256
values verified, and the optional Fig 4 panel was written. No model was loaded.

**`[[R7]]` FILLED** in manuscript §3.6 with hardware, both environment locks,
seeds 0–4 / B=1000 / bootstrap 2000, the 72.6-minute scoring run
(05:23:34→06:36:10 UTC, exit 0, 0 errors), engineering timings, seven classes
of failure/omission, and the explicit statement that **no model was omitted for
computational cost** — hence no registration amendment for model omission.
Evidence: `results/w7_release_summary.json` (SHA256 `df2ceb0c56c0a724…`, full
value in manuscript §3.6). That record
deliberately contains no timestamp and no release-file hash, so filling the
pending identifiers later does not invalidate the §3.6 citation.

**Still blocked on the author (not automatable):** public GitHub URL, Zenodo
release DOI, code licence, non-academic-use statement, CRediT / Funding /
generative-AI disclosure, the COI two-way choice, and institutional
confirmation of the 21 `VERIFIED_POLICY` rows before `[[R1]]`. These remain
`[[R9]]` / `[[R1]]`. `[[R2]]`, `[[R3]]`, `[[R5]]` are permanent placeholders.
One extra pre-submission step: re-run `w6_orthogonal.py --mode wording` on the
**final** text (the W6 wording audit is a timestamped snapshot; re-running it
changes a hash-pinned evidence file, so re-sync the §3.6 citation afterwards).
After filling any identifier, run `python w7_release.py --refresh` to recompute
`RELEASE_MANIFEST.json`, then re-sync any manuscript citation of its hash.

**Compliance:** no new inferential test, no new model score, no preregistered
criterion changed, no third OSF update required. The only registration updates
remain the two approved timestamped ones (2026-11-17 14:23:25 UTC and
2026-11-18 05:18:50 UTC).

## 4. Scientific honesty rules baked into the code

1. **DES/PDS here are operational definitions, not the Arc VCC implementation.**
   W4 aligned the DE-type side against `cell-eval` 0.8.2 (§3.4); ANNDATA_PAIR
   metrics were **unavailable at W4**; a valid h5ad now exists (§3.7) but those
   metrics have **not** been computed, and no value is estimated for them. All framework-internal scores stay labelled
   "framework-internal" and must not be compared numerically with leaderboard
   values. This is stated in the module docstring, in this README, and in the
   manuscript Methods section.
2. **Baseline naming.** A baseline that predicts the mean of control cells is
   algebraically identical to no-change in delta space. To avoid a degenerate
   duplicate, `train_mean_baseline` implements the non-trivial training-set mean
   perturbation effect. W4 must state which published baseline this corresponds
   to and report both if they differ.
3. **No silent imputation.** A missing single-gene effect raises `KeyError`
   instead of being filled in; coverage must be reported.
4. **Surrogate is always a surrogate.** `make_surrogate_effects` masks a gene and
   propagates along co-expression. Every occurrence in the manuscript must read
   *surrogate in-silico perturbation, not experimental perturbation*.
5. **No model score without baselines.** `evaluate_one_fold` raises if
   `no_change` or `train_mean` is missing.
6. **Leakage is checked**, not assumed: `check_fold_leakage` verifies disjoint
   train/test index sets for every fold.

## 5. Historical W1–W7 Technology and Code checklist

This dated checklist records the original W1–W7 state. For current public IDs,
W8/W9, the permutation correction and release status, use section 0,
`RELEASE_NOTES_v0.2.0.md` and `release/FAIR_selfcheck.md`.

Frontiers requires the project link, operating system, programming language,
any restrictions on non-academic use, and recommend a metadata file using
schema.org `SoftwareSourceCode` / `Dataset` [27]. Before submission:

- [ ] GitHub repository created (public) — **project link to be added here**
- [x] Zenodo release minted — `10.5281/zenodo.24707969` (v0.2.0)
- [ ] `LICENSE` chosen (MIT assumed above; confirm with the institution)
- [x] Two byte-exact `pip freeze` locks (110 / 102 lines) plus
      `release/environment/environment.yml` and `release/environment/Dockerfile`
      (W7 complete; the Docker path is NOT executed or CI-tested on Linux)
- [x] `release/metadata.jsonld` (`SoftwareSourceCode` + `Dataset`) and
      `release/CITATION.cff` (CFF 1.2.0); v0.2.0 release status, version DOI
      `10.5281/zenodo.24707969` and concept DOI are documented in section 0
- [x] `release/reproduce.py` + `release/reproduce.ipynb`: read-only replay of
      every main table and the Fig 4 source data. **Fig 3 is NOT executable**
      (T1 label transfer needs the τ axis that was never fitted), so no
      notebook claims to reproduce it.
- [x] `data_manifest.csv`: accession, version, download date, SHA256, licence,
      citation requirement for every source (W1, 42 rows) — **institution-level
      confirmation for the 21 `VERIFIED_POLICY` rows still outstanding; the 8
      `VERIFIED_CC0` rows need no such confirmation**
- [x] `model_manifest.csv`: repo, immutable commit, canonical + mirror URL,
      per-file SHA256, licence evidence (W5, 37 artifacts, 37/37 verified)
- [x] `w1_validate.py` content-integrity gate with quarantine (W1b) — file size
      and self-consistent SHA256 alone are **not** sufficient
- [x] `w1_repair_large.py`: reproducible selective-resume repair — remote object
      fingerprint, byte-identical ledger proof, negative control, post-repair
      h5py + AnnData acceptance (§3.7); **completed 2026-11-18, 27/27 PASS**
- [x] Separate `.venv-models` with its own 102-line lock file, both pinned
      checkpoints loadability-verified (§3.6); `.venv` unchanged
- [x] `ModelAdapter` implemented for BOTH preregistered models on a fixed
      17,555-gene axis, both embedding and delta verified on real cells (§3.8)
- [x] W5 Stage 2 scoring harness built and fully pre-verified: synthetic
      self-tests, real-data preflight, real-adapter verification on all 44
      frozen targets, synthetic-adapter smoke run (§3.9)
- [x] **REGISTRANT DECISION FILED AND APPROVED**: one consolidated OSF update
      covering the four deviations in `../osf-preregistration-draft.md` §11
      (3 < 5 atlases, τ never fitted, additive N/A, official ANNDATA_PAIR
      not applicable); schema response `6afd34e3f6fa83248e43d68e`,
      2026-11-18 05:18:50 UTC, only field 72-49 changed.
      `results/w5_amendment_decision.json` records it and unlocked the gate.
- [x] Gated preregistered T2/T3 score run COMPLETED 2026-11-18 06:36 UTC
      (exit 0, 0 errors): `results/w5_scores.csv` 80 rows / 0 nulls,
      `results/w5_score_summary.json` with bootstrap 95% CIs, BH-adjusted
      permutation p-values, `status: draft, not yet released` (§3.10)
- [x] **H2 ADJUDICATION RECORDED (18 November 2026)**: mixed outcome —
      H2 = *not confirmed as a uniform null, partial evidence against, NOT
      formally falsified*; ≥2-independent-datasets premise unmet. `[[R4]]` is
      filled in manuscript §3.3 / §4.1 / §4.6 with sources, seeds and SHA256.
      No post-scoring test, no criterion change, no third OSF update (§3.10).
      **`[[R2]]`, `[[R3]]` and `[[R5]]` cannot be filled because τ was never
      fitted; H1 stays exploratory, H3 unexecutable.** W6 complete; W7
      local release complete, public identifiers pending (§3.12).
- [x] Figure source data as CSV (`release/figure_source_data/`, 7 files +
      `SOURCE_INDEX.md` with provenance, seed, protocol and SHA256)
- [x] Seed, hardware and wall-clock time log (`results/w7_release_summary.json`,
      manuscript §3.6; `[[R7]]` FILLED)
- [ ] Statement of restrictions on non-academic use (write "none" if none) —
      **AUTHOR DECISION**; see `release/LICENSE.md`

## 6. Files

```
embryo-vc-bench/
├── README.md                     this file
├── embryo_vc_bench.py            core module (baselines / metrics / protocol)
├── test_embryo_vc_bench.py       24 self-tests in v0.2.0, synthetic data only
├── w1_fetch.py                   W1 provenance, licence gate, download, SHA256
├── w1_fetch_large.py             resumable multi-GB downloader + content gate
├── w1_validate.py                W1b deep format-integrity audit + quarantine
├── w1_repair_large.py            W1b selective-resume repair + audit trail
├── w2_qc.py                      W2 format / readiness audit (stdlib only)
├── w3_prototype.py               W3 CPU feasibility check, NOT an analysis
├── w4_baseline_calibration.py    W4 baseline calibration + official DE metrics
├── w5_fetch_models.py            W5 model-artifact freeze (pin + hash + licence)
├── w5_smoke_test.py              W5 loadability check, NO inference / NO scores
├── w5_gene_space.py              fixed 17,555-gene axis + 3 atlas loaders
├── w5_adapters.py                TWO preregistered ModelAdapter implementations
├── w5_adapter_test.py            engineering verification, NO preregistered score
├── w5_score.py                   W5 Stage 2 scoring harness (5 modes; gate now satisfied)
├── data_manifest.csv             42 source rows, single source of truth
├── model_manifest.csv            37 pinned model artifacts
├── requirements.txt              W1-W4 env lock (.venv, 110 lines)
├── requirements-models.txt       W5 env lock (.venv-models, 102 lines)
├── .venv/                        W1-W4 analysis env (frozen)
├── .venv-models/                 isolated model env (transformers 4.46.3)
├── data/                         27 hash-verified source downloads
├── models/                       pinned scGPT + Geneformer weights and source
└── results/                      w1_integrity_*, w1_repair_log.json, w2_qc_*,
                                  w3_prototype.json, w4_*, w5_model_freeze.json,
                                  w5_smoke_test.json, w5_gene_space.json,
                                  w5_protocol.json, w5_adapter_test.json,
                                  w5_self_test.json, w5_scoring_plan.json,
                                  w5_shared_features.json, w5_preflight.json,
                                  w5_preflight_baseline_calibration.csv,
                                  w5_t3_control_cells.npz,
                                  w5_verify_real_adapters.json, w5_smoke_*.{csv,json}
                                  w5_scores.csv, w5_score_summary.json,
                                  w5_amendment_decision.json (gate cleared;
                                  summary still labelled draft, not released)
```

**W7 added (18 November 2026):** `release/` now contains two byte-exact
`pip freeze` locks, `environment.yml`, an untested-on-Linux `Dockerfile`,
`platform.json`, `metadata.jsonld`, `CITATION.cff`, `LICENSE.md` (decision
pending), `FAIR_selfcheck.md`, seven figure/table source-data CSVs with
`SOURCE_INDEX.md`, `reproduce.py`, `reproduce.ipynb` and
`RELEASE_MANIFEST.json`. See `release/README.md` and §3.12. `data/` contains
only source downloads; the one
content-incomplete h5ad was repaired by selective resume (§3.7), re-registered
as `DOWNLOADED_DATA`, and `data/_quarantine/` is empty. `results/` contains
audits, prototypes and **baseline-only calibration**,
not manuscript results. No intermediate or split drafts should be archived
separately.

## 7. References

Numbering follows the proposal document: [1] Ahlmann-Eltze 2025; [3] Roohani
2025 (Virtual Cell Challenge); [10]–[13] scVI / scANVI / scvi-tools / Scanpy;
[14] FAIR; [27] Frontiers article types; [29][30] VCC leaderboard and datasets.
Full GB/T 7714 entries with verified DOIs are in the proposal.
