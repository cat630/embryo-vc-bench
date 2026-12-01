# FAIR self-check — embryo-vc-bench v0.2.0 (1 December 2026)

**Overall: MET for the public source release; version-specific Zenodo archive
verification is recorded separately after the automated deposit.** The concept
DOI is `10.5281/zenodo.24433661`; previous public version v0.1.1 is archived as
`10.5281/zenodo.24433733`. W9 and the versioned permutation correction are
included in public source release v0.2.0. The current author list, affiliations,
correspondence and A2023001 funding statement have been supplied for the
manuscript; CRediT/final-manuscript approval and submission-system ORCID checks
remain author actions.

| Principle | Criterion | Status | Evidence |
|---|---|---|---|
| **F**indable | F1 globally unique persistent identifier | **MET** | Concept DOI `10.5281/zenodo.24433661`; OSF DOI `10.17605/OSF.IO/8TZRQ` identifies the plan; Zenodo assigns version-specific DOIs |
| **F** | F2 rich metadata | **MET** | `metadata.jsonld`, `CITATION.cff`, `.zenodo.json`, `RELEASE_MANIFEST.json` and release notes |
| **F** | F3 metadata include the identifier | **MET with scope label** | The concept DOI is explicitly labelled and is not represented as a version-specific DOI |
| **F** | F4 indexed in a searchable resource | **MET for source; ZENODO VERSION PENDING VERIFICATION** | Public GitHub release; automated Zenodo version deposit checked after publication |
| **A**ccessible | A1 standardised retrieval protocol | **MET for source** | Public HTTPS GitHub and DOI/Zenodo |
| **A** | A1.1 open, free, universal protocol | **MET** | Public HTTPS, no embargo/paywall |
| **A** | A1.2 authentication where necessary | **N/A for public outputs** | Public source data only; credentials are used only for repository maintenance |
| **A** | A2 metadata persistence | **MET for archived versions** | Zenodo metadata and in-repository JSON-LD/CFF |
| **I**nteroperable | I1 formal shared languages | **MET** | CSV, JSON, JSON-LD/schema.org, CFF 1.2.0, YAML, UTF-8 |
| **I** | I2 FAIR vocabularies | **MET** | schema.org terms, SPDX MIT, accession/PMID and DOI fields |
| **I** | I3 qualified references | **MET** | Data/model manifests, OSF relation and immutable model commits |
| **R**eusable | R1 rich provenance | **MET** | W1–W9 scripts/outputs, correction ledger, protected hashes and release manifest |
| **R** | R1.1 clear usage licence | **MET** | MIT for original project code; upstream data/model terms kept separate; non-academic restrictions `none` |
| **R** | R1.2 detailed provenance | **MET** | 320/320 W9 replication comparisons, 14/14 W9 checks, 24/24 core tests, corrected-output regeneration check |
| **R** | R1.3 domain standards | **MET** | Fixed-seed preregistered protocol, mandatory baselines, OSF registration, explicit post hoc boundaries |

## Frontiers Technology and Code items

| Requirement | Status | Where |
|---|---|---|
| Project link | **MET** | https://github.com/cat630/embryo-vc-bench |
| Operating system | **MET** | `environment/platform.json`; Windows 11 / CPython 3.13.14; Linux Docker path untested |
| Programming language | **MET** | Python 3.13.14 |
| Non-academic-use restrictions | **MET** | `none` in `LICENSE.md` and metadata |
| SoftwareSourceCode / Dataset metadata | **MET** | `metadata.jsonld`; included in v0.2.0 |
| Frozen-table replay and synthetic checks | **MET** | `reproduce.py`, `reproduce.ipynb`, W5/W9 commands in `release/README.md` |
| Versioned numerical correction | **MET** | `w5_permutation_correction.py`, corrected 80-row CSV and audit JSON |
| Full third-party model re-scoring | **PARTIAL** | Documented and pinned, but computationally expensive; not part of dependency-light replay |
| Data-accession statement | **MET with conservative wording** | Public-distribution/reuse evidence is not described as institutional legal clearance |
| COI and AI disclosure | **DRAFT COMPLETE** | Topic-editor recusal and WorkBuddy/Kimi disclosure included; author approval pending |
| Author/affiliation/correspondence/funding fields | **POPULATED; APPROVAL PENDING** | Three-author metadata and A2023001 statement supplied; no ORCID invented |
| W9/correction public source archive | **MET; ZENODO VERSION PENDING VERIFICATION** | GitHub v0.2.0; version-specific Zenodo DOI verified after automated deposit |

## Limitations of this self-check

- The Docker/Linux path has not been executed; all published numbers were
  produced on Windows 11 / CPython 3.13.14.
- Replay does not reload foundation models or recompute preregistered scores.
- Historical W6 wording-audit hashes apply only to their original snapshots.
- W8/W9 are post hoc, exploratory and descriptive; they do not change W5 or H2.
- The v0.2.0 correction changes only permutation p-value fields in a separate
  output. The frozen W5 files remain byte-identical and are hash-enforced.
