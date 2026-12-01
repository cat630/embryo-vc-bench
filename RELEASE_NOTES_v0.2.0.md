# embryo-vc-bench v0.2.0 — release notes

**Release date:** 1 December 2026  
**Status:** public source release; Zenodo version archive resolved through the concept DOI.  
**Previous public version:** v0.1.1, DOI `10.5281/zenodo.24433733`.  
**Concept DOI:** `10.5281/zenodo.24433661` (always resolves to the latest archived version).  
**Version DOI:** assigned by Zenodo for the archived `v0.2.0` release and listed on its version page.

## Release purpose

This version releases the W9 construct-validity diagnostics and narrows the
scientific interpretation from an apparent direction–magnitude model advantage
to a target-identity and metric-implementation caution. It also corrects the
constant training-mean DES/PDS permutation implementation without rewriting the
frozen W5 evidence.

## Scientific and technical changes

- Add `w9_construct_validity.py` and its 100-row result table, summary, report
  and 14-check synthetic self-test record.
- Add self-only, no-zero-fill DES, tie-aware DES, target-excluded DES/PDS and
  forced-inclusion diagnostics.
- Preserve all 320 original W5 metric comparisons in W9 with maximum absolute
  difference 0.
- Keep T2 explicitly surrogate and T3 explicitly same-dataset transductive.
- Keep W8/W9 post hoc, exploratory and descriptive; no new p-values, BH,
  bootstrap or retrospective H2 decision are introduced by W9.
- Add exact constant-row handling to core and accelerated DES/PDS permutation
  functions.
- Add `w5_permutation_correction.py`, a corrected 80-row copy and a row-level
  audit JSON. The original W5 score/summary hashes are enforced at runtime.

## Numerical correction ledger

| Field | Changed cells | Reason |
|---|---:|---|
| `p_perm_DES` | 18 | Set every non-unit training-mean value to theoretical 1 |
| `p_perm_PDS` | 20 | Set every training-mean value to theoretical 1 |
| `p_adj_DES` | 0 | BH recomputed; no numerical change |
| `p_adj_PDS` | 1 | BH recomputed within the original four-method block |

No MAE, MAE_z, DES or PDS cell changes. No other method's raw permutation
p-value changes. H2 and W8/W9 outputs do not change.

## Validation completed locally

- Core synthetic unit tests: **24/24 passed**.
- W5 corrected core/fast permutation equivalence and constant-row checks: **PASS**.
- W9 synthetic checks: **14/14 passed**.
- Corrected CSV deterministic regeneration and audit hash check: **PASS**.
- Frozen W5 scores SHA256:
  `397ce31864631c1868a1dfb2ed7421578fb1bd6558c47b81e1b3bd8dbfbf2ed9`.
- Frozen W5 summary SHA256:
  `253104d49fc0d58d1fec2298e81b397c38946b850efecf5e26b64896e921a913`.

## Creator metadata

1. Long NGUYEN-HOANG — Fetal Medicine Centre, Tam Anh HCMC General Hospital,
   Ho Chi Minh City, Vietnam.
2. Qiao CHEN — Guangdong Provincial Fertility Hospital (Guangdong Provincial
   Reproductive Science Institute), NHC Key Laboratory of Male Reproduction and
   Genetics, Guangzhou 510600, China.
3. Mingpeng ZHAO — same Guangdong affiliation; correspondence
   `zhaomp@link.cuhk.edu.hk`.

The metadata lists these three contributors in manuscript order. Final CRediT
and manuscript approval remain author actions. ORCID identifiers for Long and
Qiao are not invented or populated. The MIT copyright-holder line remains
`Copyright (c) 2026 Mingpeng Zhao`, as confirmed for this release.

## Interpretation and citation

T2 is an atlas surrogate-truth task, not independent experimental perturbation
validation. T3 is a same-dataset transductive evaluation. W8/W9 are post hoc,
exploratory and descriptive. The release does not claim that H1 or H3 was
tested, and it does not change the preregistered H2 adjudication.

Cite the concept DOI for the software project or the version-specific DOI shown
by Zenodo for this exact release. The OSF preregistration is
`10.17605/OSF.IO/8TZRQ`. This is a code/version archive, not a journal
publication; the manuscript remains unsubmitted.
