# MIT Licence — embryo-vc-bench

**SPDX identifier:** `MIT`
**Restrictions on non-academic use: none.** The authors impose no additional
field-of-use restriction beyond the MIT terms below; commercial and
non-academic reuse are permitted under those terms.

> The manuscript/creator metadata lists Long NGUYEN-HOANG, Qiao CHEN and
> Mingpeng ZHAO. The copyright-holder line below was confirmed for this public
> release and remains unchanged from the previous public version.

---

MIT License

Copyright (c) 2026 Mingpeng Zhao

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

---

## Upstream licences are separate and must NOT be overridden

The MIT licence above applies only to the original source code and
documentation written for this repository. It does not relicense the data or
the model weights:

| Manifest | Rows | Verified | Excluded / pending |
|---|---|---|---|
| `data_manifest.csv` | 42 | 8 `VERIFIED_CC0`, 21 `VERIFIED_POLICY` | 13 `UNVERIFIED` → `BLOCKED_LICENCE`, excluded from analysis |
| `model_manifest.csv` | 37 | 4 `VERIFIED_MIT`, 33 `VERIFIED_APACHE2` | 0 excluded |

The **21 `VERIFIED_POLICY`** rows in `data_manifest.csv` were checked against
the primary repository's stated public-distribution/reuse policy. They do not
constitute institutional legal clearance. The revised manuscript therefore uses
conservative public-distribution/reuse-evidence wording in Table 1 and does not
claim that institutional confirmation has been obtained.

One licence-unclear mirror was excluded from the model set: the
`VirtualCell2025/scGPT_human` image carried no licence declaration. The
frozen set instead uses `perturblab/scgpt-human` (MIT) and
`ctheodoris/Geneformer` (Apache-2.0), each pinned to an immutable commit with
per-file SHA256 in `model_manifest.csv`.

## AI-assistance disclosure

Frontiers requires generative-AI use in writing or code development to be
disclosed in the manuscript. The revised working manuscript now includes a
draft disclosure naming WorkBuddy 5.11.3, its source/provider, Kimi-K3.1-Pro,
the purposes of use, and verification responsibilities. The authors must review
and approve that statement before submission.

## Frozen evidence snapshot

`results/w7_release_summary.json` is a byte-frozen 18 November 2026 historical
record. Its `pending_author_actions` checklist describes that date only and is
deliberately not rewritten. The current manuscript no longer cites its hash;
current status is documented in `release/README.md`.
