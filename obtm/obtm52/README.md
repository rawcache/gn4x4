# D4^OBTM <= 52 (conditional): verification bundle

**Result (GLOBAL_LITERATURE_CONDITIONAL).** *If* the two conditions below hold, every position of the 4x4x4 cube
can be solved in at most **52** moves in the outer-block-turn metric (OBTM): a quarter or half turn of one outer
layer or of an outer layer together with its adjacent inner layer costs 1 (36 moves), and whole-cube rotations are free.

This is **not** an unconditional theorem. Its evidence label is `GLOBAL_LITERATURE_CONDITIONAL`. It depends on:

| Condition | What | Status in this work |
|---|---|---|
| PO-13d | Lemma 2 of Byun's preprint, under its hypotheses T, C, E, W: a certificate for a phase-1 class representative transfers to every raw state of the class | used as reported; not re-proved (TCB: REPORTED_CONDITION) |
| PO-15b | the same transfer for stage-1 word sets longer than the class depth, argued in Appendix A of the paper | argued, not in Byun's paper and not independently refereed (TCB: ARGUED_CONDITION) |
| PO-9 | T. Rokicki, H. Kociemba, M. Davidson, J. Dethridge, *The diameter of the Rubik's Cube group is twenty*, SIAM J. Discrete Math. 27(2), 2013 | cited (TCB: CITED_EXTERNAL) |

It would become `GLOBAL_CERTIFIED` only if PO-13d and PO-15b were proved and checked; nothing in this bundle does that.

Budget: max(17 + 15, 16 + 16) + 20 = 52. Stages 1+2 take at most 17 moves, and when they take exactly 17 their end
state avoids B16, the 119,610,148 stage-3 cells at the stage-3 diameter 16, so stage 3 takes at most 15; otherwise
stage 3 takes at most 16. Stage 4 is the cited 3x3x3 bound of 20. No junction lemma of any form is used, and no
stage-3 merge.

## Trusted computing base

`results/E032/obtm52_proof_tcb_audit.json` tags 16 components: 3 PROVED, 3 INDEPENDENTLY_REPRODUCED,
6 LOCAL_CERTIFIED, 1 AUDITED (SwitchShift), 1 REPORTED_CONDITION (PO-13d), 1 ARGUED_CONDITION (PO-15b),
1 CITED_EXTERNAL (PO-9). Second implementations: the stage-3 search and the B16 set (full, E017 lineage vs E016
lineage plus a coordinate map); the SS5 switch family (full, 31,278 masks); the SS6 and SwitchSafe7 families are
checked on **samples only** (350 and 200 masks: `SAMPLED`, not a full second check). Residual trust: compilers,
Python, the OS and the hardware.

## Contents

| Path | What |
|---|---|
| `src/` | C++ sources of the 20 programs (directories follow the project's sessions; transitive includes resolved by the builder) |
| `third_party/4x4x4-obtm-54-research/` | unmodified MIT-licensed r54 phase-1 index sources and their pin |
| `scripts/` | sticker model, stage-3 coordinate builder, paper and explainer generators, depth-11 production driver, release checks |
| `artifacts/` | small inputs: sticker-model tables, E016 geometry tables, the G4OBTM1 target table, anchor sets B(46,s) and B(18,s), the SS5 / SS6_complete families, the 10,000-certificate depth-11 audit sample, the production ledger |
| `results/` | verified result files of sessions E012-E032 with their manifests, and the E033 paper audits |
| `paper/` | the paper (LaTeX, compiled PDF, bibliography, template, figures) and the technical explainer (Markdown, LaTeX, PDF) |
| `zenodo_staging/` | manifest, SHA-256 list and staging script for the large artifacts |
| `RELEASE_MANIFEST.sha256` | SHA-256 of every shipped file |

## Requirements

macOS with Apple clang (the stage-3 programs include `<mach/mach.h>`), `make`, Python >= 3.9 (standard library only;
matplotlib only to redraw figures), `shasum`. Quick audit: < 8 GiB RAM, < 1 GB disk. `make ARCH=...` overrides the
default `-mcpu=native`.

## Quick verification (minutes)

    make
    bash verify_obtm52_quick.sh

What it re-checks: builds all 20 programs; re-derives the model tables from the 96-sticker model; regenerates the
stage-3 coordinate tables (SHA-256 compared) and runs the independent stage-3 search to depth 7 against the recorded
layers, with its 5/5 mutation test; re-checks psi = pi^-1 for the 20 stage-3 moves in plain Python; re-verifies the
10,000-certificate depth-11 audit sample with the hash-mode verifier (statuses compared with the record) and its
5/5 mutation test; checks that the tools refuse sigtab and Byun inputs; re-derives the composition and the label
from the recorded results; re-checks every number of the paper; re-hashes every shipped file and any staged Zenodo
file (the per-chunk certificates also against the production ledger).

What it does **not** re-check: the phase-1 table and the depth 0-10 descent, the 860,329,718 depth-11 dual
certificates (verified during production, then pruned to 1-in-100 audit samples), the residual and depth-12
certificates (their verifiers read the 3.2 GB phase-1 table), the full stage-3 searches and the switch-family
scans. Those are in the full script.

## Full re-verification

    bash verify_obtm52_full.sh              # prints the plan
    RUN_FULL=1 bash verify_obtm52_full.sh   # runs the [run] steps (needs the Zenodo archive in zenodo_staging/files/)

The [run] steps rebuild the phase-1 table and pin its SHA-256, re-run the depth 0-10 descent, verify all depth-12
certificates and all depth-11 residual certificates, and repeat the E017-lineage stage-3 search. The [plan] steps
(E016-lineage stage-3 search, B16 coordinate map, switch-family scans, depth-11 dual re-production, about 803
CPU-hours) are listed with their programs but not executed by the script. The full script has not been run end to
end from this bundle; its steps were run individually in the research sessions E015-E032.

## Large artifacts

`zenodo_staging/ZENODO_MANIFEST.json` lists the upload set (depth-11 audit samples and residual certificates of the
861 production chunks, the depth-12 certificates, anchor sets, families, switch records) with SHA-256 per file.
Stage it with `bash zenodo_staging/stage_zenodo_tarball.sh <path-to-project>`. Its `not_included` entries are hashed
references with rebuild commands, among them the 3.2 GB phase-1 table `obtm_r54_depth.nib`
(SHA-256 `28a9b10c0f5c29543b44cb75a9d6cbf7d7d36d8e68e206588d283d656b1b7002`), rebuilt by
`build/e012/r54_bt_bfs bfs obtm <threads> -1 obtm_r54_depth.nib obtm_phase1_exact.json`.

## Credit

The four-stage method is due to Shuang Chen and Tomas Rokicki; the phase-1 index (r54) to Vladislav Kuznetsov; the
certificate transport lemma and the 53-move bound to Jiwon Byun. Software and computations were produced with the
assistance of an AI coding agent (Claude, Anthropic) under the author's direction.

## Availability, license and citation

* Zenodo record of this release (paper, bundle, certificate data): https://doi.org/10.5281/zenodo.25441265
* Companion BT <= 50 release: https://doi.org/10.5281/zenodo.25182569
* Source repository: https://github.com/rawcache/gn4x4
* Author: Satchit Seth, Independent Researcher
* License: MIT for code and scripts; CC BY 4.0 for the manuscript, figures and certificate data (see LICENSE)
