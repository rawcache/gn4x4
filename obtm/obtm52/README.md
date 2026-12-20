# D4^OBTM <= 52: verification bundle

**Result (GLOBAL_CERTIFIED).** Every position of the 4x4x4 cube can be solved in at most **52** moves in the
outer-block-turn metric (OBTM): a quarter or half turn of one outer layer or of an outer layer together with its
adjacent inner layer costs 1 (36 moves), and whole-cube rotations are free.

This is an author-reported, computer-assisted proof. Its evidence label is `GLOBAL_CERTIFIED`, the standard of the
companion BT <= 50 bound: the composition is complete, every component check passes, no component is a reported or
argued condition, and the only external input is cited:

| Item | What | Status in this work |
|---|---|---|
| PO-9 | T. Rokicki, H. Kociemba, M. Davidson, J. Dethridge, *The diameter of the Rubik's Cube group is twenty*, SIAM J. Discrete Math. 27(2), 2013 | cited (TCB: CITED_EXTERNAL); the only external input |
| PO-13d | class transport (the role of Lemma 2 of Byun's preprint): a certificate for a phase-1 class representative transfers to every raw state of the class | PROVED (E034, Theorem T1 and Corollary T1.1; TCB O13) |
| PO-15b | the same transfer for stage-1 words longer than the class depth | PROVED (E034, Corollary T1.2; TCB O14) |
| SwitchShift | the key of the end of a second legal cut, used by the B16-safe families | PROVED (E034, Lemma SS; TCB O7) |

An earlier version of this bundle (E033) was `GLOBAL_LITERATURE_CONDITIONAL` on PO-13d and PO-15b; its certificate is kept
as a record in `results/E032/`. The proofs are in Section "Class transport" and Appendices A and B of the
paper; their finite hypotheses (facts F1-F19) are checked exhaustively by `scripts/e034_transport_check.py`, whose
records are `results/E034/obtm_transport_check.json` and `results/E034/e3_r_d4h_invariance.json`. The proofs are the
author's and have not been independently reviewed; review and reproduction are invited.

Budget: max(17 + 15, 16 + 16) + 20 = 52. Stages 1+2 take at most 17 moves, and when they take exactly 17 their end
state avoids B16, the 119,610,148 stage-3 cells at the stage-3 diameter 16, so stage 3 takes at most 15; otherwise
stage 3 takes at most 16. Stage 4 is the cited 3x3x3 bound of 20. No junction lemma of any form is used, and no
stage-3 merge.

## Trusted computing base

`results/E034/obtm52_proof_tcb_audit.json` tags 17 components: 6 PROVED (including PO-13d, PO-15b and SwitchShift),
3 INDEPENDENTLY_REPRODUCED, 7 LOCAL_CERTIFIED (including O15, the E034 finite checks), 1 CITED_EXTERNAL (PO-9).
Second implementations: the stage-3 search and the B16 set (full, E017 lineage vs E016 lineage plus a coordinate map);
the SS5 switch family (full, 31,278 masks); the SS6 and SwitchSafe7 families are checked on **samples only** (350 and
200 masks: `SAMPLED`, not a full second check); layer 7 of the OBTM36 stage-2 tables has **no** second implementation;
the E034 finite facts are checked by one program. Residual trust: those single or sampled implementations, the
author's unreviewed proofs, compilers, Python, the OS and the hardware.

## Contents

| Path | What |
|---|---|
| `src/` | C++ sources of the 20 programs (directories follow the project's sessions; transitive includes resolved by the builder) |
| `third_party/4x4x4-obtm-54-research/` | unmodified MIT-licensed r54 phase-1 index sources and their pin |
| `scripts/` | sticker model, stage-3 coordinate builder, E034 transport check and TCB audit, paper and explainer generators, depth-11 production driver, release checks |
| `artifacts/` | small inputs: sticker-model tables, E016 geometry tables, the G4OBTM1 target table, anchor sets B(46,s) and B(18,s), the stage-2 families read by the E034 transport check (OBTM36 Good_0..7, SafeGood6, SwitchSafe6, SS6full, SS6_complete, SS5), the 10,000-certificate depth-11 audit sample, the production ledger |
| `results/` | verified result files of sessions E012-E032 with their manifests (E032 holds the earlier conditional certificate as a record), and the E034 transport check, TCB audit, global certificate and paper audits |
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
5/5 mutation test; checks that the tools refuse sigtab and Byun inputs; re-runs the exhaustive E034 checks of the
finite facts of the transport theorem (compared field by field with the record) and the TCB audit (label
GLOBAL_CERTIFIED); re-derives the composition and the label from the recorded results; re-checks every number of the paper; re-hashes every shipped file and any staged Zenodo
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
end from this bundle; its steps were run individually in the research sessions E015-E032 (E034 adds no long step).

## Large artifacts

`zenodo_staging/ZENODO_MANIFEST.json` lists the upload set (depth-11 audit samples and residual certificates of the
861 production chunks, the depth-12 certificates, anchor sets, families, switch records) with SHA-256 per file.
Stage it with `bash zenodo_staging/stage_zenodo_tarball.sh <path-to-project>`. Its `not_included` entries are hashed
references with rebuild commands, among them the 3.2 GB phase-1 table `obtm_r54_depth.nib`
(SHA-256 `28a9b10c0f5c29543b44cb75a9d6cbf7d7d36d8e68e206588d283d656b1b7002`), rebuilt by
`build/e012/r54_bt_bfs bfs obtm <threads> -1 obtm_r54_depth.nib obtm_phase1_exact.json`.

## Credit

The four-stage method is due to Shuang Chen and Tomas Rokicki; the phase-1 index (r54) to Vladislav Kuznetsov; the
certificate transport lemma (replaced here by Theorem T1) and the 53-move bound to Jiwon Byun. Software and computations were produced with the
assistance of an AI coding agent (Claude, Anthropic) under the author's direction.

## Availability, license and citation

* Zenodo record of this release (paper, bundle, certificate data): https://doi.org/10.5281/zenodo.25441265
* Companion BT <= 50 release: https://doi.org/10.5281/zenodo.25182569
* Source repository: https://github.com/rawcache/gn4x4
* Author: Satchit Seth, Independent Researcher
* License: MIT for code and scripts; CC BY 4.0 for the manuscript, figures and certificate data (see LICENSE)
