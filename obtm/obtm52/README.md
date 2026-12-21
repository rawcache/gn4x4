# D4^OBTM <= 52: verification bundle

**Result (GLOBAL_CERTIFIED).** Every position of the 4x4x4 cube can be solved in at most **52** moves in the
outer-block-turn metric (OBTM): a quarter or half turn of one outer layer or of an outer layer together with its
adjacent inner layer costs 1 (36 moves), and whole-cube rotations are free.

This is an author-reported, computer-assisted proof. In the author's classification its evidence label is
`GLOBAL_CERTIFIED`, the standard of the companion BT <= 50 bound (independent reproduction and peer review remain open
and are invited): the composition is complete, every component check passes, no component is a reported or
argued condition, and the only external input is cited:

| Item | What | Status in this work |
|---|---|---|
| PO-9 | T. Rokicki, H. Kociemba, M. Davidson, J. Dethridge, *The diameter of the Rubik's Cube group is twenty*, SIAM J. Discrete Math. 27(2), 2013 | cited (TCB: CITED_EXTERNAL); the only external input |
| PO-13d | class transport (the role of Lemma 2 of Byun's preprint): a certificate for a phase-1 class representative transfers to every raw state of the class | PROVED (E034, Theorem T1 and Corollary T1.1; TCB O13) |
| PO-15b | the same transfer for stage-1 words longer than the class depth | PROVED (E034, Corollary T1.2; TCB O14) |
| SwitchShift | the key of the end of a second legal cut, used by the B16-safe families | PROVED (E034, Lemma SS; TCB O7) |

An earlier version of this bundle (E033) was `GLOBAL_LITERATURE_CONDITIONAL` on PO-13d and PO-15b; its certificate is kept
as a record in `results/E032/`. The proofs are in Section "Class transport" and Appendices A and B of the
paper; their finite hypotheses (facts F1-F19) are checked exhaustively by two programs that share no code:
`scripts/e034_transport_check.py` (records `results/E034/obtm_transport_check.json` and
`results/E034/e3_r_d4h_invariance.json`) and, since E035, the clean-room `scripts/e035_indep_transport_check.py`
(standard library only; record `results/E035/indep_transport_check.json`, which agrees with both E034 records on every
compared field). The transport map T_k(X) = H^-1 X g is a cost-preserving bijection of the labelled cube group
(conjugation by H in {id, mu} followed by right translation by a rotation), not a group automorphism. Appendix C of
the paper proves Bridges 1 and 2 from the 96-sticker model (finite facts F20-F26, `results/E035/bridge_facts.json`), so
the paper is self-contained apart from the cited PO-9. The proofs are the author's and have not been independently
reviewed; review and reproduction are invited.

Budget: max(17 + 15, 16 + 16) + 20 = 52. Stages 1+2 take at most 17 moves, and when they take exactly 17 their end
state avoids B16, the 119,610,148 stage-3 cells at the stage-3 diameter 16, so stage 3 takes at most 15; otherwise
stage 3 takes at most 16. Stage 4 is the cited 3x3x3 bound of 20. No junction lemma of any form is used, and no
stage-3 merge.

## Trusted computing base

`results/E036/obtm52_proof_tcb_audit.json` (E036; the E034 and E035 audits are kept as records) tags 17 components:
6 PROVED (including PO-13d, PO-15b and SwitchShift), 6 INDEPENDENTLY_REPRODUCED (O1, O3, O11, O15 and, since E036,
O4 and O6), 4 LOCAL_CERTIFIED (O2, O5, O8, O9), 1 CITED_EXTERNAL (PO-9). No second-implementation check is SAMPLED and
no computed result is checked by one program only. Second implementations: the stage-3 search and the B16 set (full, E017
lineage vs E016 lineage plus a coordinate map); the OBTM36 stage-2 tables (full: the clean-room generator
`build/e036/indep_obtm36_stage2` reproduces all 48 layer files, layers 0-7 of six codes, bit for bit; record
`results/E036/indep_stage2_obtm36.json`); the switch-safe verdicts (full: SS5 in E032, and in E036 every admitted
layer-6 mask of SS6_complete and every SwitchSafe_7 mask used by the depth-1 closures, `results/E036/indep_switch_complete.json`);
the Appendix C facts F20-F26 (two programs each; F23-F26 by `scripts/e035_bridge_facts.py` and the clean-room
`scripts/e036_indep_bridge_facts.py`). The LOCAL_CERTIFIED components are exhaustive production runs whose every output is
re-checked by an independent checker. Residual trust: those production runs with their checkers, the author's
unreviewed proofs, compilers, Python, the OS and the hardware.

## Contents

| Path | What |
|---|---|
| `src/` | C++ sources of the 21 programs (directories follow the project's sessions; transitive includes resolved by the builder) |
| `third_party/4x4x4-obtm-54-research/` | unmodified MIT-licensed r54 phase-1 index sources and their pin |
| `scripts/` | sticker model, stage-3 coordinate builder, E034 transport check and TCB audit, E035 clean-room transport checker and Appendix C facts, E036 clean-room Appendix C checker, stage-2 comparison, switch scope / shard / collect scripts, end-to-end test and TCB audit, paper and explainer generators, depth-11 production driver, release checks |
| `artifacts/` | small inputs: sticker-model tables, E016 geometry tables, the G4OBTM1 target table, the TPR move table read by the clean-room stage-2 generator, anchor sets B(46,s) and B(18,s), the stage-2 families read by the E034 transport check (OBTM36 Good_0..7, SafeGood6, SwitchSafe6, SS6full, SS6_complete, SS5), the 10,000-certificate depth-11 audit sample, the production ledger |
| `results/` | verified result files of sessions E012-E032 with their manifests (E032 holds the earlier conditional certificate as a record), the E034 transport check, TCB audit and certificate, the E035 records (clean-room transport check, Appendix C facts, TCB audit and certificate, negative tests, Linux-portability audit, paper audits) and the E036 records (clean-room stage 2 and Appendix C checker, complete switch re-check, hardened full-data runs, end-to-end test, current TCB audit and certificate, paper audits) |
| `ci/verify-obtm52.yml` | GitHub Actions workflow: Linux (GCC, Clang) and macOS (Apple Clang): compile, manifest, negative tests, both transport checkers, quick verification |
| `paper/` | the paper (LaTeX, compiled PDF, bibliography, template, figures) and the technical explainer (Markdown, LaTeX, PDF) |
| `zenodo_staging/` | manifest, SHA-256 list and staging script for the large artifacts |
| `RELEASE_MANIFEST.sha256` | SHA-256 of every shipped file |

## Requirements

Linux (GCC or Clang) or macOS (Apple Clang), C++20, `make`, Python >= 3.9 (standard library only; matplotlib only
to redraw figures), `sha256sum` or `shasum`. Every macOS-only call in the shipped sources (`<mach/mach.h>`, QoS,
`F_NOCACHE`, `<sys/mount.h>`, task memory info) is guarded by `#ifdef __APPLE__` with a POSIX fallback;
`scripts/e035_portability_lint.py` checks this (records `results/E035/linux_portability_audit.json` and
`results/E036/linux_portability_audit.json`). The Makefile detects the OS and CPU (`-march=native` on x86_64,
`-mcpu=native` on arm64 / aarch64); override with `make CXX=g++`, `make CXX=clang++` or `make ARCH=` (portable build).
Quick audit: < 8 GiB RAM, < 1 GB disk.

## Quick verification (minutes)

    make
    bash verify_obtm52_quick.sh

What it re-checks: builds all 21 programs; re-derives the model tables from the 96-sticker model; regenerates the
stage-3 coordinate tables (SHA-256 compared) and runs the independent stage-3 search to depth 7 against the recorded
layers, with its 5/5 mutation test; re-checks psi = pi^-1 for the 20 stage-3 moves in plain Python; re-verifies the
10,000-certificate depth-11 audit sample with the hash-mode verifier (statuses compared with the record) and its
5/5 mutation test; checks that the tools refuse sigtab and Byun inputs; runs the negative tests (the verifiers must
exit nonzero on missing, truncated, duplicated or corrupted input, including d12_cert_verify); re-runs both transport
checkers (E034 and the clean-room E035 one, each compared field by field with its record), the Appendix C facts
(both programs), the clean-room OBTM36 stage-2 generator (48/48 files bit for bit) and the E035 and E036 TCB audits
(label GLOBAL_CERTIFIED, E036: 6 / 6 / 4 / 1, 0 SAMPLED); re-derives the composition and the label from the recorded results; re-checks every number of the paper; re-hashes every shipped file and any staged Zenodo
file (the per-chunk certificates also against the production ledger). The Zenodo step runs in `--mode quick`: it
discloses how many of the 2,943 archived files are not staged and were therefore not checked. After staging the
archive, `python3 -I scripts/rel_quick_checks.py zenodo out --mode archive` hard-fails unless every one of the 2,943
files is present and matches its SHA-256.

What it does **not** re-check: the phase-1 table and the depth 0-10 descent, the 860,329,718 depth-11 dual
certificates (verified during production, then pruned to 1-in-100 audit samples), the residual and depth-12
certificates (their verifiers read the 3.2 GB phase-1 table), the full stage-3 searches and the switch-family
scans. Those are in the full script.

## Full re-verification

    bash verify_obtm52_full.sh                              # prints the stages
    bash verify_obtm52_full.sh --run --skip-heavy           # light stages only (minutes)
    bash verify_obtm52_full.sh --run                        # every stage (days; needs the Zenodo archive staged)
    bash verify_obtm52_full.sh --run --stages phase1,descent,d12,d11

Stages: `preflight` (disk, RAM, compiler, Python, SHA-256 tool, writable temp), `build`, `model`, `transport` (both
transport checkers, Appendix C facts, E036 stage-2 generator, E035 and E036 TCB audits, composition), `negative`, and the heavy stages `anchors`
(b46_indep_enum and bset_indep_enum re-enumerate B(46,s) and B(18,s), SHA-256 pinned), `phase1` (6,902,491,710 classes,
331,292,911,950 raw, SHA-256 pinned), `descent` (6,042,144,518 classes at depths 1-10, 0 missing descents), `d12`
(17,470 classes; 0 missing / extra / duplicate / rejected), `d11` (860,329,718 = 860,058,474 dual + 271,244 residual),
`stage3` (440,974,716,000 cells, 7,041,323,520,000 raw; B16 119,610,148 cells, 1,909,413,996 raw), `s3e016` (the
same search in the E016 lineage), `b16xmap` (the two B16 sets are equal), `switch` (SS5 complete; needs
`--switch-inputs`) and `d11prod` (depth-11 re-production, about 803 CPU-hours; needs `--reach678`). Every stage
asserts its exact counts, statuses and pinned hashes; a missing input fails the stage; `verify_obtm52_full: PASS` is
printed only after every selected stage passed. The full script has not been run end to end from this bundle; its
stages were run individually in the research sessions E015-E032; E036 re-ran `descent`, `d12`, the B(18,s) part of
`anchors` and `stage3` with the current binaries, and the complete SS6_complete / SwitchSafe_7 switch re-check
(354,530 masks, 97.5 CPU-hours on two machines, `scripts/e036_switch_prep.py`, `e036_switch_shards.py`, `e036_switch_collect.py`; inputs from the
research repository).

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

* Zenodo concept DOI (all versions; resolves to the latest): https://doi.org/10.5281/zenodo.25441264
* Zenodo record of version 1 (paper, bundle, certificate data): https://doi.org/10.5281/zenodo.25441265
* Companion BT <= 50 release: https://doi.org/10.5281/zenodo.25182569
* Source repository: https://github.com/rawcache/gn4x4
* Author: Satchit Seth, Independent Researcher
* License: MIT for code and scripts; CC BY 4.0 for the manuscript, figures and certificate data (see LICENSE)
