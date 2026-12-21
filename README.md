# 4×4×4 Rubik’s Cube Upper Bounds (Project G4)

Computer-assisted upper-bound proofs and reproducible verification bundles for the 4×4×4 Rubik’s Cube (positions modulo whole-cube rotation). Both bounds cite only the 3×3×3 diameter-20 theorem of Rokicki, Kociemba, Davidson, and Dethridge (2013, `PO-9`).

| Metric | Upper bound | Status | Paper | Verification bundle | Zenodo archive | Release tag |
|---|---:|---|---|---|---|---|
| **OBTM** (outer block turns) | **52** | `GLOBAL_CERTIFIED` (cites only PO-9) | [Paper PDF](obtm/obtm52/paper/obtm52_paper.pdf) · [Explainer PDF](obtm/obtm52/paper/explainer/obtm52_explainer.pdf) | [`obtm/obtm52/`](obtm/obtm52/README.md) | [10.5281/zenodo.25441264](https://doi.org/10.5281/zenodo.25441264) | [`obtm52-v2.1`](https://github.com/rawcache/gn4x4/releases/tag/obtm52-v2.1) |
| **BT** (block turns) | **50** | Author-reported proof (cites only PO-9) | [Revised PDF](bt/bt50/paper/bt50_paper.pdf) | [`bt/bt50/`](bt/bt50/README.md) | [10.5281/zenodo.25182569](https://doi.org/10.5281/zenodo.25182569) | [`bt50-v1.0`](https://github.com/rawcache/gn4x4/releases/tag/bt50-v1.0) |

---

## OBTM ≤ 52 (Outer Block Turn Metric)

[**Read the paper (PDF, 35 pp.)**](obtm/obtm52/paper/obtm52_paper.pdf) · [**Accessible explainer (PDF, 8 pp.)**](obtm/obtm52/paper/explainer/obtm52_explainer.pdf) · [Manuscript source](obtm/obtm52/paper/obtm52_paper.tex) · [Verification guide](obtm/obtm52/README.md) · [Zenodo archive](https://doi.org/10.5281/zenodo.25441264)

**Research status** · `GLOBAL_CERTIFIED` (author-reported computer-assisted proof; independent review and reproduction are invited). Every position of the 4×4×4 cube can be solved in **at most 52 outer block turns**, citing only the 3×3×3 diameter-20 theorem (`PO-9`). Class transport for all 48 symmetries and all word lengths (discharging the earlier `PO-13d` and `PO-15b` conditions), $D_{4h}$-invariance of the stage-3 sets, and the `SwitchShift` rule are proved in the paper with exhaustive checks of all finite hypotheses. No OBTM junction lemma is used.

The four-stage budget is $\max(17+15, 16+16) + 20 = 52$: every one of the 6,902,491,710 phase-1 symmetry classes closes at stage-1+2 length at most 17, ending outside the stage-3 depth-16 set $B_{16}$ (119,610,148 cells / 1,909,413,996 raw states) whenever the length is 17.

**Trusted computing base (E036, `obtm52-v2.1`)** · 6 `PROVED`, 6 `INDEPENDENTLY_REPRODUCED`, 4 `LOCAL_CERTIFIED`, 1 `CITED_EXTERNAL` (PO-9), with **0 `SAMPLED`** second-implementation checks and **0 single-implementation components**. A clean-room generator reproduces every OBTM36 stage-2 table (layers 0–7, six codes) bit for bit; a second program re-checks every load-bearing switch-safe verdict (31,278 masks of $SS_5$ plus 354,530 layer-6/7 masks, 0 mismatches, 4,425,520 layer-6/7 witnesses replayed); and two programs that share no code check every finite fact of the paper's appendices. The four `LOCAL_CERTIFIED` components are exhaustive production runs, each re-checked in full by an independent checker. See [`results/E036/`](obtm/obtm52/results/E036/) and the TCB audit `obtm52_proof_tcb_audit.json` there.

Quick audit (macOS or Linux, ~3 minutes):

```bash
cd obtm/obtm52
bash verify_obtm52_quick.sh
```

Computations consumed 1,103.2 CPU-hours across sessions E015–E036 on a 10-core Apple M4 Mac mini (32 GiB RAM), with 11 of the 17 E036 switch-verification shards on a 12-core Apple M4 Pro MacBook Pro (24 GiB RAM). Code and scripts are MIT-licensed; manuscripts, figures, and certificate data are CC BY 4.0.

---

## BT ≤ 50 (Block-Turn Upper Bound)

[**Read the revised paper (PDF)**](bt/bt50/paper/bt50_paper.pdf) · [Original preprint (Zenodo)](https://zenodo.org/records/25182569) · [Revised manuscript source](bt/bt50/paper/bt50_paper.tex) · [Verification guide](bt/bt50/README.md) · [Computational artifacts](https://github.com/rawcache/gn4x4/releases/tag/bt50-v1.0)

**Research status** · Author-reported computer-assisted proof. Independent full reproduction is invited.
This revision clarifies the parity conditions in Sections 7 and 8 and updates the verification software.
The archived paper and original computation logs remain unchanged.

The claim is that every legal scramble can be solved in **at most 50 block turns**.
The exact worst-case distance, often called God’s Number, remains open.
A block turn moves any contiguous set of parallel layers by a quarter or half turn.
Whole-cube rotations are free. The outer block turn metric (OBTM) counts moves differently.

### Where the move is saved (BT ≤ 50)

The first two stages use at most 16 turns, improving the previous 17-turn budget.
For phase-1 depths through 9, the second stage can use 7 turns. At depth 10,
the proof uses a separate certificate for each of the 2,113,678 deepest classes
to show that 6 more turns suffice.

| Part of the argument | Turn budget |
|---|---:|
| Reach the stage-3 domain | 16 |
| Pair edges and solve centres with the required parity | 14 when the first part uses 16 |
| Solve the resulting legal 3×3×3 | 20 |

With 15 or fewer turns spent in the first part, stage 3 can use 15.
When all 16 are needed, the junction argument rewrites the last turns to avoid the 56 stage-3 maxima.
Both cases give a total of at most 50.

### Check BT ≤ 50

```bash
cd bt/bt50
bash verify_bt50_quick.sh
```

The quick audit includes two parity regressions, recomputation of stage-2 tables,
a stage-3 search through depth 7 and all 42,336 junction cases.
The full run needs about 170 GiB of free disk space and 24 GiB of RAM.
See the [full reproduction instructions](bt/bt50/README.md#full-verification) for those steps.
The original BT computations used a 10-core M4 Mac mini with 32 GiB of memory and consumed 38.2 CPU-hours.
To report a reproduction, include the commit, platform, compiler, checks run and any discrepancies.
The preprints describe the use of Claude in software development, computations and drafting.
