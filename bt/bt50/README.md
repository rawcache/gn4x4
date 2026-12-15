# D4^BT <= 50: clean-room verification bundle

[Revised paper (PDF)](paper/bt50_paper.pdf) · [Original preprint](https://zenodo.org/records/25182569) · [LaTeX source](paper/bt50_paper.tex)

**Theorem.** Every position of the 4x4x4 cube can be solved in at most **50** moves in the block-turn metric (BT):
a quarter or half turn of any contiguous block of parallel layers costs 1, whole-cube rotations are free.

**Condition.** The proof cites exactly one external result: T. Rokicki, H. Kociemba, M. Davidson, J. Dethridge,
*The diameter of the Rubik's Cube group is twenty*, SIAM J. Discrete Math. 27(2), 2013 (every 3x3x3 position in at
most 20 face turns). Everything else is proved in `paper/bt50_paper.tex` or computed by two implementations that
share no search, dynamic-programming or indexing code.

Proof budget: 16 (stages 1+2) + 14 (stage 3 after the junction lemma) + 20 (stage 4, cited) = 50.

## Trusted computing base

`results/E017/proof_tcb_audit.json` tags the 15 components: 6 PROVED, 8 INDEPENDENTLY_REPRODUCED,
1 CITED_EXTERNAL (Rokicki et al.). Residual trust: compilers, Python, the OS and the hardware.

## Contents

| Path | What |
|---|---|
| `src/` | C++ sources of every program used by the proof (directory names follow the project's sessions E007-E017) |
| `scripts/` | sticker model (`e017_cube3d*.py`), stage-3 coordinate builder, junction replay, release checks |
| `third_party/4x4x4-obtm-54-research/` | two unmodified MIT-licensed r54 files (phase-1 index), audited exhaustively |
| `artifacts/` | small model-derived tables (sticker model, r54-format tables, targets, E016 geom tables and junction inputs) |
| `results/` | the verified result JSON files of sessions E012-E017 with their manifests |
| `paper/` | the revised PDF, LaTeX, figures and bibliography |
| `zenodo_staging/` | manifest, SHA-256 list and staging script for the large artifacts (about 270 MB) |
| `RELEASE_MANIFEST.sha256` | SHA-256 of every shipped file |

## Requirements

A C++20 compiler (`c++`, clang >= 15 or g++ >= 12), `make`, Python >= 3.9 (standard library only; NumPy required for
the E016 table builder in the full run), `shasum`. Quick audit: < 8 GiB RAM, < 1 GB disk.
Full reproduction: about 40 CPU-hours, 24 GiB RAM, about 170 GiB of temporary disk.

## Quick verification (minutes)

    make
    bash verify_bt50_quick.sh

Rebuilds all 13 programs; re-derives every model table from the 96-sticker model and the r54 anchoring (no
third-party move tables); recomputes Good_0..7 with two independent programs and checks their SHA-256; re-proves
B_7(c) = empty for all six codes by core peeling; replays all 42,336 junction cases physically (<= 30 moves); runs the
independent stage-3 search to depth 7 in RAM against the recorded layers; audits a slice of the r54 index; checks
that the depth-10 verifier refuses non-model inputs; re-hashes every shipped file; and re-hashes any Zenodo artifact
staged in `zenodo_staging/files/`.  Output: `out/summary.jsonl`, logs in `out/logs/`.

## Full verification

From this directory, stage the original release archive. The full script checks
all staged hashes before running the searches. Use a clean checkout with sufficient space.
The script checks the work volume before starting. Allow about 170 GiB of free
space, plus headroom for the operating system. The original estimates are for
macOS. Linux uses buffered disk I/O.

    curl -fL https://github.com/rawcache/gn4x4/releases/download/bt50-v1.0/bt50_zenodo_v1.tar -o zenodo_staging/bt50_zenodo_v1.tar
    echo "62afa30993ab3e08e517a43747df7ad21aead5fefa0697184cfdc2603f2b5d52  zenodo_staging/bt50_zenodo_v1.tar" | shasum -a 256 -c - &&
      mkdir -p zenodo_staging/files &&
      tar -xf zenodo_staging/bt50_zenodo_v1.tar -C zenodo_staging/files
    bash verify_bt50_full.sh              # prints the plan
    RUN_FULL=1 bash verify_bt50_full.sh   # runs it (needs the Zenodo archive in zenodo_staging/files/)

To use an external drive, first confirm that the drive is mounted and has enough
space. Substitute its actual mount point in these commands. The large working
files go to that volume. The build and staged archive remain in the checkout.

    df -h /Volumes/ResearchSSD
    WORK=/Volumes/ResearchSSD/BT50 RUN_FULL=1 bash verify_bt50_full.sh

A successful full run exits with code zero and prints `verify_bt50_full: PASS`.
The quick audit can report `SKIP` for an unstaged archive. That leaves the
depth-10 certificates unchecked.

It repeats the E012-E017 computations: the phase-1 table and its Bellman check, the full r54 audit, the stage-2
tables and B_7 by both solvers, the depth-10 certificate verifier on all 2,113,678 rows, both stage-3 searches, the
exact IDA* on the 5 depth-15 cells and their 145 neighbours, and the junction replay. The depth-10 certificates
themselves were produced by `bt10_cert`, which read Byun's `sigtab.bin`; that file is not redistributed, and the
verifier (`verify_bt10_nosigtab`) does not need it.

## Large artifacts

See `zenodo_staging/ZENODO_MANIFEST.json`. Place the files under `zenodo_staging/files/` with the listed relative
paths; `verify_bt50_quick.sh` then checks their SHA-256. The 3.45 GB phase-1 table `bt_r54_depth.nib` is not in
the archive: the full script regenerates it and checks its pinned SHA-256.

## Build the paper

From this directory, use Python and Tectonic to regenerate the manuscript.
The numerical check and lint write their reports to the temporary build directory.
The release manifest pins the distributed PDF. A fresh typesetting run can produce
different PDF bytes even with identical text.

    mkdir -p build
    python3 -IB scripts/e018_make_paper.py
    python3 -IB scripts/e018_check_paper_numbers.py paper/bt50_paper.tex build/numbers.json
    python3 -IB scripts/e018_lint_tex.py paper/bt50_paper.tex build/lint.json
    (cd paper && tectonic --outdir ../build bt50_paper.tex)

## Revision notes

The solved target requires even edge-flip parity and matching permutation parities
after centre alignment. Run `python3 -IB scripts/check_parity.py` for both negative
examples and the solved control. Lowercase moves turn only the adjacent inner slice.
The new verifier accepts only the PIG10 certificates used in this release.
The original results and CPU ledgers document the author’s earlier runs.

## Links

- Public repository: https://github.com/rawcache/gn4x4
