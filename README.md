# A 50-block-turn upper bound for the 4×4×4 Rubik’s Cube

[**Read the revised paper (PDF)**](bt/bt50/paper/bt50_paper.pdf) · [Original preprint (Zenodo)](https://zenodo.org/records/25182569) · [Revised manuscript source](bt/bt50/paper/bt50_paper.tex) · [Verification guide](bt/bt50/README.md) · [Computational artifacts](https://github.com/rawcache/gn4x4/releases/tag/bt50-v1.0)

**Research status** · Author-reported computer-assisted proof. Independent full reproduction is invited.
This revision clarifies the parity conditions in Sections 7 and 8 and updates the verification software.
The archived paper and original computation logs remain unchanged.

The claim is that every legal scramble can be solved in **at most 50 block turns**.
The exact worst-case distance, often called God’s Number, remains open.
A block turn moves any contiguous set of parallel layers by a quarter or half turn.
Whole-cube rotations are free. The outer block turn metric (OBTM) counts moves differently.

## Where the move is saved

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

## Check the result

From the repository root, run the quick audit on macOS or Linux.

```bash
cd bt/bt50
bash verify_bt50_quick.sh
```

The quick audit includes two parity regressions, recomputation of stage-2 tables,
a stage-3 search through depth 7 and all 42,336 junction cases.
It does not repeat the exhaustive phase-1 and stage-3 searches or verify every depth-10 certificate.
The full run needs about 170 GiB of free disk space and 24 GiB of RAM.
See the [full reproduction instructions](bt/bt50/README.md#full-verification) for those steps.

The original computations used a 10-core M4 Mac mini with 32 GiB of memory
and consumed 38.2 CPU-hours. CPU time sums work across cores.
To report a reproduction, include the commit, platform, compiler, checks run and any discrepancies.
The preprint describes the use of Claude in software development, computations and drafting.
