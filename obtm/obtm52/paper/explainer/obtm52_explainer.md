# Fifty-two outer block turns, with two stated conditions: how the OBTM bound for the 4×4×4 cube works

*A technical companion to "A Conditional Upper Bound of 52 Outer Block Turns for the 4×4×4 Cube" (project G4), written for readers who know algorithms and data structures but not computational group theory.*

*Satchit Seth, Independent Researcher.*

## The result in one paragraph

Scramble a 4×4×4 cube as badly as you like. We show that it can always be solved in at most **52** moves in the *outer block turn metric* (OBTM), **provided two statements hold that we did not prove ourselves**. The first, called PO-13d in the project's bookkeeping, is a lemma from Jiwon Byun's 2026 preprint: it says that a certificate checked for one representative of a symmetry class also works for every other member of the class. The second, PO-15b, is our extension of that lemma to longer search words; we have an argument for it, but not a reviewed proof. The only other outside input is the 2013 theorem that every 3×3×3 position can be solved in at most 20 moves. Because the chain of computation is complete but rests on a reported lemma and an argued extension, the project labels the result **GLOBAL_LITERATURE_CONDITIONAL**, and we never state it as an unconditional theorem.

> **If PO-13d and PO-15b hold, every position of the 4×4×4 cube can be solved in at most 52 outer block turns.**

The previous published bound in this metric was 53 (Byun, 2026, a self-verified preprint). A companion result of the same project proves 50 moves in the more generous block-turn metric (BT), citing only the 2013 theorem.

## What counts as one move

Each face of a 4×4×4 cube has four parallel layers. In OBTM a move turns either the outer face layer alone, or the outer two layers together, by 90°, 180° or 270°. That gives 3 axes × 4 outer blocks × 3 turn amounts = 36 moves. Turning the whole cube is free, because it changes only how you hold the puzzle. Inner layers may never turn on their own. This is the metric used in official speed-cubing rules, and it is stricter than BT, which also allows inner blocks.

## The plan: four stages, and why the budget is max(17 + 15, 16 + 16) + 20

The cube has far too many positions to search directly, so the solve is cut into four stages. Each stage moves the cube into a smaller, more orderly set of positions that a computer can analyse *completely*:

1. **Stage 1** brings two opposite groups of centre pieces into one of 18 fixed target patterns.
2. **Stage 2** groups the remaining centres and arranges the edge pieces so that stage 3 can finish the pairing. Stages 1 and 2 together never need more than **17** moves.
3. **Stage 3** pairs every edge and finishes the centres using only 20 moves that never undo the earlier work. Its worst case is **16** moves, but only for a special set of positions we call B16; everything else needs at most **15**.
4. **Stage 4**: the cube now behaves like a 3×3×3 cube, which needs at most **20** moves by the 2013 theorem.

The naive sum is 17 + 16 + 20 = 53, which is Byun's bound. We save one move by guaranteeing that **whenever stages 1 and 2 use all 17 moves, they do not end in B16**. Then either stage 1+2 took 17 moves and stage 3 takes at most 15, or stage 1+2 took at most 16 moves and stage 3 takes at most 16. Both cases total 32, and 32 + 20 = 52.

![Figure 1](figs/fig_obtm52_budget.png)

**Figure 1.** The two budget cases. Every term is read from the verified result files.

Unlike the companion BT proof, no move of stage 3 is merged into the end of stage 2: no "junction" lemma of any kind is used here. The saving comes entirely from *where* stage 2 is allowed to end.

## Stage 1: a complete map of 6.90 billion classes

Stage 1 looks only at the centre pieces. Their arrangements, after merging the 48 symmetries of the cube, form 6,902,491,710 classes. A breadth-first search computed the exact number of moves every class needs to reach a target. The answer is at most 12, and the table is 3.45 GB at four bits per class. Depth 11 holds 860,329,718 classes (12.464% of all classes) and depth 12 only 17,470, but these deep layers are where the work is: a class at depth 11 has only 6 moves left for stage 2 if the total is to stay at 17.

## Stage 2: pairings, cuts, and a pigeonhole

On a 4×4×4 cube every edge of the 3×3×3 is split into two "wing" pieces with the same colours, and there are 24 wing slots. Stage 2 has to bring each pair of partner wings into a configuration that stage 3 can finish. Abstractly, the partner relation is a *pairing*: a perfect matching of the 24 slots into 12 pairs. A *cut* picks one slot of each pair. Up to swapping the two halves there are exactly 1,352,078 balanced cuts, and a simple parity rule makes exactly **1,024** of them "legal" for any given pairing.

For each target pattern, precomputed tables list which cuts can be finished within a given number of stage-2 moves. A stage-1 path then *transports* such a table to the starting position, and a pairing is handled if one of its 1,024 legal cuts lies in the transported table. This gives a clean pigeonhole argument: collect every cut the available paths cover, and look at the *residual*, the cuts that are **not** covered. If the residual has at most 1,023 cuts, every pairing is handled, because no pairing can hide all 1,024 of its legal cuts in it. When the residual is bigger, *peeling* repeatedly deletes cuts that no uncovered pairing could use; if fewer than 1,024 survive, the same pigeonhole argument applies.

**Depths 0 to 10.** Every class at depth 1 to 10 has a neighbour one level lower (checked for all 6,042,144,518 of them), so every position can walk down to one of the nine classes at depth 1. Each of those nine classes has a precomputed family of finishing words that covers every pairing, proved by peeling and re-checked by a second peeler and by a plain-Python replay of all 9,723,358 peeling steps.

## Depth 11: why a dual certificate beats brute force

The 860,329,718 classes at depth 11 are the heart of the computation. The obvious approach builds, for every class, the residual as a bitset over all 1,352,078 cuts and peels it. Measured on samples, that would have taken about 127.0 days of wall time on our ten-core machine.

The dual view turns the question around. Pick one stage-1 path from the class to a code-46 target, the *anchor*. The pairings the anchor alone fails to handle are known in advance and do not depend on the class: they are the transported images of a fixed set of 592 + 487 = 1,079 "bad" pairings (one set per parity), enumerated exactly once. So each class has only 1,079 *candidate* failures, and the class is closed as soon as every candidate is *killed* by some other stage-1 path. For another path to the same kind of target, killing is a single set-membership test: map the candidate back and ask whether it lies in the bad set. This brought the projection down to 10.1 days.

About 1% of the classes have no code-46 anchor. For them the anchor is a code-18 (or, by a symmetry, code-56) target, whose bad set has 995,192 pairings: computed by two independent programs that produced the identical sorted list. With almost a million candidates per class, the membership test has to be fast. Two classic tricks do it:

* **Zobrist hashing.** Each of the 276 possible slot pairs gets a random 64-bit key, and a pairing is hashed as the XOR of the keys of its 12 pairs. Relabelling the slots just relabels the keys, so the hash of a transported pairing is cheap to compute.
* **A Bloom filter.** The hashes of the 995,192 bad pairings are stored in a filter of 2^25 = 33,554,432 bits with 3 probes. A Bloom filter can give false positives but never false negatives, so a miss *proves* that the candidate is not bad, which is a kill. Every hit is confirmed by an exact lookup. The filter therefore changes only the running time: about 4.05 times faster on the hardest rows, with byte-identical certificates.

The few rows that neither anchor closes (271,244 classes, 0.032% of the layer) get the primal treatment: a residual bitset over the 1,352,078 cuts, closed by pigeonhole (49,830 rows) or peeling (221,414 rows).

![Figure 2](figs/fig_d11_breakdown.png)

**Figure 2.** How the 860,329,718 depth-11 classes were closed. The code-46 anchor alone closes almost all of them (note the log scale).

The full layer ran in 861 chunks: 803.0 CPU-hours, or 3.84 days of summed wall time. Each chunk was accepted only after an *independent verifier* (a separate program that shares no code with the producer) had re-checked every certificate, and a separate census confirmed that every class was certified exactly once.

## Depth 12

The 17,470 classes at depth 12 are closed the primal way: 105 by pigeonhole and 17,365 by peeling, each re-checked by a separate checker with its own search.

## Stage 3: 7.04 trillion states, searched twice

Stage 3 works in a space of 7,041,323,520,000 positions. Two exhaustive breadth-first searches, written without sharing any search or indexing code, computed the distance of every one of them, and they agree layer by layer with each other and with the published counts. The farthest layer, B16, has 1,909,413,996 positions (119,610,148 after merging symmetries). A third program built the dictionary between the two searches' coordinate systems from scratch, and under it the two B16 sets are identical.

![Figure 3](figs/fig_obtm_stage3_dist.png)

**Figure 3.** How many stage-3 positions lie at each distance.

**Escaping B16.** A stage-2 word of full length must not end in B16. Two devices guarantee it. A *flip* replaces a quarter turn at the end of the word by its inverse: same length, but the end moves by one stage-3 half turn, which can step out of B16. A *switch* uses a different legal cut of the same physical pairing, whose word ends somewhere else; where that other end lands is given by a formula, the SwitchShift rule. The families used at full length contain only cuts proven to escape B16 this way (labelled SAFE or SWITCH_SAFE). For the smallest family, used at depths 11 and 12, a second program re-checked all 31,278 verdicts. For the two larger families it re-checked seeded samples of 350 and 200 masks, all in agreement. These are samples (labelled SAMPLED), not a full second check, and the paper says so.

## What the conditions mean, and why they remain

All the certificates above are computed for one *representative* of each symmetry class, in a fixed frame of reference. A real scrambled cube is usually some symmetric image of a representative. PO-13d says the certificate carries over through the symmetry: the symmetry relabels moves, targets and cuts consistently, and legal cuts stay legal. Byun states this as Lemma 2 of his preprint, for shortest stage-1 paths; we use it as reported and have not re-proved it. PO-15b says the same for stage-1 paths that are longer than the shortest ones, which our depth-1 families and the 12-move paths at depth 11 use. The argument is short (a symmetry maps paths to paths of the same length), but it has not been written out as a full proof with every hypothesis checked and reviewed.

Why not just check it by computer? It would mean re-running the certificates on all 331,292,911,950 symmetric images of all classes, each with 1,024 cuts, far beyond the project's resources, and we found no shortcut that does not amount to the lemma itself. So the theorem is stated *conditionally*. Proving PO-13d and PO-15b, or finding a machine check for them, would upgrade the label to GLOBAL_CERTIFIED.

## How we know the computations are right

* **Independent re-checks.** The trust table of the paper lists 16 components. The heavy ones have a second implementation: the stage-3 search (complete), the depth-11 and depth-12 certificates (an independent verifier on every row), and the B16-escape verdicts (complete for the depth-11/12 family, sampled for the others).
* **Physical replays.** Samples of every certificate type were replayed move by move on a 96-sticker three-dimensional model in plain Python, separately from the C++ code.
* **Mutation tests.** Every verifier was fed deliberately corrupted certificates and had to reject them.
* **Exact accounting.** Every class of every layer is accounted for exactly once: no missing, extra or duplicate rows.

## What this does and does not say

It gives an upper bound of 52 moves in OBTM, conditional on PO-13d and PO-15b and on the cited 3×3×3 theorem. It does not give a lower bound (the counting lower bound reported for OBTM is 35), it does not say that 52 moves are ever needed, and it is not an unconditional theorem.

## Availability and licence

The paper, the verification bundle and the certificate data are archived at https://doi.org/10.5281/zenodo.25441265; the companion BT release is at https://doi.org/10.5281/zenodo.25182569. The source repository is https://github.com/rawcache/gn4x4. Code and scripts are released under the MIT License; the manuscript, figures and certificate data under CC BY 4.0.

## Credit

The four-stage method goes back to Shuang Chen and Tomas Rokicki; the phase-1 index is Vladislav Kuznetsov's; the certificate transport lemma and the 53-move bound are Jiwon Byun's. The software, computations and a first draft of this text were produced with the assistance of an AI coding agent (Claude, Anthropic) under the author's direction.
