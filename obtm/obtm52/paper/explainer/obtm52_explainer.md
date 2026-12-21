# Fifty-two outer block turns: how the OBTM bound for the 4×4×4 cube works

*A technical companion to "An Upper Bound of 52 Outer Block Turns for the 4×4×4 Cube" (project G4), written for readers who know algorithms and data structures but not computational group theory.*

*Satchit Seth, Independent Researcher.*

## The result in one paragraph

Scramble a 4×4×4 cube as badly as you like. We show that it can always be solved in at most **52** moves in the *outer block turn metric* (OBTM). The proof is computer-assisted. Its only outside input is the 2013 theorem that every 3×3×3 position can be solved in at most 20 moves (called PO-9 in the project's bookkeeping). Every other step is either proved in the paper or computed and re-checked. Under the project's evidence rules, the same standard as its companion block-turn bound, the author therefore classifies the result as **GLOBAL_CERTIFIED**. This is the author's classification. The proofs and programs have not yet been independently reviewed, and independent reproduction and peer review remain open; we invite review and reproduction.

> **Every position of the 4×4×4 cube can be solved in at most 52 outer block turns.**

An earlier version of this result was labelled GLOBAL_LITERATURE_CONDITIONAL. It relied on two statements we had not proved: a lemma from Jiwon Byun's 2026 preprint (PO-13d) and our extension of it to longer search words (PO-15b). Both now follow from a transport theorem proved in the paper (see "From one representative to the whole class" below).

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

**Escaping B16.** A stage-2 word of full length must not end in B16. Two devices guarantee it. A *flip* replaces a quarter turn at the end of the word by its inverse: same length, but the end moves by one stage-3 half turn, which can step out of B16. A *switch* uses a different legal cut of the same physical pairing, whose word ends somewhere else; where that other end lands is given by a formula, the switch rule, which the paper now proves (Lemma SS). The families used at full length contain only cuts proven to escape B16 this way (labelled SAFE or SWITCH_SAFE). A second program, which shares no code with the first, re-checked every verdict the proof uses: all 31,278 masks of the smallest family (used at depths 11 and 12), all 230,042 admitted masks of the layer-6 family and all 124,488 layer-7 masks used by the depth-1 closures. Every verdict and survivor count agreed, every recorded witness replayed, and the family files were rebuilt exactly. No re-check is a sample.

## From one representative to the whole class

All the certificates above are computed for one *representative* of each symmetry class, in a fixed frame of reference. A real scrambled cube is usually some symmetric image of a representative, so the certificate has to be carried over. Checking every image directly would mean re-running the certificates on all 331,292,911,950 symmetric images, far beyond the project's resources.

The paper avoids this with a transport theorem. Each of the 48 symmetries of the class index is realised by an explicit map on actual cube states: turn the cube state by a symmetry, and, if the symmetry is a mirror image, also swap the names of the R and L face colours. This map sends any solution of a cube to a solution of its image with exactly the same number of moves, because conjugating a move by a symmetry gives another move. It is a cost-preserving one-to-one map on cube states, but not a symmetry of the group in the algebraic sense: after the mirror step it also turns the whole cube, so it does not send the solved cube to itself, only to a turned copy of it. It also sends the stage-3 sets (the domain, the target and the hard depth-16 set B16) onto themselves, because the mirror and the colour swap belong to the 16 symmetries that fix the R/L axis. So a certificate for a representative is a certificate for every member of its class, whatever the length or shape of its words. This settles both former conditions at once: PO-13d for shortest words and PO-15b for longer ones.

The theorem rests on a short list of finite facts about the 96-sticker model and the index tables, and a program checks each one on its whole finite set. For example, it checks all 1,728 pairs of a symmetry and a move, and makes 10,976,000 centre-key checks (every centre colouring, both parity bits, all 16 of those symmetries) for the invariance of the stage-3 sets. The same program also checks the covariance of 13 stage-2 families under all 864 pairs of a symmetry and a target. A second program, written from the written specifications with no code in common with the first, rebuilds the sticker model on its own and checks every fact again. It agrees with the first on all 296 compared values, with 0 mismatches.

The two "bridges" between stages are also proved inside the paper (Appendix C), directly from the 96-sticker model: why a stage-2 end lands in the stage-3 domain, and why the stage-3 target behaves like a legal 3×3×3 position. So apart from the cited 3×3×3 theorem the paper does not depend on its companion paper. One subtlety is made explicit there: renaming two identical-looking edge pieces gives a labelled configuration that no sequence of moves can reach, so the proof keeps track of which statements are about reachable cubes and which are about labelled configurations in general.

![Figure 4](figs/fig_proof_deps.png)

**Figure 4.** How the pieces of the proof depend on each other. The stages and bridges combine into the main theorem; the transport theorem, the switch rule and the sticker lemmas rest on the 96-sticker model.

## How we know the computations are right

* **Independent re-checks.** The trust table of the paper lists 17 components; the only cited one is the 3×3×3 theorem, and none is an unproved condition. Every heavy one has a complete second check: the stage-3 search, the stage-2 tables (a clean-room generator reproduces all 48 layer files bit for bit), the depth-11 and depth-12 certificates (an independent verifier on every row), and the B16-escape verdicts (every mask the proof uses).
* **Physical replays.** Samples of every certificate type were replayed move by move on a 96-sticker three-dimensional model in plain Python, separately from the C++ code.
* **Mutation tests.** Every verifier was fed deliberately corrupted certificates and had to reject them.
* **Exact accounting.** Every class of every layer is accounted for exactly once: no missing, extra or duplicate rows.

## What this does and does not say

It gives an upper bound of 52 moves in OBTM, citing only the 3×3×3 theorem (PO-9). It does not give a lower bound (the counting lower bound reported for OBTM is 35), and it does not say that 52 moves are ever needed. It is an author-reported, computer-assisted proof: the proofs and programs have not yet been independently reviewed or reproduced. The residual trust is listed in the paper: the proofs, which await independent review; the exhaustive production runs whose outputs are re-checked by independent checkers rather than re-produced; and the compilers, interpreters, operating system and hardware. No second-implementation check is a sample.

## Availability and licence

The paper, the verification bundle and the certificate data are archived under the concept DOI https://doi.org/10.5281/zenodo.25441264, which always resolves to the latest version (version 1: https://doi.org/10.5281/zenodo.25441265); the companion BT release is at https://doi.org/10.5281/zenodo.25182569. The source repository is https://github.com/rawcache/gn4x4. Code and scripts are released under the MIT License; the manuscript, figures and certificate data under CC BY 4.0.

## Credit

The four-stage method goes back to Shuang Chen and Tomas Rokicki; the phase-1 index is Vladislav Kuznetsov's; the certificate transport lemma that our transport theorem replaces, and the 53-move bound, are Jiwon Byun's. The software, computations and a first draft of this text were produced with the assistance of an AI coding agent (Claude, Anthropic) under the author's direction.
