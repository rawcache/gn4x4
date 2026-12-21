# Theorem: D₄^OBTM ≤ 52

**Label: GLOBAL_CERTIFIED** (session 31 / E034), under the project's labelling rule. The proof is author-reported and
computer-assisted, and it cites exactly one published result, PO-9. Independent review is invited. Until session 30 /
E033 the label was GLOBAL_LITERATURE_CONDITIONAL, conditional on PO-13d and PO-15b; §8 says how E034 discharged them.

**Statement.** Every position of the 4×4×4 cube can be solved in at most 52 moves in the outer block turn metric
(OBTM, WCA 12a5): any turn of an outer face, or of an outer block of 2 layers, by 90°, 180° or 270° costs 1, and
whole-cube rotations cost 0.

**Cited result and former conditions.**

| Id | Statement | Status |
|---|---|---|
| PO-9 | Every legal 3×3×3 position is solved in ≤ 20 face turns (Rokicki, Kociemba, Davidson, Dethridge, SIAM J. Discrete Math. 27(2), 2013) | CITED_EXTERNAL (as in BT ≤ 50): the only external input |
| PO-13d | Class transport: a certificate for a phase-1 class representative applies to every raw state of the class (formerly Byun's Lemma 2, REPORTED) | **PROVED** (E034): Theorem T1 and Corollary T1.1 of docs/e034_obtm_transport_math.md; finite hypotheses exhaustive (results/E034) |
| PO-15b | The same for non-shortest phase-1 word sets: the 12-move paths of depth 11 and the d − 1 + 8 routes (formerly ARGUED) | **PROVED** (E034): Corollary T1.2, since T1 makes no assumption on word length or shape |
| SwitchShift | The key of the rescue cut's end is a function of key(Y₁) and h (Lemma B1c; formerly AUDITED) | **PROVED** (E034): Lemma SS |

Everything else in the chain is computed and checked locally. The trust status of each component is in
results/E036/obtm52_proof_tcb_audit.json (E036; the E034 and E035 files are kept as records). `GLOBAL_CERTIFIED` is the
author's classification under the project's label rule; peer review remains open. Since E036 no computed component
is re-checked only on a sample, and every finite fact runs in two programs (§10). Four components are still
LOCAL_CERTIFIED: one production implementation plus an exhaustive independent checker, rather than two full
implementations as in BT ≤ 50.

Not claimed: a lower bound, or any bound below 52.

## 1. Model and conventions

* The physical model, coordinates and conventions are those of docs/bt50_theorem.md §1 (cube3d, geom.py, r54 index,
  right action, unique colour-preserving bijection). They are metric-independent and are not repeated.
* **OBTM alphabet.** 36 moves: 3 axes × 4 outer blocks ({1}, {4}, {1,2}, {3,4}) × 3 powers. A whole-cube rotation is
  free. Every OBTM move is also a BT move, and BT and OBTM agree on all moves used in stages 3 and 4.
* **Stage-3 alphabet H3_OBTM, 20 moves:** U U2 U′ F F2 F′ D D2 D′ B B2 B′ R2 L2 Uw2 Rw2 Fw2 Dw2 Lw2 Bw2 (geom indices
  0..19; E017 cube3d indices 0..19, names and closure checked by the E032 BFS self-test). Each costs 1 in OBTM.
* **Stage-2 alphabet OBTM36:** the 27 rotation-reduced OBTM moves of build/e020/p2_obtm36 (MOVE2 plus Uw, Uw′, Fw, Fw′).

## 2. The four-stage solve

| Stage | Moves | Ends in |
|---|---|---|
| 1 (phase 1, r54 quotient) | d₁ = 0..12, or a certified longer path | one of 18 literal targets of the r54 coordinate |
| 2 (pairing cut) | so that stage 1+2 ≤ 17 | E₃ \ B₁₆ when stage 1+2 = 17; anywhere in E₃ when ≤ 16 |
| 3 (H3_OBTM) | ≤ 15 outside B₁₆, ≤ 16 on all of E₃ | the target R (edges paired, centres solved up to K4) |
| 4 (outer face turns) | ≤ 20 | solved |

Stage 1+2+3 ≤ max(17 + 15, 16 + 16) = 32, and the total is ≤ 32 + 20 = 52 (§7).

## 3. Stages 1 and 2: every class has a certified stage-1+2 word of length ≤ 17

**Phase-1 table.** artifacts/E015/obtm_r54_depth.nib (sha256 28a9b10c…b7002), built by r54_bt_bfs obtm (E015). Its 13
layers 4 / 9 / 41 / 406 / 4,421 / 54,523 / 712,560 / 9,349,475 / 118,573,717 / 1,242,871,835 / 4,670,577,531 /
860,329,718 / 17,470 equal the published histogram and sum to 6,902,491,710 = the number of r54 classes (E017
exhaustive index audit). So every class has a layer in 0..12. Only upper-bound properties are used (a class of
layer d has a descending neighbour, so a literal path of length d to a target exists; the depth-11 and depth-12
certificates are built on such descending paths and checked by their verifiers), so the composition never needs the
nib values to be exact distances.

**Stratum 0..10 (PO-13c; E024 composition, re-verified without sigtab in E032).**
* build/e032/po13c_nosigtab (results/E032/po13c_nosigtab.json) reads only the nib, the clean-room target table
  G4OBTM1 (artifacts/E028/obtm_clean_targets.bin, sha256 480e2212…) and results/E013/sym_tables.txt, and refuses any
  sigtab input path before opening a file. Result, exhaustive over the nib:
  * the depth-0 layer is exactly the 4 classes {0, 8, 14, 18}, and they are exactly the classes of the 18 literal
    targets decoded from G4OBTM1 (18 distinct raw states);
  * the depth-1 layer is exactly the 9 certified classes z0..z8 = 12, 16, 27295, 27307, 27311, 362340839, 362340847,
    362340857, 362340861, and each depth-0 class has a depth-1 neighbour;
  * every one of the 6,042,144,518 classes at depths 1..10 has a neighbour one layer lower (0 missing, 0 Lipschitz
    violations), and 900/900 random descents replay to a depth-1 class;
  * all of this equals E024's sigtab-era run field for field.
* At each depth-1 class the closed family (E021 SafeU₁ / U7S6 for z0, z1, z3, z4, z5, z7, z8; E023 SwitchSafe pull-backs
  for z2, z6) contains a legal cut of every pairing, by core peeling (bt7_pc, indep_peel, and the Python peel
  certificates of E024 with every removal replayed). The family inputs were rebuilt from G4OBTM1 in E032 and are
  byte-identical to the sigtab-era files (results/E032/obtm_sigtab_free_audit.json).
* Hence a state at depth d ≤ 10 has stage 1+2 ≤ (d − 1) + 8 ≤ 17 (d = 0: 1 + 8), ending in E₃ \ B₁₆ whenever the
  length is 17 (the families are B₁₆-safe: SAFE, SWITCH_SAFE, or of length ≤ 16).

**Stratum 11 (PO-13b; E031).** 860,329,718/860,329,718 classes certified: 860,058,474 by the dual criterion (G4D11C1:
code-46 anchor B(46, 0), or code-18/56 anchor B(18, 0)) and 271,244 by the residual primal (G4D11R1: 221,414 PEEL +
49,830 PIG). Families: U₁₁(SS6_complete) at 11 + 6 and U₁₂(SS5) at 12 + 5. Every row was verified by an independent
C++ checker; the census against the nib has 0 missing / 0 extra / 0 duplicates / 0 open / 0 rejected
(results/E031/d11_full_certified.json).

**Stratum 12 (PO-13e; E029).** 17,470/17,470 classes certified at 12 + SS5 (105 PIG + 17,365 PEEL) by an independent
checker with its own 12-level phase-1 BFS; census 0 missing / 0 extra (results/E029/d12_full_certified.json).

**Transport (PO-13d, PO-15b; PROVED in E034).** Each certificate is stated for a class representative in its frame.
Theorem T1 of docs/e034_obtm_transport_math.md realises each r54 symmetry S_k physically, as
T_k(X) = H_k⁻¹·X·g_k with H_k ∈ {id, μ} and g_k ∈ O_h, so that x(T_k X) = S_k(x(X)). A word W for X becomes the word
g_k⁻¹Wg_k·(g_k⁻¹H_k) for T_k(X), with the same cost and with end H_k⁻¹(X·W)H_k. Lemma D gives E₃, R, d₃ and B₁₆
invariant under conjugation by D4h ∋ μ, so the end condition (E₃, and E₃ ∖ B₁₆ at length 17) carries over.

So a certificate for the representative gives every raw state of the class a stage-1+2 word of the same length and the
same end condition. No assumption is made on the length or shape of the words (shortest or not, sideways steps), or
on the verdict engines (Corollaries T1.1–T1.3). The descent from depth d to depth 1 composes these steps class by
class (§7 of the note).

The finite hypotheses are checked exhaustively in results/E034/obtm_transport_check.json and
results/E034/e3_r_d4h_invariance.json. The second route T1-R, Byun's Lemma 2 conclusion for every family used at
every fixed length, is checked there too (move squares 1728/1728, target covariance 864/864, family covariance
864/864 for 13 families).

## 4. Bridge 1: the stage-2 end lies in E₃, and B₁₆ is escaped at no cost

**Lemma B1a (domain; restated in E034).** For a stage-2 end at a certified legal cut there is **some** free proper
rotation r with X·E·r ∈ E₃, and every such end has even ψ. E020's choice (the first such r in its rotation order) is
one admissible choice. All recorded verdicts and witnesses computed with it remain valid. Nothing uses the choice
being symmetric: under T_k a witness's rotations are carried along (docs/e034_obtm_transport_math.md §5).
*Proof.* The domain argument of docs/bt50_theorem.md §4 (E014 Lemma L: the chk11 value of the low-class cut equals
par(ψ), and a stage-2 end has f(P, H) = 0) concerns only the end state, not the move alphabet, so it applies verbatim to
OBTM36 words. The centre part is the Center3 orbit (29,400 values) by the definition of the six codes. ∎
Machine evidence: every physical replay of E020 (50 cubes), E024 (600 cuts), E025 (20 SwitchShift cubes), E031 (100
rows) and E026/E027 (SS5/SS6 witnesses) ended in E₃ on geom and on cube3d.

**Lemma B1b (flip merge, the OBTM junction).** Let w be a stage-1+2 word with end Y = X·w·r ∈ E₃, and let m be a move
of w's final syllable (the trailing moves on the axis of the last move, which commute) with r⁻¹ m r ∉ H3_OBTM. Then
g = r⁻¹ m² r ∈ H3_OBTM (checked for every recorded word, scripts/e020_words.py flips_of), and the word w′ obtained by
replacing m with m⁻¹ = m·m² has |w′| = |w| and end X·w′·r = Y·g.
*Proof.* m² commutes with the rest of the final syllable, so X·w′ = X·w·m², and X·w·m²·r = (X·w·r)(r⁻¹ m² r) = Y·g.
A quarter turn and its inverse both cost 1. ∎

**Lemma B1c (escape semantics).** For a mask M of code c with words w₁..w_k (the minimal OBTM36 words of M, with base
word w₁) and end states Y_i = Y₁·h_i, define F(c′, g) = {Y ∈ E₃ of code c′ : Y·g ∈ B₁₆} ∩ B₁₆. If no Y₁ of the base
end-code slice has Y_i ∈ B₁₆ and Y_i·g ∈ B₁₆ for all i and all flips g of w_i (SAFE), then every cube whose cut is M
has a word of length |w₁| ending in E₃ \ B₁₆ (by B1b). If such survivors Y₁ exist but each has another legal cut M₂
of the same physical pairing, M₂ ∈ Good_{≤b}(c), whose base-word end Y₂ = SwitchShift(Y₁) has Y₂·g ∉ B₁₆ for a flip g
of M₂'s base word, or Y₂ ∉ B₁₆ (SWITCH_SAFE), the same conclusion holds with M₂'s word.
The SwitchShift formula gives key(Y₂) as a function of key(Y₁) and h = (E₁r₁)⁻¹(E₂r₂). It is **Lemma SS** of
docs/e034_obtm_transport_math.md §6 (PROVED in E034):
* Y₂ = λ(Y₁·h) for an even relabelling λ of identical wings, which changes no key field;
* the pairing transforms as src⁻¹∘π∘src;
* the K4 normal form commutes with the position map;
* D(Y₁h) = D(Y₁)∘β with β a permutation, because both ends are structural;
* the α and β forms are equal.

Earlier audits are kept as regressions: 2,000 physical cases with flips, covariance cases and mutations
(results/E022/switch_shift_audit.json), 20 constructed triggering cubes (E025), and E034's 1,200 literal-state replays.

**Independent re-check of the escape verdicts (E032-C).** build/e032/indep_switch_verify re-derives SAFE / SWITCH_SAFE /
UNSAFE_UNDISCHARGED from the scan records without any code of switch_stream, switch_safegood or fast_safegood:
B₁₆ from the independent E017-coordinate BFS (no E019 file, no nbmask, no Bloom filter), exact sorted sets of its own
key, neighbours by E017 moves, and SwitchShift in the β form (the α form is asserted equal on every call). Results
(results/E032/indep_switch_stream_audit.json): see §9.

## 5. Stage 3: d₃ ≤ 16 on E₃ and d₃ ≤ 15 outside B₁₆

**Size of the space.** As in BT: 239,500,800 even ψ × 29,400 Center3 = 7,041,323,520,000 raw states; 14,999,140 Edge3
classes under D4h; 440,974,716,000 cells.

**Two independent exhaustive computations.**

| | E019 (src/e019/obtm_s3_bfs.cpp) | E032 (src/e032/indep_s3_obtm_bfs.cpp) |
|---|---|---|
| Lineage | E016 engine restricted to the 20 H3_OBTM moves | E017 zero-shared-code engine (cube3d tables only) restricted to the same 20 moves |
| Edge coordinate | π (E016 ranker), cells e·2¹⁵ + c | ψ = π⁻¹ (Lehmer code), cells r·29,400 + y |
| Checks | Bellman samples | exhaustive Bellman descent of every cell of every layer 1..15; depth 16 = the unvisited set, every cell checked to have a depth-15 neighbour |
| B₁₆ output | artifacts/E019/obtm_b16_cells.bin | artifacts/E032/indep_b16_cells.u64 (hashed, then deleted) |

Both give the published OBTM distribution layer by layer (cells / raw):

| d | cells | raw |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1 | 2 | 3 |
| 2 | 11 | 34 |
| 3 | 85 | 356 |
| 4 | 547 | 3,568 |
| 5 | 3,757 | 34,223 |
| 6 | 29,154 | 331,445 |
| 7 | 249,155 | 3,279,289 |
| 8 | 2,287,529 | 32,869,934 |
| 9 | 21,385,620 | 322,793,264 |
| 10 | 197,829,833 | 3,071,165,269 |
| 11 | 1,788,075,646 | 28,175,871,844 |
| 12 | 14,489,430,468 | 230,035,097,211 |
| 13 | 86,675,095,891 | 1,381,997,542,963 |
| 14 | 242,701,855,493 | 3,877,591,153,596 |
| 15 | 94,978,862,660 | 1,518,183,963,004 |
| 16 | 119,610,148 | 1,909,413,996 |

**B₁₆ set equality.** build/e032/b16_xmap fits the coordinate bridge Φ between the two engines from scratch (ψ = π⁻¹
is the unique fit, the Center3 bijection γ is built by BFS and checked on all 588,000 move edges, the 16 symmetries
correspond, 200,000 random evaluations agree) and maps the E019 cells into E032 cells: the two B₁₆ sets are equal
(119,610,148 cells, 1,909,413,996 raw states). Results: results/E032/indep_obtm_stage3_exact.json, §9.

**Consequence.** B₁₆ is exactly the set of E₃ states at H3_OBTM distance 16; every other state of E₃ is at distance
≤ 15, and nothing is at distance ≥ 17.

## 6. Junction

There is no junction step of BT type in this proof: no stage-3 move is merged into the stage-1+2 word. The only
merging is Lemma B1b (inside stage 2), which keeps the stage-1+2 length. The refuted conservative OBTM junction lemma
(PO-17-S8) is not used.

## 7. Bridge 2 and the total

**Lemma B2*** (results/E016/collapse_audit.json; E017 cube3d re-check), as in docs/bt50_theorem.md §7: every state in R
collapses to a legal 3×3×3 position, and outer face turns commute with the collapse. Each 3×3×3 face turn lifts to one
outer 4×4×4 face turn, which costs 1 in OBTM. By PO-9, ≤ 20 such turns solve the collapsed position and the 4×4×4.
The stage-3 target of E019/E032 is the same R (cell 0 = the solved key; E019's class tables are byte-identical to E016's).

**Total.** Let w be the certified stage-1+2 word of X (after transport, PO-13d / PO-15b).
* |w| ≤ 16: the end is in E₃, so d₃ ≤ 16, and 16 + 16 + 20 = 52.
* |w| = 17: the end is in E₃ \ B₁₆ (Lemmas B1b, B1c and the SAFE / SWITCH_SAFE family definitions), so d₃ ≤ 15,
  and 17 + 15 + 20 = 52. ∎

The existence of w for every X, not only for class representatives, is the Theorem of docs/e034_obtm_transport_math.md
§7. It is proved by induction over depths 0..10 with Corollary T1.1 at every class, and by T1.1 directly at depths 11
and 12.

## 8. How PO-13d and PO-15b were discharged (E034)

* **E032's assessment.** E032 judged a machine discharge infeasible, because running every certificate on all
  Σ 48/|Stab| = 331,292,911,950 symmetric images is far outside the project's limits. That assessment stands for that
  route.
* **What E034 does instead.** It transports solutions, not certificates.
  * Every r54 symmetry is realised on physical cubes by the cost-preserving bijection X ↦ H⁻¹·X·g of the labelled
    cube group, with H ∈ {id, μ}: conjugation by H (an automorphism) followed by right translation by the rotation
    R = H⁻¹·g. It is not a group automorphism, since it sends id to R (E035 wording).
  * This maps OBTM words to OBTM words of equal cost.
  * The end-state predicates E₃, R, d₃ and B₁₆ are invariant under conjugation by D4h (Lemma D).
  * So a representative's certificate never needs re-running.
* **The finite inputs:**
  * the alphabet's O_h closure;
  * the realisation of the 48 r54 centre actions by O_h;
  * the colour pairs of μ;
  * the evenness of the rotations' wing actions;
  * the complement invariance of the raw encoding;
  * H3_OBTM's D4h closure;
  * the D4h structure of the wing, centre and corner positions;
  * the 10,976,000-case centre-key check.

  All are checked exhaustively in a few seconds.
* **Earlier evidence, now regressions.** Good-table rotation covariance (E020), B₁₆ D4h samples (E028), engine
  target-covariance self-tests (E027) and physical replays (E021, E024, E025, E031) are kept as regressions.

## 9. E032 verification record

| Check | Result | File |
|---|---|---|
| PO-13c without sigtab | 6,042,144,518 classes at depths 1..10, 0 missing descent; depth-0 = classes of the 18 G4OBTM1 targets; identical to E024; families byte-identical, candidate pairs equal 5/5, ancestor families 41/41 and 50/50, d10 reachability equal on depths 1..10 | results/E032/po13c_nosigtab.json, obtm_sigtab_free_audit.json |
| Independent stage 3 | 17/17 layers equal E019 and the published counts; exhaustive descent on layers 1..15 (0 failures); depth 16 = 119,610,148 / 1,909,413,996; 13,566 CPU-s | results/E032/indep_obtm_stage3_exact.json |
| B₁₆ set equality | ψ = π⁻¹ unique fit, 0/588,000 γ edge failures, 16/16 symmetries, mapped E019 B₁₆ = independent B₁₆ (0 / 0 one-sided) | results/E032/b16_xmap.json |
| SS5, complete | 31,278/31,278 verdicts equal (8,414 SAFE, 1,672 SWITCH_SAFE, 21,192 UNDISCHARGED), survivor counts equal, 80,509 SWITCH + 21,192 UNDISCHARGED witnesses replayed, family files rebuilt exactly (15,450) | results/E032/indep_switch_stream_audit.json |
| SS6, sample | 350/350 equal (seed 20261229); complete since E036 | same |
| SwitchSafe_7 code 0, sample | 200/200 equal (seed 20261229); complete since E036 | same |
| TCB / composition | PASS; GLOBAL_LITERATURE_CONDITIONAL (superseded by E034) | results/E032/obtm52_proof_tcb_audit.json, obtm52_global_certificate.json |

**E034 record (session 31).**

| Check | Result | File |
|---|---|---|
| (a) alphabet and squares | O_h conjugation bijective on the 36 moves 48/48. r54 squares with k′ = k 1728/1728, bijective 48/48, parity 1728/1728; 864 k′ ≠ k duplicates = 18 wide moves × 48. Square = conjugation 1728/1728. OBTM36 covers 36/36 and is closed 48/48 up to rotation | results/E034/obtm_transport_check.json |
| (b) targets and frames | 864/864 targets. W_k even 48/48, ρ_t even 18/18. Frame change in D4h 864/864 (16 maps). Codes 0→0, 46→46, 18↔56, 28↔54 | same |
| (c) family covariance | Good36 d0–d7, SafeGood6, SwitchSafe6, SS6full, SS6_complete, SS5: 864/864 each, 0 differing masks | same |
| (d) H3 and flips | H3_OBTM closed under exactly D4h (16/16). Flip merge 128/128 (D4h rotations), 384/384 (all) | same |
| realisation | g_k unique 48/48; μ ∈ D4h swaps R/L only; rotation wing actions even 24/24; encoding complement-invariant 70/70, 12,870/12,870 | same |
| E₃ / R / B₁₆ under D4h | 16/16 elements (8 reflections): structure preserved, LOW → LOW 8 and LOW → HIGH 8; 10,976,000 centre-key checks, 0 violations; solved key fixed 16/16 | results/E034/e3_r_d4h_invariance.json |
| sigtab | not opened | both files |
| TCB / composition | PASS; GLOBAL_CERTIFIED | results/E034/obtm52_proof_tcb_audit.json, obtm52_global_certificate.json (E034); results/E035/ (E035); results/E036/ (E036, current) |

**E036 record (session 33).**

| Check | Result | File |
|---|---|---|
| Appendix C, second program | F23-F26 re-derived by scripts/e036_indep_bridge_facts.py (standard library only, no code shared with scripts/e035_bridge_facts.py); 35/35 compared fields equal, 0 mismatches | results/E036/indep_bridge_facts.json |
| OBTM36 stage 2, second program (O4) | src/e036/indep_obtm36_stage2.cpp (own geometry, own BFS, no artifacts/E020 input) rebuilds Good_0..Good_7 for all six codes: 48/48 layers equal, 48/48 files bit-for-bit, 1,695,698 masks, 0 missing / 0 extra. Layer 7: 162,376 / 238,749 / 201,830 / 360,920 / 201,830 / 238,749 (codes 0/18/28/46/54/56) | results/E036/indep_stage2_obtm36.json |
| Switch verdicts, complete (O6) | build/e032/indep_switch_verify on every in-scope mask: SS6 layer 6, six codes, 230,042 masks (81,982 SAFE, 148,060 SWITCH_SAFE); SwitchSafe_7 code 0, 124,488 masks (86,520 SAFE, 37,968 SWITCH_SAFE); 0 UNSAFE_UNDISCHARGED, 0 errors, 0 verdict / survivor-count mismatches; 4,425,520/4,425,520 witnesses replayed; 22/22 families rebuilt exactly; 97.5 CPU-h. Excluding UNSAFE masks is conservative: they are admitted to no family | results/E036/indep_switch_complete.json |
| Hardened E035 binaries, full data | po13c (no sigtab) 6,042,144,518 classes at depths 1..10, 0 missing descent, exit 0; d12_cert_verify census 17,470 / 0 / 0 / 0 and full check 17,470/17,470 certified (17,365 PEEL + 105 PIG); B(18,1) = 1,004,838 pairings, SHA-256 equal to Table 14 and byte-identical to artifacts/E030 | results/E036/hardened_closeout.json |
| End-to-end physical test (regression, not a proof component) | 1000/1000 random scrambles: the certified stage-1+2 word, composed as the proof composes it, replayed on the 96-sticker model ends in E₃ at cost ≤ 17; max cost 17; 0 of 606 cost-17 ends in B₁₆; 48/48 frames, 4/4 K elements; negative controls all detected | results/E036/e2e_physical_test.json |

## 10. Trusted computing base

results/E036/obtm52_proof_tcb_audit.json (E036; the E034 and E035 files are kept as records) tags every component (O0..O15, R) and re-reads every evidence file. The tags
are:
* PROVED;
* INDEPENDENTLY_REPRODUCED;
* LOCAL_CERTIFIED (exhaustive by one production implementation, plus an independent checker or an exhaustive
  re-check);
* AUDITED;
* CITED_EXTERNAL;
* REPORTED_CONDITION;
* ARGUED_CONDITION.

After E034:
* O7 (SwitchShift), O13 (PO-13d) and O14 (PO-15b) are PROVED;
* O15 (the E034 finite hypotheses) is LOCAL_CERTIFIED in E034 and INDEPENDENTLY_REPRODUCED since E035: the
  clean-room checker scripts/e035_indep_transport_check.py (standard library only, no code shared with
  scripts/e034_transport_check.py) re-derives F1-F19 and agrees with both E034 records on every compared field;
* O4 (OBTM36 stage-2 tables) is INDEPENDENTLY_REPRODUCED since E036: src/e036/indep_obtm36_stage2.cpp rebuilds
  every layer 0..7 for all six codes and agrees bit-for-bit with E020;
* O6 (switch verdicts) is INDEPENDENTLY_REPRODUCED since E036: the independent verifier re-checks every in-scope
  SS6 and SwitchSafe_7 mask (no sample) and the switch families are rebuilt exactly from its verdicts;
* R (PO-9) is the only CITED_EXTERNAL component;
* no REPORTED or ARGUED condition remains.

Tag counts after E036: 6 PROVED, 6 INDEPENDENTLY_REPRODUCED, 4 LOCAL_CERTIFIED, 1 CITED_EXTERNAL; 0 components
with a SAMPLED second-implementation check (E035: 6 / 4 / 6 / 1).

results/E036/obtm52_global_certificate.json (identical composition to E034's) composes the strata and stages and assigns GLOBAL_CERTIFIED.

**Residual trust.** This is stated in full in the TCB file.
* Compilers, the operating system, the hardware and the Python interpreter.
* The four LOCAL_CERTIFIED components (O2, O5, O8, O9) each have one production implementation; they rely on their
  named exhaustive independent checkers (for O2, O8 and O9 re-run on the full data with the hardened E035 binaries
  in E036).
* The E034 and E035 proofs (Section 6 and Appendices A-C of the paper) are author-written and await independent review.
* PO-9 is cited, not re-proved.

The E032 files are kept unchanged as the record of the conditional label.

## 11. Reproduction

* `scripts/verify_all.sh` rebuilds the E032 tools and runs tests/test_e032.py, which re-reads every E032 result.
* `python3 -I scripts/e034_transport_check.py results/E034/obtm_transport_check.json results/E034/e3_r_d4h_invariance.json 300`
  re-runs every E034 finite check in about half a minute. tests/test_e034.py runs it and re-reads the results.
* The large runs (indep BFS 154 GiB bitsets; s3 tables; switch verifier) are recorded in reports/E032_RESULTS.md with
  their commands, CPU time and input SHA-256. Bulky intermediates were hashed (results/E032/deleted_intermediates.sha256)
  and deleted.
