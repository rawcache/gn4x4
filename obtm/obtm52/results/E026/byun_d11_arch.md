# E026-B1: how Byun's OBTM <= 53 proof closes phase-1 depth 11 (read-only architectural study)

Clean room: files under artifacts/byun/ were READ only (no code compiled or run, no table or result imported into any
G4 artifact or claim). Evidence label for every statement below: SOURCE_AUDITED (Byun's own text/code; not reproduced).
Paper text was not re-read here (no PDF renderer installed); paper quotes come from G4's earlier audit
docs/literature_web_audit.md §4d (SOURCE_AUDITED, paper read in full in an earlier session).

## Files read
- artifacts/byun/main/P1_53_OBTM_verification/README.md (section -> file map)
- artifacts/byun/main/P1_53_OBTM_verification/chk11.cpp (218 lines, the independent depth-11 checker)
- artifacts/byun/main/P1_53_OBTM_verification/research/PROOF53.md (internal audit log, Korean; lines 20, 65, 96, 175,
  211, 231, 245, 285, 325 grep-read)
- artifacts/byun/main/P1_53_OBTM_verification/colab_pull_local/out/witver_A.jsonl, witver_B.jsonl (heads),
  fc_all_A.jsonl (head), fail_list.txt (head, line count), wit_out/verified.txt (head)
- docs/literature_web_audit.md §4d (G4's earlier audit of the P1 paper text)

## Q1. How are the 860,329,718 depth-11 classes closed at stage 1+2 <= 17?
1. **Target is weaker than G4's.** 53 = 17 + 16 + 20: stage 3 may use 16 moves, so the stage-2 family is plain Good_6
   (reach E_3 in <= 6; no B16 escape). G4's 52 needs 17 + 15, i.e. B16-escaping families (SwitchSafe_6_full, SS5).
2. **Dual (pairing-side) certificate, not a mask-family peel.** chk11.cpp loads bad-pairing sets
   B_k(code, s) = {wing pairings P : no legal cut of P with parity s lies in Good_k(code)} as ranked matchings
   (files B_<c>_<p>.u64 for codes 0/18/28/46, codes 54/56 derived by the even relabellings in maps.txt), one list and
   one hash set per (code, parity) (chk11.cpp lines 82-103; header line 6: B source = bsets).
3. **Per-class witness words, not all shortest paths.** Each class has a stored line "W dn parity w1 w2 ..." of a few
   11-move words (chk11.cpp header lines 2-6). chk11 replays each word from the class representative, requires it to
   end at one of the 18 literal targets, computes the signature (code_t, phi = L[rho_t]) and the parity
   b = par xor parity(phi) (lines 152-181), and then checks  INTERSECT_w phi_w^-1 B_6(code_w, b_w) = EMPTY:
   it enumerates the SMALLEST anchor list B_6 transported by its phi and probes the other words' hash sets
   (lines 184-200). This is exact (every pairing of the class has a Good_6 legal cut on some witness word): no
   pigeonhole and no peeling.
4. **Witness search** was offline "random-path / DP" (PROOF53.md line 285: "random-path / DP / FAIL 12+5"); words were
   stored for all classes (PROOF53.md line 20) in 1,726 shards and replayed by chk11 (README "wit_out/verified.txt and
   witver_*.jsonl (depth 11, 1,726 shards)"; witver lines "VER <shard> expected N covered N missing 0 extra 0 |
   CHK11 ok N bad 0").
5. **FAIL rows use non-minimal 12-move paths.** 24,290 classes (fail_list.txt, 24,290 lines, about 0.0028 % of the
   layer) have survivors after the 11-word intersection (third column of fail_list.txt, e.g. 10,146 / 6,102 / 158).
   These rows carry extra 12-move words; chk11 kills every surviving pairing with a Good_5 legal cut on some
   12-word (12 + 5 = 17; F5 masks = ext/good_d5; chk11.cpp lines 105-129 and 196-207, 4,096 cuts enumerated).
   fc_all_*.jsonl records these closures ("FC dn ...").
6. Path lengths: 11 + 6 for almost every class, 12 + 5 for FAIL rows; d <= 10 uses greedy descent plus a universal
   depth-7 family (B_7 empty); d = 12 uses 12 + 5 for all 17,470 rows (10,751 CERT + 6,719 UNSAT_PC).
7. Rates: every class certified (README; PROOF53.md line 96: "bad 0"); the split between "PIG-like" and "needs
   exact pairing check" is not reported in this form. The B_6 set sizes are NOT in the extracted archive (the
   2_bsets zip is absent: artifacts/byun/main/P1_53_OBTM_verification has no bsets/ directory).
8. Runtime/hardware: Google Colab (colab_pull_local/; PROOF53.md line 147 "Colab 2026-10-08"); no CPU-hour totals
   were found in the files read.

## Q2. What makes it fast enough for 860 M classes?
- Precomputation moves the work out of the per-class loop: B_6 is computed ONCE per (code, parity) by an exhaustive
  pairing search, and the per-class check costs about |smallest transported B_6| x (#witness words) hash probes,
  independent of the 1,352,078 canonical masks that G4's per-row union and peel touch (G4 E023: 3 s/row with the U5
  table, about 2.6e9 CPU-s for the layer).
- Only a FEW witness words per class are replayed (chosen offline), not every shortest descent; their phi are
  computed by replay, with no 9.2 GB U5 table.
- Exactness by enumeration of the bad side: when B_6 is small, the empty intersection is cheaper and stronger than
  peeling a residual of ~10^5-10^6 masks.

## Consequences for G4 (OBTM <= 52)
- The same architecture needs B-sets over a B16-SAFE family: B_SS6(c, s) = pairings with no legal cut in
  SwitchSafe_6_full(c). SS6_full is about 74 % of Good_<=6 by size, so B_SS6 is larger than Byun's B_6; its size is
  the first number to compute (G4 already has a pairing DFS: E007 PC search, docs/early_reduction_math.md §4).
- The FAIL branch maps onto E026-A's SwitchSafe_5 with 12-move words (Stage C).
- A G4 implementation must be clean-room: own B-set enumeration, own witness search, own checker; Byun's chk11 /
  bsets / witnesses must not be used as inputs.
