# E034: class transport for OBTM ≤ 52 (PO-13d, PO-15b), D4h invariance of E₃ / R / B₁₆, and the SwitchShift rule

**Status: PROVED** (session 31 / E034), with every finite hypothesis checked exhaustively by
scripts/e034_transport_check.py (results/E034/obtm_transport_check.json, results/E034/e3_r_d4h_invariance.json; no
sigtab input). Author-written proofs, not yet independently reviewed.

This note replaces the conditions PO-13d (Byun's Lemma 2, REPORTED) and PO-15b (its extension to non-shortest words,
ARGUED) of the OBTM ≤ 52 theorem (docs/obtm52_theorem.md), and upgrades the SwitchShift rule (Lemma B1c of that
theorem, formerly AUDITED). It plays the role that docs/e013_bt10_math.md §2 plays for BT ≤ 50, but its main theorem
transports whole solutions rather than certificate objects, which makes it independent of how a certificate was
found or which verdict engine produced it.

* §0 fixes notation.
* §1 lists the finite facts, each checked exhaustively.
* §2 proves Lemma D: E₃, R and B₁₆ are invariant under conjugation by D4h.
* §3 proves Theorem T1 (transport; PO-13d and PO-15b), with the witness-transport corollary.
* §4 proves the coverage form T1-R (Byun's Lemma 2 conclusion for our families), a second, independent route.
* §5 restates Lemma B1a with "some rotation".
* §6 proves Lemma SS (SwitchShift).
* §7 shows where T1 enters the composition of OBTM ≤ 52, with Remark C on the four colour-complement preimages.
* §8 lists what this note does not cover.

## 0. Notation

**Model** (scripts/e017_cube3d.py; docs/bt50_theorem.md §1).
* A sticker slot is a pair (p, n) with p ∈ {−3,−1,1,3}³ a cubie position and n the outward normal. There are 96 slots.
* An element E is a permutation of the slots, written as the array E[j] = source slot of the sticker that ends in slot j.
  The product is (a·b)[j] = a[b[j]].
* Every element used here is induced by signed permutation matrices acting on (p, n), layer by layer for a turn and
  globally for a symmetry. So it maps the stickers of the cubie at a position q onto the stickers of one cubie
  position. Write P(E)(q) for the position whose stickers end at q, that is, the position of E[slot at q].
* P is a homomorphism: P(a·b) = P(a)∘P(b). Indeed b[slot at q] lies at position P(b)(q), and a maps every slot at that
  position to a slot at position P(a)(P(b)(q)).
* 𝓜 is the set of 36 OBTM moves: 3 axes × 4 outer blocks {1}, {4}, {1,2}, {3,4} × 3 powers.
* 𝓡 is the set of the 24 proper rotations (det +1) of O_h.
* O_h is the set of all 48 symmetries. D4h is the set of the 16 elements of O_h that fix the R/L axis as a line.
* μ := diag(−1, 1, 1), the mirror that exchanges the R and L faces.

**States.**
* G := ⟨𝓜 ∪ 𝓡⟩ is the set of labelled states: every position of the cube, in every orientation, with its identical
  pieces labelled.
* For X ∈ G, X[j] is the home slot of the sticker in slot j, and home_X := P(X) maps each position to the home
  position of the cubie standing there.
* Applying a move or rotation w gives X·w.
* A centre's colour is fixed by its home position: the axis and sign of the coordinate ±3.
* Two wings are *twins* if their home positions form an edge's two wing positions, so they have the same colours.
  partner(q) is q with its ±1 coordinate negated.
* A *relabelling* λ swaps the labels of the two wings of each edge in a set P of edges: λ acts on home slots, and
  λX := (λ[X[j]])_j. It is *even* if |P| is even.
* The same physical cube is represented by every relabelling of X.

**Words.**
* A word W = (w₁, …, w_n) has letters w_i ∈ 𝓜 ∪ 𝓡.
* Its cost is |W| := #{i : w_i ∈ 𝓜}; rotations are free.
* X·W := X·w₁⋯w_n.

**Raw coordinate** (Byun's r54; docs/bt50_theorem.md §3; scripts/e013_phys_verify.py `coord`).
* γ is the unique bijection from cube3d centre slots to r54 centre slots that carries the 36 cube3d OBTM centre actions
  onto the r54 `center_move` tables (E017, E028).
* For X ∈ G:
  * A(X) = {γ(j) : X[j] has colour R or L}; B(X) is the same for U/D, and C(X) the same for R alone;
  * p(X) = sign of P(X) restricted to the 24 wing positions (0 = even);
  * x(X) := enc(A, B, C, p), with enc the r54 raw encoding. It ranks A absolutely, B relative to the complement of A and
    C relative to A, the last two by `relative_rank` (scripts/e017_cube3d_audit.py).
* The 48 r54 symmetries S_k have centre arrays s_k (results/E013/sym_tables.txt). They act by
  S_k(A, B, C, p) = (s_k*A, s_k*B, s_k*C, p), where s*M := {x : s[x] ∈ M}; the parity is kept by definition
  (`transform_state`).
* The *class* of a raw state y is {S_k(y) : k}, and rep(q) is the index representative of class q. There are 6,902,491,710
  classes. The depth of a class is its nib value.

**Stage-3 objects** (scripts/e017_cube3d_key.py, docs/bt50_theorem.md §4).
* LOW is the H3_BT orbit of one wing position, and HIGH is its complement. LOW_e and HIGH_e denote the wing positions
  of edge e (Fact F10).
* For Y ∈ G:
  * Y is *structural* if:
    * every pair of twins occupies one LOW and one HIGH position;
    * the number f(Y) of LOW positions holding a wing whose home is in HIGH is even;
    * every centre stands on a face of its own colour's axis.
  * On structural states:
    * π_Y is the involution on wing positions that swaps the positions of each twin pair;
    * ψ_Y(i) := edge of π_Y(HIGH_i), a permutation of the 12 edges;
    * δ_Y(i) := edge of home_Y(HIGH_i), a bijection since the HIGH positions hold one wing of every twin pair, and
      D_Y := δ_Y⁻¹;
    * cperm_Y := P(Y) restricted to the 8 corner positions;
    * m_a(Y) := the 8-bit mask of the centre positions on axis a (in sorted order) that hold the + colour of a;
    * bit(Y) := par(cperm_Y) ⊕ par(D_Y);
    * N is the K4 normal form (complement ud if its bit 0 is clear, complement fb if its bit 0 is clear, complement rl
      if exactly one of these happened).
  * key(Y) := (ψ_Y, N(m_ud, m_fb, m_rl), bit(Y)) if Y is structural, and None otherwise.
* C3 is the H3_BT orbit of the solved centre key (ud, fb, rl, bit), with 29,400 elements (`c3_orbit`).
* E₃ := {Y : key(Y) ≠ None, ψ_Y even, (N(m), bit) ∈ C3}, and R := {Y : key(Y) = key(solved)}.
* H3_OBTM is the 20 moves U U2 U′ F F2 F′ D D2 D′ B B2 B′ R2 L2 Uw2 Rw2 Fw2 Dw2 Lw2 Bw2.
* For Y ∈ E₃, d₃(Y) := min{n : ∃ h₁,…,h_n ∈ H3_OBTM with Y·h₁⋯h_n ∈ R}.
* B₁₆ := {Y ∈ E₃ : d₃(Y) = 16}. E019 and E032 computed d₃ on all of E₃ and this set (component O11).

**Good words.** For X ∈ G and L ≥ 1, Good(X, L) means there is a word W with X·W ∈ E₃ such that either |W| ≤ L − 1,
or |W| = L and X·W ∉ B₁₆. Good(X, L) implies Good(X, L′) for every L′ ≥ L. Good(X·m, L − 1) with m ∈ 𝓜 implies
Good(X, L): prepend m.

## 1. Finite facts (exhaustive; results/E034)

| Id | Fact | Count |
|---|---|---|
| F1 | For every g ∈ O_h, the conjugation m ↦ g⁻¹mg is a bijection of 𝓜. A proper g keeps the power, an improper g sends e ↦ 4 − e, and outer and wide blocks are preserved | 48/48 (24 proper, 24 improper) |
| F2 | g⁻¹𝓡g = 𝓡 for every g ∈ O_h | 48/48 |
| F3 | For every k there is exactly one g_k ∈ O_h whose centre action in r54 numbering, γ∘P(g_k)∘γ⁻¹ on centre slots, equals s_k. k ↦ g_k is a bijection, and g_k is proper iff the r54 flag of k is 1 | 48/48, 48/48 |
| F4 | μ ∈ D4h is improper. Its colour relabelling (colour of μ⁻¹[h] against colour of h) is R ↔ L with U, D, F, B fixed | yes |
| F5 | Every rotation acts on the 24 wing positions by an even permutation (so does every reflection) | 24/24 (24/24) |
| F6 | relative_rank(K, M) = relative_rank(K, K ∖ M) for every selection of 4 of 8 and of 8 of 16 container positions | 70/70, 12,870/12,870 |
| F7 | g⁻¹·H3_OBTM·g = H3_OBTM holds exactly for g ∈ D4h | 16/16, and for no other g |
| F8 | For each s ∈ D4h, with f := P(s): f maps wing positions to wing positions; edge(f(q)) = f̄(edge(q)) for a permutation f̄ of the edges; f(partner(q)) = partner(f(q)); f(LOW) is LOW or HIGH (λ_s = 0 or 1); f maps centre positions of axis a to centre positions of axis τ(a), and the colour relabelling of s maps colours of axis a to colours of axis τ(a) with a sign ε_a; f maps corner positions to corner positions | 16/16 (λ = 0: 8, λ = 1: 8); outside D4h, f(LOW) is mixed for 32/32 |
| F9 | For each s ∈ D4h, all 70³ = 343,000 axis-consistent centre colourings m and both bits b: (N(m), b) ∈ C3 ⟺ (N(Γ_s m), b) ∈ C3. Here Γ_s is the centre map of F8 (positions along f, complement on axes with ε = −1). N(Γ_s m) depends only on N(m), the induced map on normal forms is a bijection, and the solved centre key is fixed | 10,976,000 checks, 0 violations; 16/16 |
| F10 | Each edge has exactly one LOW and one HIGH wing position, and partner exchanges them | 12/12, 24/24 |
| F11 | r54 move squares with k′ = k: for every (k, m) exactly one m′ = σ_k(m) has s_k∘C_m = C_{m′}∘s_k (centres), W_k∘LM_m = LM_{m′}∘W_k (wings) and par(m) = par(m′). σ_k is a bijection of 𝓜. The other solutions (k′ ≠ k, 864 of them) are exactly the 18 wide moves × 48, from Uw = Dw′·rotation | 1728/1728, 48/48 |
| F12 | Square–conjugation agreement: σ_k(g_k⁻¹ m g_k) = m | 1728/1728 |
| F13 | Targets: the 18 G4OBTM1 targets are permuted by the 48 S_k; all W_k and ρ_t are even; LM parities equal the r54 parities | 864/864; 48/48, 18/18; 36/36 |
| F14 | Frame change Φ_{k,t′} := ρ_{t′}⁻¹∘W_k∘ρ_t (t = S_k(t′)) is the wing action of an element of D4h with the properness of k. There are 16 distinct maps. Codes: 0→0, 46→46, 18↔56, 28↔54 (both, for proper and improper k) | 864/864 |
| F15 | Family covariance Φ_{k,t′}(F(c_t)) = F(c_{t′}) (masks mod complement) for Good36_d0..d7, SafeGood6, SwitchSafe6, SS6full, SS6_complete, SS5 | 864/864 each, 0 differing masks |
| F16 | Flip merge: r⁻¹m²r ∈ H3_OBTM whenever r⁻¹mr ∉ H3_OBTM (m ∈ 𝓜) | 128/128 (D4h rotations), 384/384 (all rotations) |
| F17 | The 27 rotation-reduced OBTM36 moves cover 𝓜 up to rotation and are closed up to rotation under O_h | 36/36, 48/48 |
| F18 | x(X·m) = x(X)·m for m ∈ 𝓜: the centre actions of 𝓜 are the r54 centre tables and the LM parities are the r54 parities | 36/36 tables, 36/36 parities |
| F19 | K := {id, x, y², y²x} ⊂ D4h ∩ 𝓡 (x: 90° about the R/L axis, exchanging the axes {U,D} ↔ {F,B} and fixing R, L; y²: 180° about the U/D axis, R ↔ L). Each element acts evenly on the 24 wing positions. Left multiplication X ↦ s·X fixes A(X) and p(X), replaces B by B or Ā ∖ B and C by C or A ∖ C, and s ↦ (flip B, flip C) is a bijection K → Z₂ × Z₂, so for every X exactly one s ∈ K reaches each of the four choices. K is a transversal of the kernel {id, x²} of this action of D4h ∩ 𝓡, not a subgroup: none of the 3 subgroups of order 4 acts simply transitively (all 4-subsets checked). The fibres of relative_rank are exactly the complement pairs | 4/4 in D4h ∩ 𝓡, 4/4 even, 4/4 start choices; 0/3 subgroups; 35 and 6,435 fibres |

The same run replays the identities proved below on random states, as regressions; these are not part of the proof:
* x(T_k X) = S_k x(X): 14,400/14,400;
* word transport: 14,400/14,400;
* Lemma D's key formula and E₃ status: 150/150 E₃ and 150/150 non-E₃ states per element of D4h;
* Lemma SS: 1,200/1,200 states, 366 of them with flipped wings, with α = β and relabelling invariance 1,200/1,200;
* F19 on physical cubes: the colour sets of s·X and X·(W, s) = φ_s((s·X)·W), 1,200/1,200 each (own random stream).

## 2. Lemma D (D4h invariance of E₃, R, d₃ and B₁₆)

**Lemma D.** For every s ∈ D4h and Y ∈ G, put φ_s(Y) := s⁻¹·Y·s. Then:
* φ_s(E₃) = E₃;
* φ_s(R) = R;
* d₃(φ_s Y) = d₃(Y) on E₃;
* φ_s(B₁₆) = B₁₆.

*Proof.*

Let f := P(s), so that P(s⁻¹) = f⁻¹.

1. **Homes.** home_{φ_s Y} = f⁻¹∘home_Y∘f, because P is a homomorphism (§0). For a centre position q, the colour of
   φ_s Y at q is the colour that the colour relabelling of s assigns to the colour of Y at f(q).

2. **Twins.** Positions q, q′ hold twins in φ_s Y iff home_{φY}(q′) = partner(home_{φY}(q)). By step 1 and
   f∘partner = partner∘f (F8), this holds iff home_Y(f q′) = partner(home_Y(f q)), that is, iff f(q), f(q′) hold twins
   in Y. Hence π_{φY} = f⁻¹∘π_Y∘f. By F8, f⁻¹ maps {LOW, HIGH} onto {LOW, HIGH}, possibly exchanging them, so every twin
   pair spans LOW and HIGH in φ_s Y iff it does in Y.

3. **Flip count.**
   * If λ_s = 0, f(LOW) = LOW and the home type is kept, so f(φY) = f(Y).
   * If λ_s = 1, f(φY) is the number of HIGH positions of Y holding a wing with home in LOW. Count the 12 LOW positions
     and the 12 wings with home in LOW: #(LOW-home wings in HIGH) = 12 − #(LOW-home wings in LOW) = f(Y).
   * In both cases f(φY) = f(Y).

4. **Centre axes.** By F8, positions and colours of axis a both go to axis τ(a). So every centre is on its own axis in
   φ_s Y iff it is in Y. By steps 2 to 4, φ_s Y is structural iff Y is.

5. **ψ.** Let Y be structural. Then ψ_{φY}(i) = edge(f⁻¹(π_Y(f(HIGH_i)))) = f̄⁻¹(edge(π_Y(f(HIGH_i)))).
   * If λ_s = 0: f(HIGH_i) = HIGH_{f̄(i)}, so ψ_{φY} = f̄⁻¹∘ψ_Y∘f̄.
   * If λ_s = 1: f(HIGH_i) = LOW_{f̄(i)}, and π_Y(LOW_e) = HIGH_{ψ_Y⁻¹(e)}, so ψ_{φY} = f̄⁻¹∘ψ_Y⁻¹∘f̄.
   * In both cases par(ψ_{φY}) = par(ψ_Y), and ψ_Y = id implies ψ_{φY} = id.

6. **δ.**
   * If λ_s = 0: δ_{φY} = f̄⁻¹∘δ_Y∘f̄.
   * If λ_s = 1: δ_{φY}(i) = f̄⁻¹(edge(home_Y(LOW_{f̄ i}))). The wing at LOW_e is the twin of the wing at
     HIGH_{ψ_Y⁻¹(e)}, and twins share an edge, so δ_{φY} = f̄⁻¹∘δ_Y∘ψ_Y⁻¹∘f̄.
   * So par(D_{φY}) = par(D_Y) ⊕ λ_s·par(ψ_Y).
   * cperm_{φY} = f⁻¹∘cperm_Y∘f on the corner positions (F8), so its parity is kept.
   * Hence bit(φY) = bit(Y) whenever ψ_Y is even.

7. **Centre key.** The raw centre masks of φ_s Y are Γ_s(m(Y)) (F8, step 1), so its centre key is N(Γ_s m). This
   depends only on N(m) (F9).

8. **E₃ and R.** Y ∈ E₃ means: Y is structural, ψ_Y is even and (N(m), bit) ∈ C3. By steps 2 to 7 and F9 this is
   equivalent to: φ_s Y is structural, ψ_{φY} is even and (N(Γ_s m), bit) ∈ C3, that is, φ_s Y ∈ E₃. If
   key(Y) = key(solved), then ψ_{φY} = id, N(Γ_s m) is the solved centre key (F9), and bit(φY) = bit(Y) = 0, so
   φ_s Y ∈ R. D4h is a group, so φ_s⁻¹ = φ_{s⁻¹}, and therefore φ_s(E₃) = E₃ and φ_s(R) = R.

9. **d₃ and B₁₆.** φ_s(Y·h) = φ_s(Y)·φ_s(h), and φ_s(H3_OBTM) = H3_OBTM (F7). So Y·h₁⋯h_n ∈ R iff
   φ_s(Y)·φ_s(h₁)⋯φ_s(h_n) ∈ R, which gives d₃(φ_s Y) ≤ d₃(Y). Applying the same to s⁻¹ gives equality, and therefore
   φ_s(B₁₆) = B₁₆. ∎

## 3. Theorem T1 (OBTM class and fixed-length word transport)

For k ∈ {0, …, 47}:
* g_k is as in F3;
* H_k := id if g_k is proper and μ otherwise;
* R_k := H_k⁻¹·g_k, a proper rotation (det(μ⁻¹g_k) = (−1)(−1) = 1);
* T_k(X) := H_k⁻¹·X·g_k = (H_k⁻¹ X H_k)·R_k for X ∈ G.

For a word W = (w₁, …, w_n), put W^{(k)} := (g_k⁻¹w₁g_k, …, g_k⁻¹w_ng_k, g_k⁻¹H_k).

**Theorem T1.** For every k, every X ∈ G, every word W and every L ≥ 1:
1. T_k(X) ∈ G, T_k is a bijection of G, and x(T_k X) = S_k(x(X)).
2. W^{(k)} is a word, |W^{(k)}| = |W|, and T_k(X)·W^{(k)} = H_k⁻¹·(X·W)·H_k.
3. Good(X, L) ⟺ Good(T_k X, L).

*Proof of 1.*
* **T_k(X) ∈ G.** By F1 and F2, μ⁻¹𝓜μ = 𝓜 and μ⁻¹𝓡μ = 𝓡, so μ⁻¹Gμ = G. Hence T_k(X) = (H⁻¹XH)·R_k ∈ G.
* **Bijection.** The map X′ ↦ H X′ g_k⁻¹ is an inverse.
* **Centres.** For a centre slot j, T_k(X)[j] = H⁻¹[X[g_k[j]]]. By F4, the colour of H⁻¹[h] is the colour of h
  (H = id), or that colour with R and L exchanged (H = μ); in both cases the colour pair is the same. Hence
  A(T_k X) = {γ(j) : X[g_k[j]] ∈ RL}. By F3, γ(g_k[γ⁻¹(x)]) = s_k[x], so A(T_k X) = s_k*A(X), and likewise
  B(T_k X) = s_k*B(X).
* **R colour.** If H = id, then C(T_k X) = s_k*C(X). If H = μ, the R-coloured centres of T_k X are those whose source
  is L-coloured, so C(T_k X) = s_k*(A ∖ C) = s_k*A ∖ s_k*C. By F6 the encoding of C relative to A is unchanged by
  complementation within A, so enc gives the same value.
* **Parity.** P(T_k X) = P(H)⁻¹∘P(X)∘P(g_k) on the wing positions. Its sign is
  sign(P(X))·sign(P(H))·sign(P(g_k)) = sign(P(X))·sign(P(R_k)) = sign(P(X)) by F5. So p(T_k X) = p(X).
* Hence x(T_k X) = enc(s_k*A, s_k*B, s_k*C, p) = S_k(x(X)).

*Proof of 2.* By F1 and F2, each g_k⁻¹w_ig_k lies in 𝓜 if w_i ∈ 𝓜 and in 𝓡 if w_i ∈ 𝓡. Also g_k⁻¹H_k = R_k⁻¹ ∈ 𝓡.
So W^{(k)} is a word with the same number of letters from 𝓜, that is, |W^{(k)}| = |W|. The product telescopes:
T_k(X)·W^{(k)} = H⁻¹X g_k·g_k⁻¹w₁g_k⋯g_k⁻¹w_ng_k·g_k⁻¹H = H⁻¹(X·W)H.

*Proof of 3.*
* Let W witness Good(X, L). By part 2, T_k(X)·W^{(k)} = φ_H(X·W) with H ∈ {id, μ} ⊆ D4h (F4).
* By Lemma D, φ_H(X·W) ∈ E₃, and φ_H(X·W) ∉ B₁₆ iff X·W ∉ B₁₆. Also |W^{(k)}| = |W|. So W^{(k)} witnesses
  Good(T_k X, L).
* **Converse.** If V witnesses Good(T_k X, L), put V′ := (g_k v₁ g_k⁻¹, …, g_k v_n g_k⁻¹, g_k H_k⁻¹). This is a word
  of the same cost by F1 and F2, since g_k H_k⁻¹ is proper. Then X·V′ = H·(T_k(X)·V)·H⁻¹, which is in E₃ and in B₁₆
  iff T_k(X)·V is (Lemma D with s = H⁻¹). ∎

**Corollary T1.1 (PO-13d).** Let q be a class, y₀ a raw state of q and L ≥ 1. If Good(X, L) holds for every X ∈ G with
x(X) = y₀, then Good(X′, L) holds for every X′ ∈ G with x(X′) ∈ q.

*Proof.* Since x(X′) ∈ q, x(X′) = S_k(y₀) for some k. Put X := T_k⁻¹(X′) ∈ G. Applying part 1 to X gives
S_k(x(X)) = x(X′) = S_k(y₀), and S_k is injective on raw states, so x(X) = y₀. By hypothesis Good(X, L) holds, and
Good(X′, L) = Good(T_k X, L) follows by part 3. ∎

**Corollary T1.2 (PO-15b).** Corollary T1.1 makes no assumption on the words used for y₀: their length, whether the
phase-1 part is shortest, descending, or contains a sideways step, the stage-2 family, or how the witness was found.
In particular it applies to:
* the 11-move and 12-move phase-1 paths of depth 11 (U₁₁(SS6_complete) at 11 + 6, U₁₂(SS5) at 12 + 5);
* the 12 + 5 paths of depth 12;
* the (d − 1) + 8 routes of depths 1 … 10.

So the non-shortest case PO-15b needs nothing beyond PO-13d. ∎

**Corollary T1.3 (witness transport).** Let a certificate for y₀ provide, for a cube X with x(X) = y₀, a concrete
witness W: a phase-1 word, a reorientation, a stage-2 word, possibly with one final-syllable quarter turn replaced by
its inverse (flip merge, Lemma B1b), or the base word of a SWITCH_SAFE partner cut (Lemma B1c), and a final rotation.
Then W^{(k)} is a witness of the same cost for T_k(X), with end H_k⁻¹(X·W)H_k:
* a flip merge stays a flip merge, because g_k⁻¹m⁻¹g_k = (g_k⁻¹mg_k)⁻¹;
* the conjugated flip H⁻¹gH lies in H3_OBTM (F7, F16);
* a partner word stays a word.

No statement about the verdict engines is used: neither that SAFE / SWITCH_SAFE verdicts are invariant under symmetry,
nor any tie-break rule. They are not invariant in general; E027 dropped 4 + 4 masks of codes 28 and 54 when closing
SS6_complete under the 48 symmetries. Each witness is carried as a word. ∎

## 4. T1-R: the coverage form (Byun's Lemma 2 for our families, every length)

This section is a second route to the stage-1+2 coverage. The theorem does not need it; it shows that the certificate
objects themselves transform covariantly.

**Notation.**
* Raw states act as colour arrays: S_k(y) = y∘s_k and y·m = y∘C_m, where C_m is the r54 centre source array of m.
* LM_m is the r54 wing source array of m (from G4OBTM1).
* For a word w = m₁⋯m_ℓ of literal moves: L_w := LM_{m₁}∘⋯∘LM_{m_ℓ}. If y·w = t is a literal target,
  φ_w := L_w∘ρ_t.
* A slot map A sends a mask by bit j ↦ bit A[j], modulo complement.
* Let F be one of the families of F15 (per code). For a raw state y and an admissible word set 𝒜(y), define
  U^F_𝒜(y) := ∪_{w ∈ 𝒜(y), y·w = t target} φ_w(F(c_t)).
* 𝒜 is any of:
  * all literal OBTM words of a fixed length ℓ;
  * those whose depth profile (depth(class(y·m₁⋯m_i)))_i is a fixed sequence (descending, or with sideways steps).
* The legality bit of w is b(w) := p(y) ⊕ par(φ_w).

**Proposition T1-R.** For every raw y, every k and every 𝒜 as above:
* U^F_𝒜(S_k y) = W_k⁻¹(U^F_𝒜(y));
* w ↦ σ_k(w) := σ_k(m₁)⋯σ_k(m_ℓ) is a bijection 𝒜(S_k y) → 𝒜(y) with b(w) = b(σ_k w).

*Proof.*
1. **One move.** By F11, s_k∘C_m = C_{σ_k m}∘s_k, so S_k(y)·m = y∘s_k∘C_m = y∘C_{σ_k m}∘s_k = S_k(y·σ_k m). The parity
   bits agree because par(m) = par(σ_k m) (F11).
2. **Words.** By induction on ℓ, S_k(y)·w = S_k(y·σ_k w). The map is a bijection because each σ_k is one (F11).
   * The depth of a class is a class function, and S_k(z) lies in the class of z. So the depth profiles of w from
     S_k(y) and of σ_k w from y coincide, and 𝒜 is preserved.
   * w ends at a target t iff σ_k w ends at t′ := S_k⁻¹(t), which is a target (F13).
3. **Wing signatures.** W_k∘LM_m = LM_{σ_k m}∘W_k (F11) gives LM_m = W_k⁻¹∘LM_{σ_k m}∘W_k, and so
   L_w = W_k⁻¹∘L_{σ_k w}∘W_k.
4. **Frames.** With Φ = Φ_{k,t′} we have W_k∘ρ_t = ρ_{t′}∘Φ, so φ_w = W_k⁻¹∘L_{σ_k w}∘ρ_{t′}∘Φ = W_k⁻¹∘φ_{σ_k w}∘Φ.
   By F15, φ_w(F(c_t)) = W_k⁻¹(φ_{σ_k w}(Φ(F(c_t)))) = W_k⁻¹(φ_{σ_k w}(F(c_{t′}))). Take the union over the
   bijection w ↔ σ_k w.
5. **Legality bits.** p(S_k y) = p(y), and par(φ_w) = par(L_{σ_k w}) + par(ρ_t) = par(φ_{σ_k w}) because ρ_t and
   ρ_{t′} are both even (F13). ∎

**Remark.**
* T1-R is the conclusion of Byun's Lemma 2, with hypotheses: T (targets, F13), C (family covariance, F15), E (evenness,
  F13) and W (the word-set bijection, step 2). It holds for every fixed length ℓ.
* By F12, the raw bijection σ_k is the one induced by the physical conjugation of T1, so the two routes agree move by
  move.
* T1-R also covers certificate objects built from these families (PIG / PEEL / dual-anchor covers). A cover of every
  pairing for both legality bits at y transforms into such a cover at S_k(y), because W_k⁻¹ maps the cut set C(Q, s)
  of a pairing onto the cut set of the image pairing, for one of the two bits. Changing the chosen end of one pair flips
  the bit in both, so the bit offset is constant.
* The row-frame B₁₆-safe families (SafeU₁, the E023 pivot pull-backs) carry verdicts about end states. They are
  covered by T1 and T1.3, not by T1-R.

## 5. Lemma B1a (restated)

**Lemma B1a.** Let Z be a cube at the canonical stage-2 start of code c (Z = X·u·r_t after a phase-1 word u to a
literal target t and its finish reorientation). Suppose the pairing of Z has a legal cut M ∈ Good_b^{OBTM36}(c), and
let v be an OBTM36 word of M of minimal length (≤ b). Then:
* there is **some** proper rotation r with Z·v·r ∈ E₃;
* for every such r, ψ(Z·v·r) is even.

*Proof.*
* By the definition of Good_b(c), the abstract stage-2 state (canonical wing mask, full centre state, wing parity) of
  Z·v is one of the 18 seed states T.Rot. These are the 24 rotation images of the 6 canonical seeds
  (src/e020/p2_obtm36.cpp), so some proper rotation r carries it to a canonical seed.
* The canonical seeds have their centres in the Center3 orbit, by the definition of the six codes.
* By the domain argument of docs/bt50_theorem.md §4 (E014 Lemma L), a stage-2 end at a legal cut has f(P, H_low) = 0,
  and on a structural state the chk11 value of the low-class cut equals par(ψ). This argument concerns only the end
  state, not the move alphabet, so it applies verbatim to OBTM36 words.
* Hence Z·v·r ∈ E₃ with ψ even. ∎

**What changed and why.**
* The earlier statement fixed r as "the first rotation with X·E·r ∈ E₃" (E020's rotation order). That rule picks one
  admissible r. Every recorded verdict and witness computed with it remains a valid witness: SAFE and SWITCH_SAFE are
  universal statements over all end states Y₁ of the code slice, and they certify, for each cube, some witness (word,
  flip, rotation) ending in E₃ ∖ B₁₆.
* The "first rotation" rule is not equivariant under symmetry. Nothing in the proof needs it to be. Under T_k, a
  witness's rotations r are carried to g_k⁻¹ r g_k, and the trailing rotation g_k⁻¹H_k is appended (T1 part 2).
* The transported end H⁻¹(X·W)H stays in E₃ ∖ B₁₆ by Lemma D.
* E028's observation that B₁₆ need not be invariant under re-holding (Y ↦ Y·r for r ≠ id; 600/600 samples were equal)
  is not used anywhere.

Lemma B1b (flip merge) and Lemma B1c (escape semantics) are unchanged. B1c now cites Lemma SS (§6) for the SwitchShift
formula.

## 6. Lemma SS (SwitchShift)

**Setting.** X is at the stage-2 start of code c, and M₁ ≠ M₂ are two legal cuts of its pairing.
* Legal cuts of one cube share the cube's legality bit. Changing the chosen end of one pair flips the bit (cut_bit:
  crossing parity ⊕ the parity of the number of pairs cut at their larger end). So M₁ and M₂ differ on an even number
  of pairs. Complementation changes all 12 pairs, which is also even.
* Hence the relabellings X₁ and X₂ of X with cuts M₁ and M₂ satisfy X₂ = λX₁ for an even relabelling λ.
* w_i is the base word of M_i. E_i is its cube element, r_i its final rotation, and Y_i := X_i·E_i·r_i ∈ E₃ (B1a).
* h := (E₁r₁)⁻¹(E₂r₂) ∈ G and src := P(h), so for any Z, home_{Z·h} = home_Z∘src.

**Lemma SS.** Let Y₁ ∈ E₃, h ∈ G, and let λ be an even relabelling with Y₂ := λ(Y₁·h) ∈ E₃. This covers the setting
above, because X₂E₂r₂ = λ(X₁E₂r₂) = λ(Y₁·h). Write ψ₁, N₁ = N(m(Y₁)) and bit₁ for the parts of key(Y₁). Then
key(Y₂) = (ψ₂, N₂, bit₂), where:
1. **Pairing.** π_{Y₂} = src⁻¹∘π_{Y₁}∘src. Here π_{Y₁} is given by ψ₁ (π_{Y₁}(HIGH_j) = LOW_{ψ₁(j)}), and
   ψ₂(i) = edge(src⁻¹(π_{Y₁}(src(HIGH_i)))). This position lies in LOW.
2. **Centres.** src maps the centre positions of each axis to the same axis. N₂ = N(Π(n)) for any raw masks n with
   N(n) = N₁, where Π(n) has bit q set on the axis of q iff n has the bit of src(q) set.
3. **Bit.** bit₂ = bit₁ ⊕ par(src on the 8 corner positions) ⊕ par(β), where
   * β(i) := k if src(HIGH_i) = HIGH_k;
   * β(i) := ψ₁⁻¹(k) if src(HIGH_i) = LOW_k;
   * β is a permutation of the 12 edges.
   * Equivalently, bit₂ = bit₁ ⊕ par(src_K) ⊕ par(α) ⊕ par(ψ₁) ⊕ par(ψ₂), where α(j) := i if src(LOW_j) = LOW_i and
     α(j) := ψ₁(k) if src(LOW_j) = HIGH_k. On E₃ the parities of ψ₁ and ψ₂ are even, so par(α) = par(β).

Each right-hand side is a function of key(Y₁) and h alone.

*Proof.* Put Z := Y₁·h, so that Y₂ = λZ.

**Step 0 (relabelling).** Let λ swap the twins of the edges in P, with |P| even. Let ι swap each home position of an
edge in P with its partner, so home_{λZ} = ι∘home_Z.
* λ moves no wing, so the twin pairs occupy the same positions in λZ as in Z. Hence π_{λZ} = π_Z, and the span
  condition and ψ agree.
* ι preserves edges, so δ_{λZ} = δ_Z. Centres and corners are untouched.
* Flip count. For an edge e ∈ P, its two wings stand at one LOW and one HIGH position, since twin pairs span
  LOW/HIGH in Y₂ and so in Z. The wing at the LOW position changes home type because partner exchanges LOW and HIGH
  (F10). Each e ∈ P therefore changes f by exactly 1, so f(λZ) ≡ f(Z) + |P| ≡ f(Z) (mod 2).
* Hence Z is structural with ψ_Z = ψ_{Y₂} (even), the same centres and the same bit. So Z ∈ E₃ and key(Z) = key(Y₂).
* It remains to compute key(Z).

**Step 1 (pairing).** home_Z = home_{Y₁}∘src. So Z has at q the wing that Y₁ has at src(q), and its twin stands in
Y₁ at π_{Y₁}(src q), hence in Z at src⁻¹(π_{Y₁}(src q)). This gives π_Z = src⁻¹∘π_{Y₁}∘src. Since Z is structural,
π_Z(HIGH_i) ∈ LOW, and ψ₂(i) = edge(π_Z(HIGH_i)) as stated. By definition of ψ₁, the twin of the wing at HIGH_j
stands at LOW_{ψ₁(j)}, so π_{Y₁} is determined by ψ₁.

**Step 2 (centres).**
* The centre of Z at q is the centre of Y₁ at src(q). It has its own axis as a centre of Z, because Z is structural,
  so the axis of q is its colour's axis. It also has its own axis as a centre of Y₁, so the axis of src(q) is the same
  colour's axis. So src preserves the axis of every centre position.
* Hence m(Z) = Π(m(Y₁)).
* The normal form N is constant on the orbits of K4 := {id, ud+fb, ud+rl, fb+rl} (complementing two masks):
  * ud+fb: both tests flip, their xor is unchanged, and the output equals the input's normal form;
  * ud+rl: exactly one test flips, so rl is complemented once more, which cancels the input complement;
  * fb+rl: likewise.
* Π permutes positions within each axis, so it commutes with complementing a whole axis mask: Π(κn) = κΠ(n) for
  κ ∈ K4.
* If N(n) = N(m(Y₁)), then n = κ m(Y₁) for some κ ∈ K4, because N(n) lies in the K4-orbit of n. Therefore
  N(Π n) = N(κ Π(m(Y₁))) = N(Π(m(Y₁))) = N(m(Z)).

**Step 3 (bit).**
* cperm_Z = cperm_{Y₁}∘src_K, so par(cperm_Z) = par(cperm_{Y₁}) ⊕ par(src_K).
* δ_Z(i) = edge(home_{Y₁}(src(HIGH_i))):
  * if src(HIGH_i) = HIGH_k, this is δ_{Y₁}(k);
  * if src(HIGH_i) = LOW_k, the wing there is the twin of the wing at HIGH_{ψ₁⁻¹(k)}, and twins share an edge, so it is
    δ_{Y₁}(ψ₁⁻¹(k)).
  * Hence δ_Z = δ_{Y₁}∘β.
* δ_Z and δ_{Y₁} are bijections because Z and Y₁ are structural, so β = δ_{Y₁}⁻¹∘δ_Z is a permutation. Then
  par(D_Z) = par(δ_Z) = par(D_{Y₁}) ⊕ par(β), and bit₂ = bit₁ ⊕ par(src_K) ⊕ par(β).

**Step 4 (α form).**
* δ^L_Y(j) := edge(home_Y(LOW_j)) = δ_Y(ψ_Y⁻¹(j)) on structural Y, so δ^L = δ∘ψ⁻¹.
* As in step 3, δ^L_Z = δ^L_{Y₁}∘α:
  * if src(LOW_j) = LOW_i, the value is δ^L_{Y₁}(i);
  * if src(LOW_j) = HIGH_k, it is δ_{Y₁}(k) = δ^L_{Y₁}(ψ₁(k)).
* Hence δ_Z = δ^L_Z∘ψ₂ = δ_{Y₁}∘ψ₁⁻¹∘α∘ψ₂, and par(β) = par(ψ₁) ⊕ par(α) ⊕ par(ψ₂). ∎

**Corollary SS (flips).** For g ∈ H3_OBTM: E₃ is closed under H3_OBTM, so Y₂·g ∈ E₃, and Y₂·g = λ(Y₁·(hg)).
Hence key(Y₂·g) is given by Lemma SS with h replaced by hg. So SWITCH_SAFE decides "Y₂ ∉ B₁₆, or Y₂·g ∉ B₁₆ for a
flip g of M₂'s base word" from key(Y₁) and the fixed elements h and hg alone. B₁₆ is a set of keys: it is a union of
E₃ key cells, because d₃ depends only on the key; key-equal states have the same H3_OBTM-distance to R, since moves act
on keys by Lemma SS with h a move.

**Status of the implementations.**
* The two engines implement the two forms: switch_stream uses α and indep_switch_verify uses β, and the latter asserts
  their parity identity on every call.
* Step 4 proves the forms equal.
* Lemma SS proves the rule. The engines' correctness remains a computation: component O6, with SS5 independently
  reproduced in full and the other families checked by sampled second implementation and physical replays.
* E034 replays the lemma on 1,200 literal state pairs (366 with flipped wings) and checks relabelling invariance on
  1,200 cases, as a regression.

## 7. Where T1 enters the composition

**Proposition R** (the existing certificates, unchanged; LOCAL_CERTIFIED components O2, O5, O8 and O9 with O4, O6,
O10 and O11):
* **R1.** For each depth-1 class z, every X with x(X) = rep(z) satisfies Good(X, 8). This uses the closed families
  SafeU₁ / U7S6 / E023 pull-backs, covering every pairing and both legality bits, with B1a, B1c and Lemma SS.
* **R2.** Every class at depth d ∈ 1..10 contains a raw state y with a move m ∈ 𝓜 such that y·m lies in a class of
  depth d − 1. The forward marking of po13c_nosigtab gives y = rep(X′)·m′ with X′ at depth d − 1, and m = m′⁻¹. Every
  depth-0 class contains a raw state with a move into a depth-1 class.
* **R3, R4.** For each class q of depth 11 or 12, every X with x(X) = rep(q) satisfies Good(X, 17) (E031, E029).

**Remark C (colour complements).** The certificates are computed for one decoding (A₀, B₀, C₀, p₀) of a raw state
y₀ = rep(q). Since relative_rank is complement-invariant (F6), y₀ has the four centre-colour preimages
(B, C) ∈ {B₀, Ā₀ ∖ B₀} × {C₀, A₀ ∖ C₀}, with the same A₀ and p₀ (F19). If Good(X₀, L) holds for every X₀ ∈ G in the
canonical (A₀, B₀, C₀, p₀), then it holds for every X ∈ G with x(X) = y₀:
* by F19 a unique s ∈ K puts X₀ := s·X ∈ G into (A₀, B₀, C₀, p₀);
* if W witnesses Good(X₀, L), then W′ := (W, s) has |W′| = |W|, since s is a rotation;
* X·W′ = s⁻¹(X₀·W)s = φ_s(X₀·W);
* s ∈ D4h, so by Lemma D, W′ witnesses Good(X, L).

Remark C is the step from the certificates to "every X with x(X) = rep(q)" in R1, R3 and R4.

**Theorem.** Good(X, 17) holds for every X ∈ G.

*Proof.* Let x(X) lie in the class q, of depth d.
* **d ∈ {11, 12}:** R3 or R4 together with Corollary T1.1.
* **d ∈ 1..10:** by induction on d, every X over a depth-d class satisfies Good(X, d + 7).
  * For d = 1 this is R1 with T1.1.
  * For 2 ≤ d ≤ 10, take y and m from R2. Every X with x(X) = y has x(X·m) = y·m in a depth-(d − 1) class. The
    physical moves realise the r54 move tables (centres 36/36, wing parity 36/36). By induction Good(X·m, d + 6), hence
    Good(X, d + 7). T1.1 extends this from y to the whole class.
* **d = 0:** likewise with one move into a depth-1 class, which gives Good(X, 9).
* Since d + 7 ≤ 17, monotonicity gives Good(X, 17). ∎

The total then follows as before (docs/obtm52_theorem.md §7):
* if the witness has length ≤ 16, the end is in E₃ and d₃ ≤ 16, so the total is 16 + 16 + 20 = 52;
* if it has length 17, the end is in E₃ ∖ B₁₆ and d₃ ≤ 15, so the total is 17 + 15 + 20 = 52.

**Why E032's obstacle does not arise.** E032 §8 estimated that a machine discharge of PO-13d would have to run the
certificate on all Σ 48/|Stab| = 331,292,911,950 symmetric images. T1 avoids this: it transports solutions through
the map T_k(X) = H⁻¹Xg, a cost-preserving bijection of the labelled cube group (E035 wording; it is the
conjugation automorphism X ↦ H⁻¹XH followed by right translation by the rotation R = H⁻¹g, so T_k(id) = R ≠ id in
general and T_k is not itself a group automorphism), so the certificate is never re-run. The only finite inputs are F1–F10 and F19,
about the 96-sticker model and the r54 tables.

## 8. Scope and trust

* **Proved here:**
  * T1 (PO-13d and PO-15b), Corollaries T1.1–T1.3 and Proposition T1-R;
  * Lemma D;
  * Remark C (colour complements);
  * Lemma B1a as restated;
  * Lemma SS.
* **Exhaustive finite inputs:** F1–F19, in results/E034. The random replays are regressions only.
* **Not covered here (unchanged components of the theorem's trusted computing base):**
  * the correctness of the computations that produced the certificates and tables: phase-1 nib (O2), OBTM36 tables
    (O4; layer 7 has no second implementation), PO-13c/b/e certificates (O5, O8, O9), switch verdicts (O6; SS6_complete
    and SwitchSafe_7/6 have SAMPLED second-implementation checks), stage 3 (O11);
  * the physical model (O0);
  * PO-9 (Rokicki et al. 2013).
* **Review:** these proofs are author-written. Independent review and reproduction are invited.

## 9. E035 addendum (audit hardening; the paper is the reference text)

* **What kind of map T_k is.** T_k(X) = H_k⁻¹ X g_k = (H_k⁻¹ X H_k) · R_k with R_k = H_k⁻¹ g_k a whole-cube rotation.
  The first factor is the conjugation automorphism by H_k ∈ {id, μ}; the second is right translation by R_k. So T_k
  is a cost-preserving bijection of the labelled cube group, not a group automorphism: T_k(id) = R_k ≠ id unless
  g_k ∈ {id, μ}. Every use of T_k above needs only bijectivity, cost preservation and the transport identity.
* **Sym(96) versus G.** G = ⟨36 OBTM moves ∪ 24 rotations⟩ has four orbits of 24 on the 96 slots (centres, corners,
  two wing orbits), every wing position carries one slot of each wing orbit, and (q, n), (partner q, n) lie in
  different orbits (F20, results/E035). Hence no nonempty twin relabelling λ_P lies in G (4,095/4,095), and λX ∉ G
  for X ∈ G. Lemma SS is therefore stated on the cubie-respecting subgroup Σ ⊂ Sym(96): Y₁ = X·E₁·r₁ ∈ E₃, h ∈ G,
  Y₂ = λ(Y₁·h) ∈ Σ, with X ∈ G the one physical start carrying both witness words; Corollary "physical reading"
  shows that no relabelled configuration is ever reached by a move. Relabellings of legal cuts are even (the
  LOW-home cut is legal, f(P₀, H_low) = 0, F21).
* **Definition 11 / Lemma 12.** The conclusion is Good(X, L). The families SS5 / SS6* include the shorter-layer cuts
  of Good_{≤b−1}(c) unconditionally, and partner cuts M₂ ∈ Good_{≤b}(c) of word length b' ≤ b are allowed: the
  escape condition is b' < b, or Y₂ ∉ B₁₆, or a flip escapes.
* **Self-containment.** Bridge 1 (domain entry, f(P, H_low) = par(ψ), wing sign lemma, even reversed-wing count) and
  Bridge 2 (collapse legality, K₄ centre alignment, commutation with outer face turns) are proved from the 96-sticker
  model in Appendix C of the paper, using the finite facts F20-F26 (results/E035/bridge_facts.json and
  results/E035/indep_transport_check.json).
* **Second implementation.** F1-F19 are re-derived by scripts/e035_indep_transport_check.py (zero shared code,
  standard library only, sigtab refused before any file is opened); results/E035/indep_transport_check.json agrees
  with both E034 records on every compared field. O15 becomes INDEPENDENTLY_REPRODUCED
  (results/E035/obtm52_proof_tcb_audit.json).
