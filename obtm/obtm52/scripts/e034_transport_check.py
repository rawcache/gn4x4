#!/usr/bin/env python3
"""E034: exhaustive finite hypotheses of the OBTM transport theorem T1, Lemma D (D4h invariance of E3, R, B16) and
Lemma SS (SwitchShift), docs/e034_obtm_transport_math.md.

    e034_transport_check.py <obtm_transport_check.json> <e3_r_d4h_invariance.json> [n_random]

Inputs (read only): the cube3d model (scripts/e017_cube3d.py, scripts/e017_cube3d_key.py), the pinned r54 source text
(cycle4 definitions and kTargetRanks; parsed as data, nothing executed), artifacts/E012/r54_moves.json,
results/E013/sym_tables.txt, the clean target table artifacts/E028/obtm_clean_targets.bin (G4OBTM1) and the stage-2
family files.  sigtab.bin is never opened: every open() of this process is routed through a guard that refuses any
path containing "sigtab" (recorded as sigtab_opened = false).

Part 1 (obtm_transport_check.json), every item exhaustive:
  (a) O_h conjugation g^-1 m g of the 36 OBTM moves for all 48 g (cube3d, 96 stickers): a bijection of the alphabet;
      r54 move squares S_k o C_m = C_m' o S_k (centres), W_k o LM_m = LM_m' o W_k (wings), par(m) = par(m'), with the
      selection k' = k: unique, bijective per k (the other solutions, k' != k, are listed: they are exactly the 18 wide
      moves x 48, from Uw = Dw' x rotation); the 27 rotation-reduced OBTM36 moves cover the 36 moves up to rotation and
      are closed up to rotation under all 48; the cube3d conjugate g_k^-1 m g_k equals sigma_k^-1(m) of the r54 square.
  (b) the 18 targets of G4OBTM1 are permuted by the 48 S_k (864/864), all W_k and rho_t even, the r54 action keeps the
      parity bit, the frame-change map Phi = rho_t'^-1 o W_k o rho_t lies in the 16 D4h wing actions with matching
      properness (864/864), and the centre-code table.
  (c) exact covariance Phi(F(c_t)) = F(c_t') of every per-code family over all 864 (k, t').
  (d) H3_OBTM closed under conjugation by exactly the 16 D4h symmetries; flip-merge squares r^-1 m^2 r in H3_OBTM.
  (T) physical realisation T_k(X) = H^-1 X g_k (H = id for proper k, H = mu = the x-mirror for improper k): g_k is the
      unique O_h element whose centre action is S_k (48/48), mu is in D4h and fixes the three colour pairs, all 24
      rotations act evenly on the 24 wing cubies, the raw encoding is complement-invariant on b and c (exhaustive on
      every selection pattern); then x(T_k X) = S_k(x(X)) and T_k(X W) = T_k(X) (g_k^-1 W g_k) are replayed on random
      physical cubes (regression only: the identities are proved in the note from the exhaustive facts above).
  (K) colour-complement preimages (F19): K = {id, x, y2, y2.x} (x: 90 degrees about R/L, y2: 180 degrees about U/D)
      lies in D4h n R with even wing actions; X -> s.X fixes A and p and moves (B, C) by a bijection K -> Z2 x Z2, so
      exactly one s in K reaches each of the four preimages {B, ~A minus B} x {C, A minus C}; K is a transversal of the
      kernel {id, x2}, not a subgroup (no 4-element subgroup of D4h n R acts simply transitively: all 4-subsets
      checked); the fibres of relative_rank are exactly the complement pairs; regression on random physical cubes.
Part 2 (e3_r_d4h_invariance.json), exhaustive at the key level for all 16 D4h elements (8 reflections):
  structural facts on the 96-sticker model (wing cubies, edges, partner, LOW/HIGH, centre axes, corners); the centre
  key over all 343,000 axis-consistent centre colourings x 2 bits (C3 membership preserved both ways, image depends only
  on the K4 normal form, solved -> solved); the key transformation formula of Lemma D compared with key() of the
  literal conjugate on random E3 and non-E3 states (regression); R = {key = SOLVED} mapped to itself.
Part 3 (inside part 1): Lemma SS structural facts (one LOW and one HIGH wing position per edge, partner swaps them) and
  a regression replay of the SwitchShift formula against key() of literal states."""
import builtins
import collections
import hashlib
import itertools
import json
import os
import random
import struct
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

_OPENED = []
_real_open = builtins.open


def _guard_open(path, *a, **k):
    p = os.fspath(path) if not isinstance(path, int) else str(path)
    if "sigtab" in os.path.basename(p).lower():
        raise PermissionError("E034 refuses sigtab input: %s" % p)
    _OPENED.append(p)
    return _real_open(path, *a, **k)


builtins.open = _guard_open

import e017_cube3d_audit as E17  # noqa: E402
import e017_cube3d_key as KEY  # noqa: E402

K, C = E17.K, E17.C
mul, inv = C.mul, C.inv
W24 = (1 << 24) - 1
CODES = (0, 18, 28, 46, 54, 56)
FACES = ["U", "R", "F", "D", "L", "B"]


def A(p):
    return os.path.join(ROOT, p)


def parity(p):
    seen, s = [False] * len(p), 0
    for i in range(len(p)):
        if not seen[i]:
            j, ln = i, 0
            while not seen[j]:
                seen[j], j, ln = True, p[j], ln + 1
            s ^= (ln - 1) & 1
    return s


def invp(p):
    r = [0] * len(p)
    for i, x in enumerate(p):
        r[x] = i
    return r


def conj(S, E):
    """S^-1 E S (right-action arrays)."""
    return mul(mul(inv(S), E), S)


# ======================================================================== model objects
SYM = K.SYMEL                                   # 48 geometric O_h elements (cube3d order: 24 proper first)
PROPER = [K.det(M) == 1 for M in K.SYM48]
ROTS = [k for k in range(48) if PROPER[k]]
D4H = list(K.D4H16)
OB = [K.bt_move(C, FACES[m // 3 % 6], (1, 2) if m >= 18 else (1,), m % 3 + 1) for m in range(36)]
OBIDX = {E: i for i, E in enumerate(OB)}
M27 = ([K.bt_move(C, f, (1,), e) for f in FACES for e in (1, 2, 3)]
       + [K.bt_move(C, f, (1, 2), e) for f in "URF" for e in (1, 2, 3)])
H3 = [K.BT81[n] for _, n in K.H3[:20]]
H3SET = set(H3)
MU = next(k for k in range(48) if K.SYM48[k] == ((-1, 0, 0), (0, 1, 0), (0, 0, 1)))   # x-mirror (R <-> L)


def r54_objects():
    """r54 tables (centre moves, parity, LM from G4OBTM1, symmetries) and the cube3d -> r54 slot bijections."""
    cc = E17.r54_cycles("full_orbit_index.cpp", "center_move")
    ec = E17.r54_cycles("enhanced_dense_bfs_mt.cpp", "move_edges")
    CS = [j for j in range(96) if C.kind(j) == "centre"]
    cidx = {j: i for i, j in enumerate(CS)}
    WP = KEY.WPOS
    widx = {p: i for i, p in enumerate(WP)}

    def centre_src(E):
        return tuple(cidx[E[j]] for j in CS)

    def wing_src(E):
        return tuple(widx[KEY.pos_src(E, p)] for p in WP)
    r54c = [E17.r54_move(cc, m) for m in range(36)]
    r54w = [E17.r54_move(ec, m) for m in range(36)]
    gam = E17.all_bijections([centre_src(E) for E in OB], r54c, 24, 24)
    dlt = E17.all_bijections([wing_src(E) for E in OB], r54w, 24, 24)
    assert len(gam) == 1 and len(dlt) == 1, "cube3d -> r54 bijections not unique"
    gamma, delta = gam[0], dlt[0]
    r54mv = json.load(open(A("artifacts/E012/r54_moves.json")))
    cm = [r54mv["obtm"][m]["values"] for m in range(36)]
    par = [r54mv["obtm"][m]["parity"] for m in range(36)]
    buf = open(A("artifacts/E028/obtm_clean_targets.bin"), "rb").read()
    assert buf[:8] == b"G4OBTM1\0", "not a G4OBTM1 table"
    LM = [list(buf[8 + 24 * m: 8 + 24 * m + 24]) for m in range(36)]
    o = 8 + 36 * 24
    n = struct.unpack_from("<I", buf, o)[0]
    o += 4
    T = []
    for _ in range(n):
        raw = struct.unpack_from("<Q", buf, o)[0]
        T.append((raw, buf[o + 8], list(buf[o + 9: o + 33])))
        o += 33
    assert n == 18 and o == len(buf)
    st = {}
    for line in open(A("results/E013/sym_tables.txt")):
        v = line.split()
        if len(v) == 50:
            st[int(v[0])] = ([int(x) for x in v[2:26]], int(v[1]), [int(x) for x in v[26:50]])
    return dict(gamma=gamma, delta=delta, CS=CS, centre_src=centre_src, wing_src=wing_src, cm=cm, par=par, LM=LM, T=T,
                SC=[st[k][0] for k in range(48)], SP=[st[k][1] for k in range(48)], SW=[st[k][2] for k in range(48)],
                r54c=r54c, r54w=r54w, sha=hashlib.sha256(buf).hexdigest())


def tr(perm, msk):
    """r54 ChunkTransform: new bit x iff old bit perm[x]."""
    return sum(1 << x for x in range(24) if msk >> perm[x] & 1)


def img_table(Ar):
    """mask image bit j -> bit Ar[j], canonical min(h, ~h), as 3 byte tables."""
    tabs = []
    for b in range(3):
        t = []
        for v in range(256):
            x = 0
            for j in range(8):
                if v >> j & 1:
                    x |= 1 << Ar[8 * b + j]
            t.append(x)
        tabs.append(t)

    def f(h):
        x = tabs[0][h & 255] | tabs[1][h >> 8 & 255] | tabs[2][h >> 16 & 255]
        return x ^ W24 if x & 0x800000 else x
    return f


# ======================================================================== part 1
def part_a(R):
    out = {}
    ok = okp = 0
    power = collections.Counter()
    for k in range(48):
        img = [OBIDX.get(conj(SYM[k], OB[m]), -1) for m in range(36)]
        bij = -1 not in img and sorted(img) == list(range(36))
        ok += bij
        okp += bij and PROPER[k]
        for m in range(36):
            m2 = img[m]
            power["%s e%d->e%d %s->%s" % ("proper" if PROPER[k] else "improper", m % 3 + 1, m2 % 3 + 1,
                                           "wide" if m >= 18 else "outer", "wide" if m2 >= 18 else "outer")] += 1
    out["conj_bijection_on_36_obtm"] = "%d/48" % ok
    out["conj_bijection_proper_improper"] = [okp, ok - okp]
    out["conj_power_block_map"] = dict(sorted(power.items()))
    # r54 squares
    SC, SW, cm, LM, par = R["SC"], R["SW"], R["cm"], R["LM"], R["par"]
    rhs = collections.defaultdict(list)
    for m2 in range(36):
        for k2 in range(48):
            rhs[(tuple(cm[m2][SC[k2][q]] for q in range(24)), tuple(LM[m2][SW[k2][q]] for q in range(24)))].append((m2, k2))
    sigma = []
    n_kk = n_bij = n_par = 0
    extra = collections.Counter()
    extra_moves = set()
    for k in range(48):
        row = []
        for m in range(36):
            sols = rhs[(tuple(SC[k][cm[m][q]] for q in range(24)), tuple(SW[k][LM[m][q]] for q in range(24)))]
            kk = [s for s in sols if s[1] == k]
            if len(kk) == 1:
                n_kk += 1
                row.append(kk[0][0])
                n_par += par[kk[0][0]] == par[m]
            else:
                row.append(-1)
            for m2, k2 in sols:
                if k2 != k:
                    extra[len(sols)] += 1
                    extra_moves.add(m)
        n_bij += sorted(row) == list(range(36))
        sigma.append(row)
    out["r54_squares_kprime_eq_k_unique"] = "%d/1728" % n_kk
    out["r54_squares_bijective_per_k"] = "%d/48" % n_bij
    out["r54_squares_parity_equal"] = "%d/1728" % n_par
    out["r54_square_solutions_with_kprime_ne_k"] = sum(extra.values())
    out["r54_square_kprime_ne_k_moves"] = sorted(extra_moves)
    out["r54_square_kprime_ne_k_are_exactly_wide_x48"] = sorted(extra_moves) == list(range(18, 36)) and sum(extra.values()) == 18 * 48
    # cube3d conjugate vs r54 square: centre action of g_k must be S_k (part T); sigma_k(index(g_k^-1 m g_k)) == m
    gk = realisation_elements(R)
    agree = 0
    for k in range(48):
        for m in range(36):
            c = OBIDX[conj(SYM[gk[k]], OB[m])]
            agree += sigma[k][c] == m
    out["cube3d_conjugate_equals_sigma_inverse"] = "%d/1728" % agree
    # OBTM36 rotation reduction
    rot_el = [SYM[k] for k in ROTS]
    r27 = set()
    for m in M27:
        for r in rot_el:
            r27.add(mul(m, r))
            r27.add(mul(r, m))
    out["obtm36_moves"] = len(M27)
    out["obtm36_cover_36_up_to_rotation"] = "%d/36" % sum(E in r27 for E in OB)
    out["obtm36_closed_up_to_rotation_under"] = "%d/48" % sum(all(conj(SYM[k], m) in r27 for m in M27) for k in range(48))
    out["rotations_closed_under_conjugation"] = "%d/48" % sum(all(conj(SYM[k], r) in set(rot_el) for r in rot_el) for k in range(48))
    good = (ok == 48 and n_kk == 1728 and n_bij == 48 and n_par == 1728 and out["r54_square_kprime_ne_k_are_exactly_wide_x48"]
            and agree == 1728 and out["obtm36_cover_36_up_to_rotation"] == "36/36"
            and out["obtm36_closed_up_to_rotation_under"] == "48/48" and out["rotations_closed_under_conjugation"] == "48/48")
    return out, good, sigma


def realisation_elements(R):
    """g_k: the cube3d O_h element whose centre action (r54 numbering) is S_k."""
    gk = []
    for k in range(48):
        hits = [kk for kk in range(48) if list(E17.transport(R["gamma"], R["centre_src"](SYM[kk]))) == R["SC"][k]]
        assert len(hits) == 1, "symmetry %d realised %d times" % (k, len(hits))
        gk.append(hits[0])
    return gk


def targets_regen():
    ranks = E17.r54_target_ranks()
    tg = []
    for blk in range(3):
        a = sum(1 << p for p in range(8 * blk, 8 * blk + 8))
        b = E17.relative_unrank(0, E17.positions(W24 ^ a), 8)
        for cr in ranks:
            c = E17.relative_unrank(cr, E17.positions(a), 4)
            tg.append((E17.raw_encode(a, b, c, 0), a, b, c))
    return tg


def part_b(R):
    out = {}
    SC, SW, SP, T = R["SC"], R["SW"], R["SP"], R["T"]
    tg = targets_regen()
    out["targets_regenerated_equal_G4OBTM1"] = "%d/18" % sum(tg[t][0] == T[t][0] for t in range(18))
    rawidx = {T[t][0]: t for t in range(18)}
    out["sym_wing_actions_even"] = "%d/48" % sum(parity(SW[k]) == 0 for k in range(48))
    out["target_frames_rho_even"] = "%d/18" % sum(parity(T[t][2]) == 0 for t in range(18))
    out["lm_parity_equals_r54_parity"] = "%d/36" % sum(parity(R["LM"][m]) == R["par"][m] for m in range(36))
    out["r54_action_keeps_parity_bit"] = "by definition: transform_state(state, T) = (T(a), T(b), T(c), state.parity)"
    d4 = [k for k in range(48) if tr(SC[k], 0xFF0000) == 0xFF0000]
    wd4 = {tuple(SW[j]): j for j in d4}
    pairs, codes = [], collections.Counter()
    in_d4 = prop_ok = 0
    distinct = set()
    for k in range(48):
        for t2 in range(18):
            _, a, b, c = tg[t2]
            t = rawidx.get(E17.raw_encode(tr(SC[k], a), tr(SC[k], b), tr(SC[k], c), 0))
            if t is None:
                continue
            rt, rt2i = T[t][2], invp(T[t2][2])
            Phi = tuple(rt2i[SW[k][rt[j]]] for j in range(24))
            pairs.append((k, t2, t, Phi))
            codes[("proper" if SP[k] else "improper", T[t][1], T[t2][1])] += 1
            j = wd4.get(Phi)
            if j is not None:
                in_d4 += 1
                prop_ok += SP[j] == SP[k]
            distinct.add(Phi)
    out["target_images_are_targets"] = "%d/864" % len(pairs)
    out["r54_syms_fixing_RL_block"] = len(d4)
    out["r54_D4h_improper"] = sum(1 for k in d4 if not SP[k])
    out["frame_change_Phi_in_D4h_wing_actions"] = "%d/864" % in_d4
    out["frame_change_properness_matches_k"] = "%d/864" % prop_ok
    out["frame_change_distinct_maps"] = len(distinct)
    out["frame_change_maps_equal_D4h_set"] = distinct == set(wd4)
    tbl = {}
    for (p, c, c2), v in sorted(codes.items()):
        tbl.setdefault(p, {})["%d->%d" % (c, c2)] = v
    out["code_map_t_to_tprime"] = tbl
    allowed = {(0, 0), (46, 46), (18, 18), (18, 56), (56, 18), (56, 56), (28, 28), (28, 54), (54, 28), (54, 54)}
    out["code_map_only_0_46_fixed_18_56_28_54_swaps"] = all((c, c2) in allowed for (_, c, c2) in codes)
    good = (out["targets_regenerated_equal_G4OBTM1"] == "18/18" and len(pairs) == 864 and in_d4 == 864 and prop_ok == 864
            and len(distinct) == 16 and out["frame_change_maps_equal_D4h_set"] and out["sym_wing_actions_even"] == "48/48"
            and out["target_frames_rho_even"] == "18/18" and out["lm_parity_equals_r54_parity"] == "36/36"
            and out["code_map_only_0_46_fixed_18_56_28_54_swaps"] and len(d4) == 16)
    return out, good, pairs


FAMILIES = [("Good36_d%d" % d, "artifacts/E020/good36/d%d" % d) for d in range(8)] + [
    ("SafeGood6", "artifacts/E020/safegood6/d6"), ("SwitchSafe6", "artifacts/E022/switchsafe6/d6"),
    ("SS6full", "artifacts/E023/switchsafe6full/d6"), ("SS6_complete", "artifacts/E027/ss6_complete/d6"),
    ("SS5", "artifacts/E026/ss5/d5")]


def part_c(R, pairs):
    T = R["T"]
    groups = collections.defaultdict(list)       # (Phi, c, c') -> list of (k, t')
    for k, t2, t, Phi in pairs:
        groups[(Phi, T[t][1], T[t2][1])].append((k, t2))
    fun = {Phi: img_table(Phi) for Phi in {g[0] for g in groups}}
    res, good = {}, True
    for name, d in FAMILIES:
        F = {}
        for c in CODES:
            F[c] = frozenset(int(s, 16) for s in open(A("%s/good_masks_code%d.txt" % (d, c))) if s.strip() and s[0] != "#")
        ok = bad = sd = okp = oki = 0
        for (Phi, c, c2), mem in groups.items():
            f = fun[Phi]
            diff = len(frozenset(f(h) for h in F[c]) ^ F[c2])
            if diff == 0:
                ok += len(mem)
                okp += sum(R["SP"][k] for k, _ in mem)
                oki += sum(1 - R["SP"][k] for k, _ in mem)
            else:
                bad += len(mem)
                sd += diff * len(mem)
        res[name] = dict(dir=d, sizes={str(c): len(F[c]) for c in CODES}, covariant="%d/%d" % (ok, ok + bad),
                         proper=okp, improper=oki, failing_pairs=bad, symmetric_difference_masks=sd)
        good &= bad == 0 and ok == 864
    res["distinct_(Phi,c,c')_computations"] = len(groups)
    return res, good


def part_d():
    out = {}
    closed = [k for k in range(48) if all(conj(SYM[k], h) in H3SET for h in H3)]
    out["H3_OBTM_moves"] = len(H3)
    out["H3_OBTM_closed_under_D4h"] = "%d/16" % sum(k in closed for k in D4H)
    out["H3_OBTM_closed_symmetries_equal_D4h"] = sorted(closed) == sorted(D4H)
    out["D4h_reflections"] = sum(not PROPER[k] for k in D4H)

    def fm(rset):
        tot = ok = 0
        for m in OB:
            m2 = mul(m, m)
            for r in rset:
                if conj(r, m) in H3SET:
                    continue
                tot += 1
                ok += conj(r, m2) in H3SET
        return "%d/%d" % (ok, tot)
    out["flip_merge_square_in_H3_D4h_rotations"] = fm([SYM[k] for k in D4H if PROPER[k]])
    out["flip_merge_square_in_H3_all_rotations"] = fm([SYM[k] for k in ROTS])
    good = (out["H3_OBTM_closed_under_D4h"] == "16/16" and out["H3_OBTM_closed_symmetries_equal_D4h"]
            and out["flip_merge_square_in_H3_D4h_rotations"] == "128/128"
            and out["flip_merge_square_in_H3_all_rotations"] == "384/384")
    return out, good


# ---------------------------------------------------------------- physical realisation (part T)
COLOUR = {(1, 0, 0): "R", (-1, 0, 0): "L", (0, 1, 0): "U", (0, -1, 0): "D", (0, 0, 1): "F", (0, 0, -1): "B"}
PAIR = {"R": "RL", "L": "RL", "U": "UD", "D": "UD", "F": "FB", "B": "FB"}


def colour_of_home(h):
    return COLOUR[C.stickers[h][1]]


def coord(R, X):
    """r54 raw coordinate of a labelled cube3d state X: (a, b, c, p) with a / b / c the r54 centre slots holding the
    R/L pair, the U/D pair and R, p = parity of the 24 wing cubies' position -> home permutation."""
    a = b = c = 0
    for i, j in enumerate(R["CS"]):
        col = colour_of_home(X[j])
        s = 1 << R["gamma"][i]
        a |= s if col in "RL" else 0
        b |= s if col in "UD" else 0
        c |= s if col == "R" else 0
    return E17.raw_encode(a, b, c, parity(R["wing_src"](X)))


def act(R, k, X):
    a = b = c = 0
    for i, j in enumerate(R["CS"]):
        col = colour_of_home(X[j])
        s = 1 << R["gamma"][i]
        a |= s if col in "RL" else 0
        b |= s if col in "UD" else 0
        c |= s if col == "R" else 0
    p = parity(R["wing_src"](X))
    S = R["SC"][k]
    return E17.raw_encode(tr(S, a), tr(S, b), tr(S, c), p)


def part_t(R, n_random, rng):
    out = {}
    gk = realisation_elements(R)
    out["g_k_unique_per_symmetry"] = "48/48"
    out["g_k_bijective"] = sorted(gk) == list(range(48))
    out["g_k_properness_matches_r54_flag"] = "%d/48" % sum(PROPER[gk[k]] == bool(R["SP"][k]) for k in range(48))
    out["mu"] = {"matrix": K.SYM48[MU], "in_D4h": MU in D4H, "proper": PROPER[MU]}
    # mu fixes the three colour pairs (colour relabelling of a centre home h is the colour of mu^-1[h])
    mi = inv(SYM[MU])
    cm = {}
    for h in range(96):
        if C.kind(h) == "centre":
            cm.setdefault(colour_of_home(h), set()).add(colour_of_home(mi[h]))
    out["mu_colour_map"] = {c: sorted(v) for c, v in sorted(cm.items())}
    out["mu_fixes_colour_pairs"] = all(len(v) == 1 and PAIR[next(iter(v))] == PAIR[c] for c, v in cm.items())
    # rotations act evenly on the 24 wing cubies (cube3d numbering; parity is numbering independent)
    out["rotation_wing_actions_even"] = "%d/24" % sum(parity(R["wing_src"](SYM[k])) == 0 for k in ROTS)
    out["all_O_h_wing_parities"] = {"proper_even": sum(parity(R["wing_src"](SYM[k])) == 0 for k in ROTS),
                                    "improper_even": sum(parity(R["wing_src"](SYM[k])) == 0 for k in range(48) if not PROPER[k])}
    # raw encoding: relative_rank is complement invariant on every selection pattern of an 8- and a 16-slot container
    pos8, pos16 = list(range(8)), list(range(16))
    cont8, cont16 = (1 << 8) - 1, (1 << 16) - 1
    n8 = sum(E17.relative_rank(cont8, s, 4) == E17.relative_rank(cont8, cont8 ^ s, 4)
             for s in range(256) if bin(s).count("1") == 4)
    n16 = sum(E17.relative_rank(cont16, s, 8) == E17.relative_rank(cont16, cont16 ^ s, 8)
              for s in range(1 << 16) if bin(s).count("1") == 8)
    out["relative_rank_complement_invariant"] = {"c_in_a_patterns": "%d/70" % n8, "b_in_complement_patterns": "%d/12870" % n16,
                                                 "note": "relative_rank reads the selection only along the container's "
                                                         "sorted positions, so these patterns cover every container"}
    del pos8, pos16
    # regression: random physical cubes, all 48 symmetries
    gens = OB + [SYM[k] for k in ROTS]
    rotset = set(SYM[r] for r in ROTS)
    n_ok = n_tot = w_ok = w_tot = 0
    for _ in range(n_random):
        X = C.identity
        for _ in range(40):
            X = mul(X, rng.choice(gens))
        x0 = coord(R, X)
        W = [rng.choice(gens) for _ in range(12)]
        XW = X
        for g in W:
            XW = mul(XW, g)
        for k in range(48):
            g = SYM[gk[k]]
            H = SYM[MU] if not PROPER[gk[k]] else C.identity
            Tk = mul(mul(inv(H), X), g)
            n_tot += 1
            n_ok += coord(R, Tk) == act(R, k, X)
            # T_k(X) . (g^-1 W g) . (g^-1 H) = H^-1 (X W) H, and each g^-1 w g is an OBTM move or a rotation
            Y = Tk
            fine = True
            for w in W:
                cw = conj(g, w)
                fine &= cw in OBIDX or cw in rotset
                Y = mul(Y, cw)
            Y = mul(Y, mul(inv(g), H))
            w_tot += 1
            w_ok += fine and Y == mul(mul(inv(H), XW), H)
    out["regression_coord_T_k_equals_S_k"] = "%d/%d" % (n_ok, n_tot)
    out["regression_word_transport_identity"] = "%d/%d" % (w_ok, w_tot)
    good = (out["g_k_bijective"] and out["g_k_properness_matches_r54_flag"] == "48/48" and MU in D4H and not PROPER[MU]
            and out["mu_fixes_colour_pairs"] and out["rotation_wing_actions_even"] == "24/24" and n8 == 70 and n16 == 12870
            and n_ok == n_tot and w_ok == w_tot)
    return out, good


# ---------------------------------------------------------------- colour-complement preimages (part K)
def colour_map(S):
    """kappa_S: colour of S[h] against the colour of h over the 24 centre homes h; None if not a function of colour."""
    km = {}
    for h in range(96):
        if C.kind(h) == "centre":
            if km.setdefault(colour_of_home(h), colour_of_home(S[h])) != colour_of_home(S[h]):
                return None
    return km


def colour_sets(R, X):
    """(A, B, C, p) of a labelled state X as r54 slot masks (as in coord, before encoding)."""
    a = b = c = 0
    for i, j in enumerate(R["CS"]):
        col = colour_of_home(X[j])
        s = 1 << R["gamma"][i]
        a |= s if col in "RL" else 0
        b |= s if col in "UD" else 0
        c |= s if col == "R" else 0
    return a, b, c, parity(R["wing_src"](X))


def part_k(R, n_random, rng):
    """The four centre-colour preimages (B, C) in {B0, ~A0 minus B0} x {C0, A0 minus C0} of a raw state (F6) and the
    4-element set K = {id, x, y2, y2.x} of rotations in D4h: s -> (flip of B, flip of C) under X -> s.X is a bijection
    K -> Z2 x Z2 that fixes A and p, so for every X exactly one s in K moves (B, C) to any prescribed choice.  K is a
    transversal of the kernel {id, x2} of this action on D4h n R, not a subgroup; no 4-element subgroup of D4h n R acts
    simply transitively (every one contains the centre x2), which is checked over all 4-subsets."""
    out = {}
    mat = {tuple(map(tuple, K.SYM48[k])): k for k in range(48)}
    i_id = mat[((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    i_x = mat[((1, 0, 0), (0, 0, -1), (0, 1, 0))]          # 90 degrees about the R/L axis
    i_y2 = mat[((-1, 0, 0), (0, 1, 0), (0, 0, -1))]        # 180 degrees about the U/D axis
    y2x = mul(SYM[i_y2], SYM[i_x])
    i_y2x = next(k for k in range(48) if SYM[k] == y2x)
    KS = {"id": i_id, "x": i_x, "y2": i_y2, "y2x": i_y2x}
    out["K_elements"] = {n: {"index": k, "matrix": K.SYM48[k]} for n, k in KS.items()}
    out["K_size"] = len(set(KS.values()))
    out["K_in_D4h_and_rotations"] = "%d/4" % sum(k in D4H and PROPER[k] for k in KS.values())
    out["K_wing_actions_even"] = "%d/4" % sum(parity(R["wing_src"](SYM[k])) == 0 for k in KS.values())
    UD, FB = {"U", "D"}, {"F", "B"}

    def chi(k):
        """(flip B, flip C) of X -> SYM[k].X, from the colour relabelling; None unless A is fixed and B, C map to
        B or its complement in ~A and C or its complement in A."""
        km = colour_map(SYM[k])
        if km is None or {km["R"], km["L"]} != {"R", "L"}:
            return None
        inv_ud = {c for c in km if km[c] in UD}          # B(s.X) = {j : colour of X at j in inv_ud}
        inv_r = [c for c in km if km[c] == "R"][0]       # C(s.X) = {j : colour of X at j = inv_r}
        if inv_ud not in (UD, FB):
            return None
        return (int(inv_ud == FB), int(inv_r == "L"))
    ch = {n: chi(k) for n, k in KS.items()}
    out["K_colour_maps"] = {n: colour_map(SYM[k]) for n, k in KS.items()}
    out["K_action_on_BC_choice"] = {n: list(v) if v else None for n, v in ch.items()}
    out["K_fixes_A"] = "%d/4" % sum(v is not None for v in ch.values())
    simply = all(v is not None for v in ch.values()) and len(set(ch.values())) == 4
    # every start choice (b0, c0) reaches each of the 4 choices by exactly one s (the action is translation by chi)
    hits = sum(sorted(((b0 ^ v[0]), (c0 ^ v[1])) for v in ch.values()) == [(0, 0), (0, 1), (1, 0), (1, 1)]
               for b0 in (0, 1) for c0 in (0, 1)) if simply else 0
    out["K_simply_transitive_on_4_choices"] = "%d/4 start choices" % hits
    # the action of all of D4h n R: kernel, K a transversal, no simply transitive 4-element subgroup
    d4r = [k for k in D4H if PROPER[k]]
    chis = {k: chi(k) for k in d4r}
    out["D4h_rotations"] = len(d4r)
    out["D4h_rotations_fix_A"] = "%d/%d" % (sum(v is not None for v in chis.values()), len(d4r))
    kern = sorted(k for k, v in chis.items() if v == (0, 0))
    out["kernel_on_choices"] = [K.SYM48[k] for k in kern]
    out["K_transversal_of_kernel"] = len(kern) == 2 and sorted(chis[k] for k in KS.values()) == sorted(set(chis.values()))
    out["K_is_subgroup"] = all(mul(SYM[a], SYM[b]) in {SYM[k] for k in KS.values()} for a in KS.values() for b in KS.values())
    sub4 = st4 = 0
    for sub in itertools.combinations(d4r, 4):
        els = {SYM[k] for k in sub}
        if all(mul(SYM[a], SYM[b]) in els for a in sub for b in sub):
            sub4 += 1
            st4 += len({chis[k] for k in sub}) == 4
    out["order4_subgroups_of_D4h_rotations"] = sub4
    out["order4_subgroups_simply_transitive"] = st4
    # raw encoding: the fibres of relative_rank are exactly the complement pairs (so a raw state has exactly the four
    # (B, C) preimages for its A and p)
    cont8, cont16 = (1 << 8) - 1, (1 << 16) - 1
    f8, f16 = collections.defaultdict(set), collections.defaultdict(set)
    for s in range(256):
        if bin(s).count("1") == 4:
            f8[E17.relative_rank(cont8, s, 4)].add(s)
    for s in range(1 << 16):
        if bin(s).count("1") == 8:
            f16[E17.relative_rank(cont16, s, 8)].add(s)
    fib8 = all(len(v) == 2 and (min(v) ^ max(v)) == cont8 for v in f8.values())
    fib16 = all(len(v) == 2 and (min(v) ^ max(v)) == cont16 for v in f16.values())
    out["relative_rank_fibres_are_complement_pairs"] = {"c_in_a": "%d values, fibres %s" % (len(f8), fib8),
                                                        "b_in_complement": "%d values, fibres %s" % (len(f16), fib16)}
    # regression on random physical cubes: s.X in G has the same raw state, A and p, and (B, C) moved by chi(s); and
    # X.(W, s) = phi_s((s.X).W)
    gens = OB + [SYM[k] for k in ROTS]
    reg_ok = reg_n = enc_ok = id_ok = 0
    for _ in range(n_random):
        X = C.identity
        for _ in range(40):
            X = mul(X, rng.choice(gens))
        a, b, c, p = colour_sets(R, X)
        x0 = E17.raw_encode(a, b, c, p)
        enc_ok += all(E17.raw_encode(a, bb, cc, p) == x0 for bb in (b, W24 ^ a ^ b) for cc in (c, a ^ c))
        W = [rng.choice(gens) for _ in range(8)]
        for n, k in KS.items():
            s = SYM[k]
            sX = mul(s, X)
            a2, b2, c2, p2 = colour_sets(R, sX)
            fb, fc = ch[n]
            reg_n += 1
            reg_ok += (a2 == a and p2 == p and b2 == (W24 ^ a ^ b if fb else b) and c2 == (a ^ c if fc else c)
                       and E17.raw_encode(a2, b2, c2, p2) == x0)
            XW, X0W = X, sX
            for w in W:
                XW, X0W = mul(XW, w), mul(X0W, w)
            id_ok += mul(XW, s) == conj(s, X0W)
    out["regression_sX_colour_sets"] = "%d/%d" % (reg_ok, reg_n)
    out["regression_four_preimages_same_raw_state"] = "%d/%d" % (enc_ok, n_random)
    out["regression_word_identity_X_W_s"] = "%d/%d" % (id_ok, reg_n)
    good = (out["K_size"] == 4 and out["K_in_D4h_and_rotations"] == "4/4" and out["K_wing_actions_even"] == "4/4"
            and out["K_fixes_A"] == "4/4" and simply and hits == 4 and out["K_transversal_of_kernel"]
            and out["D4h_rotations_fix_A"] == "8/8" and len(d4r) == 8 and not out["K_is_subgroup"] and st4 == 0
            and fib8 and fib16 and len(f8) == 35 and len(f16) == 6435
            and reg_ok == reg_n and enc_ok == n_random and id_ok == reg_n)
    return out, good


# ======================================================================== part 2: E3 / R / B16 under D4h
def e3_sampler(rng, c3set):
    """random E3 states with flipped wings: words in H3_BT, the outer R / L quarter turns and the D4h rotations,
    filtered by the E3 predicate (regression inputs only)."""
    gens = KEY.H3EL + [K.BT81["R[1]1"], K.BT81["R[4]1"]] + [SYM[k] for k in D4H if PROPER[k]]

    def draw():
        while True:
            Y = C.identity
            for _ in range(30):
                Y = mul(Y, rng.choice(gens))
            if KEY.in_e3(Y, c3set):
                return Y
    return draw


def pos_map(S):
    """position map f of the element S on cubie positions: f(p) = position of sticker S[slot0(p)]."""
    return {p: C.stickers[S[KEY.SLOT0[p]]][0] for p in KEY.POS}


def part_e3(n_random, rng, c3set):
    out = {"symmetries": [], "group": "D4h (16 elements fixing the R/L axis as a line; 8 reflections)"}
    LOW = KEY.LOW
    E = KEY.EIDX
    good = True
    draw_e3 = e3_sampler(rng, c3set)
    out["C3_size"] = len(c3set)
    good &= len(c3set) == 29400
    # structural facts for Lemma SS / Lemma D: each edge has one LOW and one HIGH wing position, partner swaps them
    per_edge = collections.Counter(E[KEY.edge_of(p)] for p in LOW)
    out["one_LOW_one_HIGH_per_edge"] = all(v == 1 for v in per_edge.values()) and len(per_edge) == 12
    out["partner_swaps_LOW_HIGH"] = all((KEY.partner(p) in LOW) != (p in LOW) for p in KEY.WPOS)
    good &= out["one_LOW_one_HIGH_per_edge"] and out["partner_swaps_LOW_HIGH"]
    # all 8-bit masks with 4 bits, per axis
    m4 = [m for m in range(256) if bin(m).count("1") == 4]
    for k in range(48):
        S = SYM[k]
        f = pos_map(S)
        fi = {v: u for u, v in f.items()}
        rec = {"k": k, "proper": PROPER[k], "in_D4h": k in D4H}
        # wing cubies: positions -> positions, edges -> edges, partner commutes, LOW -> LOW or HIGH
        wok = all(KEY.nkind(f[p]) == 2 for p in KEY.WPOS)
        ebar = {}
        for p in KEY.WPOS:
            e1, e2 = E[KEY.edge_of(p)], E[KEY.edge_of(f[p])]
            wok &= ebar.setdefault(e1, e2) == e2
            wok &= f[KEY.partner(p)] == KEY.partner(f[p])
        img_low = {f[p] for p in LOW}
        lam = 0 if img_low == LOW else 1 if img_low == set(KEY.WPOS) - LOW else None
        rec["wing_structure_preserved"] = wok
        rec["LOW_maps_to"] = {0: "LOW", 1: "HIGH", None: "MIXED"}[lam]
        # centres: positions and colours on the same axis permutation
        cax = {}
        cok = True
        for p in KEY.CPOS:
            a = [i for i in range(3) if abs(p[i]) == 3][0]
            b = [i for i in range(3) if abs(f[p][i]) == 3][0]
            cok &= cax.setdefault(a, b) == b
        colour_ax = {}
        for h in range(96):
            if C.kind(h) == "centre":
                a = [i for i in range(3) if C.stickers[h][1][i]][0]
                n2 = C.stickers[inv(S)[h]][1]
                b = [i for i in range(3) if n2[i]][0]
                cok &= colour_ax.setdefault(a, b) == b
        # conjugate's centre at position p has the colour of mu^-1(home at f(p)); axis of p must map like colours
        consistent = all(cax[a] == [b for b2, b in colour_ax.items() if b2 == a][0] for a in range(3)) if cok else False
        rec["centre_axis_maps_consistent"] = cok and consistent
        rec["corner_positions_preserved"] = all(KEY.nkind(f[p]) == 3 for p in KEY.KPOS)
        if k not in D4H:
            out["symmetries"].append(rec)
            continue
        # ---- exhaustive centre key: all 70^3 axis-consistent colourings x 2 bits
        # literal conjugate Y' = S^-1 Y S: centre at position x holds home S^-1[Y[S[slot x]]]
        # per axis a': positions CAX[a'][r] -> source position f(p) on axis cax^-1... and sign map of colours
        sgn = {}
        for h in range(96):
            if C.kind(h) == "centre":
                n1 = C.stickers[h][1]
                n2 = C.stickers[inv(S)[h]][1]
                a = [i for i in range(3) if n1[i]][0]
                b = [i for i in range(3) if n2[i]][0]
                sgn[a] = (b, n1[a] * n2[b])
        # new mask on axis b, bit r (position CAX[b][r]): the colour at f(CAX[b][r]) (axis a, plus bit) maps to
        # axis sgn[a][0] = b with sign sgn[a][1]
        src_axis = {cax[a]: a for a in range(3)}
        perm_tab, flip = {}, {}
        for b in range(3):
            a = src_axis[b]
            perm_tab[b] = [KEY.CRANK[f[KEY.CAX[b][r]]] for r in range(8)]
            flip[b] = sgn[a][1] < 0
            assert sgn[a][0] == b

        def cimg(masks):     # masks indexed by axis 0 (rl), 1 (ud), 2 (fb) -> image masks
            outm = [0, 0, 0]
            for b in range(3):
                src = masks[src_axis[b]]
                v = 0
                for r in range(8):
                    if src >> perm_tab[b][r] & 1:
                        v |= 1 << r
                outm[b] = v ^ 0xFF if flip[b] else v
            return outm
        viol = 0
        nmap = {}
        wd = True
        for rl in m4:
            for ud in m4:
                for fb in m4:
                    n = KEY.normalise(ud, fb, rl)
                    mi2 = cimg([rl, ud, fb])
                    n2 = KEY.normalise(mi2[1], mi2[2], mi2[0])
                    wd &= nmap.setdefault(n, n2) == n2
                    for bit in (0, 1):
                        viol += ((n + (bit,)) in c3set) != ((n2 + (bit,)) in c3set)
        rec["centre_colourings_checked"] = len(m4) ** 3
        rec["centre_key_checks"] = 2 * len(m4) ** 3
        rec["C3_membership_violations"] = viol
        rec["centre_image_depends_only_on_K4_normal_form"] = wd
        rec["normalised_centre_map_bijective"] = len(set(nmap.values())) == len(nmap)
        rec["solved_centre_key_fixed"] = nmap[KEY.SOLVED[1:4]] == KEY.SOLVED[1:4]
        # ---- key formula of Lemma D on literal conjugates (regression on random states)
        fbar = [0] * 12
        for p in KEY.WPOS:
            fbar[E[KEY.edge_of(p)]] = E[KEY.edge_of(f[p])]
        fbari = invp(fbar)

        def predict(kk):
            psi, ud, fb, rl, bit = kk
            ps = list(psi) if lam == 0 else invp(psi)
            psi2 = tuple(fbari[ps[fbar[i]]] for i in range(12))
            mi2 = cimg([rl, ud, fb])
            return (psi2,) + KEY.normalise(mi2[1], mi2[2], mi2[0]) + (bit,)
        ok_e3 = ok_non = n_e3 = n_non = form_ok = form_n = 0
        for trial in range(n_random):
            if trial % 2 == 0:            # an E3 state (flipped wings included)
                Y = draw_e3()
            else:                         # a random legal state (mostly outside E3)
                Y = C.identity
                for _ in range(30):
                    Y = mul(Y, rng.choice(OB))
            Yc = conj(S, Y)
            e1, e2 = KEY.in_e3(Y, c3set), KEY.in_e3(Yc, c3set)
            if e1:
                n_e3 += 1
                ok_e3 += e2
            else:
                n_non += 1
                ok_non += not e2
            k1 = KEY.key(Y)
            if k1 is not None and parity(k1[0]) == 0:
                form_n += 1
                form_ok += predict(k1) == KEY.key(Yc)
        rec["regression_E3_states"] = "%d/%d stay in E3" % (ok_e3, n_e3)
        rec["regression_non_E3_states"] = "%d/%d stay outside E3" % (ok_non, n_non)
        rec["regression_key_formula"] = "%d/%d" % (form_ok, form_n)
        rec["R_solved_key_fixed"] = predict(KEY.SOLVED) == KEY.SOLVED
        good &= (wok and lam is not None and rec["centre_axis_maps_consistent"] and rec["corner_positions_preserved"]
                 and viol == 0 and wd and rec["normalised_centre_map_bijective"] and rec["solved_centre_key_fixed"]
                 and ok_e3 == n_e3 and ok_non == n_non and form_ok == form_n and rec["R_solved_key_fixed"])
        out["symmetries"].append(rec)
    d4 = [r for r in out["symmetries"] if r["in_D4h"]]
    out["summary"] = {
        "D4h_elements": len(d4), "reflections": sum(not r["proper"] for r in d4),
        "wing_structure_preserved": "%d/16" % sum(r["wing_structure_preserved"] for r in d4),
        "LOW_to_LOW": sum(r["LOW_maps_to"] == "LOW" for r in d4), "LOW_to_HIGH": sum(r["LOW_maps_to"] == "HIGH" for r in d4),
        "centre_axis_consistent": "%d/16" % sum(r["centre_axis_maps_consistent"] for r in d4),
        "centre_key_checks": sum(r["centre_key_checks"] for r in d4),
        "C3_membership_violations": sum(r["C3_membership_violations"] for r in d4),
        "solved_key_fixed": "%d/16" % sum(r["R_solved_key_fixed"] and r["solved_centre_key_fixed"] for r in d4),
        "E3_invariant": "%d/16" % sum(r["C3_membership_violations"] == 0 and r["wing_structure_preserved"]
                                       and r["LOW_maps_to"] != "MIXED" for r in d4),
        "R_invariant": "%d/16" % sum(r["R_solved_key_fixed"] for r in d4),
        "outside_D4h_wing_and_centre_structure": {
            "LOW_mixed": sum(r["LOW_maps_to"] == "MIXED" for r in out["symmetries"] if not r["in_D4h"]),
            "count": sum(1 for r in out["symmetries"] if not r["in_D4h"])}}
    return out, good


def switchshift_regression(n, rng, c3set):
    """Lemma SS on literal states (regression; the lemma is proved in the note): Y1, Y2 random E3 states (H3_BT words
    with outer R / L quarter turns and D4h rotations, so flipped wings occur), h = Y1^-1 Y2; the formula computes
    key(Y1 h) = key(Y2) from key(Y1) and h alone; the alpha form agrees with the beta form; relabelling the identical
    wings of an even number of pairs keeps the key, an odd number leaves the structural domain."""
    E, LOW = KEY.EIDX, KEY.LOW
    H, L = KEY.HIGHPOS, KEY.LOWPOS
    kidx = {p: i for i, p in enumerate(KEY.KPOS)}
    ok = tot = alpha_ok = rel_ok = rel_tot = 0
    e3_state = e3_sampler(rng, c3set)
    flipped = 0
    for _ in range(n):
        Y1, Y2 = e3_state(), e3_state()
        h = mul(inv(Y1), Y2)
        k1, k2 = KEY.key(Y1), KEY.key(Y2)
        flipped += sum(KEY.home(Y2, p) not in LOW for p in LOW) > 0
        src = {p: KEY.pos_src(h, p) for p in KEY.POS}
        dst = {v: u for u, v in src.items()}
        psi1 = k1[0]
        pp = {}
        for j in range(12):
            pp[H[j]] = L[psi1[j]]
            pp[L[psi1[j]]] = H[j]
        psi2 = []
        bad = False
        for i in range(12):
            q = dst[pp[src[H[i]]]]
            if q not in LOW:
                bad = True
                break
            psi2.append(E[KEY.edge_of(q)])
        if bad:
            tot += 1
            continue
        masks = [0, 0, 0]
        ud, fb, rl = k1[1], k1[2], k1[3]
        m = {1: ud, 2: fb, 0: rl}
        for p in KEY.CPOS:
            s = src[p]
            a = [i for i in range(3) if abs(s[i]) == 3][0]
            if m[a] >> KEY.CRANK[s] & 1:
                a2 = [i for i in range(3) if abs(p[i]) == 3][0]
                masks[a2] |= 1 << KEY.CRANK[p]
        cen = KEY.normalise(masks[1], masks[2], masks[0])
        cp = parity([kidx[src[p]] for p in KEY.KPOS])
        psi1i = invp(psi1)
        beta = []
        for i in range(12):
            s = src[H[i]]
            beta.append(E[KEY.edge_of(s)] if s not in LOW else psi1i[E[KEY.edge_of(s)]])
        alpha = []
        for j in range(12):
            s = src[L[j]]
            alpha.append(E[KEY.edge_of(s)] if s in LOW else psi1[E[KEY.edge_of(s)]])
        bit2 = k1[4] ^ cp ^ parity(beta)
        pred = (tuple(psi2),) + cen + (bit2,)
        tot += 1
        ok += pred == k2
        # identical-wing relabelling lambda (left action on homes): swap the two wings of a random set of pairs
        sw = rng.sample(range(12), rng.randrange(0, 13))
        lam = list(range(96))
        for e in sw:
            pa, pb = L[e], H[e]
            for j in range(96):
                q, nn = C.stickers[j]
                if q in (pa, pb):
                    lam[j] = C.index[(KEY.partner(q), nn)]
        Yl = tuple(lam[x] for x in Y2)
        kl = KEY.key(Yl)
        rel_tot += 1
        rel_ok += (kl == k2) if len(sw) % 2 == 0 else (kl is None)
        alpha_ok += parity(alpha) == parity(beta) ^ parity(psi1) ^ parity(psi2) and sorted(alpha) == list(range(12)) \
            and sorted(beta) == list(range(12))
    return {"cases": tot, "key_equal": ok, "alpha_beta_parity_identity_and_bijective": alpha_ok,
            "cases_with_flipped_wings": flipped, "relabelling_cases": rel_tot, "relabelling_ok": rel_ok}, \
        ok == tot and alpha_ok == tot and rel_ok == rel_tot and tot > 0


def main(out1, out2, n_random=200):
    t0 = time.time()
    rng = random.Random(20261220)
    R = r54_objects()
    res = {"theorem": "T1 (OBTM class and fixed-length word transport), Lemma D, Lemma SS: docs/e034_obtm_transport_math.md",
           "inputs": {"G4OBTM1_sha256": R["sha"]}}
    a, ga, _ = part_a(R)
    b, gb, pairs = part_b(R)
    c, gc = part_c(R, pairs)
    d, gd = part_d()
    t, gt = part_t(R, n_random, rng)
    kk, gk = part_k(R, n_random, random.Random(20261221))     # own stream: the other regressions are unchanged
    c3set = set(KEY.c3_orbit())
    res["C3_size"] = len(c3set)
    ss, gs = switchshift_regression(4 * n_random, rng, c3set)
    res.update({"a_alphabet_and_squares": a, "b_targets_frames_parity": b, "c_family_covariance": c,
                "d_H3_and_flip_merge": d, "T_physical_realisation": t, "K_colour_complement_preimages": kk,
                "SS_switchshift_regression": ss})
    res["sigtab_opened"] = any("sigtab" in os.path.basename(p).lower() for p in _OPENED)
    res["files_read"] = sorted({os.path.relpath(p, ROOT) for p in _OPENED if os.path.isabs(p) and p.startswith(ROOT)})
    res["checks_pass"] = {"a": ga, "b": gb, "c": gc, "d": gd, "T": gt, "K": gk, "SS": gs}
    e3, ge = part_e3(n_random, rng, c3set)
    e3["sigtab_opened"] = res["sigtab_opened"]
    e3["status"] = "PASS" if ge else "FAIL"
    e3["seconds"] = round(time.time() - t0, 1)
    res["e3_r_d4h_invariance"] = {"file": os.path.relpath(out2, ROOT) if os.path.isabs(out2) else out2,
                                  "status": e3["status"], "summary": e3["summary"]}
    ok = ga and gb and gc and gd and gt and gk and gs and ge and not res["sigtab_opened"]
    res["status"] = "PASS" if ok else "FAIL"
    res["seconds"] = round(time.time() - t0, 1)
    json.dump(e3, open(out2, "w"), indent=1)
    json.dump(res, open(out1, "w"), indent=1)
    print(json.dumps({"status": res["status"], "pass": res["checks_pass"], "e3": e3["summary"], "seconds": res["seconds"]}))
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) == 4 else 200))
