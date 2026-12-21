#!/usr/bin/env python3
"""E036 (deliverable 1): clean-room second implementation of the Appendix C finite facts F23-F26 of the OBTM <= 52 paper.

    e036_indep_bridge_facts.py <out.json> [--reference results/E035/bridge_facts.json]

Shares no code with the E035 bridge checker (scripts/e035_bridge_facts.py) or anything it imports
(scripts/e034_transport_check.py, e017_cube3d.py, e017_cube3d_key.py): standard library only, nothing is imported from
scripts/ or src/.  Everything is rebuilt here from the written specification (paper Sections 2 and 6.1, Appendix C;
the E017 stage-3 key specification; docs/bt50_theorem.md):

  * the 96-sticker model (stickers (p, n), p in {-3,-1,1,3}^3), written with DESTINATION maps (sticker in slot i goes
    to slot d[i]) instead of the source arrays of the first implementation; the 54-sticker 3x3x3 and the collapse
    f(+-3) = +-2, f(+-1) = 0;
  * O_h as the 48 signed permutation matrices, the 24 rotations, D4h (matrices fixing the R/L axis as a line), K4;
  * face turns from layer sets (outer face, wide two-layer block, inner slices) with the clockwise-from-outside rule;
    the OBTM alphabet (36), H3_OBTM (20 moves) and the block-turn stage-3 alphabet H3_BT (29 = H3_OBTM + the 6 inner
    single-slice half turns + the 3 middle double-slice half turns);
  * LOW (orbit of the least wing position), the centre key (axis masks by sorted rank, K4 normal form, bit = corner
    parity xor HIGH-edge parity) and C3 (orbit of the solved centre key) for both stage-3 alphabets;
  * the stage-2 seeds from their definition (A = centre slots 16..23, B = slots 0..7, C = combinatorial unrank of
    (code mod 70) / 2 on slots 16..23), in the TPR / r54 centre numbering, which is FITTED here from the raw move data
    artifacts/E012/p2_moves.json (the 28 moves whose TPR centre action is physical) and must be the unique fit; it is
    cross-checked against artifacts/E012/r54_moves.json (all 36 moves, source maps) and the seed lines of
    artifacts/E020/p2_tables.txt (data comparisons only).

Facts checked (all exhaustive):
  F23  every one of the 6 x 4 x 70 x 70 = 117,600 literal readings of the seed centres enters C3' after some rotation
       (histogram of the number of such rotations; all of them in D4h); C3 = C3' x {0, 1};
  F24  exactly 4 rotations (K4) give the solved centre normal form; their raw masks are the K4 orbit of the solved
       masks; corner and edge permutation parities agree; the face permutations are even; the stage-3 wing structure
       of those rotations is valid (domain test re-implemented);
  F25  the collapse commutes with the 18 outer face turns (1,728 sticker checks) and the 24 rotations (2,304), but with
       none of the 18 wide turns; every rotation has even 3x3x3 edge-flip sum; each of the 36 OBTM moves acts on the
       corners as the outer face turn of its face; x, y, z act on corners as R' L, U' D, F' B and generate the 24
       rotations;
  F26  LOW and C3 are the same sets for H3_OBTM and for H3_BT (29,400 centre keys).
The output repeats the field names of results/E035/bridge_facts.json sections C, D, E, F, H; every one of those fields
(and checks_pass C, D, E, F, H) is compared with the E035 record and the number of mismatches is reported (must be 0).
Exit codes: 0 PASS, 1 FAIL, 2 usage / input error, 3 refused (a sigtab input was named)."""
import builtins
import hashlib
import itertools
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_REAL_OPEN = builtins.open
OPENED = []


def guarded_open(path, *a, **k):
    p = os.fspath(path)
    if "sigtab" in os.path.basename(str(p)).lower():
        print("refused: sigtab input " + str(p), file=sys.stderr)
        sys.exit(3)
    OPENED.append(str(p))
    return _REAL_OPEN(path, *a, **k)


builtins.open = guarded_open
CODES = (0, 18, 28, 46, 54, 56)


def A(*p):
    return os.path.join(ROOT, *p)


# ------------------------------------------------------------------------------------------------ geometry
def mat_vec(M, v):
    return (M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2], M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2],
            M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2])


def mat_mul(P, Q):
    return tuple(tuple(sum(P[i][k] * Q[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def transpose(M):
    return tuple(tuple(M[j][i] for j in range(3)) for i in range(3))


def determinant(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


ID3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
SIGNED_PERMS = []
for _perm in itertools.permutations(range(3)):
    for _sg in itertools.product((1, -1), repeat=3):
        SIGNED_PERMS.append(tuple(tuple(_sg[r] if _perm[r] == c else 0 for c in range(3)) for r in range(3)))
ROT24 = [M for M in SIGNED_PERMS if determinant(M) == 1]
D4H = [M for M in SIGNED_PERMS if abs(M[0][0]) == 1]          # the R/L axis is fixed as a line
assert len(SIGNED_PERMS) == 48 and len(ROT24) == 24 and len(D4H) == 16


def quarter_about(axis, sign):
    """Rotation by +90 degrees (right-hand rule) about sign * e_axis, built from the cross product rule."""
    cols = []
    for k in range(3):
        e = [0, 0, 0]
        e[k] = 1
        u = [0, 0, 0]
        u[axis] = sign
        # R e = (u . e) u + u x e   (rotation by 90 degrees about the unit vector u)
        dot = u[0] * e[0] + u[1] * e[1] + u[2] * e[2]
        cr = (u[1] * e[2] - u[2] * e[1], u[2] * e[0] - u[0] * e[2], u[0] * e[1] - u[1] * e[0])
        cols.append(tuple(dot * u[i] + cr[i] for i in range(3)))
    return tuple(tuple(cols[c][r] for c in range(3)) for r in range(3))


def mat_pow(M, k):
    R = ID3
    for _ in range(k % 4):
        R = mat_mul(M, R)
    return R


class Model:
    """Stickers (p, n) of the N-cube (h = N - 1): p on the lattice {-h, -h+2, ..., h}^3 with p[a] = h * n[a]."""

    def __init__(self, N):
        h = N - 1
        self.h = h
        co = range(-h, h + 1, 2)
        st = []
        for p in itertools.product(co, repeat=3):
            for a in range(3):
                for s in (1, -1):
                    if p[a] == s * h:
                        n = [0, 0, 0]
                        n[a] = s
                        st.append((p, tuple(n)))
        self.st = sorted(st)
        self.idx = {s: i for i, s in enumerate(self.st)}
        self.n = len(self.st)

    def dest(self, M, inlayer=lambda p: True):
        """destination map of the rigid motion M applied to the stickers with inlayer(p)."""
        return tuple(self.idx[(mat_vec(M, p), mat_vec(M, n))] if inlayer(p) else i for i, (p, n) in enumerate(self.st))

    def kind(self, i):
        k = sum(abs(c) == self.h for c in self.st[i][0])
        return {1: "centre", 2: "edge", 3: "corner"}[k]


M4, M3 = Model(4), Model(3)
assert M4.n == 96 and M3.n == 54
FACE_AXIS = {"R": (0, 1), "L": (0, -1), "U": (1, 1), "D": (1, -1), "F": (2, 1), "B": (2, -1)}


def turn(model, face, layers, power):
    """layers: the set of values of s * p[axis] that turn (outer = {h}; wide = {h, h-2}; inner slices {1} / {-1}).
    power quarter turns clockwise seen from outside the face = -90 degrees each about the outward normal."""
    a, s = FACE_AXIS[face]
    M = mat_pow(quarter_about(a, -s), power)
    return model.dest(M, lambda p: s * p[a] in layers)


def compose(d1, d2):
    """first d1 then d2 (destination maps)."""
    return tuple(d2[x] for x in d1)


def invert(d):
    r = [0] * len(d)
    for i, x in enumerate(d):
        r[x] = i
    return tuple(r)


def perm_sign(seq):
    """parity (0 even, 1 odd) of a permutation given as a list of images of 0..n-1."""
    seen = [False] * len(seq)
    odd = 0
    for i in range(len(seq)):
        if not seen[i]:
            j, ln = i, 0
            while not seen[j]:
                seen[j] = True
                j = seq[j]
                ln += 1
            odd ^= (ln - 1) & 1
    return odd


ID96 = tuple(range(96))
OUTER = {f + ["", "2", "'"][e - 1]: turn(M4, f, {3}, e) for f in "URFDLB" for e in (1, 2, 3)}
WIDE = {f + "w" + ["", "2", "'"][e - 1]: turn(M4, f, {3, 1}, e) for f in "URFDLB" for e in (1, 2, 3)}
OBTM36 = dict(OUTER, **WIDE)
H3_OBTM_NAMES = ["U", "U2", "U'", "F", "F2", "F'", "D", "D2", "D'", "B", "B2", "B'", "R2", "L2",
                 "Uw2", "Rw2", "Fw2", "Dw2", "Lw2", "Bw2"]
H3_OBTM = [OBTM36[n] for n in H3_OBTM_NAMES]
INNER9 = [turn(M4, f, {1}, 2) for f in "UDFBRL"] + [turn(M4, f, {1, -1}, 2) for f in "UFR"]
H3_BT = H3_OBTM + INNER9
assert len(H3_OBTM) == 20 and len(H3_BT) == 29 and len(set(H3_BT)) == 29

# positions (cubie centroids) by kind, sorted
POSITIONS = sorted({p for p, _ in M4.st})


def nthree(p):
    return sum(abs(c) == 3 for c in p)


CENT = [p for p in POSITIONS if nthree(p) == 1]
WING = [p for p in POSITIONS if nthree(p) == 2]
CORN = [p for p in POSITIONS if nthree(p) == 3]
assert (len(CENT), len(WING), len(CORN)) == (24, 24, 8)
FIRST_SLOT = {}
for _i, (_p, _n) in enumerate(M4.st):
    FIRST_SLOT.setdefault(_p, _i)


def pos_dest(d, p):
    """position the cubie at position p moves to under the destination map d."""
    return M4.st[d[FIRST_SLOT[p]]][0]


def edge_id(p):
    return tuple(0 if abs(c) == 1 else c for c in p)


EDGE_LIST = sorted({edge_id(p) for p in WING})
EDGE_IX = {e: i for i, e in enumerate(EDGE_LIST)}


def twin(p):
    return tuple(-c if abs(c) == 1 else c for c in p)


def orbit_of(start, gens):
    seen, todo = {start}, [start]
    while todo:
        p = todo.pop()
        for d in gens:
            q = pos_dest(d, p)
            if q not in seen:
                seen.add(q)
                todo.append(q)
    return seen


LEAST_WING = WING[0]
LOW_BT = orbit_of(LEAST_WING, H3_BT)
LOW_OBTM = orbit_of(LEAST_WING, H3_OBTM)
HIGH_OF_EDGE = {EDGE_IX[edge_id(p)]: p for p in WING if p not in LOW_BT}
AXIS_FACES = [[p for p in CENT if abs(p[a]) == 3] for a in range(3)]      # sorted (CENT is sorted)
RANK = {p: r for a in range(3) for r, p in enumerate(AXIS_FACES[a])}
CAXIS = {p: [a for a in range(3) if abs(p[a]) == 3][0] for p in CENT}


def k4_normal(ud, fb, rl):
    fa, fbb = not ud & 1, not fb & 1
    if fa:
        ud ^= 0xFF
    if fbb:
        fb ^= 0xFF
    if fa != fbb:
        rl ^= 0xFF
    return ud, fb, rl


def move_bit(d):
    """bit increment of a move: corner permutation parity xor parity of the edge map read on the HIGH wings."""
    cperm = [CORN.index(pos_dest(d, p)) for p in CORN]
    eperm = [EDGE_IX[edge_id(pos_dest(d, HIGH_OF_EDGE[i]))] for i in range(12)]
    return perm_sign(cperm) ^ perm_sign(eperm)


def centre_dest_positions(d):
    return {p: pos_dest(d, p) for p in CENT}


SOLVED_PLUS = {p: CENT_P for p, CENT_P in ((p, p[CAXIS[p]] > 0) for p in CENT)}   # + colour on the + face


def masks_of(colour):
    """colour: position -> (axis, plus).  Returns raw (rl, ud, fb) masks; None if a centre is off its colour axis."""
    m = [0, 0, 0]
    for p in CENT:
        a, plus = colour[p]
        if a != CAXIS[p]:
            return None
        if plus:
            m[a] |= 1 << RANK[p]
    return m


def c3_orbit(gens):
    """orbit of the solved centre key (ud, fb, rl, bit) under gens (centres never leave their axis under H3)."""
    info = [(centre_dest_positions(d), move_bit(d)) for d in gens]
    m0 = masks_of({p: (CAXIS[p], SOLVED_PLUS[p]) for p in CENT})
    start = k4_normal(m0[1], m0[2], m0[0]) + (0,)
    seen, todo = {start}, [start]
    while todo:
        ud, fb, rl, bit = todo.pop()
        raw = {1: ud, 2: fb, 0: rl}
        colour = {p: (CAXIS[p], bool(raw[CAXIS[p]] >> RANK[p] & 1)) for p in CENT}
        for cd, db in info:
            new = {cd[p]: colour[p] for p in CENT}
            m = masks_of(new)
            assert m is not None, "an H3 move moved a centre off its axis"
            key = k4_normal(m[1], m[2], m[0]) + (bit ^ db,)
            if key not in seen:
                seen.add(key)
                todo.append(key)
    return seen


# ------------------------------------------------------------------------------------------------ TPR / r54 numbering
def fit_bijections(A_list, G_list):
    """all maps pi (TPR slot -> my position index) with pi(A[m][x]) = G[m][pi(x)] for every m: per orbit of the TPR
    action, every image of the orbit's first slot is propagated; consistent component maps with disjoint images are
    combined.  Returns the list of complete solutions."""
    comp, comps = [-1] * 24, []
    for r in range(24):
        if comp[r] < 0:
            q = [r]
            comp[r] = len(comps)
            for x in q:
                for Am in A_list:
                    if comp[Am[x]] < 0:
                        comp[Am[x]] = len(comps)
                        q.append(Am[x])
            comps.append(q)
    per = []
    for cp in comps:
        ok_maps = []
        for base in range(24):
            pi = {cp[0]: base}
            stack, ok = [cp[0]], True
            while stack and ok:
                x = stack.pop()
                for Am, Gm in zip(A_list, G_list):
                    y, gy = Am[x], Gm[pi[x]]
                    if y in pi:
                        if pi[y] != gy:
                            ok = False
                            break
                    else:
                        pi[y] = gy
                        stack.append(y)
            if ok and len(set(pi.values())) == len(pi):
                ok_maps.append(pi)
        per.append(ok_maps)
    sols = []
    for choice in itertools.product(*per):
        pi = {}
        for c in choice:
            pi.update(c)
        if len(pi) == 24 and len(set(pi.values())) == 24 and all(
                pi[Am[x]] == Gm[pi[x]] for Am, Gm in zip(A_list, G_list) for x in range(24)):
            sols.append([pi[x] for x in range(24)])
    return sols


def centre_slot_numbering(p2json, r54json):
    js = json.load(open(p2json))
    o36 = js["obtm36"]
    names = [m["name"] for m in o36]
    phys = [i for i, n in enumerate(names) if not (len(n) >= 2 and n[1] == "w" and n[0] in "UFDB" and n[-1] != "2")]
    cidx = {p: i for i, p in enumerate(CENT)}
    out = {}
    for conv, sign in (("clockwise", 1), ("counterclockwise", -1)):
        G = []
        for i in phys:
            n = names[i]
            f, wide = n[0], len(n) > 1 and n[1] == "w"
            pw = {"": 1, "2": 2, "'": 3}[n[2 if wide else 1:]]
            d = turn(M4, f, {3, 1} if wide else {3}, pw if sign == 1 else (4 - pw) % 4 or 4)
            G.append([cidx[pos_dest(d, p)] for p in CENT])
        out[conv] = fit_bijections([o36[i]["centre_dest"] for i in phys], G)
    good = [(c, s) for c, s in out.items() if len(s) == 1]
    if len(good) != 1:
        raise SystemExit("TPR centre numbering: no unique fit %s" % {c: len(s) for c, s in out.items()})
    conv, sol = good[0][0], good[0][1][0]
    # cross-check: r54 'values' are source maps (new slot x holds old slot values[x]) for all 36 OBTM moves
    r54 = json.load(open(r54json))["obtm"]
    r54_ok = 0
    for i, mv in enumerate(r54):
        n = mv["name"]
        f, wide = n[0], len(n) > 1 and n[1] == "w"
        pw = {"": 1, "2": 2, "'": 3}[n[2 if wide else 1:]]
        d = turn(M4, f, {3, 1} if wide else {3}, pw if conv == "clockwise" else (4 - pw) % 4 or 4)
        cd = [cidx[pos_dest(d, p)] for p in CENT]
        r54_ok += all(sol[mv["values"][x]] == invert(cd)[sol[x]] for x in range(24))
    return [CENT[sol[x]] for x in range(24)], {"tpr_fit_solutions": {c: len(s) for c, s in out.items()}, "turn_convention": conv,
                                               "tpr_moves_used": len(phys), "r54_moves_consistent": "%d/36" % r54_ok}


def rel_unrank(rank, n, k):
    sel, rem = 0, k
    for i in range(n - 2, -1, -1):
        c = comb(i, rem)
        if rank >= c:
            rank -= c
            rem -= 1
            sel |= 1 << i
    assert rank == 0 and rem == 0
    return sel


def comb(n, k):
    if k < 0 or k > n:
        return 0
    r = 1
    for i in range(1, k + 1):
        r = r * (n - k + i) // i
    return r


# ------------------------------------------------------------------------------------------------ F23
def f23(slot_pos, c3):
    c3c = {k[:3] for k in c3}
    bits = {}
    for k in c3:
        bits.setdefault(k[:3], set()).add(k[3])
    seeds = []
    for c in CODES:
        cm = rel_unrank((c % 70) // 2, 8, 4) << 16
        seeds.append((c, 0xFF0000, 0xFF, min(cm, cm ^ 0xFF0000)))
    a_is_rl = all(CAXIS[slot_pos[x]] == 0 for x in range(16, 24))
    # rotation M (state followed by the symmetry): the centre now at q came from position M^-1 q
    back = [{q: mat_vec(transpose(M), q) for q in CENT} for M in ROT24]
    cases = entering = 0
    hist = {}
    used = set()
    for code, Am, Bm, Cm in seeds:
        nonA = [x for x in range(24) if not Am >> x & 1]
        full_nonA = sum(1 << x for x in nonA)
        for Bl in (Bm, full_nonA ^ Bm):
            for Cl in (Cm, Am ^ Cm):
                axis_of = {}
                for x in range(24):
                    axis_of[slot_pos[x]] = 0 if Am >> x & 1 else (1 if Bl >> x & 1 else 2)
                candidates = [r for r in range(24) if all(axis_of[back[r][q]] == CAXIS[q] for q in CENT)]
                ud = [x for x in range(24) if Bl >> x & 1]
                fb = [x for x in nonA if not Bl >> x & 1]
                cplus = {slot_pos[x]: bool(Cl >> x & 1) for x in range(24) if Am >> x & 1}
                for Uset in itertools.combinations(ud, 4):
                    us = {slot_pos[x] for x in Uset}
                    for Fset in itertools.combinations(fb, 4):
                        fs = {slot_pos[x] for x in Fset}
                        plus = dict(cplus)
                        for x in ud:
                            plus[slot_pos[x]] = slot_pos[x] in us
                        for x in fb:
                            plus[slot_pos[x]] = slot_pos[x] in fs
                        cases += 1
                        hits = 0
                        for r in candidates:
                            m = [0, 0, 0]
                            for q in CENT:
                                if plus[back[r][q]]:
                                    m[CAXIS[q]] |= 1 << RANK[q]
                            if k4_normal(m[1], m[2], m[0]) in c3c:
                                hits += 1
                                used.add(r)
                        entering += hits > 0
                        hist[hits] = hist.get(hits, 0) + 1
    used_m = sorted(ROT24[r] for r in used)
    out = {"A_slots_are_R_L_faces": a_is_rl, "seeds": len(seeds), "literal_readings_per_seed": 4, "cases": cases,
           "cases_entering_E3_after_some_rotation": entering,
           "rotations_that_work_histogram": {str(k): v for k, v in sorted(hist.items())},
           "rotations_used": [[list(r) for r in M] for M in used_m],
           "rotations_used_in_D4h": "%d/%d" % (sum(M in D4H for M in used_m), len(used_m)),
           "C3_size": len(c3), "C3_centre_normal_forms": len(c3c),
           "C3_is_C3prime_times_both_bits": all(v == {0, 1} for v in bits.values())}
    ok = (a_is_rl and cases == 117600 and entering == cases and all(M in D4H for M in used_m)
          and out["C3_is_C3prime_times_both_bits"] and 2 * len(c3c) == len(c3))
    return out, ok, seeds


# ------------------------------------------------------------------------------------------------ F24
def structure_ok(d):
    """stage-3 wing structure of the state reached by d from solved: wing positions hold wings whose LOW / HIGH type
    and pairing satisfy the domain conditions (even number of flipped wings; each HIGH position's wing has its twin in a
    LOW position)."""
    holder = {pos_dest(d, p): p for p in WING}          # position -> home position of the wing it holds
    flipped = sum(holder[q] not in LOW_BT for q in LOW_BT)
    if flipped % 2:
        return False
    where = {h: q for q, h in holder.items()}
    return all(where[twin(holder[HIGH_OF_EDGE[i]])] in LOW_BT for i in range(12))


def f24():
    solved = None
    rows = []
    for M in ROT24:
        colour = {}
        for q in CENT:
            src = mat_vec(transpose(M), q)                 # the centre now at q came from src
            home_n = mat_vec(transpose(M), tuple(1 if q[a] == 3 else (-1 if q[a] == -3 else 0) for a in range(3)))
            a = [k for k in range(3) if home_n[k]][0]
            colour[q] = (a, home_n[a] > 0)
            del src
        m = masks_of(colour)
        nf = k4_normal(m[1], m[2], m[0]) if m is not None else None
        rows.append((M, m, nf))
        if M == ID3:
            solved = nf
    hits = [(M, m) for M, m, nf in rows if nf is not None and nf == solved and structure_ok(M4.dest(M))]
    mats = sorted(M for M, _ in hits)
    sm = [m for M, m in hits if M == ID3][0]
    orbit = {tuple(sm), (sm[0], sm[1] ^ 255, sm[2] ^ 255), (sm[0] ^ 255, sm[1] ^ 255, sm[2]), (sm[0] ^ 255, sm[1], sm[2] ^ 255)}
    raw = {tuple(m) for _, m in hits}

    def face_even(M):
        normals = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        return perm_sign([normals.index(mat_vec(M, v)) for v in normals]) == 0

    def parities(M):
        cp = perm_sign([CORN.index(mat_vec(M, p)) for p in CORN])
        ep = perm_sign([EDGE_IX[edge_id(mat_vec(M, e))] for e in EDGE_LIST])
        return cp, ep
    pe = [parities(M) for M in mats]
    out = {"rotations_with_solved_centre_normal_form": len(mats), "matrices": [[list(r) for r in M] for M in mats],
           "corner_edge_parities_equal": "%d/%d" % (sum(a == b for a, b in pe), len(pe)),
           "masks_equal_K4_orbit_of_solved": raw == orbit,
           "face_permutations_even": "%d/%d" % (sum(face_even(M) for M in mats), len(mats))}
    k4 = {ID3, ((1, 0, 0), (0, -1, 0), (0, 0, -1)), ((-1, 0, 0), (0, 1, 0), (0, 0, -1)), ((-1, 0, 0), (0, -1, 0), (0, 0, 1))}
    ok = len(mats) == 4 and set(mats) == k4 and raw == orbit and all(face_even(M) for M in mats) and all(a == b for a, b in pe)
    return out, ok


# ------------------------------------------------------------------------------------------------ F25
def collapse_index():
    def f(c):
        return 2 if c == 3 else (-2 if c == -3 else 0)
    return [M3.idx[(tuple(f(c) for c in p), n)] for p, n in M4.st]


COL = collapse_index()


def f25():
    viol = checks = 0
    for f in "URFDLB":
        for e in (1, 2, 3):
            d4, d3 = turn(M4, f, {3}, e), turn(M3, f, {2}, e)
            for j in range(96):
                checks += 1
                viol += COL[d4[j]] != d3[COL[j]]
    rviol = rchecks = 0
    for M in ROT24:
        d4, d3 = M4.dest(M), M3.dest(M)
        for j in range(96):
            rchecks += 1
            rviol += COL[d4[j]] != d3[COL[j]]
    wide_nc = 0
    for f in "URFDLB":
        for e in (1, 2, 3):
            d4, d3 = turn(M4, f, {3, 1}, e), turn(M3, f, {2}, e)
            wide_nc += any(COL[d4[j]] != d3[COL[j]] for j in range(96))
    # 3x3x3 edge-flip sum of each rotation: reference sticker of an edge = its sticker with normal on the y or z axis
    # (y first); an edge is flipped if the reference slot receives a non-reference sticker
    e3pos = sorted({p for p, _ in M3.st if sum(c != 0 for c in p) == 2})

    def ref(p):
        for ax in (1, 2):
            for i, (q, n) in enumerate(M3.st):
                if q == p and n[ax] != 0:
                    return i
    REF = {p: ref(p) for p in e3pos}
    refset = set(REF.values())
    even_rot = 0
    for M in ROT24:
        src = invert(M3.dest(M))
        fl = sum(src[REF[p]] not in refset for p in e3pos)
        even_rot += fl % 2 == 0
    # corners
    cslots = [i for i in range(96) if M4.kind(i) == "corner"]
    corner_ok = 0
    for name, d in OBTM36.items():
        o = OUTER[name.replace("w", "")]
        corner_ok += all(d[j] == o[j] for j in cslots)
    basic = {"x": (quarter_about(0, 1), "R", "L"), "y": (quarter_about(1, 1), "U", "D"), "z": (quarter_about(2, 1), "F", "B")}
    found = {}
    for nm, (M, f1, f2) in basic.items():
        dr = M4.dest(M)
        hit = None
        for e1 in (1, 3):
            P = compose(turn(M4, f1, {3}, e1), turn(M4, f2, {3}, 4 - e1))
            if all(dr[j] == P[j] for j in cslots):
                hit = "%s%s %s%s" % (f1, "" if e1 == 1 else "'", f2, "'" if e1 == 1 else "")
        found[nm] = hit
    gen = [basic[n][0] for n in "xyz"]
    grp, todo = {ID3}, [ID3]
    while todo:
        X = todo.pop()
        for g in gen:
            Y = mat_mul(g, X)
            if Y not in grp:
                grp.add(Y)
                todo.append(Y)
    E = {"outer_face_turn_checks": checks, "outer_violations": viol, "rotation_checks": rchecks,
         "rotation_violations": rviol, "rotations_with_even_edge_flip_sum": "%d/24" % even_rot,
         "wide_moves_not_commuting": "%d/18" % wide_nc}
    F = {"obtm_moves_act_on_corners_as_outer_face_turn": "%d/36" % corner_ok, "quarter_rotations_on_corners": found,
         "rotations_generated_by_x_y_z": "%d/24" % len(grp & set(ROT24)), "group_size": len(grp)}
    okE = checks == 1728 and rchecks == 2304 and viol == 0 and rviol == 0 and even_rot == 24 and wide_nc == 18
    okF = corner_ok == 36 and all(found.values()) and len(grp) == 24 and grp == set(ROT24)
    return E, okE, F, okF


# ------------------------------------------------------------------------------------------------ F26
def f26(c3_bt, c3_obtm):
    out = {"least_wing_position": list(LEAST_WING), "LOW_from_H3_OBTM_equals_LOW": LOW_OBTM == LOW_BT,
           "C3_from_H3_OBTM_size": len(c3_obtm), "C3_from_H3_OBTM_equals_C3": c3_obtm == c3_bt}
    ok = LOW_OBTM == LOW_BT and len(LOW_BT) == 12 and c3_obtm == c3_bt and len(c3_obtm) == 29400
    return out, ok


# ------------------------------------------------------------------------------------------------ comparison
def norm(v):
    """order-insensitive normal form for lists of matrices; everything else compared literally."""
    if isinstance(v, list) and v and isinstance(v[0], list) and v[0] and isinstance(v[0][0], list):
        return sorted(json.dumps(x) for x in v)
    return v


def compare(mine, ref):
    rows, mism = [], 0
    for sec in ("C_seed_centre_entry", "D_K4_alignment", "E_collapse_commutation", "F_corner_actions",
                "H_definitions_with_H3_OBTM_only"):
        for k, v in ref[sec].items():
            eq = k in mine[sec] and norm(mine[sec][k]) == norm(v)
            rows.append({"field": sec + "." + k, "equal": eq})
            mism += not eq
    for k in "CDEFH":
        eq = mine["checks_pass"][k] == ref["checks_pass"][k]
        rows.append({"field": "checks_pass." + k, "equal": eq})
        mism += not eq
    return rows, mism


def main(argv):
    if not argv or argv[0].startswith("-"):
        print(__doc__, file=sys.stderr)
        return 2
    out_path = argv[0]
    ref_path = A("results/E035/bridge_facts.json")
    if len(argv) == 3 and argv[1] == "--reference":
        ref_path = argv[2]
    elif len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    t0 = time.time()
    p2, r54 = A("artifacts/E012/p2_moves.json"), A("artifacts/E012/r54_moves.json")
    slot_pos, fitinfo = centre_slot_numbering(p2, r54)
    c3_bt, c3_obtm = c3_orbit(H3_BT), c3_orbit(H3_OBTM)
    C, gC, seeds = f23(slot_pos, c3_bt)
    D, gD = f24()
    E, gE, F, gF = f25()
    H, gH = f26(c3_bt, c3_obtm)
    seed_lines = {}
    for ln in open(A("artifacts/E020/p2_tables.txt")):
        if ln.startswith("SEED"):
            v = ln.split()
            seed_lines[int(v[1])] = tuple(int(x) for x in v[2:])
    seeds_equal = all(seed_lines.get(c) == (a, b, cm) for c, a, b, cm in seeds)
    mine = {"C_seed_centre_entry": C, "D_K4_alignment": D, "E_collapse_commutation": E, "F_corner_actions": F,
            "H_definitions_with_H3_OBTM_only": H, "checks_pass": {"C": gC, "D": gD, "E": gE, "F": gF, "H": gH}}
    ref = json.load(open(ref_path))
    rows, mism = compare(mine, ref)
    ins = {r: hashlib.sha256(_REAL_OPEN(A(r), "rb").read()).hexdigest() for r in (
        "artifacts/E012/p2_moves.json", "artifacts/E012/r54_moves.json", "artifacts/E020/p2_tables.txt")}
    res = {
        "experiment": "E036-1 clean-room second implementation of Appendix C facts F23-F26",
        "tool": "scripts/e036_indep_bridge_facts.py (standard library only; no import from scripts/ or src/; shares no "
                "code with scripts/e035_bridge_facts.py, e034_transport_check.py, e017_cube3d.py, e017_cube3d_key.py)",
        "facts": {"F23": "C_seed_centre_entry", "F24": "D_K4_alignment", "F25": "E_collapse_commutation + F_corner_actions",
                  "F26": "H_definitions_with_H3_OBTM_only"},
        "numbering": fitinfo, "seeds_from_definition": [list(s) for s in seeds], "seed_lines_equal_p2_tables": seeds_equal,
        "H3_OBTM_moves": len(H3_OBTM), "H3_BT_moves": len(H3_BT), "LOW_size": len(LOW_BT),
        **mine,
        "comparison": {"reference": os.path.relpath(ref_path, ROOT), "fields_compared": len(rows), "mismatches": mism,
                       "rows": rows},
        "inputs_sha256": ins,
        "opened": sorted({os.path.relpath(p, ROOT) for p in OPENED}),
        "sigtab_opened": any("sigtab" in os.path.basename(p).lower() for p in OPENED),
    }
    ok = all(mine["checks_pass"].values()) and mism == 0 and seeds_equal and not res["sigtab_opened"]
    res["status"] = "PASS" if ok else "FAIL"
    res["seconds"] = round(time.time() - t0, 1)
    with _REAL_OPEN(out_path, "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({"status": res["status"], "pass": mine["checks_pass"], "fields_compared": len(rows),
                      "mismatches": mism, "seconds": res["seconds"]}))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
