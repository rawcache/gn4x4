#!/usr/bin/env python3
"""E035: independent (clean-room) second implementation of the E034 finite-facts checker.

Re-derives, from the written specification (docs/e034_obtm_transport_math.md section 1, the stage-3 key spec of
E017, docs/bt50_theorem.md sections 1/3/4) and from raw data only, every finite fact F1-F19 used by Theorem T1,
Lemma D, Lemma SS and Proposition T1-R, plus three new facts:

  F20  orbits of G = <36 OBTM moves, 24 rotations> on the 96 slots; no non-identity twin relabelling lies in G;
  F21  f(P0, H_low) = 0 in the r54 wing numbering, and the canonical H_low mask is the stage-2 seed mask;
  F22  C3 = C3' x {0,1}.

It shares no code with the first implementation: standard library only, no import from scripts/ or src/. The
96-sticker model, O_h, D4h, the moves, LOW/HIGH, key(), C3, the r54 raw encoding, the cube3d<->r54 slot bijections
and the family covariance are all rebuilt here. Raw inputs are read as data (the third-party C++ sources are parsed
as text, never compiled or executed).

Usage: python3 -I scripts/e035_indep_transport_check.py OUT_JSON [--e034-dir results/E034] [--n-random 300]
                                                                   [--input NAME=PATH ...]
Exit codes: 0 PASS, 1 FAIL, 3 refused (a sigtab input was named), 2 usage / input error.
"""
import builtins
import hashlib
import io
import itertools
import json
import os
import random
import re
import struct
import sys
import time
from collections import Counter
from operator import itemgetter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T_START = time.time()

FAMILIES = [
    ("Good36_d0", "artifacts/E020/good36/d0"), ("Good36_d1", "artifacts/E020/good36/d1"),
    ("Good36_d2", "artifacts/E020/good36/d2"), ("Good36_d3", "artifacts/E020/good36/d3"),
    ("Good36_d4", "artifacts/E020/good36/d4"), ("Good36_d5", "artifacts/E020/good36/d5"),
    ("Good36_d6", "artifacts/E020/good36/d6"), ("Good36_d7", "artifacts/E020/good36/d7"),
    ("SafeGood6", "artifacts/E020/safegood6/d6"), ("SwitchSafe6", "artifacts/E022/switchsafe6/d6"),
    ("SS6full", "artifacts/E023/switchsafe6full/d6"), ("SS6_complete", "artifacts/E027/ss6_complete/d6"),
    ("SS5", "artifacts/E026/ss5/d5"),
]
CODES = (0, 18, 28, 46, 54, 56)
P1 = "third_party/4x4x4-obtm-54-research/research/phase1"


def default_inputs(e034_dir):
    d = {
        "r54_moves": "artifacts/E012/r54_moves.json",
        "sym_tables": "results/E013/sym_tables.txt",
        "g4obtm1": "artifacts/E028/obtm_clean_targets.bin",
        "full_orbit_index_cpp": P1 + "/full_orbit_index.cpp",
        "enhanced_dense_bfs_mt_cpp": P1 + "/enhanced_dense_bfs_mt.cpp",
        "e034_transport": os.path.join(e034_dir, "obtm_transport_check.json"),
        "e034_e3": os.path.join(e034_dir, "e3_r_d4h_invariance.json"),
    }
    for name, path in FAMILIES:
        d["family_" + name] = path
    return d


# ----------------------------------------------------------------------------------------------------------------
# 1. argument handling, sigtab refusal (before any file is opened) and the open() guard
# ----------------------------------------------------------------------------------------------------------------
def parse_args(argv):
    out = None
    e034_dir = "results/E034"
    n_random = 300
    overrides = []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == "--e034-dir":
            e034_dir = argv[i + 1]; i += 2
        elif a.startswith("--e034-dir="):
            e034_dir = a.split("=", 1)[1]; i += 1
        elif a == "--n-random":
            n_random = int(argv[i + 1]); i += 2
        elif a.startswith("--n-random="):
            n_random = int(a.split("=", 1)[1]); i += 1
        elif a == "--input":
            overrides.append(argv[i + 1]); i += 2
        elif a.startswith("--input="):
            overrides.append(a.split("=", 1)[1]); i += 1
        elif a.startswith("--"):
            print("unknown option " + a, file=sys.stderr); sys.exit(2)
        elif out is None:
            out = a; i += 1
        else:
            print("unexpected argument " + a, file=sys.stderr); sys.exit(2)
    if out is None:
        print(__doc__, file=sys.stderr); sys.exit(2)
    if n_random < 2:
        print("--n-random must be >= 2", file=sys.stderr); sys.exit(2)
    inputs = default_inputs(e034_dir)
    extra = {}
    for ov in overrides:
        if "=" not in ov:
            print("--input expects NAME=PATH, got " + ov, file=sys.stderr); sys.exit(2)
        name, path = ov.split("=", 1)
        if name in inputs:
            inputs[name] = path
        else:
            extra[name] = path
    return out, e034_dir, n_random, inputs, extra


def is_sigtab(path):
    try:
        p = os.fspath(path)
    except TypeError:
        return False
    if isinstance(p, bytes):
        p = p.decode("utf-8", "replace")
    return "sigtab" in os.path.basename(os.path.normpath(p)).lower()


FILES_READ = []
SIGTAB_OPENED = False


def install_guard():
    real_open = builtins.open
    real_os_open = os.open

    def note(path, mode):
        if isinstance(path, int):
            return
        if "r" in mode or mode == "":
            p = os.path.abspath(os.fspath(path))
            rel = os.path.relpath(p, ROOT) if p.startswith(ROOT + os.sep) else p
            if rel not in FILES_READ:
                FILES_READ.append(rel)

    def guarded_open(file, mode="r", *args, **kwargs):
        if not isinstance(file, int) and is_sigtab(file):
            raise PermissionError("E035 refuses to open sigtab input: %r" % (file,))
        f = real_open(file, mode, *args, **kwargs)
        note(file, mode)
        return f

    def guarded_os_open(path, flags, *args, **kwargs):
        if is_sigtab(path):
            raise PermissionError("E035 refuses to open sigtab input: %r" % (path,))
        return real_os_open(path, flags, *args, **kwargs)

    builtins.open = guarded_open
    io.open = guarded_open
    os.open = guarded_os_open


def rp(path):
    return path if os.path.isabs(path) else os.path.join(ROOT, path)


# ----------------------------------------------------------------------------------------------------------------
# 2. small exact helpers
# ----------------------------------------------------------------------------------------------------------------
def parity(seq):
    """Sign of a permutation given as a sequence of distinct comparable values (0 = even), by cycle count."""
    vals = list(seq)
    order = sorted(vals)
    idx = {v: i for i, v in enumerate(order)}
    perm = [idx[v] for v in vals]
    seen = [False] * len(perm)
    par = 0
    for i in range(len(perm)):
        if not seen[i]:
            j = i
            length = 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                length += 1
            par ^= (length - 1) & 1
    return par


def inv(a):
    r = [0] * len(a)
    for j, x in enumerate(a):
        r[x] = j
    return tuple(r)


def mul(a, b):
    """(a.b)[j] = a[b[j]] (right action)."""
    return itemgetter(*b)(a)


CH = [[0] * 25 for _ in range(25)]
for _n in range(25):
    CH[_n][0] = 1
    for _k in range(1, _n + 1):
        CH[_n][_k] = CH[_n - 1][_k - 1] + CH[_n - 1][_k]


def popcount(x):
    return bin(x).count("1")


def rank_mask(mask, n, k):
    r = 0
    rem = k
    for pos in range(n - 1, -1, -1):
        if (mask >> pos) & 1:
            r += CH[pos][rem]
            rem -= 1
    assert rem == 0
    return r


def bits_of(mask, n=24):
    return [i for i in range(n) if (mask >> i) & 1]


def relative_rank(container, selected, k):
    pos = bits_of(container)
    assert len(pos) == 2 * k and (selected & ~container) == 0 and popcount(selected) == k
    ref = (selected >> pos[-1]) & 1
    r = 0
    rem = k
    for i in range(len(pos) - 2, -1, -1):
        if ((selected >> pos[i]) & 1) != ref:
            r += CH[i][rem]
            rem -= 1
    assert rem == 0
    return r


def relative_unrank(rank, positions, k):
    sel = 0
    rem = k
    for i in range(len(positions) - 2, -1, -1):
        if rank >= CH[i][rem]:
            rank -= CH[i][rem]
            rem -= 1
            sel |= 1 << positions[i]
    assert rank == 0 and rem == 0
    return sel


FULL24 = (1 << 24) - 1
KB, KC = 6435, 35
KTAIL = KB * KC * 2


def enc(a, b, c, p):
    br = relative_rank(FULL24 ^ a, b, 8)
    cr = relative_rank(a, c, 4)
    return rank_mask(a, 24, 8) * KTAIL + (((br * KC + cr) << 1) | p)


def pull(s, mask):
    """s*M = {x : s[x] in M}."""
    r = 0
    for x in range(24):
        if (mask >> s[x]) & 1:
            r |= 1 << x
    return r


# ----------------------------------------------------------------------------------------------------------------
# 3. the 96-sticker model
# ----------------------------------------------------------------------------------------------------------------
VALS = (-3, -1, 1, 3)
POSITIONS = sorted(p for p in itertools.product(VALS, repeat=3) if any(abs(c) == 3 for c in p))
PIDX = {p: i for i, p in enumerate(POSITIONS)}
NPOS = len(POSITIONS)
SLOTS = []
for _p in POSITIONS:
    for _a in range(3):
        if abs(_p[_a]) == 3:
            _nv = [0, 0, 0]
            _nv[_a] = 1 if _p[_a] > 0 else -1
            SLOTS.append((_p, tuple(_nv)))
SLOTS.sort()
SIDX = {s: i for i, s in enumerate(SLOTS)}
NS = len(SLOTS)
POSOF = tuple(PIDX[s[0]] for s in SLOTS)
SLOT0 = [None] * NPOS
for _j, _s in enumerate(SLOTS):
    if SLOT0[PIDX[_s[0]]] is None:
        SLOT0[PIDX[_s[0]]] = _j


def nthree(p):
    return sum(1 for c in p if abs(c) == 3)


CENTRE_P = [i for i, p in enumerate(POSITIONS) if nthree(p) == 1]
WING_P = [i for i, p in enumerate(POSITIONS) if nthree(p) == 2]
CORNER_P = [i for i, p in enumerate(POSITIONS) if nthree(p) == 3]
CENTRE_S = [j for j, s in enumerate(SLOTS) if nthree(s[0]) == 1]
WING_S = [j for j, s in enumerate(SLOTS) if nthree(s[0]) == 2]
CORNER_S = [j for j, s in enumerate(SLOTS) if nthree(s[0]) == 3]
assert (len(CENTRE_P), len(WING_P), len(CORNER_P), NS) == (24, 24, 8, 96)
COLOUR_NAME = {(1, 0, 0): "R", (-1, 0, 0): "L", (0, 1, 0): "U", (0, -1, 0): "D", (0, 0, 1): "F", (0, 0, -1): "B"}
FACE_VEC = {v: k for k, v in COLOUR_NAME.items()}


def colour(slot_index):
    return COLOUR_NAME[SLOTS[slot_index][1]]


def axis_of_centre(p):
    return [a for a in range(3) if abs(p[a]) == 3][0]


def apply_m(M, v):
    return tuple(M[i][0] * v[0] + M[i][1] * v[1] + M[i][2] * v[2] for i in range(3))


def matmul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def det(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def all_signed_perm_matrices():
    out = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            M = [[0] * 3 for _ in range(3)]
            for i in range(3):
                M[i][perm[i]] = signs[i]
            out.append(tuple(tuple(r) for r in M))
    return sorted(out)


def rot_quarter(axis, t):
    """Right-hand rotation by t*90 degrees about +e_axis."""
    t %= 4
    M = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    b = [((1, 2), (2, 0), (0, 1))[axis]][0]
    one = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
    R = [r[:] for r in one]
    i, j = b
    R[i][i] = 0; R[j][j] = 0; R[i][j] = -1; R[j][i] = 1  # e_i -> e_j, e_j -> -e_i
    R = tuple(tuple(r) for r in R)
    for _ in range(t):
        M = matmul(R, M)
    return M


def element_from_motion(motion):
    """Physical motion phi on slots (sticker in slot j moves to slot phi(j)); element E[phi(j)] = j."""
    E = [None] * NS
    for j, s in enumerate(SLOTS):
        E[SIDX[motion(s)]] = j
    assert None not in E
    return tuple(E)


def sym_element(M):
    return element_from_motion(lambda s: (apply_m(M, s[0]), apply_m(M, s[1])))


def block_element(axis, coords, M):
    return element_from_motion(
        lambda s: (apply_m(M, s[0]), apply_m(M, s[1])) if s[0][axis] in coords else s)


FACES = {"U": (1, 1), "D": (1, -1), "R": (0, 1), "L": (0, -1), "F": (2, 1), "B": (2, -1)}


def face_turn(face, layers_from_face, power):
    """Block of layers (numbered 1..4 from `face`) turned clockwise (seen from the face) `power` quarter turns."""
    axis, sgn = FACES[face]
    coords = {sgn * (3 - 2 * (k - 1)) for k in layers_from_face}
    M = rot_quarter(axis, -sgn * power)
    return block_element(axis, coords, M)


def posmap(E):
    """P(E)(q) = position of E[slot at q], as a tuple over position indices."""
    return tuple(POSOF[E[SLOT0[q]]] for q in range(NPOS))


IDENT = tuple(range(NS))
MATS = all_signed_perm_matrices()
OH = [(M, sym_element(M)) for M in MATS]
ROT = [(M, E) for (M, E) in OH if det(M) == 1]
D4H = [(M, E) for (M, E) in OH if abs(M[0][0]) == 1]
MU_M = ((-1, 0, 0), (0, 1, 0), (0, 0, 1))
MU = sym_element(MU_M)

# OBTM moves in r54 order: families U R F D L B Uw Rw Fw Dw Lw Bw, turns q, 2, '
FAM_ORDER = ["U", "R", "F", "D", "L", "B"]
MOVE_NAMES = []
MOVES = []
MOVE_INFO = []  # (face, wide, power)
for _wide in (False, True):
    for _f in FAM_ORDER:
        for _pw in (1, 2, 3):
            nm = _f + ("w" if _wide else "") + {1: "", 2: "2", 3: "'"}[_pw]
            MOVE_NAMES.append(nm)
            MOVES.append(face_turn(_f, (1, 2) if _wide else (1,), _pw))
            MOVE_INFO.append((_f, _wide, _pw))
MOVE_INDEX = {E: i for i, E in enumerate(MOVES)}
assert len(MOVE_INDEX) == 36


def h3bt_moves():
    names = []
    els = []
    for f in ("U", "F", "D", "B"):
        for pw in (1, 2, 3):
            names.append(f + {1: "", 2: "2", 3: "'"}[pw]); els.append(face_turn(f, (1,), pw))
    for f in ("R", "L"):
        names.append(f + "2"); els.append(face_turn(f, (1,), 2))
    for f in ("U", "R", "F", "D", "L", "B"):
        names.append(f + "w2"); els.append(face_turn(f, (1, 2), 2))
    for f in ("U", "D", "F", "B", "R", "L"):
        names.append(f.lower() + "2"); els.append(face_turn(f, (2,), 2))
    for f in ("U", "F", "R"):
        names.append("M_" + f + "2"); els.append(face_turn(f, (2, 3), 2))
    return names, els


H3BT_NAMES, H3BT = h3bt_moves()
H3OBTM = H3BT[:20]
H3OBTM_SET = set(H3OBTM)
assert len(H3BT) == 29 and all(e in MOVE_INDEX for e in H3OBTM)

# wing positions, edges, partner, LOW / HIGH
WPOS = sorted(POSITIONS[q] for q in WING_P)
WPI = [PIDX[p] for p in WPOS]


def edge_of_pos(p):
    return tuple(0 if abs(c) == 1 else c for c in p)


def partner_pos(p):
    return tuple(-c if abs(c) == 1 else c for c in p)


EDGES = sorted({edge_of_pos(p) for p in WPOS})
EIDX = {e: i for i, e in enumerate(EDGES)}
EDGE_OF = {}
PARTNER = {}
for _q in WING_P:
    EDGE_OF[_q] = EIDX[edge_of_pos(POSITIONS[_q])]
    PARTNER[_q] = PIDX[partner_pos(POSITIONS[_q])]
H3BT_PM = [posmap(h) for h in H3BT]
LOW = {WPI[0]}
_frontier = [WPI[0]]
while _frontier:
    _q = _frontier.pop()
    for _pm in H3BT_PM:
        for _r in (_pm[_q], _pm.index(_q)):
            if _r not in LOW:
                LOW.add(_r); _frontier.append(_r)
HIGH = set(WING_P) - LOW
LOWP = [None] * 12
HIGHP = [None] * 12
for _q in WING_P:
    if _q in LOW:
        assert LOWP[EDGE_OF[_q]] is None
        LOWP[EDGE_OF[_q]] = _q
    else:
        assert HIGHP[EDGE_OF[_q]] is None
        HIGHP[EDGE_OF[_q]] = _q
CORNERS = sorted(CORNER_P, key=lambda q: POSITIONS[q])
CIDX = {q: i for i, q in enumerate(CORNERS)}
AX_UD, AX_FB, AX_RL = 1, 2, 0
KEY_AXES = (AX_UD, AX_FB, AX_RL)
CEN_AXIS = {a: sorted([q for q in CENTRE_P if axis_of_centre(POSITIONS[q]) == a], key=lambda q: POSITIONS[q])
            for a in range(3)}
CEN_RIDX = {}
for _a in range(3):
    for _r, _q in enumerate(CEN_AXIS[_a]):
        CEN_RIDX[_q] = (_a, _r)


def kfour_normal(ud, fb, rl):
    u = 0 if ud & 1 else 1
    v = 0 if fb & 1 else 1
    if u:
        ud ^= 255
    if v:
        fb ^= 255
    if u ^ v:
        rl ^= 255
    return (ud, fb, rl)


def home_positions(Y):
    return [POSOF[Y[SLOT0[q]]] for q in range(NPOS)]


def key_parts(Y):
    """Returns None outside the structural domain, else dict with psi, raw masks, normal form, bit, flips."""
    home = home_positions(Y)
    where = {}
    for q in WING_P:
        where[home[q]] = q
    psi = [0] * 12
    for i in range(12):
        q = HIGHP[i]
        q2 = where[PARTNER[home[q]]]
        if q2 not in LOW:
            return None
        psi[i] = EDGE_OF[q2]
    flips = sum(1 for q in LOW if home[q] in HIGH)
    if flips & 1:
        return None
    for q in CENTRE_P:
        if axis_of_centre(POSITIONS[q]) != axis_of_centre(POSITIONS[home[q]]):
            return None
    masks = []
    for a in KEY_AXES:
        m = 0
        for r, q in enumerate(CEN_AXIS[a]):
            if POSITIONS[home[q]][a] > 0:
                m |= 1 << r
        masks.append(m)
    pc = parity([CIDX[home[q]] for q in CORNERS])
    delta = [EDGE_OF[home[HIGHP[i]]] for i in range(12)]
    assert sorted(delta) == list(range(12))
    pd = parity(delta)
    bit = pc ^ pd
    nf = kfour_normal(*masks)
    return {"psi": tuple(psi), "masks": tuple(masks), "N": nf, "bit": bit, "flips": flips, "home": home}


def key(Y):
    kp = key_parts(Y)
    if kp is None:
        return None
    return (kp["psi"],) + kp["N"] + (kp["bit"],)


SOLVED_KEY = key(IDENT)


# ----------------------------------------------------------------------------------------------------------------
# 4. raw data
# ----------------------------------------------------------------------------------------------------------------
def cycle4(values, idx, turn):
    old = [values[i] for i in idx]
    for r in range(4):
        values[idx[(r + turn + 1) % 4]] = old[r]


def parse_cycle_function(text, fname):
    m = re.search(r"void\s+" + fname + r"\s*\([^)]*\)\s*\{(.*?)\n\}", text, re.S)
    if not m:
        raise SystemExit("cannot find %s in C++ source" % fname)
    body = m.group(1)
    fams = {}
    for cm in re.finditer(r"case\s+(\d+)\s*:(.*?)(?=case\s+\d+\s*:|default\s*:)", body, re.S):
        fams[int(cm.group(1))] = [tuple(int(x) for x in t) for t in
                                  re.findall(r"cycle4\(\s*values\s*,\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*,"
                                             r"\s*turn\s*\)", cm.group(2))]
    assert sorted(fams) == list(range(12)), fname
    tables = []
    for mv in range(36):
        vals = list(range(24))
        for cyc in fams[mv // 3]:
            cycle4(vals, cyc, mv % 3)
        tables.append(tuple(vals))
    return tables


def load_inputs(inputs):
    data = {}
    with open(rp(inputs["full_orbit_index_cpp"]), "r", encoding="utf-8") as f:
        foi = f.read()
    with open(rp(inputs["enhanced_dense_bfs_mt_cpp"]), "r", encoding="utf-8") as f:
        mt = f.read()
    data["cpp_centre"] = parse_cycle_function(foi, "center_move")
    data["cpp_edges"] = parse_cycle_function(mt, "move_edges")
    m = re.search(r"kTargetRanks\s*=\s*\{([^}]*)\}", mt)
    data["target_ranks"] = [int(x) for x in m.group(1).split(",")]
    with open(rp(inputs["r54_moves"]), "r", encoding="utf-8") as f:
        r54 = json.load(f)
    data["r54_names"] = [mv["name"] for mv in r54["obtm"]]
    data["C"] = [tuple(mv["values"]) for mv in r54["obtm"]]
    data["r54_parity"] = [int(mv["parity"]) for mv in r54["obtm"]]
    syms = []
    with open(rp(inputs["sym_tables"]), "r", encoding="utf-8") as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                v = [int(x) for x in line.split()]
                assert len(v) == 50
                syms.append((v[0], v[1], tuple(v[2:26]), tuple(v[26:50])))
    syms.sort()
    assert [s[0] for s in syms] == list(range(48))
    data["sym_flag"] = [s[1] for s in syms]
    data["s"] = [s[2] for s in syms]
    data["W"] = [s[3] for s in syms]
    with open(rp(inputs["g4obtm1"]), "rb") as f:
        blob = f.read()
    data["g4obtm1_sha256"] = hashlib.sha256(blob).hexdigest()
    if blob[:8] != b"G4OBTM1\x00":
        raise SystemExit("bad G4OBTM1 magic")
    off = 8
    LM = []
    for _ in range(36):
        LM.append(tuple(blob[off:off + 24])); off += 24
    (n,) = struct.unpack_from("<I", blob, off); off += 4
    targets = []
    for _ in range(n):
        (raw,) = struct.unpack_from("<Q", blob, off)
        code = blob[off + 8]
        rho = tuple(blob[off + 9:off + 33])
        targets.append((raw, code, rho)); off += 33
    if off != len(blob) or n != 18:
        raise SystemExit("G4OBTM1 length mismatch")
    data["LM"] = LM
    data["targets"] = targets
    fams = {}
    for name, _ in FAMILIES:
        d = inputs["family_" + name]
        per = {}
        raw_lines = {}
        for c in CODES:
            s = set()
            cnt = 0
            with open(rp(os.path.join(d, "good_masks_code%d.txt" % c)), "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    v = int(line, 16)
                    if v >> 23:
                        v ^= FULL24
                    s.add(v)
                    cnt += 1
            per[c] = s
            raw_lines[c] = cnt
        fams[name] = {"dir": d, "sets": per, "lines": raw_lines}
    data["families"] = fams
    return data


# ----------------------------------------------------------------------------------------------------------------
# 5. bijection search: unique beta with beta(E_m[d]) = T_m[beta(d)] for all generators m
# ----------------------------------------------------------------------------------------------------------------
def find_bijections(dom, mine, theirs):
    """dom: list of domain labels; mine[m]: dict d -> d' (source map); theirs[m]: source array on 0..23."""
    sols = []
    tinv = [inv(t) for t in theirs]
    minv = [{v: k for k, v in mm.items()} for mm in mine]
    d0 = dom[0]
    for x0 in range(len(dom)):
        beta = {d0: x0}
        stack = [d0]
        ok = True
        while stack and ok:
            d = stack.pop()
            x = beta[d]
            for mm, mi, t, ti in zip(mine, minv, theirs, tinv):
                for dd, xx in ((mm[d], t[x]), (mi[d], ti[x])):
                    if dd in beta:
                        if beta[dd] != xx:
                            ok = False
                            break
                    else:
                        beta[dd] = xx
                        stack.append(dd)
                if not ok:
                    break
        if ok and len(beta) == len(dom) and sorted(beta.values()) == list(range(len(dom))):
            ok = all(beta[mm[d]] == t[beta[d]] for mm, t in zip(mine, theirs) for d in dom)
            if ok:
                sols.append(beta)
    return sols


# ----------------------------------------------------------------------------------------------------------------
# main computation
# ----------------------------------------------------------------------------------------------------------------
def frac(a, b):
    return "%d/%d" % (a, b)


def main():
    out_path, e034_dir, n_random, inputs, extra = parse_args(sys.argv[1:])
    named = dict(inputs)
    named.update(extra)
    named["e034_dir"] = e034_dir
    bad = sorted(k for k, v in named.items() if is_sigtab(v))
    if bad:
        print("REFUSED: sigtab input named (%s); no file was opened." % ", ".join(
            "%s=%s" % (k, named[k]) for k in bad), file=sys.stderr)
        sys.exit(3)
    install_guard()
    for k, v in sorted(extra.items()):
        print("note: extra input %s=%s is not used by this checker" % (k, v), file=sys.stderr)

    data = load_inputs(inputs)
    res = {"facts": {}, "new_facts": {}, "regressions": {}}
    F = res["facts"]
    fails = []

    def need(cond, label):
        if not cond:
            fails.append(label)
        return bool(cond)

    # ---- raw data self-consistency -------------------------------------------------------------------------
    rawchk = {}
    rawchk["r54_json_names_equal_model_names"] = data["r54_names"] == MOVE_NAMES
    rawchk["cpp_center_move_equals_r54_json"] = frac(sum(a == b for a, b in zip(data["cpp_centre"], data["C"])), 36)
    rawchk["cpp_move_edges_equals_G4OBTM1_LM"] = frac(sum(a == b for a, b in zip(data["cpp_edges"], data["LM"])),
                                                     36)
    cpp_par_rule = sum(parity(data["cpp_edges"][m]) == int(m >= 18 and m % 3 != 1) for m in range(36))
    rawchk["cpp_wing_parity_rule"] = frac(cpp_par_rule, 36)
    rawchk["target_ranks"] = data["target_ranks"]
    res["raw_data_consistency"] = rawchk
    need(rawchk["r54_json_names_equal_model_names"], "move names")
    need(rawchk["cpp_center_move_equals_r54_json"] == "36/36", "cpp centre tables")
    need(rawchk["cpp_move_edges_equals_G4OBTM1_LM"] == "36/36", "cpp edge tables")
    C = data["C"]
    LM = data["LM"]
    S = data["s"]
    W = data["W"]
    SFLAG = data["sym_flag"]

    # ---- model sanity ----------------------------------------------------------------------------------------
    model = {"slots": NS, "positions": NPOS, "O_h": len(OH), "rotations": len(ROT), "D4h": len(D4H),
             "solved_key": [list(SOLVED_KEY[0])] + list(SOLVED_KEY[1:]),
             "solved_key_matches_spec_(id,51,85,240,0)": SOLVED_KEY == (tuple(range(12)), 51, 85, 240, 0),
             "LOW_size": len(LOW), "H3_BT_moves": len(H3BT), "H3_OBTM_moves": len(H3OBTM)}
    res["model"] = model
    need(model["solved_key_matches_spec_(id,51,85,240,0)"], "solved key")
    need(len(set(e for _, e in OH)) == 48, "O_h distinct")

    # ---- gamma (centre bijection) and omega (wing bijection) -----------------------------------------------
    cen_dom = list(CENTRE_S)
    mine_c = [{j: E[j] for j in cen_dom} for E in MOVES]
    gam_sols = find_bijections(cen_dom, mine_c, C)
    wing_dom = list(WING_P)
    MOVE_PM = [posmap(E) for E in MOVES]
    mine_w = [{q: pm[q] for q in wing_dom} for pm in MOVE_PM]
    om_sols = find_bijections(wing_dom, mine_w, LM)
    res["bijections"] = {"gamma_solutions": len(gam_sols), "omega_solutions": len(om_sols)}
    if len(gam_sols) != 1 or len(om_sols) != 1:
        need(False, "unique bijections")
        raise SystemExit("bijection search failed: gamma %d, omega %d" % (len(gam_sols), len(om_sols)))
    GAM = gam_sols[0]
    GAMI = {v: k for k, v in GAM.items()}
    OM = om_sols[0]
    OMI = {v: k for k, v in OM.items()}

    def r54_centre_action(E):
        return tuple(GAM[E[GAMI[x]]] for x in range(24))

    def r54_wing_action(E):
        pm = posmap(E)
        return tuple(OM[pm[OMI[x]]] for x in range(24))

    # F18
    f18_c = sum(r54_centre_action(E) == C[m] for m, E in enumerate(MOVES))
    f18_w = sum(r54_wing_action(E) == LM[m] for m, E in enumerate(MOVES))
    wing_par = [parity([pm[q] for q in WING_P]) for pm in MOVE_PM]
    f18_p = sum(wing_par[m] == data["r54_parity"][m] for m in range(36))
    lm_par = sum(parity(LM[m]) == data["r54_parity"][m] for m in range(36))
    F["F18"] = {"centre_tables": frac(f18_c, 36), "wing_tables": frac(f18_w, 36),
                "model_wing_parity_equals_r54": frac(f18_p, 36), "LM_parity_equals_r54": frac(lm_par, 36)}
    need(f18_c == 36 and f18_w == 36 and f18_p == 36 and lm_par == 36, "F18")

    # ---- per-element geometric data ---------------------------------------------------------------------------
    def colour_map(E):
        """colour of E^{-1}[h] -> colour(s) of h, over the centre home slots."""
        Ei = inv(E)
        mp = {}
        for h in CENTRE_S:
            mp.setdefault(colour(Ei[h]), set()).add(colour(h))
        return {k: sorted(v) for k, v in mp.items()}

    def axis_perm_positions(pm):
        t = {}
        for q in CENTRE_P:
            a = axis_of_centre(POSITIONS[q])
            b = axis_of_centre(POSITIONS[pm[q]])
            t.setdefault(a, set()).add(b)
        return {a: (list(v)[0] if len(v) == 1 else None) for a, v in t.items()}

    # F3: g_k
    oh_centre = [r54_centre_action(E) for _, E in OH]
    gk = []
    f3_unique = 0
    for k in range(48):
        hits = [i for i in range(48) if oh_centre[i] == S[k]]
        if len(hits) == 1:
            f3_unique += 1
        gk.append(hits[0] if hits else None)
    f3_bij = sorted(x for x in gk if x is not None) == list(range(48))
    f3_prop = sum(1 for k in range(48) if gk[k] is not None and (det(OH[gk[k]][0]) == 1) == (SFLAG[k] == 1))
    wk_equal = sum(1 for k in range(48) if gk[k] is not None and r54_wing_action(OH[gk[k]][1]) == W[k])
    F["F3"] = {"g_k_unique": frac(f3_unique, 48), "g_k_bijective": f3_bij,
               "g_k_properness_matches_r54_flag": frac(f3_prop, 48),
               "info_W_k_equals_r54_wing_action_of_g_k": frac(wk_equal, 48)}
    need(f3_unique == 48 and f3_bij and f3_prop == 48, "F3")
    G_K = [OH[i][1] for i in gk]
    G_KM = [OH[i][0] for i in gk]
    K_OF_ELEMENT = {OH[gk[k]][1]: k for k in range(48)}

    # F1, F2
    rot_set = set(E for _, E in ROT)
    conj_bij = [0, 0]
    pb = Counter()
    f1_ok = 0
    f2_ok = 0
    for M, g in OH:
        gi = inv(g)
        proper = det(M) == 1
        imgs = []
        good = True
        for m, E in enumerate(MOVES):
            c = mul(mul(gi, E), g)
            j = MOVE_INDEX.get(c)
            if j is None:
                good = False
                break
            imgs.append(j)
            f0, w0, p0 = MOVE_INFO[m]
            f1, w1, p1 = MOVE_INFO[j]
            exp_p = p0 if proper else 4 - p0
            if p1 != exp_p or w0 != w1:
                good = False
            pb["%s e%d->e%d %s->%s" % ("proper" if proper else "improper", p0, p1,
                                       "wide" if w0 else "outer", "wide" if w1 else "outer")] += 1
        if good and sorted(imgs) == list(range(36)):
            f1_ok += 1
            conj_bij[0 if proper else 1] += 1
        if set(mul(mul(gi, r), g) for r in rot_set) == rot_set:
            f2_ok += 1
    F["F1"] = {"conj_bijection_on_36_obtm": frac(f1_ok, 48), "proper_improper": conj_bij,
               "power_block_map": dict(sorted(pb.items()))}
    F["F2"] = {"rotations_closed_under_conjugation": frac(f2_ok, 48)}
    need(f1_ok == 48 and f2_ok == 48, "F1/F2")

    # F4
    mu_cm = colour_map(MU)
    F["F4"] = {"mu_matrix": [list(r) for r in MU_M], "mu_in_D4h": MU in set(E for _, E in D4H),
               "mu_proper": det(MU_M) == 1, "mu_colour_map": mu_cm,
               "mu_fixes_colour_pairs": mu_cm == {"R": ["L"], "L": ["R"], "U": ["U"], "D": ["D"], "F": ["F"],
                                                  "B": ["B"]}}
    need(F["F4"]["mu_in_D4h"] and not F["F4"]["mu_proper"] and F["F4"]["mu_fixes_colour_pairs"], "F4")

    # F5
    def wing_parity_of(E):
        pm = posmap(E)
        return parity([pm[q] for q in WING_P])

    rot_even = sum(1 for _, E in ROT if wing_parity_of(E) == 0)
    impr_even = sum(1 for M, E in OH if det(M) == -1 and wing_parity_of(E) == 0)
    F["F5"] = {"rotation_wing_actions_even": frac(rot_even, 24), "improper_wing_actions_even": frac(impr_even, 24)}
    need(rot_even == 24, "F5")

    # F6 and the relative_rank fibres (F19)
    f6 = {}
    fib = {}
    for n, k in ((8, 4), (16, 8)):
        cont = (1 << n) - 1
        tot = 0
        ok = 0
        fibres = {}
        for sel in itertools.combinations(range(n), k):
            msk = sum(1 << i for i in sel)
            tot += 1
            r1 = relative_rank(cont, msk, k)
            if r1 == relative_rank(cont, cont ^ msk, k):
                ok += 1
            fibres.setdefault(r1, set()).add(msk)
        f6[n] = (ok, tot)
        fib[n] = (len(fibres), all(len(v) == 2 and (min(v) ^ max(v)) == cont for v in fibres.values()))
    F["F6"] = {"c_in_a_patterns": frac(*f6[8]), "b_in_complement_patterns": frac(*f6[16])}
    need(f6[8] == (70, 70) and f6[16] == (12870, 12870), "F6")

    # F7
    h3_closed = []
    for M, g in OH:
        gi = inv(g)
        if set(mul(mul(gi, h), g) for h in H3OBTM) == H3OBTM_SET:
            h3_closed.append(g)
    d4h_set = set(E for _, E in D4H)
    F["F7"] = {"H3_OBTM_moves": len(H3OBTM), "closed_under_D4h": frac(sum(1 for g in h3_closed if g in d4h_set), 16),
               "closed_symmetries_equal_D4h": set(h3_closed) == d4h_set,
               "D4h_reflections": sum(1 for M, _ in D4H if det(M) == -1)}
    need(F["F7"]["closed_symmetries_equal_D4h"], "F7")

    # F10
    f10_edges = sum(1 for i in range(12) if LOWP[i] is not None and HIGHP[i] is not None)
    f10_partner = sum(1 for q in WING_P if (q in LOW) != (PARTNER[q] in LOW) and EDGE_OF[q] == EDGE_OF[PARTNER[q]])
    F["F10"] = {"one_LOW_one_HIGH_per_edge": frac(f10_edges, 12), "partner_swaps_LOW_HIGH": frac(f10_partner, 24)}
    need(f10_edges == 12 and f10_partner == 24, "F10")

    # ---- C3 (BFS on normal forms) and F22 -------------------------------------------------------------------
    def move_centre_tables(E):
        pm = posmap(E)
        perms = []
        for a in KEY_AXES:
            src = []
            for q in CEN_AXIS[a]:
                aa, r = CEN_RIDX[pm[q]]
                assert aa == a
                src.append(r)
            perms.append(src)
        return perms

    def mask_perm_table(src, comp=0):
        tab = [0] * 256
        for v in range(256):
            o = 0
            for r in range(8):
                if (v >> src[r]) & 1:
                    o |= 1 << r
            tab[v] = o ^ comp
        return tab

    h3_actions = []
    for E in H3BT:
        pm = posmap(E)
        tabs = [mask_perm_table(src) for src in move_centre_tables(E)]
        assert all(pm[HIGHP[i]] in HIGH for i in range(12))
        c = parity([CIDX[pm[q]] for q in CORNERS]) ^ parity([EDGE_OF[pm[HIGHP[i]]] for i in range(12)])
        h3_actions.append((tabs, c))
    start = SOLVED_KEY[1:]
    C3 = {start}
    frontier = [start]
    while frontier:
        nxt = []
        for (ud, fb, rl, b) in frontier:
            for tabs, c in h3_actions:
                st = kfour_normal(tabs[0][ud], tabs[1][fb], tabs[2][rl]) + (b ^ c,)
                if st not in C3:
                    C3.add(st)
                    nxt.append(st)
        frontier = nxt
    C3NF = Counter(st[:3] for st in C3)
    F["C3"] = {"size": len(C3)}
    need(len(C3) == 29400, "C3 size")
    res["new_facts"]["F22"] = {
        "C3_size": len(C3), "normal_forms": len(C3NF),
        "every_normal_form_with_both_bits": all(v == 2 for v in C3NF.values()),
        "holds": len(C3NF) == 14700 and all(v == 2 for v in C3NF.values()),
        "statement": "C3 = C3' x {0,1}: every centre normal form in C3 occurs with both bits"}
    need(res["new_facts"]["F22"]["holds"], "F22")
    C3BITS = {}
    for st in C3:
        code = (st[0] << 16) | (st[1] << 8) | st[2]
        C3BITS[code] = C3BITS.get(code, 0) | (1 << st[3])

    def in_e3(kp):
        return kp is not None and parity(kp["psi"]) == 0 and (kp["N"] + (kp["bit"],)) in C3

    # ---- F8 / F9 per symmetry ---------------------------------------------------------------------------------
    MASKS4 = [m for m in range(256) if popcount(m) == 4]
    e3_records = []
    d4h_geom = {}
    outside_mixed = 0
    f9_total_checks = 0
    f9_total_viol = 0
    for k in range(48):
        g = G_K[k]
        M = G_KM[k]
        pm = posmap(g)
        rec = {"k": k, "proper": SFLAG[k] == 1, "in_D4h": g in d4h_set}
        ws = all(pm[q] in PARTNER for q in WING_P)
        fbar = {}
        for q in WING_P:
            e1, e2 = EDGE_OF[q], EDGE_OF.get(pm[q])
            if e2 is None or fbar.setdefault(e1, e2) != e2:
                ws = False
        ws = ws and sorted(fbar.values()) == list(range(12))
        ws = ws and all(pm[PARTNER[q]] == PARTNER[pm[q]] for q in WING_P)
        rec["wing_structure_preserved"] = ws
        img_low = {pm[q] for q in LOW}
        rec["LOW_maps_to"] = "LOW" if img_low == LOW else ("HIGH" if img_low == HIGH else "MIXED")
        tau_pos = axis_perm_positions(pm)
        gi = inv(g)
        tau_col = {}
        sign_col = {}
        for a in range(3):
            v = [0, 0, 0]
            v[a] = 1
            hslot = [h for h in CENTRE_S if SLOTS[h][1] == tuple(v)][0]
            nv = SLOTS[gi[hslot]][1]
            b = [i for i in range(3) if nv[i] != 0][0]
            tau_col[a] = b
            sign_col[a] = nv[b]
        rec["centre_axis_maps_consistent"] = (None not in tau_pos.values()) and tau_pos == tau_col
        rec["corner_positions_preserved"] = all(pm[q] in CIDX for q in CORNERS)
        if rec["in_D4h"]:
            # Gamma_s: bit r of axis a of the image = bit idx(f(q_r)) of axis b = axis(f(q_r)), complemented if
            # the colour relabelling sends +b to -a.
            tabs = []
            srcax = []
            for a in KEY_AXES:
                qs = CEN_AXIS[a]
                b = axis_of_centre(POSITIONS[pm[qs[0]]])
                srcr = []
                for q in qs:
                    bb, r = CEN_RIDX[pm[q]]
                    assert bb == b
                    srcr.append(r)
                assert tau_col[b] == a
                comp = 255 if sign_col[b] < 0 else 0
                tabs.append(mask_perm_table(srcr, comp))
                srcax.append(KEY_AXES.index(b))
            T0, T1, T2 = tabs
            s0, s1, s2 = srcax
            nfmap = {}
            consistent = True
            viol = 0
            checks = 0
            cols = 0
            get = C3BITS.get
            for mu_ in MASKS4:
                for mf_ in MASKS4:
                    for mr_ in MASKS4:
                        mm = (mu_, mf_, mr_)
                        # normal form of m
                        u = 0 if mu_ & 1 else 255
                        v = 0 if mf_ & 1 else 255
                        c1 = ((mu_ ^ u) << 16) | ((mf_ ^ v) << 8) | (mr_ ^ (u ^ v))
                        i0, i1, i2 = T0[mm[s0]], T1[mm[s1]], T2[mm[s2]]
                        u = 0 if i0 & 1 else 255
                        v = 0 if i1 & 1 else 255
                        c2 = ((i0 ^ u) << 16) | ((i1 ^ v) << 8) | (i2 ^ (u ^ v))
                        b1 = get(c1, 0)
                        b2 = get(c2, 0)
                        x = b1 ^ b2
                        viol += (x & 1) + (x >> 1)
                        checks += 2
                        cols += 1
                        prev = nfmap.setdefault(c1, c2)
                        if prev != c2:
                            consistent = False
            bij = len(set(nfmap.values())) == len(nfmap)
            sk = SOLVED_KEY[1:4]
            sm = (204, 170, 240)
            si = (T0[sm[s0]], T1[sm[s1]], T2[sm[s2]])
            solved_fixed = kfour_normal(*si) == sk
            rec.update({"centre_colourings_checked": cols, "centre_key_checks": checks,
                        "C3_membership_violations": viol,
                        "centre_image_depends_only_on_K4_normal_form": consistent,
                        "normalised_centre_map_bijective": bij, "solved_centre_key_fixed": solved_fixed})
            f9_total_checks += checks
            f9_total_viol += viol
            fbar_l = [fbar[i] for i in range(12)]
            d4h_geom[k] = {"g": g, "pm": pm, "fbar": fbar_l, "fbar_inv": list(inv(fbar_l)),
                           "lam": 0 if rec["LOW_maps_to"] == "LOW" else 1, "tabs": tabs, "srcax": srcax}
            # R: predicted key of the image of the solved key is the solved key
            rec["R_solved_key_fixed"] = solved_fixed  # psi = id is fixed by conjugation/inversion, bit kept
        else:
            if rec["LOW_maps_to"] == "MIXED":
                outside_mixed += 1
        e3_records.append(rec)
    d4h_recs = [r for r in e3_records if r["in_D4h"]]
    F["F8"] = {"D4h_elements": len(d4h_recs),
               "wing_structure_preserved": frac(sum(r["wing_structure_preserved"] for r in d4h_recs), 16),
               "LOW_to_LOW": sum(r["LOW_maps_to"] == "LOW" for r in d4h_recs),
               "LOW_to_HIGH": sum(r["LOW_maps_to"] == "HIGH" for r in d4h_recs),
               "centre_axis_consistent": frac(sum(r["centre_axis_maps_consistent"] for r in d4h_recs), 16),
               "corner_positions_preserved": frac(sum(r["corner_positions_preserved"] for r in d4h_recs), 16),
               "outside_D4h_LOW_mixed": frac(outside_mixed, 32)}
    F["F9"] = {"centre_key_checks": f9_total_checks, "C3_membership_violations": f9_total_viol,
               "per_element_K4_normal_form_function": frac(sum(r["centre_image_depends_only_on_K4_normal_form"]
                                                               for r in d4h_recs), 16),
               "per_element_bijective": frac(sum(r["normalised_centre_map_bijective"] for r in d4h_recs), 16),
               "solved_key_fixed": frac(sum(r["solved_centre_key_fixed"] for r in d4h_recs), 16)}
    need(len(d4h_recs) == 16 and F["F8"]["wing_structure_preserved"] == "16/16"
         and F["F8"]["LOW_to_LOW"] == 8 and F["F8"]["LOW_to_HIGH"] == 8
         and F["F8"]["centre_axis_consistent"] == "16/16" and F["F8"]["corner_positions_preserved"] == "16/16"
         and outside_mixed == 32, "F8")
    need(f9_total_checks == 10976000 and f9_total_viol == 0 and F["F9"]["per_element_K4_normal_form_function"]
         == "16/16" and F["F9"]["per_element_bijective"] == "16/16" and F["F9"]["solved_key_fixed"] == "16/16", "F9")

    # ---- F11, F12 (r54 squares) ------------------------------------------------------------------------------
    PAR = data["r54_parity"]
    sigma = []
    sq_unique = 0
    sq_par = 0
    sq_bij = 0
    for k in range(48):
        sk, wk = S[k], W[k]
        row = []
        for m in range(36):
            lhs_c = mul(sk, C[m])
            lhs_w = mul(wk, LM[m])
            sols = [mp for mp in range(36) if mul(C[mp], sk) == lhs_c and mul(LM[mp], wk) == lhs_w
                    and PAR[mp] == PAR[m]]
            if len(sols) == 1:
                sq_unique += 1
                row.append(sols[0])
            else:
                row.append(None)
            if sols and PAR[sols[0]] == PAR[m]:
                sq_par += 1
        if None not in row and sorted(row) == list(range(36)):
            sq_bij += 1
        sigma.append(row)
    rhs = {}
    for kp in range(48):
        for mp in range(36):
            rhs.setdefault((mul(C[mp], S[kp]), mul(LM[mp], W[kp])), []).append((kp, mp))
    other = []
    for k in range(48):
        for m in range(36):
            for (kp, mp) in rhs.get((mul(S[k], C[m]), mul(W[k], LM[m])), []):
                if kp != k and PAR[mp] == PAR[m]:
                    other.append((k, m, kp, mp))
    other_moves = sorted({m for (_, m, _, _) in other})
    other_moves_rhs = sorted({mp for (_, _, _, mp) in other})
    wide = list(range(18, 36))
    per_km = Counter((k, m) for (k, m, _, _) in other)
    exactly_wide_x48 = (other_moves == wide and other_moves_rhs == wide and len(per_km) == 864
                        and all(v == 1 for v in per_km.values()))
    F["F11"] = {"squares_kprime_eq_k_unique": frac(sq_unique, 1728), "sigma_bijective_per_k": frac(sq_bij, 48),
                "parity_equal": frac(sq_par, 1728), "solutions_with_kprime_ne_k": len(other),
                "kprime_ne_k_moves": other_moves, "kprime_ne_k_are_exactly_wide_x48": exactly_wide_x48}
    need(sq_unique == 1728 and sq_bij == 48 and len(other) == 864 and exactly_wide_x48, "F11")
    f12 = 0
    for k in range(48):
        g = G_K[k]
        gi = inv(g)
        for m in range(36):
            c = MOVE_INDEX.get(mul(mul(gi, MOVES[m]), g))
            if c is not None and sigma[k][c] == m:
                f12 += 1
    F["F12"] = {"sigma_of_conjugate_is_identity": frac(f12, 1728)}
    need(f12 == 1728, "F12")

    # ---- F13, F14 (targets and frames) -----------------------------------------------------------------------
    regen = []
    for block in range(3):
        a = sum(1 << p for p in range(block * 8, block * 8 + 8))
        inside, outside = bits_of(a), bits_of(FULL24 ^ a)
        b = relative_unrank(0, outside, 8)
        for cr in data["target_ranks"]:
            c = relative_unrank(cr, inside, 4)
            regen.append((enc(a, b, c, 0), a, b, c))
    tgt = data["targets"]
    raw_eq = sum(1 for i in range(18) if regen[i][0] == tgt[i][0])
    rot_wing = {}
    for M, E in ROT:
        rot_wing.setdefault(r54_wing_action(E), []).append((M, E))
    rho_is_rot = sum(1 for t in tgt if t[2] in rot_wing)
    # regenerate the code: the finish rotation carries the target to the R/L block with B rank 0; code = 2*rank(C)
    # Two readings of "apply the frame": pull = s*M with s the r54 centre action of the rotation whose wing action is
    # rho_t, push = the inverse. Exactly one reading must reproduce all 18 stored codes.
    RL_BLOCK = sum(1 << p for p in range(16, 24))
    dir_hits = Counter()
    for i in range(18):
        raw, code, rho = tgt[i]
        _, a, b, c = regen[i]
        for direction in ("pull", "push"):
            ok = False
            for (M, E) in rot_wing.get(rho, []):
                ca = r54_centre_action(E)
                s_ = ca if direction == "pull" else inv(ca)
                a2, b2, c2 = pull(s_, a), pull(s_, b), pull(s_, c)
                if a2 == RL_BLOCK and relative_rank(FULL24 ^ a2, b2, 8) == 0 and \
                        2 * relative_rank(a2, c2, 4) == code:
                    ok = True
            dir_hits[direction] += ok
    good_dirs = [d_ for d_ in ("pull", "push") if dir_hits[d_] == 18]
    code_eq = 18 if len(good_dirs) == 1 else 0
    code_details = {"pull": dir_hits["pull"], "push": dir_hits["push"], "direction": good_dirs}
    regen_ok = sum(1 for i in range(18) if regen[i][0] == tgt[i][0] and tgt[i][2] in rot_wing)
    raw_set = {t[0] for t in tgt}
    raw_to_t = {t[0]: i for i, t in enumerate(tgt)}
    timg = 0
    tmap = {}
    for k in range(48):
        for tp in range(18):
            _, a, b, c = regen[tp]
            y = enc(pull(S[k], a), pull(S[k], b), pull(S[k], c), 0)
            if y in raw_set:
                timg += 1
                tmap[(k, tp)] = raw_to_t[y]
    wk_even = sum(1 for k in range(48) if parity(W[k]) == 0)
    rho_even = sum(1 for t in tgt if parity(t[2]) == 0)
    rl_fix = [k for k in range(48) if pull(S[k], RL_BLOCK) == RL_BLOCK]
    F["F13"] = {"targets_raw_regenerated_equal_G4OBTM1": frac(raw_eq, 18),
                "targets_rho_is_rotation_wing_action": frac(rho_is_rot, 18),
                "targets_regenerated_equal_G4OBTM1": frac(regen_ok, 18),
                "target_codes_regenerated_from_finish_frame": frac(code_eq, 18),
                "target_code_frame_reading": code_details,
                "target_images_are_targets": frac(timg, 864), "sym_wing_actions_even": frac(wk_even, 48),
                "target_frames_rho_even": frac(rho_even, 18), "lm_parity_equals_r54_parity": F["F18"][
                    "LM_parity_equals_r54"],
                "r54_syms_fixing_RL_block": len(rl_fix),
                "r54_D4h_improper": sum(1 for k in rl_fix if SFLAG[k] == 0),
                "r54_RL_fixing_syms_equal_g_k_in_D4h": set(rl_fix) == {k for k in range(48) if G_K[k] in d4h_set}}
    need(raw_eq == 18 and rho_is_rot == 18 and code_eq == 18 and timg == 864 and wk_even == 48 and rho_even == 18
         and len(rl_fix) == 16 and F["F13"]["r54_RL_fixing_syms_equal_g_k_in_D4h"], "F13")
    d4h_wing = {}
    for M, E in D4H:
        d4h_wing[r54_wing_action(E)] = det(M) == 1
    rho_inv = [inv(t[2]) for t in tgt]
    phi_in = 0
    phi_prop = 0
    phis = {}
    code_map = {"proper": Counter(), "improper": Counter()}
    for k in range(48):
        for tp in range(18):
            t = tmap[(k, tp)]
            Phi = mul(mul(rho_inv[tp], W[k]), tgt[t][2])
            phis[(k, tp)] = Phi
            if Phi in d4h_wing:
                phi_in += 1
                if d4h_wing[Phi] == (SFLAG[k] == 1):
                    phi_prop += 1
            code_map["proper" if SFLAG[k] == 1 else "improper"]["%d->%d" % (tgt[t][1], tgt[tp][1])] += 1
    pairs_ok = set()
    for c1, c2 in [(0, 0), (46, 46), (18, 56), (56, 18), (28, 54), (54, 28), (18, 18), (56, 56), (28, 28),
                   (54, 54)]:
        pairs_ok.add("%d->%d" % (c1, c2))
    only_expected = all(set(code_map[p]) <= pairs_ok and {"18->56", "56->18", "28->54", "54->28"} <= set(code_map[p])
                        for p in code_map)
    F["F14"] = {"Phi_in_D4h_wing_actions": frac(phi_in, 864), "Phi_properness_matches_k": frac(phi_prop, 864),
                "distinct_maps": len(set(phis.values())),
                "maps_equal_D4h_set": set(phis.values()) == set(d4h_wing),
                "code_map_t_to_tprime": {p: dict(sorted(v.items())) for p, v in code_map.items()},
                "code_map_only_0_46_fixed_18_56_28_54_swaps": only_expected}
    need(phi_in == 864 and phi_prop == 864 and len(set(phis.values())) == 16 and F["F14"]["maps_equal_D4h_set"]
         and only_expected, "F14")

    # ---- F15 family covariance ------------------------------------------------------------------------------
    triples = {}
    for (k, tp), Phi in phis.items():
        t = tmap[(k, tp)]
        triples.setdefault((Phi, tgt[t][1], tgt[tp][1]), []).append(k)
    fam_res = {}
    tab_cache = {}

    def tables_for(Phi):
        if Phi not in tab_cache:
            tabs = []
            for ch in range(3):
                tb = [0] * 256
                for v in range(256):
                    o = 0
                    for bb in range(8):
                        if (v >> bb) & 1:
                            o |= 1 << Phi[8 * ch + bb]
                    tb[v] = o
                tabs.append(tb)
            tab_cache[Phi] = tabs
        return tab_cache[Phi]

    for name, _ in FAMILIES:
        fam = data["families"][name]
        sets = fam["sets"]
        triple_ok = {}
        triple_diff = {}
        for (Phi, ct, ctp) in triples:
            T0, T1, T2 = tables_for(Phi)
            img = set()
            add = img.add
            for v in sets[ct]:
                x = T0[v & 255] | T1[(v >> 8) & 255] | T2[v >> 16]
                if x >> 23:
                    x ^= FULL24
                add(x)
            diff = len(img ^ sets[ctp])
            triple_ok[(Phi, ct, ctp)] = diff == 0
            triple_diff[(Phi, ct, ctp)] = diff
        cov = 0
        prop = 0
        imp = 0
        sdiff = 0
        for (k, tp), Phi in phis.items():
            key3 = (Phi, tgt[tmap[(k, tp)]][1], tgt[tp][1])
            sdiff += triple_diff[key3]
            if triple_ok[key3]:
                cov += 1
                if SFLAG[k] == 1:
                    prop += 1
                else:
                    imp += 1
        fam_res[name] = {"dir": fam["dir"], "sizes": {str(c): len(sets[c]) for c in CODES},
                         "file_lines_equal_canonical_set_sizes": all(fam["lines"][c] == len(sets[c]) for c in CODES),
                         "covariant": frac(cov, 864), "proper": prop, "improper": imp, "failing_pairs": 864 - cov,
                         "symmetric_difference_masks": sdiff}
        need(cov == 864 and sdiff == 0 and fam_res[name]["file_lines_equal_canonical_set_sizes"], "F15 " + name)
    F["F15"] = {"families": fam_res, "distinct_(Phi,c,c')_computations": len(triples)}

    # ---- F16, F17 ---------------------------------------------------------------------------------------------
    d4h_rot = [E for M, E in D4H if det(M) == 1]
    all_rot = [E for _, E in ROT]

    def flip_merge(rots):
        tot = 0
        ok = 0
        for r in rots:
            ri = inv(r)
            for m in MOVES:
                if mul(mul(ri, m), r) not in H3OBTM_SET:
                    tot += 1
                    if mul(mul(ri, mul(m, m)), r) in H3OBTM_SET:
                        ok += 1
        return ok, tot

    fm1 = flip_merge(d4h_rot)
    fm2 = flip_merge(all_rot)
    F["F16"] = {"flip_merge_square_in_H3_D4h_rotations": frac(*fm1),
                "flip_merge_square_in_H3_all_rotations": frac(*fm2)}
    need(fm1 == (128, 128) and fm2 == (384, 384), "F16")
    o36_names = MOVE_NAMES[:18] + ["Uw", "Uw2", "Uw'", "Rw", "Rw2", "Rw'", "Fw", "Fw2", "Fw'"]
    O36 = [MOVES[MOVE_NAMES.index(n)] for n in o36_names]
    o36_rot = set(mul(m0, r) for m0 in O36 for r in all_rot)
    cover = sum(1 for m in MOVES if m in o36_rot)
    closed = 0
    for M, g in OH:
        gi = inv(g)
        if all(mul(mul(gi, m0), g) in o36_rot for m0 in O36):
            closed += 1
    F["F17"] = {"obtm36_moves": len(O36), "cover_36_up_to_rotation": frac(cover, 36),
                "closed_up_to_rotation_under_O_h": frac(closed, 48)}
    need(len(O36) == 27 and cover == 36 and closed == 48, "F17")

    # ---- F19 ---------------------------------------------------------------------------------------------------
    XM = ((1, 0, 0), (0, 0, -1), (0, 1, 0))
    Y2M = ((-1, 0, 0), (0, 1, 0), (0, 0, -1))
    xe, y2e = sym_element(XM), sym_element(Y2M)
    y2xe = mul(y2e, xe)
    mat_of = {E: M for M, E in OH}
    Kel = {"id": IDENT, "x": xe, "y2": y2e, "y2x": y2xe}
    solved_ABC = None

    def colour_sets(X):
        A = B = Cc = 0
        for j in CENTRE_S:
            col = colour(X[j])
            bit = 1 << GAM[j]
            if col in "RL":
                A |= bit
            if col in "UD":
                B |= bit
            if col == "R":
                Cc |= bit
        pm = posmap(X)
        p = parity([pm[q] for q in WING_P])
        return A, B, Cc, p

    def xcoord(X):
        return enc(*colour_sets(X))

    A0, B0, C0, _ = colour_sets(IDENT)

    def bc_choice(X, Xs):
        A, B, Cc, p = colour_sets(X)
        A2, B2, C2, p2 = colour_sets(Xs)
        if A2 != A or p2 != p:
            return None
        fb = 0 if B2 == B else (1 if B2 == (FULL24 ^ A) & ~B & FULL24 else None)
        fc = 0 if C2 == Cc else (1 if C2 == A & ~Cc else None)
        if fb is None or fc is None:
            return None
        return (fb, fc)

    rot_d4h = [(M, E) for M, E in D4H if det(M) == 1]
    act = {}
    for M, E in rot_d4h:
        act[E] = bc_choice(IDENT, mul(E, IDENT))
    k_in = sum(1 for E in Kel.values() if E in set(E2 for _, E2 in rot_d4h))
    k_even = sum(1 for E in Kel.values() if wing_parity_of(E) == 0)
    k_act = {n: act.get(E) for n, E in Kel.items()}
    k_fix_A = sum(1 for E in Kel.values() if act.get(E) is not None)
    k_trans = 0
    for st in itertools.product((0, 1), repeat=2):
        reach = {(st[0] ^ v[0], st[1] ^ v[1]) for v in k_act.values() if v is not None}
        if len(reach) == 4:
            k_trans += 1
    kernel = sorted([list(list(r) for r in M) for M, E in rot_d4h if act[E] == (0, 0)])
    kern_els = [E for M, E in rot_d4h if act[E] == (0, 0)]
    transversal = (len(kern_els) == 2 and len({tuple(sorted(mul(kk, E) for kk in kern_els)) for E in Kel.values()})
                   == 4 and len(set(Kel.values())) == 4)
    kset = set(Kel.values())
    is_subgroup = all(mul(a, b) in kset for a in kset for b in kset)
    rd = [E for _, E in rot_d4h]
    rdset = set(rd)
    subs = []
    for comb in itertools.combinations(rd, 4):
        cs = set(comb)
        if IDENT in cs and all(mul(a, b) in cs for a in cs for b in cs):
            subs.append(comb)
    subs_st = sum(1 for comb in subs if len({act[E] for E in comb}) == 4)
    K_colour_maps = {}
    for n, E in Kel.items():
        cm = colour_map(E)
        K_colour_maps[n] = {k_: v[0] for k_, v in cm.items()}
    F["F19"] = {
        "K_elements": {n: {"matrix": [list(r) for r in mat_of[E]]} for n, E in Kel.items()},
        "K_size": len(kset), "K_in_D4h_and_rotations": frac(k_in, 4), "K_wing_actions_even": frac(k_even, 4),
        "K_colour_maps": K_colour_maps, "K_action_on_BC_choice": {n: list(v) for n, v in k_act.items()},
        "K_fixes_A": frac(k_fix_A, 4), "K_simply_transitive_on_4_choices": "%d/4 start choices" % k_trans,
        "D4h_rotations": len(rot_d4h), "D4h_rotations_fix_A": frac(sum(1 for v in act.values() if v is not None), 8),
        "kernel_on_choices": kernel, "K_transversal_of_kernel": transversal, "K_is_subgroup": is_subgroup,
        "order4_subgroups_of_D4h_rotations": len(subs), "order4_subgroups_simply_transitive": subs_st,
        "relative_rank_fibres_are_complement_pairs": {
            "c_in_a": "%d values, fibres %s" % (fib[8][0], fib[8][1]),
            "b_in_complement": "%d values, fibres %s" % (fib[16][0], fib[16][1])}}
    need(len(kset) == 4 and k_in == 4 and k_even == 4 and k_fix_A == 4 and k_trans == 4 and transversal
         and not is_subgroup and len(subs) == 3 and subs_st == 0 and fib[8] == (35, True)
         and fib[16] == (6435, True)
         and sorted(tuple(v) for v in k_act.values()) == [(0, 0), (0, 1), (1, 0), (1, 1)], "F19")

    # ---- F20 (new): orbits of G on the slots; twin relabellings ---------------------------------------------
    parent = list(range(NS))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for E in MOVES + all_rot:
        for j in range(NS):
            a_, b_ = find(j), find(E[j])
            if a_ != b_:
                parent[a_] = b_
    orbits = {}
    for j in range(NS):
        orbits.setdefault(find(j), []).append(j)
    orb_of = {j: find(j) for j in range(NS)}
    orb_kinds = sorted((len(v), nthree(SLOTS[v[0]][0])) for v in orbits.values())
    kinds_pure = all(len({nthree(SLOTS[j][0]) for j in v}) == 1 for v in orbits.values())
    twin_slot = {}
    for j in WING_S:
        p, n = SLOTS[j]
        twin_slot[j] = SIDX[(partner_pos(p), n)]
    other_orbit = sum(1 for j in WING_S if orb_of[twin_slot[j]] != orb_of[j])
    edge_slots = {i: [j for j in WING_S if EDGE_OF[PIDX[SLOTS[j][0]]] == i] for i in range(12)}

    def relabelling(Pset):
        lam = list(range(NS))
        for i in Pset:
            for j in edge_slots[i]:
                lam[j] = twin_slot[j]
        return tuple(lam)

    col_ok = 0
    not_in_G = 0
    in_G = 0
    for mask in range(1 << 12):
        lam = relabelling([i for i in range(12) if (mask >> i) & 1])
        if all(colour(lam[h]) == colour(h) for h in range(NS)) and sorted(lam) == list(range(NS)):
            col_ok += 1
        moves_orbit = any(orb_of[lam[j]] != orb_of[j] for j in range(NS))
        if moves_orbit:
            not_in_G += 1
        elif mask == 0:
            in_G += 1
    f20 = {"orbits": len(orbits), "orbit_sizes_and_kinds_(size,#pm3coords)": [list(x) for x in orb_kinds],
           "orbits_pure_by_cubie_kind": kinds_pure,
           "wing_slot_twin_in_other_orbit": frac(other_orbit, 48),
           "relabellings_checked": 1 << 12, "relabellings_colour_preserving": col_ok,
           "nonempty_relabellings_not_in_G_by_orbit_criterion": frac(not_in_G, (1 << 12) - 1),
           "empty_relabelling_is_identity": in_G == 1,
           "consequence": "no non-identity twin relabelling lambda_P lies in G (G preserves each slot orbit, "
                          "lambda_P moves a wing slot to the other wing orbit); hence lambda X is not in G for "
                          "X in G and P nonempty: relabellings are representation changes on Sym(96)"}
    f20["holds"] = (len(orbits) == 4 and orb_kinds == [(24, 1), (24, 2), (24, 2), (24, 3)] and kinds_pure
                    and other_orbit == 48 and col_ok == 4096 and not_in_G == 4095 and in_G == 1)
    res["new_facts"]["F20"] = f20
    need(f20["holds"], "F20")

    # ---- F21 (new): f(P0, H_low) in r54 numbering --------------------------------------------------------------
    P0 = sorted(tuple(sorted((OM[LOWP[i]], OM[HIGHP[i]]))) for i in range(12))
    Hlow = sum(1 << OM[q] for q in LOW)

    def f_value(P, H):
        cross = 0
        for (a, b), (a2, b2) in itertools.combinations(P, 2):
            if a < a2 < b < b2 or a2 < a < b2 < b:
                cross += 1
        cnt = sum(1 for (a, b) in P if (H >> b) & 1)
        return (cross + cnt) & 1

    fval = f_value(P0, Hlow)
    canon = min(Hlow, FULL24 ^ Hlow)
    seed_masks = {c: sorted(data["families"]["Good36_d0"]["sets"][c]) for c in CODES}
    seed_equal = all(seed_masks[c] == [canon] for c in CODES)
    legal = Counter()
    for bits in range(1 << 12):
        H = 0
        for i, (a, b) in enumerate(P0):
            H |= 1 << (b if (bits >> i) & 1 else a)
        if H >> 23:
            continue
        legal[f_value(P0, H)] += 1
    res["new_facts"]["F21"] = {
        "P0_pairs_r54": [list(p) for p in P0], "H_low_r54_slots": bits_of(Hlow),
        "H_low_mask_hex": "%06x" % Hlow, "canonical_H_low_mask_hex": "%06x" % canon,
        "f_P0_H_low": fval, "Good36_d0_seed_masks_hex": {str(c): ["%06x" % v for v in seed_masks[c]] for c in CODES},
        "canonical_H_low_equals_stage2_seed_mask_all_codes": seed_equal,
        "P0_canonical_cuts_by_bit": {str(b): legal[b] for b in (0, 1)},
        "numbering": "r54 wing slots via the unique bijection omega carrying the 36 model wing position actions "
                     "onto the G4OBTM1 LM tables (= parsed move_edges)",
        "holds": fval == 0 and seed_equal and legal[0] == 1024 and legal[1] == 1024}
    need(res["new_facts"]["F21"]["holds"], "F21")

    # ---- regressions ------------------------------------------------------------------------------------------
    rng = random.Random(0xE035_7A1)
    REG = res["regressions"]
    letters = MOVES + all_rot

    def rand_word(n, alphabet):
        return [rng.choice(alphabet) for _ in range(n)]

    def apply_word(X, w):
        for e in w:
            X = mul(X, e)
        return X

    def rand_state():
        return apply_word(IDENT, rand_word(30, letters))

    # T1 part 1 and part 2
    H_K = [IDENT if SFLAG[k] == 1 else MU for k in range(48)]
    coord_ok = 0
    word_ok = 0
    cases = 0
    for _ in range(n_random):
        X = rand_state()
        A, B, Cc, p = colour_sets(X)
        Wd = rand_word(rng.randint(1, 12), letters)
        XW = apply_word(X, Wd)
        for k in range(48):
            g = G_K[k]
            gi = inv(g)
            Hk = H_K[k]
            Hi = inv(Hk)
            TX = mul(mul(Hi, X), g)
            cases += 1
            if xcoord(TX) == enc(pull(S[k], A), pull(S[k], B), pull(S[k], Cc), p):
                coord_ok += 1
            Wk = [mul(mul(gi, w), g) for w in Wd] + [mul(gi, Hk)]
            cost_ok = (sum(1 for w in Wd if w in MOVE_INDEX) == sum(1 for w in Wk if w in MOVE_INDEX)
                       and all((w in MOVE_INDEX) == (w2 in MOVE_INDEX) and (w in rot_set) == (w2 in rot_set)
                               for w, w2 in zip(Wd, Wk)) and Wk[-1] in rot_set)
            if cost_ok and apply_word(TX, Wk) == mul(mul(Hi, XW), Hk):
                word_ok += 1
    REG["coord_T_k_equals_S_k"] = frac(coord_ok, cases)
    REG["word_transport_identity"] = frac(word_ok, cases)
    need(coord_ok == cases and word_ok == cases, "regression T1")

    # E3 state pool
    def rand_e3():
        while True:
            w1 = rand_word(rng.randint(10, 30), H3BT)
            r = rng.choice(all_rot) if rng.random() < 0.5 else IDENT
            w2 = rand_word(rng.randint(5, 20), H3BT)
            Y = apply_word(apply_word(IDENT, w1), [r] + w2)
            if rng.random() < 0.5:
                s_ = rng.choice([E for _, E in OH])
                Y = mul(mul(inv(s_), Y), s_)
            kp = key_parts(Y)
            if in_e3(kp):
                return Y, kp

    # Lemma D per element
    half = n_random // 2
    pool_e3 = [rand_e3() for _ in range(max(half, 50))]
    pool_non = []
    while len(pool_non) < max(half, 50):
        Y = rand_state()
        kp = key_parts(Y)
        if not in_e3(kp):
            pool_non.append((Y, kp))
    e3_with_flips = sum(1 for _, kp in pool_e3 if kp["flips"] > 0)
    # C3 regression: every random H3_BT state's centre key lies in C3
    c3_reg = 0
    for _ in range(n_random):
        Y = apply_word(IDENT, rand_word(rng.randint(1, 40), H3BT))
        kp = key_parts(Y)
        if kp is not None and (kp["N"] + (kp["bit"],)) in C3:
            c3_reg += 1
    REG["H3_BT_states_centre_key_in_C3"] = frac(c3_reg, n_random)
    need(c3_reg == n_random, "regression C3")

    def predicted_phi_key(kp, geo):
        fb, fbi, lam = geo["fbar"], geo["fbar_inv"], geo["lam"]
        psi = kp["psi"]
        if lam == 0:
            psi2 = tuple(fbi[psi[fb[i]]] for i in range(12))
        else:
            psii = inv(psi)
            psi2 = tuple(fbi[psii[fb[i]]] for i in range(12))
        m = kp["masks"]
        T = geo["tabs"]
        sa = geo["srcax"]
        img = kfour_normal(T[0][m[sa[0]]], T[1][m[sa[1]]], T[2][m[sa[2]]])
        bit = kp["bit"] ^ (lam & parity(psi))
        return (psi2,) + img + (bit,)

    by_k = {}
    for k, geo in d4h_geom.items():
        g = geo["g"]
        gi = inv(g)
        e3_ok = 0
        non_ok = 0
        formula_ok = 0
        sample_e3 = rng.sample(pool_e3, half) if len(pool_e3) >= half else pool_e3
        sample_non = rng.sample(pool_non, half) if len(pool_non) >= half else pool_non
        for Y, kp in sample_e3:
            Z = mul(mul(gi, Y), g)
            kz = key_parts(Z)
            if in_e3(kz):
                e3_ok += 1
            if kz is not None and (kz["psi"],) + kz["N"] + (kz["bit"],) == predicted_phi_key(kp, geo):
                formula_ok += 1
        for Y, kp in sample_non:
            Z = mul(mul(gi, Y), g)
            if not in_e3(key_parts(Z)):
                non_ok += 1
        by_k[k] = (e3_ok, non_ok, formula_ok, len(sample_e3), len(sample_non))
        rec = e3_records[k]
        rec["regression_E3_states"] = "%d/%d stay in E3" % (e3_ok, len(sample_e3))
        rec["regression_non_E3_states"] = "%d/%d stay outside E3" % (non_ok, len(sample_non))
        rec["regression_key_formula"] = frac(formula_ok, len(sample_e3))
        need(e3_ok == len(sample_e3) and non_ok == len(sample_non) and formula_ok == len(sample_e3),
             "regression Lemma D k=%d" % k)
    def rand_even_P():
        while True:
            P = [i for i in range(12) if rng.random() < 0.3]
            if len(P) % 2 == 0:
                return P

    # the same formula on even relabellings of E3 states (labelled configurations outside G, flipped wings)
    rel_tot = 0
    rel_ok_d = 0
    rel_flip = 0
    for k, geo in sorted(d4h_geom.items()):
        g = geo["g"]
        gi = inv(g)
        for Y, _ in rng.sample(pool_e3, min(len(pool_e3), max(n_random // 10, 5))):
            P = rand_even_P() or [0, 1]
            Yl = mul(relabelling(P), Y)
            kp = key_parts(Yl)
            rel_tot += 1
            if kp is None or not in_e3(kp):
                continue
            rel_flip += kp["flips"] > 0
            kz = key_parts(mul(mul(gi, Yl), g))
            if in_e3(kz) and (kz["psi"],) + kz["N"] + (kz["bit"],) == predicted_phi_key(kp, geo):
                rel_ok_d += 1
    REG["lemma_D_relabelled_states"] = {"cases": rel_tot, "ok": rel_ok_d, "with_flipped_wings": rel_flip}
    need(rel_ok_d == rel_tot, "regression Lemma D relabelled")
    REG["lemma_D_per_element"] = {"elements": len(by_k), "E3_states_each": half, "non_E3_states_each": half,
                                  "all_pass": all(v[0] == v[3] and v[1] == v[4] and v[2] == v[3]
                                                  for v in by_k.values()),
                                  "pool_E3_states_with_flipped_wings": e3_with_flips}

    # Lemma SS on 4n literal pairs (Y1 in E3 possibly relabelled, Y2 = lambda(Y1 . h))
    ss_cases = 4 * n_random
    ss_key = 0
    ss_ab = 0
    ss_flip = 0
    rel_cases = 0
    rel_ok = 0
    for _ in range(ss_cases):
        Z1, _ = rand_e3()
        Z2, kz2 = rand_e3()
        lam1 = relabelling(rand_even_P()) if rng.random() < 0.5 else IDENT
        lam2 = relabelling(rand_even_P())
        Y1 = mul(lam1, Z1)
        h = mul(inv(Z1), Z2)  # in G
        Y2 = mul(lam2, mul(Y1, h))
        k1 = key_parts(Y1)
        k2 = key_parts(Y2)
        if k2 is not None and k2["flips"] > 0:
            ss_flip += 1
        src = posmap(h)
        srci = inv(src)
        psi1 = k1["psi"]
        psi1i = inv(psi1)
        pi1 = {}
        for j in range(12):
            pi1[HIGHP[j]] = LOWP[psi1[j]]
            pi1[LOWP[psi1[j]]] = HIGHP[j]
        psi2 = []
        okl = True
        for i in range(12):
            t = srci[pi1[src[HIGHP[i]]]]
            if t not in LOW:
                okl = False
            psi2.append(EDGE_OF[t])
        psi2 = tuple(psi2)
        n_ = k1["N"]
        Pi = []
        for ai, a in enumerate(KEY_AXES):
            m = 0
            for r, q in enumerate(CEN_AXIS[a]):
                aa, rr = CEN_RIDX[src[q]]
                if aa != a:
                    okl = False
                if (n_[ai] >> rr) & 1:
                    m |= 1 << r
            Pi.append(m)
        N2 = kfour_normal(*Pi)
        pcs = parity([CIDX[src[q]] for q in CORNERS])
        beta = []
        alpha = []
        for i in range(12):
            t = src[HIGHP[i]]
            beta.append(EDGE_OF[t] if t in HIGH else psi1i[EDGE_OF[t]])
            t = src[LOWP[i]]
            alpha.append(EDGE_OF[t] if t in LOW else psi1[EDGE_OF[t]])
        perm_ok = sorted(beta) == list(range(12)) and sorted(alpha) == list(range(12))
        bit2 = k1["bit"] ^ pcs ^ (parity(beta) if perm_ok else 0)
        if perm_ok and parity(beta) == parity(psi1) ^ parity(alpha) ^ parity(psi2) and parity(alpha) == parity(
                beta):
            ss_ab += 1
        if okl and k2 is not None and (psi2,) + N2 + (bit2,) == (k2["psi"],) + k2["N"] + (k2["bit"],):
            ss_key += 1
        # relabelling invariance: even lambda keeps the key, odd lambda gives None
        rel_cases += 1
        Pe = rand_even_P()
        Po = rand_even_P()
        Po = Po[:-1] if Po else [rng.randrange(12)]
        if key(mul(relabelling(Pe), Z2)) == key(Z2) and key(mul(relabelling(Po), Z2)) is None:
            rel_ok += 1
    REG["lemma_SS"] = {"cases": ss_cases, "key_equal": ss_key, "alpha_beta_parity_identity_and_bijective": ss_ab,
                       "cases_with_flipped_wings": ss_flip, "relabelling_cases": rel_cases,
                       "relabelling_ok": rel_ok}
    need(ss_key == ss_cases and ss_ab == ss_cases and rel_ok == rel_cases, "regression Lemma SS")

    # F19 on physical cubes
    sx_ok = 0
    wid_ok = 0
    four_ok = 0
    for _ in range(n_random):
        X = rand_state()
        xs = set()
        Wd = rand_word(rng.randint(1, 10), letters)
        for n, s_ in Kel.items():
            sX = mul(s_, X)
            if bc_choice(X, sX) == tuple(k_act[n]):
                sx_ok += 1
            xs.add(xcoord(sX))
            lhs = apply_word(X, Wd + [s_])
            rhs = mul(mul(inv(s_), apply_word(sX, Wd)), s_)
            if lhs == rhs:
                wid_ok += 1
        if xs == {xcoord(X)}:
            four_ok += 1
    REG["F19_physical"] = {"sX_colour_sets": frac(sx_ok, 4 * n_random),
                           "four_preimages_same_raw_state": frac(four_ok, n_random),
                           "word_identity_X_W_s": frac(wid_ok, 4 * n_random)}
    need(sx_ok == 4 * n_random and four_ok == n_random and wid_ok == 4 * n_random, "regression F19")

    # ---- assemble the E034-shaped view ------------------------------------------------------------------------
    f15 = F["F15"]["families"]
    view = {
        "C3_size": len(C3),
        "inputs": {"G4OBTM1_sha256": data["g4obtm1_sha256"]},
        "a_alphabet_and_squares": {
            "conj_bijection_on_36_obtm": F["F1"]["conj_bijection_on_36_obtm"],
            "conj_bijection_proper_improper": F["F1"]["proper_improper"],
            "conj_power_block_map": F["F1"]["power_block_map"],
            "r54_squares_kprime_eq_k_unique": F["F11"]["squares_kprime_eq_k_unique"],
            "r54_squares_bijective_per_k": F["F11"]["sigma_bijective_per_k"],
            "r54_squares_parity_equal": F["F11"]["parity_equal"],
            "r54_square_solutions_with_kprime_ne_k": F["F11"]["solutions_with_kprime_ne_k"],
            "r54_square_kprime_ne_k_moves": F["F11"]["kprime_ne_k_moves"],
            "r54_square_kprime_ne_k_are_exactly_wide_x48": F["F11"]["kprime_ne_k_are_exactly_wide_x48"],
            "cube3d_conjugate_equals_sigma_inverse": F["F12"]["sigma_of_conjugate_is_identity"],
            "obtm36_moves": F["F17"]["obtm36_moves"],
            "obtm36_cover_36_up_to_rotation": F["F17"]["cover_36_up_to_rotation"],
            "obtm36_closed_up_to_rotation_under": F["F17"]["closed_up_to_rotation_under_O_h"],
            "rotations_closed_under_conjugation": F["F2"]["rotations_closed_under_conjugation"]},
        "b_targets_frames_parity": {
            "targets_regenerated_equal_G4OBTM1": F["F13"]["targets_regenerated_equal_G4OBTM1"],
            "sym_wing_actions_even": F["F13"]["sym_wing_actions_even"],
            "target_frames_rho_even": F["F13"]["target_frames_rho_even"],
            "lm_parity_equals_r54_parity": F["F13"]["lm_parity_equals_r54_parity"],
            "target_images_are_targets": F["F13"]["target_images_are_targets"],
            "r54_syms_fixing_RL_block": F["F13"]["r54_syms_fixing_RL_block"],
            "r54_D4h_improper": F["F13"]["r54_D4h_improper"],
            "frame_change_Phi_in_D4h_wing_actions": F["F14"]["Phi_in_D4h_wing_actions"],
            "frame_change_properness_matches_k": F["F14"]["Phi_properness_matches_k"],
            "frame_change_distinct_maps": F["F14"]["distinct_maps"],
            "frame_change_maps_equal_D4h_set": F["F14"]["maps_equal_D4h_set"],
            "code_map_t_to_tprime": F["F14"]["code_map_t_to_tprime"],
            "code_map_only_0_46_fixed_18_56_28_54_swaps": F["F14"]["code_map_only_0_46_fixed_18_56_28_54_swaps"]},
        "c_family_covariance": dict(
            [(n, {k_: v for k_, v in f15[n].items() if k_ != "file_lines_equal_canonical_set_sizes"})
             for n, _ in FAMILIES] + [("distinct_(Phi,c,c')_computations", F["F15"]["distinct_(Phi,c,c')_computations"])]),
        "d_H3_and_flip_merge": {
            "H3_OBTM_moves": F["F7"]["H3_OBTM_moves"], "H3_OBTM_closed_under_D4h": F["F7"]["closed_under_D4h"],
            "H3_OBTM_closed_symmetries_equal_D4h": F["F7"]["closed_symmetries_equal_D4h"],
            "D4h_reflections": F["F7"]["D4h_reflections"],
            "flip_merge_square_in_H3_D4h_rotations": F["F16"]["flip_merge_square_in_H3_D4h_rotations"],
            "flip_merge_square_in_H3_all_rotations": F["F16"]["flip_merge_square_in_H3_all_rotations"]},
        "T_physical_realisation": {
            "g_k_unique_per_symmetry": F["F3"]["g_k_unique"], "g_k_bijective": F["F3"]["g_k_bijective"],
            "g_k_properness_matches_r54_flag": F["F3"]["g_k_properness_matches_r54_flag"],
            "mu": {"matrix": F["F4"]["mu_matrix"], "in_D4h": F["F4"]["mu_in_D4h"], "proper": F["F4"]["mu_proper"]},
            "mu_colour_map": F["F4"]["mu_colour_map"], "mu_fixes_colour_pairs": F["F4"]["mu_fixes_colour_pairs"],
            "rotation_wing_actions_even": F["F5"]["rotation_wing_actions_even"],
            "all_O_h_wing_parities": {"proper_even": rot_even, "improper_even": impr_even},
            "relative_rank_complement_invariant": {"c_in_a_patterns": F["F6"]["c_in_a_patterns"],
                                                   "b_in_complement_patterns": F["F6"]["b_in_complement_patterns"]},
            "regression_coord_T_k_equals_S_k": REG["coord_T_k_equals_S_k"],
            "regression_word_transport_identity": REG["word_transport_identity"]},
        "K_colour_complement_preimages": dict(
            [(k_, v) for k_, v in F["F19"].items()] +
            [("regression_sX_colour_sets", REG["F19_physical"]["sX_colour_sets"]),
             ("regression_four_preimages_same_raw_state", REG["F19_physical"]["four_preimages_same_raw_state"]),
             ("regression_word_identity_X_W_s", REG["F19_physical"]["word_identity_X_W_s"])]),
        "SS_switchshift_regression": REG["lemma_SS"],
        "sigtab_opened": SIGTAB_OPENED,
    }
    summary = {"D4h_elements": 16, "reflections": F["F7"]["D4h_reflections"],
               "wing_structure_preserved": F["F8"]["wing_structure_preserved"],
               "LOW_to_LOW": F["F8"]["LOW_to_LOW"], "LOW_to_HIGH": F["F8"]["LOW_to_HIGH"],
               "centre_axis_consistent": F["F8"]["centre_axis_consistent"],
               "centre_key_checks": f9_total_checks, "C3_membership_violations": f9_total_viol}
    e3_inv = sum(1 for r in d4h_recs if r["wing_structure_preserved"] and r["LOW_maps_to"] in ("LOW", "HIGH")
                 and r["centre_axis_maps_consistent"] and r["C3_membership_violations"] == 0
                 and r["centre_image_depends_only_on_K4_normal_form"] and r["corner_positions_preserved"])
    r_inv = sum(1 for r in d4h_recs if r["R_solved_key_fixed"] and r["wing_structure_preserved"])
    summary.update({"solved_key_fixed": F["F9"]["solved_key_fixed"], "E3_invariant": frac(e3_inv, 16),
                    "R_invariant": frac(r_inv, 16),
                    "outside_D4h_wing_and_centre_structure": {"LOW_mixed": outside_mixed,
                                                              "count": 48 - len(d4h_recs)}})
    need(e3_inv == 16 and r_inv == 16, "Lemma D summary")
    e3_view = {"C3_size": len(C3), "one_LOW_one_HIGH_per_edge": f10_edges == 12,
               "partner_swaps_LOW_HIGH": f10_partner == 24, "summary": summary, "symmetries": e3_records,
               "sigtab_opened": SIGTAB_OPENED}
    checks_pass = {
        "a": all(x not in fails for x in ("F1/F2", "F11", "F12", "F17")),
        "b": all(x not in fails for x in ("F13", "F14")),
        "c": not any(x.startswith("F15") for x in fails),
        "d": all(x not in fails for x in ("F7", "F16")),
        "T": all(x not in fails for x in ("F3", "F4", "F5", "regression T1")) and F["F6"]["c_in_a_patterns"] == "70/70",
        "K": all(x not in fails for x in ("F19", "regression F19")),
        "SS": "regression Lemma SS" not in fails}
    view["checks_pass"] = checks_pass
    view["e3_r_d4h_invariance"] = {"status": "PASS" if e3_inv == 16 and r_inv == 16 and "F8" not in fails
                                   and "F9" not in fails else "FAIL", "summary": summary}
    e3_view["status"] = view["e3_r_d4h_invariance"]["status"]

    # ---- agreement with E034 ------------------------------------------------------------------------------------
    with open(rp(inputs["e034_transport"]), "r", encoding="utf-8") as f:
        ref = json.load(f)
    with open(rp(inputs["e034_e3"]), "r", encoding="utf-8") as f:
        ref3 = json.load(f)
    compared = []
    mismatches = []
    excluded = []
    regression_count_fields = {
        "T_physical_realisation.regression_coord_T_k_equals_S_k",
        "T_physical_realisation.regression_word_transport_identity",
        "K_colour_complement_preimages.regression_sX_colour_sets",
        "K_colour_complement_preimages.regression_four_preimages_same_raw_state",
        "K_colour_complement_preimages.regression_word_identity_X_W_s",
        "SS_switchshift_regression.cases", "SS_switchshift_regression.key_equal",
        "SS_switchshift_regression.alpha_beta_parity_identity_and_bijective",
        "SS_switchshift_regression.relabelling_cases", "SS_switchshift_regression.relabelling_ok"}
    same_n = n_random == 300

    def exclusion(path):
        last = path.split(".")[-1]
        if path in ("theorem",):
            return "descriptive text, not a computed value"
        if path in ("seconds", "files_read", "e3_r_d4h_invariance.file"):
            return "run-dependent (timing / file paths)"
        if path == "b_targets_frames_parity.r54_action_keeps_parity_bit":
            return "descriptive text (parity kept by definition of transform_state); re-checked as F18/F13 instead"
        if path == "T_physical_realisation.relative_rank_complement_invariant.note":
            return "descriptive text"
        if path.startswith("c_family_covariance.") and last == "dir":
            return "input file path"
        if path.startswith("K_colour_complement_preimages.K_elements.") and last == "index":
            return "index in the first implementation's private cube3d element numbering"
        if path == "SS_switchshift_regression.cases_with_flipped_wings":
            return "depends on the random stream"
        if path in regression_count_fields and not same_n:
            return "regression case count depends on --n-random (E034 used 300)"
        return None

    def walk(refv, mine, path):
        if isinstance(refv, dict) and not (path and exclusion(path)):
            for k_, v in refv.items():
                p = path + "." + k_ if path else k_
                why = exclusion(p)
                if why:
                    excluded.append({"field": p, "reason": why})
                    continue
                if not isinstance(mine, dict) or k_ not in mine:
                    mismatches.append({"field": p, "E034": v, "E035": "<missing>"})
                    compared.append(p)
                    continue
                if isinstance(v, dict) and not (p.endswith("K_colour_maps") or p.endswith("mu_colour_map")):
                    walk(v, mine[k_], p)
                else:
                    compared.append(p)
                    if json.loads(json.dumps(mine[k_])) != v:
                        mismatches.append({"field": p, "E034": v, "E035": mine[k_]})
        else:
            compared.append(path)
            if json.loads(json.dumps(mine)) != refv:
                mismatches.append({"field": path, "E034": refv, "E035": mine})

    status_placeholder = "PASS"
    view["status"] = status_placeholder
    ref_main = {k_: v for k_, v in ref.items() if k_ != "status"}
    walk(ref_main, view, "")
    # e3_r_d4h_invariance.json
    ref3_top = {k_: v for k_, v in ref3.items() if k_ not in ("symmetries", "status")}
    for k_, v in ref3_top.items():
        p = "e3:" + k_
        if k_ in ("group",):
            excluded.append({"field": p, "reason": "descriptive text"}); continue
        if k_ == "seconds":
            excluded.append({"field": p, "reason": "run-dependent (timing)"}); continue
        if isinstance(v, dict):
            for kk, vv in v.items():
                compared.append(p + "." + kk)
                if json.loads(json.dumps(e3_view[k_].get(kk))) != vv:
                    mismatches.append({"field": p + "." + kk, "E034": vv, "E035": e3_view[k_].get(kk)})
        else:
            compared.append(p)
            if json.loads(json.dumps(e3_view.get(k_))) != v:
                mismatches.append({"field": p, "E034": v, "E035": e3_view.get(k_)})

    def rec_key(r, drop_reg):
        d = {k_: v for k_, v in r.items() if k_ != "k" and not (drop_reg and k_.startswith("regression_"))}
        return json.dumps(d, sort_keys=True)

    ms_ref = Counter(rec_key(r, not same_n) for r in ref3["symmetries"])
    ms_mine = Counter(rec_key(r, not same_n) for r in e3_records)
    compared.append("e3:symmetries (multiset of 48 per-symmetry records without k)")
    if ms_ref != ms_mine:
        mismatches.append({"field": "e3:symmetries", "E034_only": list((ms_ref - ms_mine).elements()),
                           "E035_only": list((ms_mine - ms_ref).elements())})
    excluded.append({"field": "e3:symmetries[*].k", "reason": "symmetry index; records compared as a multiset"})
    if not same_n:
        excluded.append({"field": "e3:symmetries[*].regression_*",
                         "reason": "regression case count depends on --n-random (E034 used 300)"})
    per_k_r54 = sum(1 for r in ref3["symmetries"]
                    if rec_key(r, not same_n) == rec_key(e3_records[r["k"]], not same_n))
    # top-level status fields compared last
    compared.append("status")
    compared.append("e3:status")

    agreement = {"compared_fields": compared, "n_compared": len(compared), "mismatches": mismatches,
                 "n_mismatches": None, "excluded_fields": excluded, "n_excluded": len(excluded),
                 "info_per_symmetry_records_equal_when_k_read_as_r54_index": frac(per_k_r54, 48)}

    status_ok = not fails and not SIGTAB_OPENED
    own_status = "PASS" if status_ok else "FAIL"
    if ref.get("status") != own_status:
        mismatches.append({"field": "status", "E034": ref.get("status"), "E035": own_status})
    if ref3.get("status") != e3_view["status"]:
        mismatches.append({"field": "e3:status", "E034": ref3.get("status"), "E035": e3_view["status"]})
    agreement["n_mismatches"] = len(mismatches)
    agreement["status"] = "PASS" if not mismatches else "FAIL"

    status = "PASS" if (status_ok and not mismatches) else "FAIL"
    out = {
        "checker": "scripts/e035_indep_transport_check.py (clean-room second implementation of the E034 facts)",
        "spec": "docs/e034_obtm_transport_math.md section 1; E017 stage-3 key spec; docs/bt50_theorem.md 1, 3, 4",
        "n_random": n_random,
        "conventions": {
            "element": "E[j] = source slot of the sticker ending in slot j; (a.b)[j] = a[b[j]]",
            "matrix_to_element": "a symmetry with matrix M moves the sticker at (p,n) to (Mp,Mn), so E[j] = M^-1 j",
            "moves": "clockwise seen from the face = right-hand rotation by -90 degrees about the outward normal",
            "y2x": "the element product y2 . x (right action)",
            "colour_map": "key = colour of s^-1[h], value = colour of h (h a centre home slot)"},
        "model": model, "raw_data_consistency": rawchk, "bijections": res["bijections"],
        "facts": F, "new_facts": res["new_facts"], "regressions": REG,
        "e3_r_d4h_invariance": e3_view,
        "e034_shaped_view": view,
        "agreement_with_E034": agreement,
        "failed_checks": fails,
        "sigtab_opened": SIGTAB_OPENED,
        "files_read": list(FILES_READ),
        "seconds": round(time.time() - T_START, 1),
        "status": status,
    }
    op = rp(out_path)
    d = os.path.dirname(op)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(op, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, sort_keys=False)
        f.write("\n")
    print("E035 independent transport check: %s (facts fail: %d, agreement: %d compared, %d mismatches, %d "
          "excluded) in %.1f s" % (status, len(fails), len(compared), len(mismatches), len(excluded),
                                   time.time() - T_START))
    if fails:
        print("failed: " + ", ".join(fails))
    for mm in mismatches[:20]:
        print("mismatch: " + json.dumps(mm)[:400])
    sys.exit(0 if status == "PASS" else 1)


if __name__ == "__main__":
    main()
