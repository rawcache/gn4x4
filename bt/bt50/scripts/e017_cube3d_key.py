"""E017: stage-3 coordinate on cube3d, written from the E017 specification (not from e010_geomcheck).

State e: e[j] = home slot (label) of the sticker in slot j (cube3d slot numbering).
* Wing cubie positions WPOS (24, sorted); edge of a wing position = the position with its +-1 coordinate set to 0;
  EDGES = the 12 edges sorted.  LOW = the orbit of WPOS[0] under the 29 H3_BT moves (one wing slot per edge), HIGH =
  the other 12.  partner(h) = h with its +-1 coordinate negated (the other wing of the same edge).
* Domain (structure): for every edge, the partner of the wing in its HIGH position sits in a LOW position (pairs span
  one LOW and one HIGH slot), the number of LOW positions holding HIGH-type wings (flipped wings) is even, and every
  centre sits on a face of its own colour axis.  States reached from the solved cube by H3_BT have no flipped wings;
  flipped pairs (e.g. after an R quarter turn) are 3x3x3 edge flips, invisible to the stage-3 coordinate.
* psi (the inverse orientation of E016's pi): for the HIGH position q of edge i, holding wing w, psi[i] = edge of the
  position that holds partner(w).  Paired <=> psi = identity.
* Centre masks: for axis a, the 8 centre positions on its two faces in sorted order; bit r set iff that centre has
  the + colour of axis a (R, U, F).  ud = axis y, fb = axis z, rl = axis x.
* bit = parity(corner permutation) xor parity(D), D[edge of home(w)] = i for the HIGH wing w at edge i.
* K4 relabelling normal form: if ud bit 0 is clear, complement ud (flag a); if fb bit 0 is clear, complement fb
  (flag b); if a xor b, complement rl.
key(e) = (psi, ud, fb, rl, bit) or None outside the structural domain.  E3 = structural domain, psi even and the
centre key (ud, fb, rl, bit) in the H3_BT orbit of the solved centre key (C3, 29,400 expected)."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import e017_cube3d as K  # noqa: E402

C = K.C4
POS = sorted({p for p, _ in C.stickers})
SLOT0 = {}
for j, (p, _) in enumerate(C.stickers):
    SLOT0.setdefault(p, j)


def nkind(p):
    return sum(abs(c) == 3 for c in p)


WPOS = [p for p in POS if nkind(p) == 2]
CPOS = [p for p in POS if nkind(p) == 1]
KPOS = [p for p in POS if nkind(p) == 3]


def edge_of(p):
    return tuple(0 if abs(c) == 1 else c for c in p)


def partner(p):
    return tuple(-c if abs(c) == 1 else c for c in p)


EDGES = sorted({edge_of(p) for p in WPOS})
EIDX = {e: i for i, e in enumerate(EDGES)}
H3EL = [K.BT81[b] for _, b in K.H3]


def pos_src(E, p):
    """Position whose cubie moves to position p under element E."""
    return C.stickers[E[SLOT0[p]]][0]


def _low():
    seen, fr = {WPOS[0]}, [WPOS[0]]
    while fr:
        nx = []
        for p in fr:
            for E in H3EL:
                q = pos_src(E, p)
                if q not in seen:
                    seen.add(q)
                    nx.append(q)
        fr = nx
    return seen


LOW = _low()
HIGHPOS = {EIDX[edge_of(p)]: p for p in WPOS if p not in LOW}
LOWPOS = {EIDX[edge_of(p)]: p for p in WPOS if p in LOW}
CAX = [[p for p in CPOS if p[a] != 0 and abs(p[a]) == 3] for a in range(3)]
CRANK = {p: r for a in range(3) for r, p in enumerate(CAX[a])}


def parity(perm):
    seen, par = [False] * len(perm), 0
    for s in range(len(perm)):
        if not seen[s]:
            ln, x = 0, s
            while not seen[x]:
                seen[x], x, ln = True, perm[x], ln + 1
            par ^= (ln - 1) & 1
    return par


def home(e, p):
    return C.stickers[e[SLOT0[p]]][0]


def colour_axis_plus(e, p):
    nn = C.stickers[e[SLOT0[p]]][1]
    a = [k for k in range(3) if nn[k]][0]
    return a, nn[a] > 0


def normalise(ud, fb, rl):
    a, b = not (ud & 1), not (fb & 1)
    if a:
        ud ^= 0xFF
    if b:
        fb ^= 0xFF
    if a ^ b:
        rl ^= 0xFF
    return ud, fb, rl


def key(e):
    hm = {p: home(e, p) for p in WPOS}
    if sum(hm[p] not in LOW for p in LOW) % 2:
        return None
    where = {h: p for p, h in hm.items()}
    psi = []
    for i in range(12):
        q = where[partner(hm[HIGHPOS[i]])]
        if q not in LOW:
            return None
        psi.append(EIDX[edge_of(q)])
    masks = [0, 0, 0]
    for p in CPOS:
        a, plus = colour_axis_plus(e, p)
        if abs(p[a]) != 3:
            return None
        if plus:
            masks[a] |= 1 << CRANK[p]
    kidx = {p: i for i, p in enumerate(KPOS)}
    cperm = [kidx[home(e, p)] for p in KPOS]
    D = [0] * 12
    for i in range(12):
        D[EIDX[edge_of(hm[HIGHPOS[i]])]] = i
    bit = parity(cperm) ^ parity(D)
    ud, fb, rl = normalise(masks[1], masks[2], masks[0])
    return (tuple(psi), ud, fb, rl, bit)


SOLVED = key(C.identity)


def c3_orbit():
    """BFS of the centre key under H3_BT starting from the solved key; moves applied to a raw arrangement built from the
    normal-form masks (left K4 relabelling commutes with right moves)."""
    def arr(ck):
        ud, fb, rl, bit = ck
        m = {1: ud, 2: fb, 0: rl}
        return {p: (a, bool(m[a] >> CRANK[p] & 1)) for a in range(3) for p in CAX[a]}, bit
    dbit = []
    kidx = {p: i for i, p in enumerate(KPOS)}
    for E in H3EL:
        cp = [kidx[pos_src(E, p)] for p in KPOS]
        D = [0] * 12
        for i in range(12):
            D[EIDX[edge_of(pos_src(E, HIGHPOS[i]))]] = i
        dbit.append(parity(cp) ^ parity(D))
    start = SOLVED[1:]
    seen, fr = {start: 0}, [start]
    while fr:
        nx = []
        for ck in fr:
            col, bit = arr(ck)
            for E, db in zip(H3EL, dbit):
                masks = [0, 0, 0]
                for p in CPOS:
                    a, plus = col[pos_src(E, p)]
                    if plus:
                        masks[a] |= 1 << CRANK[p]
                n = normalise(masks[1], masks[2], masks[0]) + (bit ^ db,)
                if n not in seen:
                    seen[n] = seen[ck] + 1
                    nx.append(n)
        fr = nx
    return seen


def in_e3(e, c3set):
    k = key(e)
    return k is not None and parity(k[0]) == 0 and k[1:] in c3set


# ---------------------------------------------------------------- 3x3x3 collapse and legality (first principles)
C3 = K.C3
ROT_EL = [K.SYMEL[k] for k in range(24)]        # proper rotations (det +1)


def centres_literal(e):
    """Every centre sticker carries the colour of its own face."""
    return all(C.stickers[e[j]][1] == C.stickers[j][1] for j in range(96) if C.kind(j) == "centre")


def collapse(e):
    """3x3x3 state s3 (s3[j3] = home slot) of a reduced 4x4x4 state with literally solved centres, or None if two
    4x4x4 stickers over one 3x3x3 sticker disagree."""
    s3 = [None] * C3.size
    for j in range(96):
        h = K.COLLAPSE[e[j]]
        j3 = K.COLLAPSE[j]
        if s3[j3] is None:
            s3[j3] = h
        elif s3[j3] != h:
            return None
    return tuple(s3)


def legal3(s3):
    """Standard characterisation of the 3x3x3 group (centres fixed): corner twist sum 0 mod 3, edge flip sum even,
    corner and edge permutation parities equal.  Returns (legal, details)."""
    st = C3.stickers
    pos3 = sorted({p for p, _ in st})
    slots_at = {p: [j for j in range(C3.size) if st[j][0] == p] for p in pos3}
    corners = [p for p in pos3 if sum(c != 0 for c in p) == 3]
    edges = [p for p in pos3 if sum(c != 0 for c in p) == 2]
    if any(s3[j] != j for j in range(C3.size) if sum(c != 0 for c in st[j][0]) == 1):
        return False, "centres"

    def cyc(p):  # stickers of a corner in a fixed cyclic order starting from its y sticker
        ss = slots_at[p]
        y = [j for j in ss if st[j][1][1] != 0][0]
        o = [j for j in ss if j != y]
        a, b = st[o[0]][1], st[o[1]][1]
        n = st[y][1]
        d = K.det((n, a, b))
        return [y] + (o if d > 0 else o[::-1])
    twist, cperm = 0, []
    cpos = {p: i for i, p in enumerate(corners)}
    for p in corners:
        order = cyc(p)
        hp = st[s3[order[0]]][0]
        cperm.append(cpos[hp])
        twist += [k for k, j in enumerate(order) if st[s3[j]][1][1] != 0][0]
    flip, eperm = 0, []
    epos = {p: i for i, p in enumerate(edges)}

    def ref(p):
        ss = slots_at[p]
        for ax in (1, 2):
            r = [j for j in ss if st[j][1][ax] != 0]
            if r:
                return r[0]
    for p in edges:
        r = ref(p)
        h = s3[r]
        hp = st[h][0]
        eperm.append(epos[hp])
        flip += h != ref(hp)
    ok = twist % 3 == 0 and flip % 2 == 0 and parity(cperm) == parity(eperm)
    return ok, {"twist": twist % 3, "flip": flip % 2, "cpar": parity(cperm), "epar": parity(eperm)}


def reduced_legal(e):
    """Reorient by a proper rotation so that centres are literally solved, collapse, test legality."""
    for q in ROT_EL:
        f = C.mul(e, q)
        if centres_literal(f):
            s3 = collapse(f)
            return s3 is not None and legal3(s3)[0]
    return False
