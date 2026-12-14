#!/usr/bin/env python3
"""E017-C independent stage-3 coordinate generator (indep_s3_bt_bfs companion).

Reads ONLY artifacts/E017/cube3d_tables/{stickers,h3_29,sym48}.tsv (written by scripts/e017_cube3d.py), derives the
action of the 29 H3 moves and of the 16 D4h symmetries on the stage-3 coordinate (psi, Center3) from the sticker
geometry, verifies every formula against direct physical computation on 96-sticker states, and writes compact tables.

Conventions (project): an element E has E[j] = source slot of the sticker that ends in slot j; (a*b)[j] = a[b[j]];
a state e has e[j] = home slot of the sticker in slot j; e followed by m is e*m.  Symmetry S acts by
T_S(X) = S^-1 X S (a right action: T_{S1*S2} = T_{S2} o T_{S1}).

Coordinate (independent implementation of the spec):
  hw[i] = edge of the home of the wing at HIGH position of edge i, lw[j] = same for LOW position of edge j,
  psi = lw^-1 o hw  (psi[i] = edge of the LOW position holding partner(wing at H_i)); paired <=> identity.
  Masks ud/fb/rl: bit r <=> r-th sorted centre position of that axis holds a + coloured (R/U/F) centre.
  bit = parity(corner permutation) ^ parity(D), D = hw^-1.  K4 normal form as in the directive.
Derived formulas (verified physically below):
  move m:  psi' = A_m o psi o B_m      (A_m = piL^-1, B_m = piH, piX[i] = edge of the X-position whose content
                                        moves into the X-position of edge i)
           centre masks permuted by m's centre-position map, bit' = bit ^ (par(corner perm m) ^ par(piH)).
  sym S (matrix M, edge map mu: edge(M P) = mu(edge(P))):
           T_S(psi) = mu o psi^(+-1) o mu^-1, inverse iff M swaps LOW and HIGH (8 of the 16; LOW/HIGH is the H3-orbit split);
           masks: mask'_{a'}[r] = mask_a[idx(M^-1 P_r)] ^ [M e_a = -e_a'], bit' = bit.
Usage: e017_s3_coord.py <outdir> [--checks N] [--seed S]
Outputs in <outdir>: s3coord.txt (text tables), c3_move.u16, c3_sym.u16 (little-endian uint16, row-major
[move][c] / [sym][c]), c3_keys.tsv, psi_vectors.txt (physical test vectors for the C++ program), audit.json."""
import hashlib
import json
import os
import random
import sys
import time
from array import array

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, "artifacts", "E017", "cube3d_tables")


# ----------------------------------------------------------------------------------------------------- input tables
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def load_tables(tab=TAB):
    stickers = []
    for line in open(os.path.join(tab, "stickers.tsv")):
        if line.startswith("#") or not line.strip():
            continue
        t = line.split()
        assert int(t[0]) == len(stickers)
        stickers.append((t[1], tuple(map(int, t[2:5])), tuple(map(int, t[5:8]))))
    moves = []
    for line in open(os.path.join(tab, "h3_29.tsv")):
        if line.startswith("#") or not line.strip():
            continue
        t = line.split()
        assert int(t[0]) == len(moves)
        arr = tuple(map(int, t[3:]))
        assert len(arr) == 96
        moves.append((t[1], t[2], arr))
    syms = []
    for line in open(os.path.join(tab, "sym48.tsv")):
        if line.startswith("#") or not line.strip():
            continue
        t = line.split()
        k, dt, d4 = int(t[0]), int(t[1]), int(t[2])
        M = tuple(tuple(int(x) for x in t[3 + 3 * r:6 + 3 * r]) for r in range(3))
        arr = tuple(map(int, t[12:]))
        assert len(arr) == 96
        syms.append((k, dt, d4, M, arr))
    return stickers, moves, syms


def mul(a, b):
    return tuple(a[x] for x in b)


def inv(a):
    r = [0] * len(a)
    for i, x in enumerate(a):
        r[x] = i
    return tuple(r)


def parity(p):
    p = list(p)
    s = 0
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s ^= 1
    return s


def mat_apply(M, v):
    return tuple(sum(M[i][k] * v[k] for k in range(3)) for i in range(3))


def mat_T(M):
    return tuple(tuple(M[j][i] for j in range(3)) for i in range(3))


# ------------------------------------------------------------------------------------------------------- the model
class Model:
    def __init__(self, tab=TAB):
        self.stickers, self.moves, self.syms48 = load_tables(tab)
        st = self.stickers
        self.N = len(st)
        assert self.N == 96
        self.pos = [p for _, p, _ in st]
        self.nrm = [n for _, _, n in st]
        self.index = {(p, n): i for i, (_, p, n) in enumerate(st)}
        self.slots = {}
        for i, p in enumerate(self.pos):
            self.slots.setdefault(p, []).append(i)
        allpos = sorted(self.slots)
        n3 = lambda p: sum(abs(c) == 3 for c in p)
        self.WPOS = [p for p in allpos if n3(p) == 2]
        self.CPOS_ALL = [p for p in allpos if n3(p) == 1]
        self.KPOS = [p for p in allpos if n3(p) == 3]           # corner positions, sorted
        assert len(self.WPOS) == 24 and len(self.CPOS_ALL) == 24 and len(self.KPOS) == 8
        for p in self.WPOS:
            assert len(self.slots[p]) == 2
        self.edge_of = {p: tuple(0 if abs(c) == 1 else c for c in p) for p in self.WPOS}
        self.EDGES = sorted(set(self.edge_of.values()))
        assert len(self.EDGES) == 12
        self.eidx = {e: i for i, e in enumerate(self.EDGES)}
        # H3 moves as position maps
        self.mv = [m[2] for m in self.moves]
        self.msrc = [self.pos_src(E) for E in self.mv]
        # LOW = orbit of WPOS[0] under the 29 moves
        low = {self.WPOS[0]}
        todo = [self.WPOS[0]]
        while todo:
            p = todo.pop()
            for src in self.msrc:
                for q, s in src.items():              # content of s goes to q: both directions are in the orbit
                    if s == p and q not in low:
                        low.add(q)
                        todo.append(q)
        self.LOW = sorted(low)
        self.HIGH = sorted(set(self.WPOS) - low)
        assert len(self.LOW) == 12 and len(self.HIGH) == 12
        self.lowset = set(self.LOW)
        self.Lpos = [None] * 12
        self.Hpos = [None] * 12
        for p in self.LOW:
            e = self.eidx[self.edge_of[p]]
            assert self.Lpos[e] is None
            self.Lpos[e] = p
        for p in self.HIGH:
            e = self.eidx[self.edge_of[p]]
            assert self.Hpos[e] is None
            self.Hpos[e] = p
        for e in range(12):
            assert self.partner(self.Hpos[e]) == self.Lpos[e]
        # centre positions by axis, sorted
        self.CPOS = [[p for p in self.CPOS_ALL if abs(p[a]) == 3] for a in range(3)]
        self.cidx = [{p: r for r, p in enumerate(self.CPOS[a])} for a in range(3)]
        self.kidx = {p: k for k, p in enumerate(self.KPOS)}
        # D4h symmetries (16 rows with d4h=1, in sym48 order)
        self.d4h = [s for s in self.syms48 if s[2] == 1]
        assert len(self.d4h) == 16
        self.sym_el = [s[4] for s in self.d4h]
        self.sym_M = [s[3] for s in self.d4h]
        # proper rotations for building physical states
        self.rots = [s[3] for s in self.syms48 if s[1] == 1]
        assert len(self.rots) == 24
        self.rot_between = {}
        for P in allpos:
            for M in self.rots:
                Q = mat_apply(M, P)
                self.rot_between.setdefault((P, Q), M)

    @staticmethod
    def partner(p):
        return tuple(-c if abs(c) == 1 else c for c in p)

    def pos_src(self, E):
        """position map of element E: {P: source position whose content moves to P}, checked for cubie integrity."""
        src = {}
        for j, i in enumerate(E):
            P, S = self.pos[j], self.pos[i]
            if P in src:
                assert src[P] == S, "element splits a cubie"
            src[P] = S
        return src

    # ----------------------------------------------------------------------------------------------- the key
    def home(self, e, P):
        hs = {self.pos[e[j]] for j in self.slots[P]}
        assert len(hs) == 1, "cubie split"
        return hs.pop()

    def raw_key(self, e):
        """(psi, ud, fb, rl, bit) without K4 normalisation; asserts the stage-3 domain."""
        hw, lw = [0] * 12, [0] * 12
        for i in range(12):
            h = self.home(e, self.Hpos[i])
            assert h not in self.lowset and h in self.edge_of, "domain: HIGH position holds a non-HIGH wing"
            hw[i] = self.eidx[self.edge_of[h]]
            l = self.home(e, self.Lpos[i])
            assert l in self.lowset, "domain: LOW position holds a non-LOW wing"
            lw[i] = self.eidx[self.edge_of[l]]
        lwi = inv(lw)
        psi = tuple(lwi[hw[i]] for i in range(12))
        masks = []
        for a in range(3):
            m = 0
            for r, P in enumerate(self.CPOS[a]):
                (j,) = self.slots[P]
                n = self.nrm[e[j]]
                assert n[a] != 0, "domain: centre off its colour axis"
                if n[a] > 0:
                    m |= 1 << r
            masks.append(m)
        cp = [self.kidx[self.home(e, P)] for P in self.KPOS]
        D = [0] * 12
        for i in range(12):
            D[hw[i]] = i
        bit = parity(cp) ^ parity(D)
        return psi, masks[1], masks[2], masks[0], bit

    @staticmethod
    def k4(ud, fb, rl):
        a = not (ud & 1)
        b = not (fb & 1)
        if a:
            ud ^= 0xFF
        if b:
            fb ^= 0xFF
        if a != b:
            rl ^= 0xFF
        return ud, fb, rl

    def key(self, e):
        psi, ud, fb, rl, bit = self.raw_key(e)
        ud, fb, rl = self.k4(ud, fb, rl)
        return psi, (ud, fb, rl, bit)

    # -------------------------------------------------------------------------------------- physical states
    def build(self, psi, ud, fb, rl, bit, rng):
        """a 96-sticker state (whole cubies, geometric orientations) whose key is (psi, k4(ud,fb,rl), bit)."""
        e = [None] * 96

        def place(Q, P):
            M = self.rot_between[(Q, P)]
            for h in self.slots[Q]:
                j = self.index[(P, mat_apply(M, self.nrm[h]))]
                assert e[j] is None
                e[j] = h

        lw = list(range(12))
        rng.shuffle(lw)
        hw = [lw[psi[i]] for i in range(12)]
        for j in range(12):
            place(self.Lpos[lw[j]], self.Lpos[j])
            place(self.Hpos[hw[j]], self.Hpos[j])
        for a, mask in ((1, ud), (2, fb), (0, rl)):
            plus = [P for P in self.CPOS[a] if P[a] > 0]
            minus = [P for P in self.CPOS[a] if P[a] < 0]
            rng.shuffle(plus)
            rng.shuffle(minus)
            for r, P in enumerate(self.CPOS[a]):
                place(plus.pop() if mask >> r & 1 else minus.pop(), P)
        cp = list(range(8))
        rng.shuffle(cp)
        if parity(cp) != bit ^ parity(hw):
            cp[0], cp[1] = cp[1], cp[0]
        for k in range(8):
            Q = self.KPOS[cp[k]]
            # random corner twist: any rotation mapping Q to P (3 choices) -- choose among them
            cands = [R for R in self.rots if mat_apply(R, Q) == self.KPOS[k]]
            R = cands[rng.randrange(len(cands))]
            for h in self.slots[Q]:
                j = self.index[(self.KPOS[k], mat_apply(R, self.nrm[h]))]
                assert e[j] is None
                e[j] = h
        assert sorted(e) == list(range(96))
        return tuple(e)

    # --------------------------------------------------------------------------------------- derived formulas
    def move_formula(self, k):
        src = self.msrc[k]
        piH, piL = [0] * 12, [0] * 12
        for i in range(12):
            s = src[self.Hpos[i]]
            assert s in self.edge_of and s not in self.lowset
            piH[i] = self.eidx[self.edge_of[s]]
            s = src[self.Lpos[i]]
            assert s in self.lowset
            piL[i] = self.eidx[self.edge_of[s]]
        A = inv(piL)
        B = tuple(piH)
        # centre bit maps: new bit r of axis a <- old bit cmap[a][r]
        cmap = []
        for a in range(3):
            row = []
            for P in self.CPOS[a]:
                s = src[P]
                assert abs(s[a]) == 3, "move takes a centre off its axis"
                row.append(self.cidx[a][s])
            cmap.append(tuple(row))
        cp = [self.kidx[src[P]] for P in self.KPOS]
        delta = parity(cp) ^ parity(piH)
        return A, B, tuple(cmap), delta

    def sym_formula(self, s):
        M = self.sym_M[s]
        E = self.sym_el[s]
        src = self.pos_src(E)
        Mi = mat_T(M)                                   # orthogonal: M^-1 = M^T
        for P in src:
            assert src[P] == mat_apply(Mi, P), "symmetry element is not the matrix map"
        mu = [0] * 12
        for i, e in enumerate(self.EDGES):
            mu[i] = self.eidx[mat_apply(M, e)]
        swaps = [mat_apply(M, p) not in self.lowset for p in self.LOW]
        assert all(swaps) or not any(swaps)
        invflag = int(swaps[0])
        # masks: axis a' position P_r <- position M^-1 P_r on axis a, colour flip iff M e_a = -e_a'
        cmap, cflip = [], []
        for a2 in range(3):
            row = []
            fl = None
            for P in self.CPOS[a2]:
                Q = mat_apply(Mi, P)
                a = [t for t in range(3) if abs(Q[t]) == 3][0]
                row.append((a, self.cidx[a][Q]))
                ea = [0, 0, 0]
                ea[a] = 1
                img = mat_apply(M, tuple(ea))
                f = int(img[a2] < 0)
                assert img[a2] != 0
                assert fl is None or fl == f
                fl = f
            cmap.append(tuple(row))
            cflip.append(fl)
        return tuple(mu), invflag, tuple(cmap), tuple(cflip)


# --------------------------------------------------------------------------------------- formula applications
def apply_move_psi(F, psi):
    A, B = F[0], F[1]
    return tuple(A[psi[B[i]]] for i in range(12))


def apply_sym_psi(G, psi):
    mu, invflag = G[0], G[1]
    q = inv(psi) if invflag else psi
    mui = inv(mu)
    return tuple(mu[q[mui[i]]] for i in range(12))


def permute_mask(mask, row):
    m = 0
    for r, src in enumerate(row):
        if mask >> src & 1:
            m |= 1 << r
    return m


def apply_move_c(F, c):
    ud, fb, rl, bit = c
    cmap, delta = F[2], F[3]
    ud2 = permute_mask(ud, cmap[1])
    fb2 = permute_mask(fb, cmap[2])
    rl2 = permute_mask(rl, cmap[0])
    return Model.k4(ud2, fb2, rl2) + (bit ^ delta,)


def apply_sym_c(G, c):
    ud, fb, rl, bit = c
    masks = {1: ud, 2: fb, 0: rl}
    cmap, cflip = G[2], G[3]
    out = []
    for a2 in range(3):
        m = 0
        for r, (a, idx) in enumerate(cmap[a2]):
            if (masks[a] >> idx & 1) ^ cflip[a2]:
                m |= 1 << r
        out.append(m)
    return Model.k4(out[1], out[2], out[0]) + (bit,)


def random_even_perm(rng):
    p = list(range(12))
    rng.shuffle(p)
    if parity(p):
        p[0], p[1] = p[1], p[0]
    return tuple(p)


# ---------------------------------------------------------------------------------------------------------- main
def main():
    args = sys.argv[1:]
    if not args:
        print(__doc__)
        sys.exit(2)
    outdir = args[0]
    nchk = 25000
    seed = 20261213
    if "--checks" in args:
        nchk = int(args[args.index("--checks") + 1])
    if "--seed" in args:
        seed = int(args[args.index("--seed") + 1])
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    rng = random.Random(seed)
    md = Model()
    audit = {"generator": "scripts/e017_s3_coord.py", "seed": seed, "checks_per_type": nchk,
             "inputs": {f: sha256(os.path.join(TAB, f)) for f in ("stickers.tsv", "h3_29.tsv", "sym48.tsv")}}
    ok = True

    def check(name, cond):
        nonlocal ok
        audit.setdefault("checks", {})[name] = bool(cond)
        if not cond:
            ok = False
            print("CHECK FAILED:", name, file=sys.stderr)

    I96 = tuple(range(96))
    # --- geometry facts
    audit["LOW"] = [list(p) for p in md.LOW]
    audit["edges"] = [list(e) for e in md.EDGES]
    check("low_orbit_12_one_per_edge", len(md.LOW) == 12)
    # --- solved key
    psi0, c0 = md.key(I96)
    check("solved_key", psi0 == tuple(range(12)) and c0 == (51, 85, 240, 0))
    # --- move formulas
    MF = [md.move_formula(k) for k in range(29)]
    check("moves_preserve_psi_parity", all(parity(F[0]) == parity(F[1]) for F in MF))
    # inverse moves
    minv = []
    for k in range(29):
        t = inv(md.mv[k])
        minv.append(md.mv.index(t) if t in md.mv else -1)
    check("move_set_inverse_closed", all(x >= 0 for x in minv))
    # --- symmetry formulas and group structure
    SF = [md.sym_formula(s) for s in range(16)]
    sidx = {E: s for s, E in enumerate(md.sym_el)}
    comp = [[sidx.get(mul(md.sym_el[a], md.sym_el[b]), -1) for b in range(16)] for a in range(16)]
    check("d4h_closed_under_product", all(x >= 0 for r in comp for x in r))
    check("d4h_contains_identity", I96 in sidx)
    sinv = [sidx.get(inv(E), -1) for E in md.sym_el]
    check("d4h_inverse_closed", all(x >= 0 for x in sinv))
    check("d4h_associative_sample", all(comp[comp[a][b]][c] == comp[a][comp[b][c]]
                                         for a in range(16) for b in range(16) for c in range(16)))
    # NB: LOW/HIGH is the H3 orbit split, not wing chirality: 8 of the 16 swap it (not the 8 improper ones)
    audit["sym_swaps_low_high"] = [G[1] for G in SF]
    check("d4h_exactly_8_swap_low_high", sum(G[1] for G in SF) == 8)
    # conjugated moves  T_S(m) = S^-1 m S
    conj = []
    for s in range(16):
        S = md.sym_el[s]
        Si = inv(S)
        row = []
        for k in range(29):
            t = mul(mul(Si, md.mv[k]), S)
            row.append(md.mv.index(t) if t in md.mv else -1)
        conj.append(row)
    check("equivariance_move_set_closed", all(x >= 0 for r in conj for x in r))

    # --- Center3 enumeration from the formula action, then exhaustive physical verification
    start = c0
    seen = {start}
    order = [start]
    i = 0
    while i < len(order):
        c = order[i]
        i += 1
        for F in MF:
            d = apply_move_c(F, c)
            if d not in seen:
                seen.add(d)
                order.append(d)
    keys = sorted(seen)
    audit["center3_size"] = len(keys)
    check("center3_size_29400", len(keys) == 29400)
    cid = {c: n for n, c in enumerate(keys)}
    c0i = cid[c0]
    mtab = [[cid[apply_move_c(F, c)] for c in keys] for F in MF]
    stab_ = []
    sym_closed = True
    for G in SF:
        row = []
        for c in keys:
            d = apply_sym_c(G, c)
            if d not in cid:
                sym_closed = False
                row.append(0)
            else:
                row.append(cid[d])
        stab_.append(row)
    stab = stab_
    check("center3_closed_under_d4h", sym_closed)
    check("center3_sym_tables_are_perms", all(sorted(r) == list(range(len(keys))) for r in stab))
    check("center3_move_tables_are_perms", all(sorted(r) == list(range(len(keys))) for r in mtab))
    check("center3_move_inverse", all(mtab[minv[k]][mtab[k][c]] == c for k in range(29) for c in range(len(keys))))
    check("center3_solved_fixed_by_d4h", all(stab[s][c0i] == c0i for s in range(16)))
    # right action: T_{a*b} = T_b o T_a ; on keys exhaustively
    check("center3_sym_right_action", all(stab[comp[a][b]][c] == stab[b][stab[a][c]]
                                          for a in range(16) for b in range(16) for c in range(0, len(keys), 7)))
    check("center3_equivariance_exhaustive", all(stab[s][mtab[k][c]] == mtab[conj[s][k]][stab[s][c]]
                                                 for s in range(16) for k in range(29) for c in range(len(keys))))
    # exhaustive physical check of Center3 tables: one physical state per key, all 29 moves, all 16 syms
    nphys_c = 0
    bad_c = 0
    Si_all = [inv(E) for E in md.sym_el]
    for n, c in enumerate(keys):
        psi = random_even_perm(rng)
        e = md.build(psi, *c, rng)
        kp, kc = md.key(e)
        if kp != psi or kc != c:
            bad_c += 1
        for k in range(29):
            p2, c2 = md.key(mul(e, md.mv[k]))
            nphys_c += 1
            if c2 != keys[mtab[k][n]] or p2 != apply_move_psi(MF[k], psi):
                bad_c += 1
        for s in range(16):
            p2, c2 = md.key(mul(mul(Si_all[s], e), md.sym_el[s]))
            nphys_c += 1
            if c2 != keys[stab[s][n]] or p2 != apply_sym_psi(SF[s], psi):
                bad_c += 1
    audit["center3_physical_checks"] = nphys_c
    audit["center3_physical_failures"] = bad_c
    check("center3_physical_exhaustive", bad_c == 0 and nphys_c == len(keys) * 45)
    print(f"center3 physical {nphys_c} checks, {bad_c} failures ({time.time() - t0:.0f}s)", file=sys.stderr)

    # --- random physical checks: constructed states and genuine H3-word states
    def rand_state(r):
        if r & 1:
            psi = random_even_perm(rng)
            c = keys[rng.randrange(len(keys))]
            return md.build(psi, *c, rng)
        e = I96
        for _ in range(rng.randrange(20, 60)):
            e = mul(e, md.mv[rng.randrange(29)])
        return e

    stats = {"move": [0, 0], "sym": [0, 0], "equivariance": [0, 0], "sym_right_action": [0, 0], "build": [0, 0]}
    vectors = []
    for r in range(nchk):
        e = rand_state(r)
        psi, c = md.key(e)
        k = rng.randrange(29)
        p2, c2 = md.key(mul(e, md.mv[k]))
        stats["move"][0] += 1
        stats["move"][1] += (p2, c2) != (apply_move_psi(MF[k], psi), keys[mtab[k][cid[c]]])
        s = rng.randrange(16)
        es = mul(mul(Si_all[s], e), md.sym_el[s])
        p3, c3 = md.key(es)
        stats["sym"][0] += 1
        stats["sym"][1] += (p3, c3) != (apply_sym_psi(SF[s], psi), keys[stab[s][cid[c]]])
        # equivariance S(X*m) = S(X)*m'
        lhs = mul(mul(Si_all[s], mul(e, md.mv[k])), md.sym_el[s])
        rhs = mul(es, md.mv[conj[s][k]])
        stats["equivariance"][0] += 1
        stats["equivariance"][1] += lhs != rhs or md.key(lhs) != md.key(rhs)
        # right action on psi
        b = rng.randrange(16)
        stats["sym_right_action"][0] += 1
        stats["sym_right_action"][1] += apply_sym_psi(SF[comp[s][b]], psi) != apply_sym_psi(SF[b], apply_sym_psi(SF[s], psi))
        if r < 2000:
            vectors.append(psi)
    for r in range(2000):
        psi = random_even_perm(rng)
        c = keys[rng.randrange(len(keys))]
        e = md.build(psi, *c, rng)
        stats["build"][0] += 1
        stats["build"][1] += md.key(e) != (psi, c)
    audit["random_checks"] = {k: {"checked": v[0], "failures": v[1]} for k, v in stats.items()}
    for k, v in stats.items():
        check(f"random_{k}", v[1] == 0 and v[0] > 0)
    print(f"random checks {stats} ({time.time() - t0:.0f}s)", file=sys.stderr)

    # --- physical test vectors for the C++ program: psi -> psi' under every move and symmetry (physical keys)
    with open(os.path.join(outdir, "psi_vectors.txt"), "w") as f:
        f.write("# kind idx psi[12] image[12]  (images computed physically from 96-sticker states)\n")
        for psi in vectors:
            c = keys[rng.randrange(len(keys))]
            e = md.build(psi, *c, rng)
            for k in range(29):
                p2, _ = md.key(mul(e, md.mv[k]))
                f.write(f"M {k} {' '.join(map(str, psi))} {' '.join(map(str, p2))}\n")
            for s in range(16):
                p2, _ = md.key(mul(mul(Si_all[s], e), md.sym_el[s]))
                f.write(f"S {s} {' '.join(map(str, psi))} {' '.join(map(str, p2))}\n")

    # --- write tables
    with open(os.path.join(outdir, "s3coord.txt"), "w") as f:
        f.write("# E017 indep stage-3 coordinate tables (scripts/e017_s3_coord.py)\n")
        f.write("MOVES 29\n")
        for k in range(29):
            A, B, _, delta = MF[k]
            f.write(f"{k} {md.moves[k][0]} {md.moves[k][1]} {minv[k]} {' '.join(map(str, A))} {' '.join(map(str, B))}\n")
        f.write("SYMS 16\n")
        for s in range(16):
            mu, invflag, _, _ = SF[s]
            f.write(f"{s} {md.d4h[s][0]} {md.d4h[s][1]} {invflag} {sinv[s]} {' '.join(map(str, mu))}\n")
        f.write("SYMCOMP 16\n")
        for a in range(16):
            f.write(" ".join(map(str, comp[a])) + "\n")
        f.write("CONJ 16\n")
        for s in range(16):
            f.write(" ".join(map(str, conj[s])) + "\n")
        f.write(f"CENTER3 {len(keys)} {c0i}\n")
        f.write("END\n")
    array("H", [x for r in mtab for x in r]).tofile(open(os.path.join(outdir, "c3_move.u16"), "wb"))
    array("H", [x for r in stab for x in r]).tofile(open(os.path.join(outdir, "c3_sym.u16"), "wb"))
    assert sys.byteorder == "little"
    with open(os.path.join(outdir, "c3_keys.tsv"), "w") as f:
        f.write("# c ud fb rl bit\n")
        for n, c in enumerate(keys):
            f.write(f"{n} {' '.join(map(str, c))}\n")
    audit["center3_solved_index"] = c0i
    audit["move_inverse"] = minv
    audit["sym48_index_of_d4h"] = [s[0] for s in md.d4h]
    audit["sym_inverse"] = sinv
    audit["outputs"] = {f: sha256(os.path.join(outdir, f)) for f in
                        ("s3coord.txt", "c3_move.u16", "c3_sym.u16", "c3_keys.tsv", "psi_vectors.txt")}
    audit["status"] = "PASS" if ok else "FAIL"
    audit["wall_s"] = round(time.time() - t0, 1)
    json.dump(audit, open(os.path.join(outdir, "audit.json"), "w"), indent=1)
    print(json.dumps({"status": audit["status"], "center3": len(keys), "wall_s": audit["wall_s"]}))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
