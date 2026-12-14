#!/usr/bin/env python3
"""E016-0: H3_BT generators, the 16 D4h stage-3 symmetries and the Center3 / Edge3 coordinate actions, all derived on
src/geometry/geom.py (sticker geometry), plus closure / equivariance checks.  Exports the tables used by the C++ BFS.

    python3 -I scripts/e016_s3_bt_geom.py <outdir> <audit.json> [n_random]

Conventions (CLAUDE.md): right action, (a*b)[j] = a[b[j]]; a state X followed by move m is X*m.  A symmetry sigma acts on
states by conjugation S_sigma(X) = sigma^-1 * X * sigma; then S_sigma(X*m) = S_sigma(X) * (sigma^-1 m sigma).
Stage-3 coordinate = scripts/e010_geomcheck.e3_key (pi, ud, fb, rl, bit), with K4-normalised masks (E010, PINNED).
Center3 = (ud, fb, rl, bit) [29,400 values]; Edge3 = pi, an even permutation of the 12 edges (EDGES order).

Outputs in <outdir>:
  geom_tables.json : move names, 96-slot sticker permutations of the 29 moves and 16 symmetries, sym inverse and
                     multiplication tables, conjugation table cj[s][m] (sigma_s^-1 m sigma_s = move cj[s][m]), Edge3 move
                     maps (src_lo, dst_hi: pi' [e] = dst_hi[pi[src_lo[e]]]), Edge3 sym maps (pi' = sh^-1 o pi^(+-1) o sh),
                     the Center3 state list (index 0 = solved, BFS order).
  c3_move.u16      : uint16 [29][29400]  index of c3(X*m) given c3(X)
  c3_sym.u16       : uint16 [16][29400]  index of c3(S_s(X)) given c3(X)
"""
import hashlib
import json
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e010_geomcheck as E10  # noqa: E402

C = E10.C
EDGES, LOWBYEDGE, HIGHBYEDGE, LOW = E10.EDGES, E10.LOWBYEDGE, E10.HIGHBYEDGE, E10.LOW
H3 = ["U", "U2", "U'", "F", "F2", "F'", "D", "D2", "D'", "B", "B2", "B'", "R2", "L2",
      "Uw2", "Rw2", "Fw2", "Dw2", "Lw2", "Bw2"]
assert sorted(H3) == sorted(E10.H3)
EXTRA = [("u2", ["U2", "Uw2"]), ("d2", ["D2", "Dw2"]), ("f2", ["F2", "Fw2"]), ("b2", ["B2", "Bw2"]),
         ("r2", ["R2", "Rw2"]), ("l2", ["L2", "Lw2"]),
         ("M_U2", ["U2", "Uw2", "D2", "Dw2"]), ("M_F2", ["F2", "Fw2", "B2", "Bw2"]), ("M_R2", ["R2", "Rw2", "L2", "Lw2"])]
NAMES = H3 + [n for n, _ in EXTRA]


def word(ws):
    e = C.identity
    for t in ws:
        e = C.mul(e, C.parse(t)[0])
    return e


def build_moves():
    mv = [C.parse(t)[0] for t in H3] + [word(ws) for _, ws in EXTRA]
    # independent construction of the nine BT half turns as direct layer turns (geom layer_turn, no H3 tables)
    direct = {}
    for name, ax, face in [("u2", 1, "U"), ("d2", 1, "D"), ("f2", 2, "F"), ("b2", 2, "B"), ("r2", 0, "R"), ("l2", 0, "L")]:
        sg = E10.geom.FACES[face][1]
        direct[name] = C.layer_turn(ax, {sg * 1}, 2)  # the inner layer adjacent to the face (coordinate +-1)
    for name, ax in [("M_U2", 1), ("M_F2", 2), ("M_R2", 0)]:
        direct[name] = C.layer_turn(ax, {-1, 1}, 2)
    eq = {n: mv[NAMES.index(n)] == direct[n] for n in direct}
    return mv, eq


def rotations():
    gx, gy = C.parse("x")[0], C.parse("y")[0]
    R = [C.identity]
    i = 0
    while i < len(R):
        for g in (gx, gy):
            q = C.mul(R[i], g)
            if q not in R:
                R.append(q)
        i += 1
    assert len(R) == 24
    return R


def inversion():
    m = [0] * C.size
    for j, (p, n) in enumerate(C.slots):
        m[j] = C.index[(tuple(-c for c in p), tuple(-c for c in n))]
    return tuple(m)


def fixes_x_axis(g):
    # sticker of the R-face centre (3,1,1)/(1,0,0) must land on the R or L face
    j = C.index[((3, 1, 1), (1, 0, 0))]
    dst = g.index(j)  # g[dst] = j: sticker from slot j goes to slot dst
    return abs(C.slots[dst][1][0]) == 1


def wing_posmap(g):
    """position p -> position s(p) such that S_g(X) holds at p the (relabelled) piece X holds at s(p): s(p) = position of
    slot g[j] for a slot j at p (Y[j] = ginv[X[g[j]]])."""
    out = {}
    for p in E10.WPOS:
        j = C.piece_slots[p][0]
        out[p] = C.slots[g[j]][0]
    return out


def c3_of(key):
    return key[1:]


def main():
    outdir, audit_path = sys.argv[1], sys.argv[2]
    nrand = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    res = {}
    mv, eq = build_moves()
    res["moves"] = NAMES
    res["bt_half_turns_equal_direct_layer_turns"] = eq
    assert all(eq.values()), eq
    assert len(set(mv)) == 29, "moves not distinct"
    inv_idx = [mv.index(C.inv(m)) if C.inv(m) in mv else -1 for m in mv]
    res["closed_under_inverses"] = all(i >= 0 for i in inv_idx)
    # 16 symmetries
    rots = [r for r in rotations() if fixes_x_axis(r)]
    assert len(rots) == 8
    rots.sort()
    rots.remove(C.identity)
    rots = [C.identity] + rots
    I = inversion()
    syms = rots + [C.mul(r, I) for r in rots]
    assert len(set(syms)) == 16
    sinv = [syms.index(C.inv(s)) for s in syms]
    smul = [[syms.index(C.mul(a, b)) for b in syms] for a in syms]  # sigma_a * sigma_b
    # conjugation table: sigma^-1 m sigma
    cj = [[-1] * 29 for _ in range(16)]
    for si, s in enumerate(syms):
        for mi, m in enumerate(mv):
            c = C.mul(C.mul(C.inv(s), m), s)
            cj[si][mi] = mv.index(c) if c in mv else -1
    res["closed_under_conjugation"] = all(x >= 0 for row in cj for x in row)
    assert res["closed_under_inverses"] and res["closed_under_conjugation"]
    # wing classes and centre axes preserved by moves; symmetries preserve or swap wing classes, preserve the x axis
    mv_ok = True
    for m in mv:
        pm = wing_posmap(m)
        mv_ok &= all((pm[p] in LOW) == (p in LOW) for p in E10.WPOS)
    res["moves_preserve_wing_classes"] = mv_ok
    sym_swap = []
    for s in syms:
        pm = wing_posmap(s)
        sw = {(pm[p] in LOW) != (p in LOW) for p in E10.WPOS}
        assert len(sw) == 1
        sym_swap.append(int(sw.pop()))
    res["sym_swaps_wing_classes"] = sym_swap
    # Edge3 maps.  Moves: pi'[e] = dst_hi[pi[src_lo[e]]] (s3_core cmove convention), derived from position maps.
    E = {ed: i for i, ed in enumerate(EDGES)}
    mv_src_lo, mv_dst_hi = [], []
    for m in mv:
        pm = wing_posmap(m)  # piece at p after m came from pm[p]
        inv_pm = {v: k for k, v in pm.items()}
        mv_src_lo.append([E[E10.edge_of(pm[LOWBYEDGE[ed]])] for ed in EDGES])
        mv_dst_hi.append([E[E10.edge_of(inv_pm[HIGHBYEDGE[ed]])] for ed in EDGES])
    # Symmetries: pi_Y = sh^-1 o pi_X^(+-1) o sh, sh[e] = edge of s(lowpos[e]); verified below on physical states
    sym_sh = []
    for s in syms:
        pm = wing_posmap(s)
        sym_sh.append([E[E10.edge_of(pm[LOWBYEDGE[ed]])] for ed in EDGES])

    def pi_move(pi, mi):
        return tuple(mv_dst_hi[mi][pi[mv_src_lo[mi][e]]] for e in range(12))

    def pi_sym(pi, si):
        sh = sym_sh[si]
        shinv = [0] * 12
        for e in range(12):
            shinv[sh[e]] = e
        p = pi
        if sym_swap[si]:
            q = [0] * 12
            for e in range(12):
                q[p[e]] = e
            p = q
        return tuple(shinv[p[sh[e]]] for e in range(12))

    # Center3 BFS on physical states (H3_BT, from solved)
    k0 = E10.e3_key(C.identity)
    c0 = c3_of(k0)
    assert k0[0] == tuple(range(12))
    idx = {c0: 0}
    rep = [C.identity]
    lst = [c0]
    cm = np.zeros((29, 29400), dtype=np.uint16)
    i = 0
    while i < len(lst):
        X = rep[i]
        for mi, m in enumerate(mv):
            Y = C.mul(X, m)
            k = E10.e3_key(Y)
            assert k is not None, "move left E3"
            c = c3_of(k)
            if c not in idx:
                assert len(lst) < 29400, "more than 29,400 Center3 states"
                idx[c] = len(lst)
                lst.append(c)
                rep.append(Y)
            cm[mi, i] = idx[c]
        i += 1
    NC = len(lst)
    res["center3_states"] = NC
    assert NC == 29400, NC
    cs = np.zeros((16, NC), dtype=np.uint16)
    for ci in range(NC):
        X = rep[ci]
        for si, s in enumerate(syms):
            k = E10.e3_key(C.mul(C.mul(C.inv(s), X), s))
            assert k is not None, "symmetry left E3"
            cs[si, ci] = idx[c3_of(k)]
    res["t_center3_tables_s"] = round(time.time() - t0, 1)
    # Center3 checks (exhaustive, table level)
    res["c3_move_is_permutation"] = all(len(set(cm[m].tolist())) == NC for m in range(29))
    res["c3_sym_is_permutation"] = all(len(set(cs[s].tolist())) == NC for s in range(16))
    res["c3_sym_identity"] = bool((cs[0] == np.arange(NC)).all())
    viol = 0
    for a in range(16):  # S_b(S_a(X)) = S_{a*b}(X):  (sigma_a sigma_b)^-1 X sigma_a sigma_b
        for b in range(16):
            viol += int((cs[b][cs[a]] != cs[smul[a][b]]).sum())
    res["c3_group_closure_checks"] = 16 * 16 * NC
    res["c3_group_closure_violations"] = viol
    viol = 0
    for s in range(16):
        for m in range(29):
            viol += int((cs[s][cm[m]] != cm[cj[s][m]][cs[s]]).sum())
    res["c3_equivariance_checks"] = 16 * 29 * NC
    res["c3_equivariance_violations"] = viol
    viol = 0
    for m in range(29):
        viol += int((cm[inv_idx[m]][cm[m]] != np.arange(NC)).sum())
    res["c3_inverse_violations"] = viol
    # c3 distance under H3_BT (BFS on the table)
    dist = np.full(NC, 255, dtype=np.uint8)
    dist[0] = 0
    fr = [0]
    d = 0
    while fr:
        nx = []
        for c in fr:
            for m in range(29):
                t = int(cm[m, c])
                if dist[t] == 255:
                    dist[t] = d + 1
                    nx.append(t)
        fr = nx
        d += 1
    res["c3_bt_depth_hist"] = np.bincount(dist).tolist()
    # Physical checks of the coordinate model on random H3_BT states: the coordinate of X*m and of S_s(X) is the
    # predicted function of the coordinate of X (Edge3 by the maps above, Center3 by the tables).
    rng = random.Random(20261213)
    bad_m = bad_s = 0
    n_m = n_s = 0
    for _ in range(nrand):
        X = C.identity
        for _ in range(60):
            X = C.mul(X, mv[rng.randrange(29)])
        k = E10.e3_key(X)
        pi, c = k[0], idx[c3_of(k)]
        for mi in rng.sample(range(29), 5):
            k2 = E10.e3_key(C.mul(X, mv[mi]))
            n_m += 1
            bad_m += (k2[0] != pi_move(pi, mi)) or (idx[c3_of(k2)] != cm[mi, c])
        for si in range(16):
            s = syms[si]
            k2 = E10.e3_key(C.mul(C.mul(C.inv(s), X), s))
            n_s += 1
            bad_s += (k2[0] != pi_sym(pi, si)) or (idx[c3_of(k2)] != cs[si, c])
    res["physical_move_checks"] = n_m
    res["physical_move_violations"] = bad_m
    res["physical_sym_checks"] = n_s
    res["physical_sym_violations"] = bad_s
    # Edge3 equivariance on random permutations (table level): pi_sym(pi_move(pi, m), s) = pi_move(pi_sym(pi, s), cj[s][m])
    bad = 0
    n = 0
    for _ in range(20000):
        p = list(range(12))
        rng.shuffle(p)
        p = tuple(p)
        s, m = rng.randrange(16), rng.randrange(29)
        n += 1
        bad += pi_sym(pi_move(p, m), s) != pi_move(pi_sym(p, s), cj[s][m])
        bad += pi_sym(pi_sym(p, s), (t := rng.randrange(16))) != pi_sym(p, smul[s][t])
    res["edge_equivariance_checks_random"] = n
    res["edge_equivariance_violations"] = bad
    res["status"] = "PASS" if (res["closed_under_inverses"] and res["closed_under_conjugation"] and mv_ok
                               and res["c3_move_is_permutation"] and res["c3_sym_is_permutation"]
                               and res["c3_sym_identity"] and res["c3_group_closure_violations"] == 0
                               and res["c3_equivariance_violations"] == 0 and res["c3_inverse_violations"] == 0
                               and bad_m == 0 and bad_s == 0 and bad == 0) else "FAIL"
    tables = {"moves": NAMES, "move_perm": [list(m) for m in mv], "move_inv": inv_idx,
              "sym_perm": [list(s) for s in syms], "sym_inv": sinv, "sym_mul": smul, "sym_proper": [1] * 8 + [0] * 8,
              "conj": cj, "sym_swap": sym_swap, "sym_sh": sym_sh, "mv_src_lo": mv_src_lo, "mv_dst_hi": mv_dst_hi,
              "edges": [list(e) for e in EDGES], "c3_states": [list(c) for c in lst]}
    with open(os.path.join(outdir, "geom_tables.json"), "w") as f:
        json.dump(tables, f)
    with open(os.path.join(outdir, "geom_tables.txt"), "w") as f:  # same content, token stream for the C++ readers
        def sec(name, rows):
            f.write(f"{name} {len(rows)} {len(rows[0])}\n")
            for r in rows:
                f.write(" ".join(str(int(x)) for x in r) + "\n")
        sec("move_perm", tables["move_perm"]); sec("move_inv", [inv_idx]); sec("sym_perm", tables["sym_perm"])
        sec("sym_inv", [sinv]); sec("sym_mul", smul); sec("conj", cj); sec("sym_swap", [sym_swap])
        sec("sym_sh", sym_sh); sec("mv_src_lo", mv_src_lo); sec("mv_dst_hi", mv_dst_hi)
        sec("edges", tables["edges"]); sec("c3_states", tables["c3_states"])
    cm.tofile(os.path.join(outdir, "c3_move.u16"))
    cs.tofile(os.path.join(outdir, "c3_sym.u16"))
    res["sha256"] = {fn: hashlib.sha256(open(os.path.join(outdir, fn), "rb").read()).hexdigest()
                     for fn in ("geom_tables.json", "geom_tables.txt", "c3_move.u16", "c3_sym.u16")}
    res["wall_s"] = round(time.time() - t0, 1)
    json.dump(res, open(audit_path, "w"), indent=1, default=int)
    print(json.dumps({k: v for k, v in res.items() if k not in ("sha256", "moves")}, default=int))
    sys.exit(0 if res["status"] == "PASS" else 1)


if __name__ == "__main__":
    main()
