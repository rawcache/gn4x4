"""E013-C: end-to-end physical 4x4x4 solves on src/geometry/geom.py from the depth-10 certificates.

  build  <reps.tsv> <sym_tables.txt> <geomcheck.json> <n> <seed> <cubes.json> <solve_in.tsv>
  replay <cubes.json> <solve_out.jsonl> <reps.tsv.targets> <sym_tables.txt> <geomcheck.json> <p2_moves.json>
         <good6dir> <seed> <out.json>

build: for each sampled depth-10 class (representative x0 from bt10_solve reps) pick a symmetry k (even cases proper,
odd cases improper), z = S_k(x0), and construct a random legal physical cube X with phase-1 coordinate exactly z:
centre colours from z (a = R/L pair with c = R, b = U/D; the U/D and F/B splits random), a uniformly random wing permutation of parity z.parity, random
corners with twist 0, centre labels fixed so that corner parity = labelled-centre parity (the 4x4x4 group invariants,
checked on random reachable states).  Every piece is placed by the unique proper rotation taking its home to its
position (corners: one of three, chosen for twist 0).  The pairing P_z of identical wings (TPR slots) is written for
bt10_solve.
replay: bt10_solve returns a 10-move word w in the representative frame, read off the certificate (one recorded
prefix + a 4-word), and the covered row-frame cut h0.  The word is transported to the z frame with the move squares
(S_s(X).m = S_s'(X.m')), applied to X with geom layer turns, and must end at a literal phase-1 target (physical centre
colours).  The cube is reoriented into the target's finish frame (a proper rotation, cost 0); the wings that were in
the cut's slots are tracked physically and their slot mask must lie in Good_6(code).  A stage-2 word over MOVE2_BT
(38 moves, geom tables) of length <= 6 is found by meet-in-the-middle on the p2 coordinates and applied physically;
the final cube must satisfy Byun's E3 predicates (e010_geomcheck.e3_key) after a whole-cube reorientation (E3.Rot =
{X : X*r in E3 for a rotation r}; the p2 centre coordinate is complement-canonical, so e.g. U/D colours on the F/B
faces is a stage-2 target, i.e. E3 for the cube held rotated; if X*r is solved by W then X is solved, up to
orientation, by r W r^-1, a fixed-frame BT word of the same length).  10 mutated words must fail E3 in every
orientation.
"""
import json
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
sys.path.insert(0, os.path.join(ROOT, "src", "geometry"))
import e012_bt_verify as V  # noqa: E402
import e012_geom_replay as R  # noqa: E402
import e010_geomcheck as E10  # noqa: E402
import geom  # noqa: E402

C = V.C
inv = V.inverse
FULL = 0xFFFFFF


def comp(a, b):
    return [a[b[p]] for p in range(len(b))]


def load_syms(path):
    rows = [list(map(int, l.split())) for l in open(path) if l.strip()]
    rots = V.closure([C.parse(t)[0] for t in ("x", "y", "z")])
    MIR = V.mirror_el()
    geo = list(rots) + [C.mul(MIR, r) for r in rots]
    return rows, geo


class Ctx:
    def __init__(self, symf, gcf):
        gc = json.load(open(gcf))["result"]
        self.pc, self.pw = gc["pi_centre"], gc["pi_wing"]
        self.pcinv, self.pwinv = inv(self.pc), inv(self.pw)
        rows, geo = load_syms(symf)
        self.sc = [r[2:26] for r in rows]
        self.sw = [r[26:50] for r in rows]
        self.prop = [r[1] for r in rows]
        self.sel = [None] * 48
        for G in geo:
            cs = self.csrc(G)
            k = [q for q in range(48) if self.sc[q] == cs]
            assert len(k) == 1
            self.sel[k[0]] = G
        assert all(x is not None for x in self.sel)
        self.red = []
        for idx in range(54):
            a, rest = divmod(idx, 18)
            b, e1 = divmod(rest, 3)
            self.red.append(V.block_el(V.AXF[a], V.BLOCKS9[b], e1 + 1))
        self.BTc = [self.csrc(G) for G in self.red]
        self.BTw = [self.wsrc(G) for G in self.red]
        self.CENTSL = [V.CENT[self.pc[x]] for x in range(24)]
        self.WSL = [C.piece_slots[V.WPOS[self.pw[i]]][0] for i in range(24)]
        self.WHOME = {V.WPOS[self.pw[i]]: i for i in range(24)}

    def csrc(self, G):
        g = V.centre_dest(G)
        return inv([self.pcinv[g[self.pc[x]]] for x in range(24)])

    def wsrc(self, G):
        g = V.piece_dest(G, V.WIDX)
        return inv([self.pwinv[g[self.pw[i]]] for i in range(24)])

    def coord(self, e):
        a = b = c = 0
        for x in range(24):
            col = C.colour(e[self.CENTSL[x]])
            a |= (col in "RL") << x
            b |= (col in "UD") << x
            c |= (col == "R") << x
        lab = [self.WHOME[C.slots[e[self.WSL[i]]][0]] for i in range(24)]
        return R.canon_state((a, b, c, V.parity(lab))), lab

    def act(self, k, st):
        a, b, c, p = st
        cs = self.sc[k]
        f = lambda x: sum(1 << q for q in range(24) if x >> cs[q] & 1)
        return R.canon_state((f(a), f(b), f(c), p))


# ---------------------------------------------------------------- physical cube construction
def mat_rots():
    def m_of(fn):
        cols = [fn(v) for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
        return tuple(tuple(cols[j][i] for j in range(3)) for i in range(3))
    def mul(A, B):
        return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))
    gens = [m_of(lambda v, a=a: geom.rot90(a, v)) for a in range(3)]
    I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    out, fr = {I}, [I]
    while fr:
        nx = []
        for A in fr:
            for G in gens:
                B = mul(A, G)
                if B not in out:
                    out.add(B)
                    nx.append(B)
        fr = nx
    assert len(out) == 24
    return list(out)


ROTS = mat_rots()


def apply_m(A, v):
    return tuple(sum(A[i][k] * v[k] for k in range(3)) for i in range(3))


def apply_t(A, v):  # inverse (transpose) of a rotation
    return tuple(sum(A[k][i] * v[k] for k in range(3)) for i in range(3))


def place(assign):
    """assign: position -> (home position, rotation matrix with R(home) = position); returns the labelled state."""
    e = [None] * C.size
    for p, (h, A) in assign.items():
        for j in C.piece_slots[p]:
            n = C.slots[j][1]
            e[j] = C.index[(h, apply_t(A, n))]
    assert None not in e and sorted(e) == list(range(C.size))
    return tuple(e)


def rots_taking(h, p):
    return [A for A in ROTS if apply_m(A, h) == p]


def build_cube(X, z, rng):
    a, b, c, par = z
    POS = sorted(C.piece_slots)
    cpos = [p for p in POS if C.piece_kind(p) == "centre"]
    wpos = [p for p in POS if C.piece_kind(p) == "edge"]
    kpos = [p for p in POS if C.piece_kind(p) == "corner"]
    # centre colours wanted per r54 slot
    bl = [x for x in range(24) if b >> x & 1]
    rest = [x for x in range(24) if not (a >> x & 1) and not (b >> x & 1)]
    rng.shuffle(bl)
    rng.shuffle(rest)
    want = {}
    for x in range(24):
        if a >> x & 1:
            want[x] = "R" if c >> x & 1 else "L"
    for i, x in enumerate(bl):
        want[x] = "U" if i < 4 else "D"
    for i, x in enumerate(rest):
        want[x] = "F" if i < 4 else "B"
    pos_of_slot = {x: C.slots[X.CENTSL[x]][0] for x in range(24)}
    homes_by_col = {}
    for p in cpos:
        homes_by_col.setdefault(C.colour(C.piece_slots[p][0]), []).append(p)
    for v in homes_by_col.values():
        rng.shuffle(v)
    assign = {}
    used = {k: 0 for k in homes_by_col}
    for x in range(24):
        col = want[x]
        h = homes_by_col[col][used[col]]
        used[col] += 1
        p = pos_of_slot[x]
        (A,) = rots_taking(h, p)
        assign[p] = (h, A)
    # wings: random permutation, parity fixed below
    wh = list(wpos)
    rng.shuffle(wh)
    for p, h in zip(wpos, wh):
        (A,) = rots_taking(h, p)
        assign[p] = (h, A)
    kh = list(kpos)
    rng.shuffle(kh)
    for p, h in zip(kpos, kh):
        assign[p] = (h, rng.choice(rots_taking(h, p)))
    e = place(assign)
    if X.coord(e)[0][3] != par:  # swap two wings
        p1, p2 = wpos[0], wpos[1]
        h1, h2 = assign[p1][0], assign[p2][0]
        assign[p1] = (h2, rots_taking(h2, p1)[0])
        assign[p2] = (h1, rots_taking(h1, p2)[0])
        e = place(assign)
    inv0 = C.invariants(e)
    while inv0["twist_mod3"]:
        p = kpos[0]
        h = assign[p][0]
        opts = rots_taking(h, p)
        assign[p] = (h, opts[(opts.index(assign[p][1]) + 1) % 3])
        e = place(assign)
        inv0 = C.invariants(e)
    if inv0["corner_parity"] != inv0["centre_parity"]:  # swap two same-colour centre pieces
        col = "R"
        ps = [p for p in cpos if C.colour(C.piece_slots[assign[p][0]][0]) == col][:2]
        h1, h2 = assign[ps[0]][0], assign[ps[1]][0]
        assign[ps[0]] = (h2, rots_taking(h2, ps[0])[0])
        assign[ps[1]] = (h1, rots_taking(h1, ps[1])[0])
        e = place(assign)
        inv0 = C.invariants(e)
    assert inv0["twist_mod3"] == 0 and inv0["corner_parity"] == inv0["centre_parity"]
    return e


def pairing(X, e):
    """TPR pairing of identical wings: slot i -> slot holding the partner piece."""
    home = {}
    for i in range(24):
        home[i] = C.slots[e[X.WSL[i]]][0]
    where = {h: i for i, h in home.items()}
    return [where[E10.partner(home[i])] for i in range(24)]


def cmd_build(argv):
    reps = [list(map(int, l.split())) for l in open(argv[0]) if l.strip()]
    X = Ctx(argv[1], argv[2])
    n, seed = int(argv[3]), int(argv[4])
    rng = random.Random(seed)
    # reachability invariants on random reachable states
    for _ in range(20):
        e = C.identity
        for _ in range(40):
            e = C.mul(e, rng.choice(X.red))
        iv = C.invariants(e)
        assert iv["twist_mod3"] == 0 and iv["corner_parity"] == iv["centre_parity"]
    proper = [k for k in range(48) if X.prop[k]]
    improper = [k for k in range(48) if not X.prop[k]]
    cubes, lines = [], []
    for i, (cid, a, b, c, p) in enumerate(reps[:n]):
        k = rng.choice(proper if i % 2 == 0 else improper)
        z = X.act(k, (a, b, c, p))
        e = build_cube(X, z, rng)
        assert X.coord(e)[0] == z
        P = pairing(X, e)
        assert all(P[P[i2]] == i2 and P[i2] != i2 for i2 in range(24))
        cubes.append({"id": cid, "k": k, "proper": X.prop[k], "z": list(z), "x0": [a, b, c, p], "state": list(e)})
        lines.append(" ".join(map(str, [cid, k] + P)))
    json.dump(cubes, open(argv[5], "w"))
    open(argv[6], "w").write("\n".join(lines) + "\n")
    print(json.dumps({"cubes": len(cubes), "proper": sum(c["proper"] for c in cubes)}))


# ---------------------------------------------------------------- stage 2 (p2 coordinates, geom tables)
class P2:
    def __init__(self, p2json):
        p2 = json.load(open(p2json))
        r, ok, pc, pw, turns = R.p2_check(p2)
        assert ok, r
        self.pc, self.pw = pc, pw
        pcinv, pwinv = inv(pc), inv(pw)
        self.names, self.cd, self.wd, self.par, self.el = [], [], [], [], []
        for mv in p2["move2_bt"]:
            nm = mv["name"]
            M = R.bt_name_el(nm) if "[" in nm else C.parse(nm)[0]
            g, w = V.centre_dest(M), V.piece_dest(M, V.WIDX)
            self.names.append(nm)
            self.el.append(M)
            self.cd.append(self.tab([pcinv[g[pc[x]]] for x in range(24)]))
            self.wd.append(self.tab([pwinv[w[pw[x]]] for x in range(24)]))
            self.par.append(V.parity(w))
        n = len(self.names)
        self.invm = []
        for m in range(n):
            q = [m2 for m2 in range(n) if C.mul(self.el[m], self.el[m2]) == C.identity]
            assert len(q) == 1
            self.invm.append(q[0])
        self.ct0 = self.cn(R.rel_unrank(0, list(range(16)), 8), 16)
        self.rl_of_code = {}
        for code in (0, 18, 28, 46, 54, 56):
            self.rl_of_code[code] = self.cn(R.rel_unrank((code % 70) // 2, list(range(8)), 4), 8)
        self.back = {}
        for code, rl in self.rl_of_code.items():
            self.back[(0xFFF, self.ct0, rl, 0)] = []
        fr = list(self.back)
        for _ in range(3):
            nx = []
            for s in fr:
                for m in range(n):
                    s2 = self.step(s, self.invm[m])
                    if s2 not in self.back:
                        self.back[s2] = [m] + self.back[s]
                        nx.append(s2)
            fr = nx

    @staticmethod
    def tab(d):
        return [[sum(1 << d[8 * k + j] for j in range(8) if v >> j & 1) for v in range(256)] for k in range(3)]

    @staticmethod
    def cn(x, nb):
        return min(x, x ^ ((1 << nb) - 1))

    @staticmethod
    def ap(T, x):
        return T[0][x & 255] | T[1][(x >> 8) & 255] | T[2][x >> 16]

    def step(self, s, m):
        mask, ct, rl, par = s
        mm = self.ap(self.wd[m], mask)
        full = self.ap(self.cd[m], ct | (rl << 16))
        return (min(mm, mm ^ FULL), self.cn(full & 0xFFFF, 16), self.cn(full >> 16, 8), par ^ self.par[m])

    def solve(self, start):
        fwd = {start: []}
        fr = [start]
        for d in range(4):
            for s in fr:
                if s in self.back:
                    return fwd[s] + self.back[s]
            if d == 3:
                break
            nx = []
            for s in fr:
                for m in range(len(self.names)):
                    s2 = self.step(s, m)
                    if s2 not in fwd:
                        fwd[s2] = fwd[s] + [m]
                        nx.append(s2)
            fr = nx
        return None

    def state_of(self, e, mask, par):
        ct = rl = 0
        for x in range(24):
            col = C.colour(e[V.CENT[self.pc[x]]])
            if x < 16:
                ct |= (col in "UD") << x
            else:
                rl |= (col == "R") << (x - 16)
        return (min(mask, mask ^ FULL), self.cn(ct, 16), self.cn(rl, 8), par)


def e3rot(X, e):
    """E3 up to reorientation: some whole-cube rotation r (proper symmetry, cost 0) has e*r in E3."""
    return any(E10.e3_key(C.mul(e, X.sel[r])) is not None for r in range(48) if X.prop[r])


def cmd_replay(argv):
    cubes = json.load(open(argv[0]))
    sol = {}
    for l in open(argv[1]):
        if l.strip():
            d = json.loads(l)
            sol[(d["id"], d["k"])] = d
    targ = {}
    for l in open(argv[2]):
        t, code, fk, a, b, c, p = map(int, l.split())
        targ[(a, b, c, p)] = (t, code, fk)
    X = Ctx(argv[3], argv[4])
    P = P2(argv[5])
    assert P.pw == X.pw, "p2 wing numbering differs from TPR"
    good = {}
    for code in (0, 18, 28, 46, 54, 56):
        good[code] = {int(l, 16) for l in open(os.path.join(argv[6], f"good_masks_code{code}.txt")) if l.strip() and l[0] != "#"}
    rng = random.Random(int(argv[7]))
    # inverse move squares: for symmetry s and representative-frame move m', the z-frame move m and next symmetry s'
    isq = [[None] * 54 for _ in range(48)]
    for k in range(48):
        for m in range(54):
            lc, lw = comp(X.sc[k], X.BTc[m]), comp(X.sw[k], X.BTw[m])
            hit = [(k2, m2) for m2 in range(54) for k2 in range(48)
                   if comp(X.BTc[m2], X.sc[k2]) == lc and comp(X.BTw[m2], X.sw[k2]) == lw]
            assert len(hit) == 1
            k2, m2 = hit[0]
            assert isq[k][m2] is None
            isq[k][m2] = (m, k2)
    res = {"cubes": len(cubes), "proper": 0, "improper": 0, "certificate_word_found": 0, "phase1_end_is_literal_target": 0,
           "end_equals_transported_target": 0, "tracked_cut_in_Good6": 0, "stage2_word_found": 0, "E3_reached": 0,
           "max_total_moves": 0, "phase1_len": set(), "stage2_len_hist": {}}
    fails, samples, mut_pool = [], [], []
    for cb in cubes:
        res["proper" if cb["proper"] else "improper"] += 1
        d = sol.get((cb["id"], cb["k"]))
        if not d or not d["ok"] or len(d["w"]) != 10:
            fails.append({"id": cb["id"], "stage": "certificate"})
            continue
        res["certificate_word_found"] += 1
        e = tuple(cb["state"])
        k = cb["k"]
        s, wz = k, []
        for m2 in d["w"]:
            m, s = isq[s][m2]
            wz.append(m)
        y = e
        for m in wz:
            y = C.mul(y, X.red[m])
        cy, laby = X.coord(y)
        if cy not in targ:
            fails.append({"id": cb["id"], "stage": "phase1 end not a target"})
            continue
        res["phase1_end_is_literal_target"] += 1
        res["phase1_len"].add(len(wz))
        # the representative-frame target t maps to S_s(t)
        tcan = [kk for kk, v in targ.items() if v[0] == d["t"]][0]
        res["end_equals_transported_target"] += X.act(s, tcan) == cy
        t_z, code, fk = targ[cy]
        # cut pieces: representative-frame slot j <-> z-frame slot W_k^-1[j]
        Wi = inv(X.sw[k])
        zslots = [Wi[j] for j in range(24) if d["h0"] >> j & 1]
        home0 = {i: C.slots[e[X.WSL[i]]][0] for i in range(24)}
        pieces = {home0[i] for i in zslots}
        yp = C.mul(y, X.sel[fk])
        cyp, _ = X.coord(yp)
        assert targ[cyp][2] == 0, "reoriented end not in the identity finish frame"
        H = sum(1 << i for i in range(24) if C.slots[yp[X.WSL[i]]][0] in pieces)
        Hc = min(H, H ^ FULL)
        if Hc not in good[targ[cyp][1]]:
            fails.append({"id": cb["id"], "stage": "tracked cut not in Good_6"})
            continue
        res["tracked_cut_in_Good6"] += 1
        st = P.state_of(yp, H, cyp[3])
        w2 = P.solve(st)
        if w2 is None or len(w2) > 6:
            fails.append({"id": cb["id"], "stage": "no stage-2 word"})
            continue
        res["stage2_word_found"] += 1
        fin = yp
        for m in w2:
            fin = C.mul(fin, P.el[m])
        tot = len(wz) + len(w2)
        ok = e3rot(X, fin) and tot <= 16
        res["E3_reached"] += ok
        res["E3_fixed_frame"] = res.get("E3_fixed_frame", 0) + (E10.e3_key(fin) is not None)
        res["max_total_moves"] = max(res["max_total_moves"], tot)
        res["stage2_len_hist"][len(w2)] = res["stage2_len_hist"].get(len(w2), 0) + 1
        if not ok:
            fails.append({"id": cb["id"], "stage": "final not in E3"})
        if len(samples) < 5:
            samples.append({"id": cb["id"], "k": k, "proper": cb["proper"], "phase1_bt_moves": wz, "finish_frame_k": fk,
                            "stage2": [P.names[m] for m in w2]})
        if ok and len(mut_pool) < 10:
            mut_pool.append((e, wz, fk, w2))
    # mutations: one move of the phase-1 or stage-2 word replaced; the end must fail E3 in every frame
    rej = 0
    for i, (e, wz, fk, w2) in enumerate(mut_pool):
        wz, w2 = list(wz), list(w2)
        if i % 2 == 0:
            j = rng.randrange(len(wz))
            wz[j] = rng.choice([m for m in range(54) if m != wz[j]])
        else:
            j = rng.randrange(len(w2))
            w2[j] = rng.choice([m for m in range(len(P.names)) if m != w2[j]])
        y = e
        for m in wz:
            y = C.mul(y, X.red[m])
        y = C.mul(y, X.sel[fk])
        for m in w2:
            y = C.mul(y, P.el[m])
        rej += not e3rot(X, y)
    res["phase1_len"] = sorted(res["phase1_len"])
    res["mutations"] = {"mutated": len(mut_pool), "rejected": rej}
    res["failures"] = fails[:20]
    res["samples"] = samples
    res["status"] = "PASS" if (res["E3_reached"] == len(cubes) and rej == len(mut_pool) == 10 and not fails and
                                res["end_equals_transported_target"] == len(cubes)) else "FAIL"
    json.dump(res, open(argv[8], "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("samples", "failures")}))
    sys.exit(0 if res["status"] == "PASS" else 1)


if __name__ == "__main__":
    {"build": cmd_build, "replay": cmd_replay}[sys.argv[1]](sys.argv[2:])
