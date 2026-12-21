#!/usr/bin/env python3
"""E020-D: independent re-check of OBTM36 SafeGood verdicts (Python) and physical replay on geom and cube3d.

    python3 -I -B scripts/e020_phys_check.py <tables.txt> <words.txt> <scan_masks.txt> <verdicts.tsv> <fsizes.json>
                                             <n_unsafe> <n_safe> <n_samples> <n_phys> <seed> <out.json>

* Words: the scanned words of each mask are re-derived from the p2_obtm36 word list with scripts/e020_words.py
  (physical anchor, rotations, flips, twin classes, choice of K) and must equal the scan record (actions, dbit, flips).
* Own cell lookup (not shared with the C++): raw Edge3 index = Lehmer rank of pi >> 1; class / symmetry from the
  stage-3 class tables (artifacts/E020/tmp/s3tab: cls.u32, csym.u8, rep.u32); c_rep = c3_sym[s^-1][c]; membership by
  binary search in obtm_b16_cells.bin; flip g of the raw state is in B16 iff bit cinv[s][g] of the cell's neighbour mask
  is set.  Shifts by scripts/e019_shift.predict.
* UNSAFE: the C++ witness Y_1 must lie in the base slice and in F_1, and Y_1 . h_i in F_i for every scanned word i.
* SAFE: n_samples random Y_1 in F_1 (random B16 cells and symmetries, numpy pre-filter on code and flip bits, exact
  Python check after) must each have a word i with Y_1 . h_i outside F_i.
* Physical (SAFE masks of depth b): random start cubes X = Y_b . (E_b r_b)^-1 (Y_b a random E3 cube of the base slice,
  random H3 words) must pass the full stage-2 start check; every scanned word end X . E_i . r_i and flip is replayed
  (a) on geom, where e3_key must equal the shift prediction, and (b) on cube3d (scripts/e017_cube3d.py, 3D-geometry
  moves, sticker bijection beta from artifacts/E017/cube3d_tables), where the state must equal the beta-transport of
  the geom state and the cube3d stage-3 key (scripts/e017_cube3d_key.py) must exist (E3 by the independent spec).  At
  least one candidate must be outside B16, i.e. stage-3 distance <= 15 (E019: exact OBTM stage-3 BFS, diameter 16,
  B16 = the depth-16 layer), so X is solved in <= b + 15 OBTM moves through stages 2+3."""
import json
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e020_words as E  # noqa: E402
import e017_cube3d as K3  # noqa: E402
import e017_cube3d_key as KK  # noqa: E402

S, C, E10 = E.S, E.C, E.E10
A = E.A
CUBE3D = {"U": "U[1]1", "U2": "U[1]2", "U'": "U[1]3", "D": "U[4]3", "D2": "U[4]2", "D'": "U[4]1",
          "R": "R[1]1", "R2": "R[1]2", "R'": "R[1]3", "L": "R[4]3", "L2": "R[4]2", "L'": "R[4]1",
          "F": "F[1]1", "F2": "F[1]2", "F'": "F[1]3", "B": "F[4]3", "B2": "F[4]2", "B'": "F[4]1",
          "Uw": "U[12]1", "Uw2": "U[12]2", "Uw'": "U[12]3", "Rw": "R[12]1", "Rw2": "R[12]2", "Rw'": "R[12]3",
          "Fw": "F[12]1", "Fw2": "F[12]2", "Fw'": "F[12]3"}


class Tab:
    def __init__(self, tabdir):
        gt = json.load(open(A("artifacts/E016/geom/geom_tables.json")))
        self.sh, self.sw, self.sinv, self.conj = gt["sym_sh"], gt["sym_swap"], gt["sym_inv"], gt["conj"]
        self.c3 = [tuple(x) for x in gt["c3_states"]]
        self.c3i = {k: i for i, k in enumerate(self.c3)}
        self.csym = np.fromfile(A("artifacts/E016/geom/c3_sym.u16"), dtype=np.uint16).reshape(16, 29400)
        self.cls = np.memmap(os.path.join(tabdir, "cls.u32"), dtype=np.uint32, mode="r")
        self.cs = np.memmap(os.path.join(tabdir, "csym.u8"), dtype=np.uint8, mode="r")
        self.rep = np.fromfile(os.path.join(tabdir, "rep.u32"), dtype=np.uint32)
        self.B = np.fromfile(A("artifacts/E019/obtm_b16_cells.bin"), dtype=np.uint64)
        self.NB = np.fromfile(A("artifacts/E019/obtm_b16_nbmask.u32"), dtype=np.uint32)
        self.code = np.array(json.load(open(A("artifacts/E019/c3_code.json")))["code_of_c3"], dtype=np.int64)
        self.cinv = np.zeros((16, 20), dtype=np.int64)
        for t in range(16):
            for m in range(20):
                self.cinv[t][self.conj[t][m]] = m

    @staticmethod
    def rank(p):
        r, used = 0, 0
        for i in range(12):
            c = bin(used & ((1 << p[i]) - 1)).count("1")
            r = r * (12 - i) + (p[i] - c)
            used |= 1 << p[i]
        return r

    @staticmethod
    def unrank(r):
        d = [0] * 12
        for i in range(11, -1, -1):
            d[i] = r % (12 - i)
            r //= (12 - i)
        avail, p = list(range(12)), []
        for i in range(12):
            p.append(avail.pop(d[i]))
        return tuple(p)

    @staticmethod
    def parity(p):
        seen, par = [False] * 12, 0
        for i in range(12):
            if not seen[i]:
                j, n = i, 0
                while not seen[j]:
                    seen[j] = True
                    j = p[j]
                    n += 1
                par ^= (n + 1) & 1
        return par

    def eperm(self, i):
        p = self.unrank(2 * i)
        return p if not self.parity(p) else self.unrank(2 * i + 1)

    def sym(self, p, s):
        q = list(p)
        if self.sw[s]:
            for e in range(12):
                q[p[e]] = e
        shinv = [0] * 12
        for e in range(12):
            shinv[self.sh[s][e]] = e
        return tuple(shinv[q[self.sh[s][e]]] for e in range(12))

    def cell(self, pi, c):
        j = self.rank(pi) >> 1
        e, s = int(self.cls[j]), int(self.cs[j])
        assert self.sym(self.eperm(int(self.rep[e])), s) == tuple(pi)
        crep = int(self.csym[self.sinv[s]][c])
        k = (e << 15) | crep
        i = int(np.searchsorted(self.B, np.uint64(k)))
        return (i if i < len(self.B) and int(self.B[i]) == k else -1), s

    def in_F(self, pi, c, flips):
        i, s = self.cell(pi, c)
        if i < 0:
            return False
        nb = int(self.NB[i])
        return all(nb >> int(self.cinv[s][g]) & 1 for g in flips)

    def in_B16(self, key):
        return self.cell(tuple(key[0]), self.c3i[tuple(key[1:])])[0] >= 0


def survives(Tb, pi, c, words):
    """True iff Y_1 = (pi, c) is in F_1 and Y_1 . h_i is in F_i for every scanned word i >= 2"""
    if not Tb.in_F(pi, c, words[0]["flips"]):
        return False
    key = (tuple(pi),) + Tb.c3[c]
    for w in words[1:]:
        k = w["key"]
        k2 = S.predict(key, (list(k[0]), list(k[1]), k[2], list(k[3])), k[4])
        if not Tb.in_F(tuple(k2[0]), Tb.c3i[tuple(k2[1:])], w["flips"]):
            return False
    return True


def read_scan(path):
    out, cur = {}, None
    for line in open(path):
        t = line.split()
        if t[0] == "M":
            cur = [int(t[4]), []]
            out[(int(t[1]), int(t[2]))] = cur
        else:
            cur[1].append((int(t[1]), int(t[2]), tuple(map(int, t[3].split(","))), tuple(map(int, t[4].split(","))),
                           tuple(map(int, t[5].split(","))), tuple(map(int, t[7].split(",")))))
    return out


def main(a):
    tables, wpath, spath, vpath, fsizes = a[:5]
    n_uns, n_safe, n_samp, n_phys, seed = map(int, a[5:10])
    out = a[10]
    t0 = time.time()
    E._init_prep(tables, 16, fsizes)
    W = E.W
    Tb = Tab(A("artifacts/E020/tmp/s3tab"))
    words = {(m["code"], m["mask"]): m for m in E.read_words(wpath)}
    scan = read_scan(spath)
    with open(vpath) as f:
        f.readline()
        rows = [l.rstrip("\n").split("\t") for l in f]
    rng = random.Random(seed)
    uns = [r for r in rows if r[5] == "UNSAFE" and int(r[4]) > 1]
    uns1 = [r for r in rows if r[5] == "UNSAFE" and int(r[4]) == 1]
    safe = [r for r in rows if r[5] == "SAFE"]
    rng.shuffle(uns)
    rng.shuffle(safe)
    res = dict(record_mismatch=0, unsafe_checked=0, unsafe_confirmed=0, unsafe_k1_checked=0, unsafe_k1_confirmed=0,
               safe_checked=0, safe_samples=0, safe_sample_failures=0, safe_masks_short_of_samples=0,
               phys_masks=0, phys_cubes=0, phys_start_fail=0, phys_key_mismatch=0, phys_cube3d_state_mismatch=0,
               phys_cube3d_not_e3=0, phys_candidates=0, phys_escape=0, phys_no_escape=0, phys_max_total_moves=0)

    def chosen(r):
        m = words[(int(r[0]), int(r[1]))]
        recs, err = E.mask_words(m)
        if err:
            res["record_mismatch"] += 1
            return None
        ch, err = E.choose(recs, 16)
        if err:
            res["record_mismatch"] += 1
            return None
        rec = scan[(int(r[0]), int(r[1]))]
        mine = [(w["key"][2], w["key"][4], tuple(w["key"][0]), tuple(w["key"][1]), tuple(w["key"][3]), tuple(w["flips"])) for w in ch["words"]]
        if mine != rec[1] or ch["base_end_code"] != rec[0] or ch["base_end_code"] != int(r[3]):
            res["record_mismatch"] += 1
            return None
        return ch

    # UNSAFE witnesses (k >= 2: the multi-word conjunction; k = 1 masks need only Y_1 in F_1)
    for r in uns[:n_uns] + uns1[:max(0, n_uns // 10)]:
        ch = chosen(r)
        if ch is None:
            continue
        pi, c = Tb.eperm(int(r[7])), int(r[8])
        ok = int(Tb.code[c]) == ch["base_end_code"] and survives(Tb, pi, c, ch["words"])
        if int(r[4]) == 1:
            res["unsafe_k1_checked"] += 1
            res["unsafe_k1_confirmed"] += ok
        else:
            res["unsafe_checked"] += 1
            res["unsafe_confirmed"] += ok
    # SAFE: random Y_1 in F_1
    nB = len(Tb.B)
    nprng = np.random.default_rng(seed)
    for r in safe[:n_safe]:
        ch = chosen(r)
        if ch is None:
            continue
        res["safe_checked"] += 1
        ec, f1 = ch["base_end_code"], ch["words"][0]["flips"]
        got, draws = 0, 0
        while got < n_samp and draws < 40_000_000:
            n = 2_000_000
            draws += n
            idx = nprng.integers(0, nB, n)
            t = nprng.integers(0, 16, n)
            k = Tb.B[idx]
            c = (k & np.uint64(32767)).astype(np.int64)
            c2 = Tb.csym[t, c].astype(np.int64)
            ok = Tb.code[c2] == ec
            nb = Tb.NB[idx].astype(np.int64)
            for g in f1:
                ok &= ((nb >> Tb.cinv[t, g]) & 1).astype(bool)
            for q in np.nonzero(ok)[0]:
                if got >= n_samp:
                    break
                e = int(k[q]) >> 15
                pi = Tb.sym(Tb.eperm(int(Tb.rep[e])), int(t[q]))
                cc = int(c2[q])
                assert Tb.in_F(pi, cc, f1)
                got += 1
                res["safe_samples"] += 1
                res["safe_sample_failures"] += survives(Tb, pi, cc, ch["words"])
        res["safe_masks_short_of_samples"] += got < n_samp
    # physical replay on geom and cube3d
    beta = json.load(open(A("artifacts/E017/cube3d_tables/beta_geom.json")))["beta_cube3d_to_geom"]
    binv = [0] * 96
    for j, g in enumerate(beta):
        binv[g] = j

    def to3(X):
        return tuple(binv[X[beta[j]]] for j in range(96))
    el3 = {n: K3.BT81[CUBE3D[n]] for n in CUBE3D}
    H3E = [C.parse(n)[0] for n in S.H3N]
    phys = [r for r in safe if int(r[2]) == max(int(x[2]) for x in safe)]
    for r in phys[:n_phys]:
        ch = chosen(r)
        if ch is None:
            continue
        m = words[(int(r[0]), int(r[1]))]
        recs, _ = E.mask_words(m)
        base = min(range(len(recs)), key=lambda i: (-len(recs[i]["flips"]), E.fsize(recs[i]["end_code"], recs[i]["flips"]), i))
        b = recs[base]
        res["phys_masks"] += 1
        y = b["y"]
        while True:
            for _ in range(30):
                y = C.mul(y, rng.choice(H3E))
            if W["code_of"][W["c3idx"][E10.e3_key(y)[1:]]] == b["end_code"]:
                break
        X = C.mul(y, C.inv(b["Er"]))
        res["phys_cubes"] += 1
        if not E.start_ok(X, m["mask"], m["code"]):
            res["phys_start_fail"] += 1
            continue
        k1 = E10.e3_key(y)
        X3 = to3(X)
        esc = False
        for w in ch["words"]:
            # the chosen word: find a record with this action (the representative's own word list w)
            rw = next(q for q in recs if q["w"] == w["w"])
            Yi = C.mul(X, rw["Er"])
            ki = E10.e3_key(Yi)
            k = w["key"]
            res["phys_key_mismatch"] += ki != S.predict(k1, (list(k[0]), list(k[1]), k[2], list(k[3])), k[4])
            # cube3d replay of the same word and rotation
            Y3 = X3
            for x in rw["w"]:
                Y3 = K3.Cube.mul(Y3, el3[W["names27"][x]])
            Y3 = K3.Cube.mul(Y3, to3(S.G["rots"][rw["rot"]]))
            res["phys_cube3d_state_mismatch"] += Y3 != to3(Yi)
            res["phys_cube3d_not_e3"] += KK.key(Y3) is None
            cands = [(ki, Y3)] + [(E10.e3_key(C.mul(Yi, list(W["H3P"][g]))), K3.Cube.mul(Y3, to3(list(W["H3P"][g])))) for g in w["flips"]]
            for kk, y3 in cands:
                res["phys_candidates"] += 1
                res["phys_cube3d_not_e3"] += KK.key(y3) is None
                if not Tb.in_B16(kk):
                    esc = True
            res["phys_max_total_moves"] = max(res["phys_max_total_moves"], len(rw["w"]) + 15)
        res["phys_escape" if esc else "phys_no_escape"] += 1
    res["seconds"] = round(time.time() - t0, 1)
    res["status"] = "PASS" if (res["record_mismatch"] == 0 and res["unsafe_confirmed"] == res["unsafe_checked"] and
                               res["unsafe_k1_confirmed"] == res["unsafe_k1_checked"] and res["safe_sample_failures"] == 0 and
                               res["safe_masks_short_of_samples"] == 0 and res["phys_start_fail"] == 0 and
                               res["phys_key_mismatch"] == 0 and res["phys_cube3d_state_mismatch"] == 0 and
                               res["phys_cube3d_not_e3"] == 0 and res["phys_no_escape"] == 0 and
                               res["unsafe_checked"] >= n_uns and res["safe_samples"] >= n_safe * n_samp and
                               res["phys_cubes"] >= n_phys) else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res))
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
