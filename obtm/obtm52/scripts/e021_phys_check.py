#!/usr/bin/env python3
"""E021-D: independent Python re-check of fast_safegood verdicts at depth 1 and 2, and physical depth-10 replays.

    e021_phys_check.py verdicts <n_unsafe_per_depth> <n_safe_per_depth> <n_samples> <seed> <out.json>
    e021_phys_check.py replay   <walks.tsv> <transport.json> <n> <seed> <out.json>

verdicts (scripts/e020_phys_check.py cell lookup and F_i semantics, no C++):
  rows: depth 1 = artifacts/E021/b/d1_*_verdicts.tsv (closure driver), depth 2 = artifacts/E021/c/pilot_verdicts.tsv.
  Each sampled row's word record is re-derived (scripts/e021_depth_prep.py: physical anchor at y0, prefix start checks,
  E020 choose(), caps SCAP = WCAP = 4 as scanned) and must match the verdict row (k, base end code); depth-2 rows also
  the full scanned record (artifacts/E021/c/<tag>_scan.txt).  UNSAFE: the C++ witness Y_1 (Lehmer pi index, c3) must be
  in the base code slice, in F_1 and Y_1 h_i in F_i for every word.  SAFE: n_samples random Y_1 in F_1 must each escape.
replay (closed depth-1 classes; family = artifacts/E021/safe_u1/<tag> if closed by scan, else dw/fam/<tag>_U7S6):
  d10_walks.tsv rows (build/e021/d10_walks: a depth-10 class, a 9-step nib-descending prefix to the raw depth-1 state
  z, the symmetry k with S_k(y0) = z).  A random legal physical cube X10 with coordinate x0 (e013 build_cube) is moved
  by the 9 r54 OBTM moves: coord must equal z.  X' = T_k^-1(Z) (the calibrated physical realization of S_k from
  results/E021/depth12_shift_audit.json / transport audit: T_k(X) = (H^-1 X H) R) must have coordinate y0.  Its wing
  pairing gives 1,024 legal cuts (even number of identical-wing swaps, coordinate parity kept); at least one must lie in
  the family (the closure, per cube).  The chosen cut h0 is realised by relabelling identical wings (every sticker
  colour of X10 unchanged, coordinate unchanged).  A word for (y0, h0) is built from the class signatures: prefix u
  (L moves, the signature's first prefix word) then a minimal stage-2 word v of g = phi^-1(h0) (layer words of
  artifacts/E021/tmp/w; U^(7): g in Good_{7-L}; inherited: L = 2, g in SafeGood_6; scanned SAFE: exactly the scanned
  items, build_items with SCAP = WCAP = 4) with the E020 start check; explicit
  variants = v and every single inversion of a final-syllable move.  The word is transported to the X10 frame
  (conjugation by H R, each move must be an r54 OBTM move) and replayed on geom AND cube3d (E017 3D geometry, beta
  transport): 9 + |u| + |v| OBTM moves to E3 (some proper rotation; cube3d key by the independent spec).  Escape = the
  stage-3 key outside B16 (exact OBTM stage-3 BFS, diameter 16), so stage 3 needs <= 15 more moves.
"""
import collections
import glob
import json
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
os.environ["E21_SCAP"] = "4"
os.environ["E21_WCAP"] = "4"
import e021_depth_prep as P  # noqa: E402
import e020_phys_check as PC  # noqa: E402
import e017_cube3d as K3  # noqa: E402
import e017_cube3d_key as KK  # noqa: E402

EW, C, E10, S, PV = P.EW, P.C, P.E10, P.S, P.PV
A = P.A
DW1 = A("artifacts/E021/dw")
DW2 = A("artifacts/E021/tmp/dw2")
S3TAB = A("artifacts/E021/tmp/s3tab")
FULL = P.FULL


def set_tag(tag, cache={}):
    if cache.get("tag") != tag:
        P.DW = DW1 if tag.startswith("d1_") else DW2
        P._init(tag)
        cache["tag"] = tag


def rederive(tag, M):
    jobs, _ = P.build_items(tag, [M])
    _, items, _ = jobs[0]
    X, err = P.anchor_at_y0(M, items[0])
    if err:
        return None, err
    recs, err, mism = P.mask_records(M, items, X)
    if err or mism:
        return None, err or "prefix_mismatch"
    ch, err = EW.choose(recs, P.K)
    return (ch, None) if not err else (None, err)


# ------------------------------------------------------------------------------------------------ verdicts
def cmd_verdicts(a):
    n_uns, n_safe, n_samp, seed = map(int, a[:4])
    out = a[4]
    t0 = time.time()
    rng = random.Random(seed)
    Tb = PC.Tab(S3TAB)
    res = dict(record_mismatch=0, rederive_errors=0)
    srcs = {1: sorted(glob.glob(A("artifacts/E021/b/d1_*_verdicts.tsv"))), 2: [A("artifacts/E021/c/pilot_verdicts.tsv")]}
    for depth in (1, 2):
        rows = []
        for f in srcs[depth]:
            with open(f) as fh:
                fh.readline()
                rows += [l.rstrip("\n").split("\t") for l in fh]
        uns = [r for r in rows if r[5] == "UNSAFE" and int(r[4]) > 1]
        uns1 = [r for r in rows if r[5] == "UNSAFE" and int(r[4]) == 1]
        safe = [r for r in rows if r[5] == "SAFE"]
        for lst in (uns, uns1, safe):
            rng.shuffle(lst)
        pick = [("U", r) for r in uns[:n_uns]] + [("U1", r) for r in uns1[:max(1, n_uns // 10)]] + [("S", r) for r in safe[:n_safe]]
        pick.sort(key=lambda x: (int(x[1][0]), x[0]))
        d = dict(rows_available=len(rows), unsafe_checked=0, unsafe_confirmed=0, unsafe_k1_checked=0, unsafe_k1_confirmed=0,
                 safe_checked=0, safe_samples=0, safe_sample_failures=0, safe_masks_short=0, classes=set())
        scans = {}
        nprng = np.random.default_rng(seed + depth)
        nB = len(Tb.B)
        for kind, r in pick:
            code, M = int(r[0]), int(r[1])
            tag = "d%d_z%d" % (depth, code - 100 * depth)
            d["classes"].add(tag)
            set_tag(tag)
            ch, err = rederive(tag, M)
            if ch is None:
                res["rederive_errors"] += 1
                continue
            if len(ch["words"]) != int(r[4]) or ch["base_end_code"] != int(r[3]):
                res["record_mismatch"] += 1
                continue
            if depth == 2:
                if tag not in scans:
                    scans[tag] = PC.read_scan(A("artifacts/E021/c/%s_scan.txt" % tag))
                rec = scans[tag][(code, M)]
                mine = [(w["key"][2], w["key"][4], tuple(w["key"][0]), tuple(w["key"][1]), tuple(w["key"][3]), tuple(w["flips"]))
                        for w in ch["words"]]
                if mine != rec[1] or rec[0] != ch["base_end_code"]:
                    res["record_mismatch"] += 1
                    continue
            if kind in ("U", "U1"):
                pi, c = Tb.eperm(int(r[7])), int(r[8])
                ok = int(Tb.code[c]) == ch["base_end_code"] and PC.survives(Tb, pi, c, ch["words"])
                k = "unsafe_k1" if kind == "U1" else "unsafe"
                d[k + "_checked"] += 1
                d[k + "_confirmed"] += ok
                continue
            d["safe_checked"] += 1
            ec, f1 = ch["base_end_code"], ch["words"][0]["flips"]
            got, draws = 0, 0
            while got < n_samp and draws < 40_000_000:
                n = 2_000_000
                draws += n
                idx = nprng.integers(0, nB, n)
                t = nprng.integers(0, 16, n)
                kk = Tb.B[idx]
                c = (kk & np.uint64(32767)).astype(np.int64)
                c2 = Tb.csym[t, c].astype(np.int64)
                ok = Tb.code[c2] == ec
                nb = Tb.NB[idx].astype(np.int64)
                for g in f1:
                    ok &= ((nb >> Tb.cinv[t, g]) & 1).astype(bool)
                for q in np.nonzero(ok)[0]:
                    if got >= n_samp:
                        break
                    e = int(kk[q]) >> 15
                    pi = Tb.sym(Tb.eperm(int(Tb.rep[e])), int(t[q]))
                    cc = int(c2[q])
                    assert Tb.in_F(pi, cc, f1)
                    got += 1
                    d["safe_samples"] += 1
                    d["safe_sample_failures"] += PC.survives(Tb, pi, cc, ch["words"])
            d["safe_masks_short"] += got < n_samp
        d["classes"] = sorted(d["classes"])
        res["depth%d" % depth] = d
    tot = lambda k: sum(res["depth%d" % x][k] for x in (1, 2))  # noqa: E731
    res.update(unsafe_checked=tot("unsafe_checked"), unsafe_confirmed=tot("unsafe_confirmed"),
               unsafe_k1_checked=tot("unsafe_k1_checked"), unsafe_k1_confirmed=tot("unsafe_k1_confirmed"),
               safe_checked=tot("safe_checked"), safe_samples=tot("safe_samples"), safe_sample_failures=tot("safe_sample_failures"),
               seconds=round(time.time() - t0, 1))
    res["status"] = "PASS" if (res["record_mismatch"] == 0 and res["rederive_errors"] == 0 and
                               res["unsafe_confirmed"] == res["unsafe_checked"] >= 2 * n_uns and
                               res["unsafe_k1_confirmed"] == res["unsafe_k1_checked"] and
                               res["safe_checked"] >= 2 * n_safe and res["safe_samples"] >= 2 * n_safe * n_samp and
                               res["safe_sample_failures"] == 0 and
                               all(res["depth%d" % x]["safe_masks_short"] == 0 for x in (1, 2))) else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("depth")}))
    return 0 if res["status"] == "PASS" else 1


# ------------------------------------------------------------------------------------------------ replay
CUBE3D36 = dict(PC.CUBE3D)
CUBE3D36.update({"Dw": "U[34]3", "Dw2": "U[34]2", "Dw'": "U[34]1", "Lw": "R[34]3", "Lw2": "R[34]2", "Lw'": "R[34]1",
                 "Bw": "F[34]3", "Bw2": "F[34]2", "Bw'": "F[34]1"})


def good_sets():
    G = {}
    for b in range(0, 8):
        for c in (0, 18, 28, 46, 54, 56):
            G[(b, c)] = P.read_family(A("artifacts/E020/good36/d%d/good_masks_code%d.txt" % (b, c)))
    for c in (0, 18, 28, 46, 54, 56):
        G[("s6", c)] = P.read_family(A("artifacts/E020/safegood6/d6/good_masks_code%d.txt" % c))
    return G


def phi_inv(phi, M):
    g = 0
    for j in range(24):
        if M >> phi[j] & 1:
            g |= 1 << j
    return min(g, g ^ FULL)


def cmd_replay(a):
    wpath, tpath, n, seed, out = a[0], a[1], int(a[2]), int(a[3]), a[4]
    t0 = time.time()
    rng = random.Random(seed)
    Tb = PC.Tab(S3TAB)
    G = good_sets()
    cal = json.load(open(tpath))["calibration"]["rule"]
    run = json.load(open(A("results/E021/depth12_words_run.json")))
    tag_of = {c["dense_id"]: c["tag"] for c in run["classes"] if c["depth"] == 1}
    r54 = json.load(open(A("artifacts/E012/r54_moves.json")))
    names36 = [m["name"] for m in r54["obtm"]]
    beta = json.load(open(A("artifacts/E017/cube3d_tables/beta_geom.json")))["beta_cube3d_to_geom"]
    binv = [0] * 96
    for j, g in enumerate(beta):
        binv[g] = j

    def to3(X):
        return tuple(binv[X[beta[j]]] for j in range(96))
    res = dict(cubes=0, start_coord_mismatch=0, prefix_coord_mismatch=0, transport_coord_mismatch=0, legal_cuts_per_cube=set(),
               covered_cuts=[], closure_violations=0, relabel_colour_mismatch=0, relabel_coord_mismatch=0, no_word=0,
               word_kind=collections.Counter(), escape=0, no_escape=0, move_not_obtm=0, geom_not_e3=0, geom_key_mismatch=0,
               cube3d_state_mismatch=0, cube3d_not_e3=0, b16_status_mismatch=0, max_moves_escape=0, max_moves_any=0,
               by_class=collections.Counter(), improper=0, cube3d_move_table_mismatch=0)
    # the r54 OBTM moves on cube3d (beta transport of each generator)
    el3 = {m: K3.BT81[CUBE3D36[nm]] for m, nm in enumerate(names36)}
    rows = [l.rstrip("\n").split("\t") for l in open(wpath) if l.strip()][:n]
    fams = {}
    for row in rows:
        x0 = tuple(int(v) for v in row[1:5])
        moves9 = [int(v) for v in row[5].split(",")]
        eid = int(row[6])
        z = tuple(int(v) for v in row[7:11])
        k = int(row[11])
        tag = tag_of[eid]
        set_tag(tag)
        X13, el36, rots = P.G["X13"], P.G["el36"], P.G["rots"]
        if "chk3" not in fams:  # cube3d move table: beta transport of every r54 OBTM generator equals the cube3d move
            fams["chk3"] = True
            for m in range(36):
                res["cube3d_move_table_mismatch"] += to3(el36[m]) != K3.Cube.mul(to3(C.identity), el3[m])
            idx36 = {tuple(e): m for m, e in enumerate(el36)}
            MIR = PV.V.mirror_el()
            MIRi = C.inv(MIR)
            sigs_cache = {}
        if tag not in fams:
            u7s6 = P.read_family(os.path.join(DW1, "fam", "%s_U7S6" % tag, "good_masks_code0.txt"))
            sc = A("artifacts/E021/safe_u1", tag, "good_masks_code0.txt")  # closed by scan: U7S6 u SAFE
            fams[tag] = (P.read_family(sc) if os.path.exists(sc) else u7s6, u7s6)
            sigs_cache[tag] = P.read_sigs(tag)
        (fam, u7s6), sigs = fams[tag], sigs_cache[tag]
        res["cubes"] += 1
        res["by_class"][tag] += 1
        X10 = PV.build_cube(X13, x0, rng)
        st10, _ = X13.coord(X10)
        res["start_coord_mismatch"] += st10 != P.canon_state(x0)
        U9 = P.U_of(moves9)
        Z = C.mul(X10, U9)
        res["prefix_coord_mismatch"] += X13.coord(Z)[0] != P.canon_state(z)
        hname, ri = cal[k]["H"], cal[k]["rot"]
        R = rots[ri]
        Rinv = C.inv(R)
        H, Hi = (C.identity, C.identity) if hname == "I" else (MIR, MIRi)
        res["improper"] += hname != "I"
        Xp = C.mul(C.mul(H, C.mul(Z, Rinv)), Hi)
        stp, lab = X13.coord(Xp)
        if stp != P.G["y0c"]:
            res["transport_coord_mismatch"] += 1
            continue
        # wing pairing of X' and its legal cuts
        pos_of = {i: p for p, i in X13.WHOME.items()}
        slot_of = {lab[i]: i for i in range(24)}
        pairs, seen = [], set()
        for i in range(24):
            if i in seen:
                continue
            j = slot_of[X13.WHOME[E10.partner(pos_of[lab[i]])]]
            seen |= {i, j}
            pairs.append((i, j))
        m0 = sum(1 << i for i in range(24) if lab[i] < 12)
        legal = {}
        for s in range(1 << 12):
            if bin(s).count("1") % 2:
                continue
            h = m0
            for q in range(12):
                if s >> q & 1:
                    h ^= (1 << pairs[q][0]) | (1 << pairs[q][1])
            legal.setdefault(min(h, h ^ FULL), s)
        res["legal_cuts_per_cube"].add(len(legal))
        cov = [h for h in legal if h in fam]
        res["covered_cuts"].append(len(cov))
        if not cov:
            res["closure_violations"] += 1
            continue
        rng.shuffle(cov)
        done = False
        for h0 in cov:
            s = legal[h0]
            # relabel identical wings of the flipped pairs at X' (colour-preserving sticker map), carry back to X10
            swap = set()
            for q in range(12):
                if s >> q & 1:
                    for sl in pairs[q]:
                        swap.add(pos_of[lab[sl]])
            rel = {}
            for hpos in swap:
                pp = E10.partner(hpos)
                for jj in C.piece_slots[hpos]:
                    rel[jj] = next(kk for kk in C.piece_slots[pp] if C.colour(kk) == C.colour(jj))
            Xpr = tuple(rel.get(l, l) for l in Xp)
            str_, labr = X13.coord(Xpr)
            if str_ != P.G["y0c"] or P.rowmask(labr) != h0:
                res["relabel_coord_mismatch"] += 1
                continue
            Zr = C.mul(C.mul(C.mul(Hi, Xpr), H), R)
            X10r = C.mul(Zr, C.inv(U9))
            res["relabel_colour_mismatch"] += any(C.colour(p) != C.colour(q) for p, q in zip(X10, X10r))
            res["relabel_coord_mismatch"] += X13.coord(X10r)[0] != st10
            # items for (y0, h0)
            items = []
            for sid in sorted(sigs, key=lambda q: (sigs[q]["L"], q)):
                sg = sigs[sid]
                L, code = sg["L"], sg["code"]
                g = phi_inv(sg["phi"], h0)
                kind = None
                if L + min((b for b in range(8) if g in G[(b, code)]), default=99) <= 7:
                    kind = "U7"
                elif L == 2 and g in G[("s6", code)]:
                    kind = "S6"
                if kind is None:
                    continue
                b = min(bb for bb in range(8) if g in G[(bb, code)])
                if b < 5:
                    continue
                items.append((kind, sid, L, code, g, b))
            words = P.load_words({(b, code, g) for _, _, _, code, g, b in items}) if items else {}
            mr = []
            for kind, sid, L, code, g, b in items:
                ws = words.get((b, code, g))
                if ws:
                    mr.append((kind, (sid, L, code, g, [sigs[sid]["u"][0][1]], ws)))
            if h0 not in u7s6:  # a scanned SAFE mask: exactly the scanned word items (build_items, SCAP = WCAP = 4)
                jobs, _ = P.build_items(tag, [h0])
                mr += [("SAFE", it) for it in jobs[0][1]]
            if not mr:
                continue
            best = None
            for kind, it in mr:
                sid, L, code, g, pres, ws = it
                pm = pres[0]
                recs, err, mism = P.mask_records(h0, [it], Xpr)
                if err or mism or not recs:
                    continue
                for rc in recs:
                    _, _, w = rc["w"]
                    Rj = None
                    # explicit variants: v and single inversions of final-syllable moves
                    ax = P.W["axis"][w[-1]]
                    vars_ = [list(w)]
                    j = len(w) - 1
                    while j >= 0 and P.W["axis"][w[j]] == ax:
                        w2 = list(w)
                        w2[j] = P.W["inv27"][w2[j]]
                        vars_.append(w2)
                        j -= 1
                    U = P.U_of(pm)
                    Rj = next(Rr for Rr in rots if EW.start_ok(C.mul(C.mul(Xpr, U), Rr), g, code))
                    for v in vars_:
                        Ev = EW.prod([P.W["el27"][x] for x in v])
                        Yp = C.mul(C.mul(C.mul(Xpr, U), Rj), Ev)
                        rr = next((r for r in rots if E10.e3_key(C.mul(Yp, r)) is not None), None)
                        if rr is None:
                            continue
                        esc = not Tb.in_B16(E10.e3_key(C.mul(Yp, rr)))
                        cand = (not esc, kind != "S6", L + len(v), kind, pm, Rj, v, rr, esc, L)
                        if best is None or cand[:3] < best[:3]:
                            best = cand
            if best is None:
                continue
            _, _, nmov, kind, pm, Rj, v, rr, esc, L = best
            # moves in the X' frame: prefix moves, then R_j-conjugated stage-2 moves; transport to the X10 frame
            gm = [el36[m] for m in pm] + [C.mul(C.mul(Rj, P.W["el27"][x]), C.inv(Rj)) for x in v]
            tm = []
            for gg in gm:
                t_ = C.mul(C.mul(Rinv, C.mul(C.mul(Hi, gg), H)), R)
                mi = idx36.get(tuple(t_))
                if mi is None:
                    res["move_not_obtm"] += 1
                    break
                tm.append(mi)
            if len(tm) != len(gm):
                continue
            full = moves9 + tm
            Y = X10r
            for m in full:
                Y = C.mul(Y, el36[m])
            ks = [(r, E10.e3_key(C.mul(Y, r))) for r in rots]
            ks = [(r, kk) for r, kk in ks if kk is not None]
            if not ks:
                res["geom_not_e3"] += 1
                continue
            st_b16 = {Tb.in_B16(kk) for _, kk in ks}
            res["b16_status_mismatch"] += st_b16 != {not esc}
            Y3 = to3(X10r)
            for m in full:
                Y3 = K3.Cube.mul(Y3, el3[m])
            res["cube3d_state_mismatch"] += Y3 != to3(Y)
            res["cube3d_not_e3"] += KK.key(K3.Cube.mul(Y3, to3(ks[0][0]))) is None
            res["word_kind"][kind] += 1
            res["escape" if esc else "no_escape"] += 1
            res["max_moves_any"] = max(res["max_moves_any"], len(full))
            if esc:
                res["max_moves_escape"] = max(res["max_moves_escape"], len(full))
            done = True
            break
        if not done:
            res["no_word"] += 1
    res["legal_cuts_per_cube"] = sorted(res["legal_cuts_per_cube"])
    cc = res["covered_cuts"]
    res["covered_cuts"] = dict(min=min(cc), median=sorted(cc)[len(cc) // 2], max=max(cc)) if cc else {}
    res["word_kind"] = dict(res["word_kind"])
    res["by_class"] = dict(res["by_class"])
    res["seconds"] = round(time.time() - t0, 1)
    bad = ("start_coord_mismatch", "prefix_coord_mismatch", "transport_coord_mismatch", "closure_violations", "relabel_colour_mismatch",
           "relabel_coord_mismatch", "no_word", "move_not_obtm", "geom_not_e3", "cube3d_state_mismatch", "cube3d_not_e3",
           "b16_status_mismatch", "cube3d_move_table_mismatch")
    res["status"] = "PASS" if (res["cubes"] == n and all(res[k] == 0 for k in bad) and res["legal_cuts_per_cube"] == [1024] and
                               res["escape"] + res["no_escape"] == n and res["max_moves_escape"] <= 17 and res["max_moves_any"] <= 17) else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res))
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit({"verdicts": cmd_verdicts, "replay": cmd_replay}[sys.argv[1]](sys.argv[2:]))
