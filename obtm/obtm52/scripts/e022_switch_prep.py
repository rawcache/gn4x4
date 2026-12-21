#!/usr/bin/env python3
"""E022-B prep: switch records for every mask of Good_<=7^OBTM36(c) and scanner records for the exact layer 7.

    e022_switch_prep.py masks <out_masks.txt>     every mask of Good_<=7 once, "code mask" (decimal); the good36 files
                                                  d<t> are cumulative (Good_<=t), so layer 7 = d7 minus d6
    e022_switch_prep.py prep  <words.txt> <threads> <switch.txt> <scan.txt> <out.json> [<stride> [<scan_layer> [only]]]
        (E022-C: scan_layer 6 with "only" writes switch and scanner records for the exact layer 6 alone)

Frame.  Every anchor (the physical start cube X of a mask, scripts/e020_words.anchor) is taken in ONE centre frame F0:
besides the stage-2 start check, the U/D-colour slot set of X must be the literal canonical pattern ct0 (start_ok
accepts its complement too).  Every start cube X with the mask's p2 state and U/D colours on the ct0 slots then has
X . H(M) in E3 for H(M) = E_b r_b (E_b the base word, r_b its physical rotation on the anchor), and the E3 states of the
base word's end-code slice correspond bijectively to these X.  Since relabelling identical wings and the R/L or U/D
splits inside an axis do not change the centre frame, two cuts M1, M2 of one physical cube X share the frame, and
Y_2 = relabel(Y_1 . h) with h = H(M1)^-1 H(M2) (SwitchShift, audited in results/E022/switch_shift_audit.json).

Base word = E020 rule (most flips, then smallest per-code |F|, then index); for layer-7 masks the scanner record is
E020's choose() with K = 16 from the same anchor (so its word 1 is this base word).

switch.txt:  "#P2POS w_0 .. w_23": wing index (below) of the geom position of each p2 slot;
             "S code mask d end_code nflips flips srcW srcC kpar" per mask, with H = H(M):
             wing index 2e = LOW position of edge e (scripts/e010_geomcheck EDGES / LOWBYEDGE), 2e+1 = its partner;
             centre index 8 * axis + CRANK;  srcW[i] / srcC[i] = index of the position whose cubie H moves to position
             i;  kpar = parity of H on the 8 corner positions.
scan.txt:    fast_safegood format, "M code mask 7 base_end_code k k_eff" + k "W ..." lines (layer 7 only)."""
import json
import os
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src", "geometry"))
import e021_depth_prep as P  # noqa: E402

EW, C, E10, S = P.EW, P.C, P.E10, P.S
A = P.A
CODES = EW.CODES
K = 16
G = {}


def init():
    if G:
        return
    EW._init_prep(P.TABLES, K, P.FSIZES)
    G["P2"] = S.G["P"]
    widx = []
    for ed in E10.EDGES:
        widx += [E10.LOWBYEDGE[ed], E10.HIGHBYEDGE[ed]]
    G["WI"] = {p: i for i, p in enumerate(widx)}
    G["CI"] = {p: 8 * E10.axis_of_pos(p) + E10.CRANK[p] for p in E10.CPOS}
    G["KL"] = sorted(E10.KPOS)
    V = S.M13.V
    posV = {v: p for p, v in V.WIDX.items()}
    G["P2POS"] = [G["WI"][posV[G["P2"].pw[s]]] for s in range(24)]


def anchor_f0(m, E0):
    P2 = G["P2"]
    for r in S.G["rots"]:
        Erinv = C.inv(C.mul(E0, r))
        for c in CODES:
            X = C.mul(EW.W["yref"][c], Erinv)
            if EW.start_ok(X, m["mask"], m["code"]) and EW.full_p2(X)[2] == P2.ct0:
                return X
    return None


def mask_words_f0(m):
    W = EW.W
    if any(k < 0 for _, k, _ in m["words"]):
        return None, "seed_info"
    els_l = [[W["el27"][x] for x in w] for _, _, w in m["words"]]
    E = [EW.prod(els) for els in els_l]
    X = anchor_f0(m, E[0])
    if X is None:
        return None, "anchor_f0"
    recs = []
    for (_, _, w), els, Ei in zip(m["words"], els_l, E):
        XE = C.mul(X, Ei)
        ri = next((i for i, r in enumerate(S.G["rots"]) if E10.e3_key(C.mul(XE, r)) is not None), None)
        if ri is None:
            return None, "no_rotation"
        r = S.G["rots"][ri]
        fl = EW.flips_of([W["names27"][x] for x in w], [W["axis"][x] for x in w], els, r)
        if fl is None or not fl:
            return None, "syllable"
        y = C.mul(XE, r)
        recs.append(dict(w=w, end_code=EW.code_of_y(y), rot=ri, Er=C.mul(Ei, r), flips=fl, y=y))
    return recs, None


def src_maps(H):
    wp, kp = {}, {}
    sw, sc = [0] * 24, [0] * 24
    for p in E10.WPOS:
        sw[G["WI"][p]] = G["WI"][C.slots[H[C.piece_slots[p][0]]][0]]
    for p in E10.CPOS:
        sc[G["CI"][p]] = G["CI"][C.slots[H[C.piece_slots[p][0]]][0]]
    kl = G["KL"]
    kp = [kl.index(C.slots[H[C.piece_slots[p][0]]][0]) for p in kl]
    return sw, sc, E10.perm_parity(kp)


def job(m):
    init()
    if m["d"] < 0:
        return dict(code=m["code"], mask=m["mask"], error="not_found")
    if m["d"] == 0:  # the stage-2 target mask itself: empty word, no flips; not used as a switch target
        return dict(code=m["code"], mask=m["mask"], skip="d0")
    recs, err = mask_words_f0(m)
    if err:
        return dict(code=m["code"], mask=m["mask"], error=err)
    bi = min(range(len(recs)), key=lambda i: (-len(recs[i]["flips"]), EW.fsize(recs[i]["end_code"], recs[i]["flips"]), i))
    b = recs[bi]
    sw, sc, kpar = src_maps(b["Er"])
    if sorted(sw) != list(range(24)) or sorted(sc) != list(range(24)):
        return dict(code=m["code"], mask=m["mask"], error="srcmap")
    out = dict(code=m["code"], mask=m["mask"], d=m["d"],
               sw="S %d %d %d %d %d %s %s %s %d" % (m["code"], m["mask"], m["d"], b["end_code"], len(b["flips"]),
                                                   ",".join(map(str, b["flips"])), ",".join(map(str, sw)),
                                                   ",".join(map(str, sc)), kpar))
    if m["d"] == m.get("scan_layer", 7):
        ch, err = EW.choose(recs, K)
        if err:
            return dict(code=m["code"], mask=m["mask"], error=err)
        if ch["base_end_code"] != b["end_code"] or not set(b["flips"]) <= set(ch["words"][0]["flips"]):
            return dict(code=m["code"], mask=m["mask"], error="base_mismatch")
        lines = ["M %d %d %d %d %d %d" % (m["code"], m["mask"], m["d"], ch["base_end_code"], len(ch["words"]), ch["k_eff"])]
        for w in ch["words"]:
            k = w["key"]
            lines.append("W %d %d %s %s %s %d %s" % (k[2], k[4], ",".join(map(str, k[0])), ",".join(map(str, k[1])),
                                                     ",".join(map(str, k[3])), len(w["flips"]),
                                                     ",".join(map(str, w["flips"]))))
        out["scan"] = "\n".join(lines)
        out["k_eff"] = ch["k_eff"]
    return out


def cmd_masks(a):
    out = a[0]
    n, per = 0, {}
    with open(out, "w") as f:
        for c in CODES:
            seen = set()
            for d in range(8):  # the good36 files are cumulative (d<t> = Good_<=t); each mask once, at its exact layer
                for l in open(A("artifacts/E020/good36/d%d/good_masks_code%d.txt" % (d, c))):
                    if l[0] != "#" and int(l, 16) not in seen:
                        seen.add(int(l, 16))
                        f.write("%d %d\n" % (c, int(l, 16)))
                        per.setdefault(str(c), [0] * 8)[d] += 1
                        n += 1
    print(json.dumps(dict(masks=n, per_code_layer=per)))
    return 0


def iter_words(path, stride=1, scan_layer=7, only=False):
    """stream e020_words.read_words records (every stride-th mask; only=True keeps masks of layer scan_layer)"""
    for r in _iter_words(path, stride):
        if only and r["d"] != scan_layer:
            continue
        r["scan_layer"] = scan_layer
        yield r


def _iter_words(path, stride=1):
    cur, n = None, 0
    for line in open(path):
        p = line.split()
        if p[0] == "M":
            if cur is not None and n % stride == 0:
                yield cur
            n += 1 if cur is not None else 0
            cur = dict(code=int(p[1]), mask=int(p[2]), d=int(p[3]), nwords=int(p[4]), ndistinct=int(p[5]),
                       capped=int(p[6]), words=[])
        else:
            cur["words"].append((int(p[1]), int(p[2]), [int(x) for x in p[3].split(",")]))
    if cur is not None and n % stride == 0:
        yield cur


def chunks(it, n):
    buf = []
    for x in it:
        buf.append(x)
        if len(buf) == n:
            yield buf
            buf = []
    if buf:
        yield buf


def cmd_prep(a):
    wpath, th, sw_out, sc_out, js_out = a[0], int(a[1]), a[2], a[3], a[4]
    stride = int(a[5]) if len(a) > 5 else 1
    scan_layer = int(a[6]) if len(a) > 6 else 7
    only = len(a) > 7 and a[7] == "only"
    t0 = time.time()
    init()
    err, hist, per, nres, nok, nskip = {}, {}, {}, 0, 0, 0
    with Pool(th, initializer=init) as pool, open(sw_out, "w") as fw, open(sc_out, "w") as fs:
        fw.write("#P2POS " + " ".join(map(str, G["P2POS"])) + "\n")
        for ch in chunks(iter_words(wpath, stride, scan_layer, only), 20000):
            for r in pool.imap(job, ch, chunksize=16):
                nres += 1
                if "error" in r:
                    err[r["error"]] = err.get(r["error"], 0) + 1
                    continue
                if "skip" in r:
                    nskip += 1
                    continue
                nok += 1
                fw.write(r["sw"] + "\n")
                per.setdefault(str(r["code"]), [0] * 8)[r["d"]] += 1
                if "scan" in r:
                    fs.write(r["scan"] + "\n")
                    hist.setdefault(str(r["code"]), {}).setdefault(str(r["k_eff"]), 0)
                    hist[str(r["code"])][str(r["k_eff"])] += 1
            print("progress %d masks %.0fs" % (nres, time.time() - t0), file=sys.stderr, flush=True)
    js = dict(tool="e022_switch_prep", masks=nres, ok=nok, skipped_d0=nskip, errors=err, stride=stride, per_code_layer=per,
              layer7_k_eff_hist=hist, scan_layer=scan_layer, only_scan_layer=only, K=K, frame="F0: U/D colours on the literal ct0 slots",
              seconds=round(time.time() - t0, 1))
    js["status"] = "PASS" if not err else "FAIL"
    json.dump(js, open(js_out, "w"), indent=1)
    print(json.dumps({k: js[k] for k in ("masks", "ok", "errors", "status", "seconds")}))
    return 0 if not err else 1



# ---------------------------------------------------------------- the SwitchShift on record encodings (mirror of C++)
def parse_srec(line):
    p = line.split()
    return dict(code=int(p[1]), mask=int(p[2]), d=int(p[3]), end_code=int(p[4]),
                flips=[int(x) for x in p[6].split(",")], sw=[int(x) for x in p[7].split(",")],
                sc=[int(x) for x in p[8].split(",")], kpar=int(p[9]))


def parity(seq):
    return E10.perm_parity(list(seq))


def predict_idx(key1, r1, r2):
    """geom e3_key of Y_2 from the geom e3_key of Y_1 = X . H(M1) and the records of M1, M2 (h = H1^-1 H2):
    src_h = dst_H1 o src_H2; LOW_j of Y_2 takes its cubie from s = src_h(2j): s = 2i (LOW of edge i) -> alpha(j) = i,
    Y_1 partner 2 pi1[i] + 1; s = 2e + 1 (HIGH of edge e) -> alpha(j) = pi1^-1(e), partner 2 alpha(j); the partner's
    image dst_h(partner) must be a HIGH slot 2t + 1 and pi2[j] = t.  bit2 = bit1 ^ kpar1 ^ kpar2 ^ par(alpha).
    Centre bit (8 a + r) of Y_2 = bit src_h(8 a + r) of Y_1 (same axis), then the K4 normal form.  None = domain exit."""
    pi1, ud, fb, rl, bit1 = key1
    dW1 = [0] * 24
    dC1 = [0] * 24
    for i in range(24):
        dW1[r1["sw"][i]] = i
        dC1[r1["sc"][i]] = i
    dW2 = [0] * 24
    for i in range(24):
        dW2[r2["sw"][i]] = i
    srcW = [dW1[r2["sw"][p]] for p in range(24)]
    srcC = [dC1[r2["sc"][p]] for p in range(24)]
    inv1 = [0] * 12
    for i, e in enumerate(pi1):
        inv1[e] = i
    alpha, pi2 = [], []
    for j in range(12):
        s_ = srcW[2 * j]
        if s_ % 2 == 0:
            i = s_ // 2
            part = 2 * pi1[i] + 1
        else:
            i = inv1[s_ // 2]
            part = 2 * i
        alpha.append(i)
        t = dW2[r1["sw"][part]]  # dst_h(part) = dst_H2(src_H1(part))
        if t % 2 == 0:
            return None
        pi2.append(t // 2)
    raw = rl | ud << 8 | fb << 16
    out = 0
    for p in range(24):
        if srcC[p] // 8 != p // 8:
            return None
        out |= (raw >> srcC[p] & 1) << p
    rl2, ud2, fb2 = out & 255, out >> 8 & 255, out >> 16 & 255
    a_, b_ = not (ud2 & 1), not (fb2 & 1)
    if a_:
        ud2 ^= 0xFF
    if b_:
        fb2 ^= 0xFF
    if a_ ^ b_:
        rl2 ^= 0xFF
    return (tuple(pi2), ud2, fb2, rl2, bit1 ^ r1["kpar"] ^ r2["kpar"] ^ parity(alpha))


def cmd_selftest(a):
    """A2 cases (physical cubes, two legal cuts in Good_<=7): records from job() on the A2 words; check that
    X_i . H(M_i) is in E3 (geom) for the relabelled start cubes and that predict_idx gives the geom key of Y_2."""
    import e022_switch_audit as AU
    cpath, wpath, out = a[0], a[1], a[2]
    init()
    AU.init()
    cases = json.load(open(cpath))["cases"]
    words = {(m["code"], m["mask"]): m for m in EW.read_words(wpath)}
    res = dict(cases=0, h_not_e3=0, predict_mismatch=0, end_code_mismatch=0, ok=0, d0_skipped=0)
    for cs in cases:
        recs = {}
        for m in (cs["m1"], cs["m2"]):
            r = job(words[(cs["code"], m)])
            if "skip" in r:
                break
            recs[m] = parse_srec(r["sw"])
        if len(recs) < 2:
            res["d0_skipped"] += 1
            continue
        res["cases"] += 1
        X, _ = AU.make_cube(cs["code"], cs["cube_seed"])
        _, lab, pairs, _ = AU.pairs_and_cuts(X)
        X1, X2 = AU.relabel(X, lab, pairs, cs["s1"]), AU.relabel(X, lab, pairs, cs["s2"])
        # rebuild H(M) = E_b r_b exactly as job() does (the record keeps only its position maps)
        ks = []
        for Xi, m in ((X1, cs["m1"]), (X2, cs["m2"])):
            recs_w, _ = mask_words_f0(words[(cs["code"], m)])
            bi = min(range(len(recs_w)), key=lambda i: (-len(recs_w[i]["flips"]),
                                                       EW.fsize(recs_w[i]["end_code"], recs_w[i]["flips"]), i))
            y = C.mul(Xi, recs_w[bi]["Er"])
            k = E10.e3_key(y)
            ks.append(k)
            if k is None:
                res["h_not_e3"] += 1
            elif EW.code_of_y(y) != recs[m]["end_code"]:
                res["end_code_mismatch"] += 1
        if None in ks:
            continue
        pr = predict_idx(ks[0], recs[cs["m1"]], recs[cs["m2"]])
        if pr != ks[1]:
            res["predict_mismatch"] += 1
        else:
            res["ok"] += 1
    res["status"] = "PASS" if res["ok"] == res["cases"] > 0 and not res["h_not_e3"] else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res))
    return 0 if res["status"] == "PASS" else 1

if __name__ == "__main__":
    sys.exit({"masks": cmd_masks, "prep": cmd_prep, "selftest": cmd_selftest}[sys.argv[1]](sys.argv[2:]))
