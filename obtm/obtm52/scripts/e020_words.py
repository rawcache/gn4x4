#!/usr/bin/env python3
"""E020-A word layer over scripts/e019_shift.py (geom elements, e3_key, O(1) shift actions).

    twins  <e019_masks.txt> <e019_verdicts.tsv> <threads> <out.json>
    prep   <tables.txt> <words.txt (build/e020/p2_obtm36 words)> <K> <threads> <out_masks.txt> <out.json> [fsizes.json]
    layer  <good_root> <b> <out_list.txt>
    sample <good_root> <n_per_code_b> <seed> <out_masks_list.txt> <out.json>
    audit  <tables.txt> <words.txt> <n_pairs> <seed> <threads> <out.json>
    selftest <tables.txt> <n_random_cubes> <seed> <out.json>

Words of a mask, base word b (the scanner's word 1):  the p2 end state of a word (C++ SEEDINFO) does not fix the
physical orientation (the p2 centre coordinates are canonical: B against ~A, C against A), so rotations are chosen
physically as in E019.  Anchor: the first rotation r (identity first) and code c' (CODES order) for which
X = Y_ref(c') . (E_0 r)^-1 passes the full stage-2 start check (wing mask M up to complement, A = 0xFF0000, ct0, rl_code,
even wing parity) gives a physical start cube X.  For every word i, r_i = the first rotation (identity first) with
X.E_i.r_i in E3, Y_i = X.E_i.r_i and end_code_i = the code of Y_i.  With h_i = (E_b r_b)^-1 E_i r_i, Y_i = Y_b . h_i
for every X = Y_b . (E_b r_b)^-1, Y_b in the base word's E3 code slice (the E019 scanner domain).  The coordinate action of h_i is e019_shift.action; its bit change dbit_i
is read on a reference Y_ref in E3 of the base word's end code (an exact H3-BFS representative per code), and the
prediction is checked on that reference.  The final syllable of word i = the trailing moves on the axis of its last
move (they commute); each must satisfy r_i^-1 m r_i not in H3 (else the word is not minimal) and gives the flip
g = r_i^-1 m^2 r_i in H3 (Y_i -> Y_i . g, same length).
Flip twins: word j is a twin of word i if (action, dbit) of h_j equals that of h_i . g_S for a nonempty subset S of
the flips of i (g_S the product of the commuting half turns): Y_j = Y_i . g_S is then the same check as a flip of i.
Twin classes are the connected components of this relation; k_eff = number of classes.
The scanner semantics (conjunction over words of Y_i in F_i) make duplicates of one action mergeable (union of flips).
"""
import json
import os
import random
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e019_shift as S  # noqa: E402

C, E10 = S.C, S.E10
A = lambda *p: os.path.join(ROOT, *p)  # noqa: E731
FULL = 0xFFFFFF
CODES = (0, 18, 28, 46, 54, 56)
W = {}


def init36(tables=None):
    if W:
        return W
    g = S.init()
    gt = json.load(open(A("artifacts/E016/geom/geom_tables.json")))
    W["H3P"] = [tuple(x) for x in gt["move_perm"][:20]]
    W["c3idx"] = {tuple(c): i for i, c in enumerate(gt["c3_states"])}
    W["code_of"] = json.load(open(A("artifacts/E019/c3_code.json")))["code_of_c3"]
    # exact H3-BFS representative of every code (Y_ref)
    rep, q, i = {}, [C.identity], 0
    seen = {tuple(C.identity)}
    H3E = [C.parse(n)[0] for n in S.H3N]
    while len(rep) < 6:
        y = q[i]; i += 1
        cd = W["code_of"][W["c3idx"][E10.e3_key(y)[1:]]]
        rep.setdefault(cd, y)
        for m in H3E:
            z = C.mul(y, m)
            if tuple(z) not in seen:
                seen.add(tuple(z)); q.append(z)
    W["yref"] = rep
    if tables:
        names = [l.split()[1] for l in open(tables) if l.startswith("MOVE ")]
        W["names27"] = names
        W["el27"] = [C.parse(n)[0] for n in names]
        W["axis"] = ["U" if n[0] in "UD" else "R" if n[0] in "RL" else "F" for n in names]
        inv = [int(l.split()[4]) for l in open(tables) if l.startswith("MOVE ")]
        W["inv27"] = inv
    W["rotinv"] = [C.inv(r) for r in g["rots"]]
    pw = g["P"].pw
    W["pwinv"] = {v: k for k, v in enumerate(pw)}
    return W


def full_p2(e):
    """physical stage-2 coordinates of cube e in p2 numbering: (wing mask, A, ct, rl, wing parity)"""
    g = S.G
    P, V = g["P"], S.M13.V
    w = V.piece_dest(e, V.WIDX)
    pwinv = W["pwinv"]
    mask = 0
    for y in range(12):
        mask |= 1 << pwinv[w[P.pw[y]]]
    a = ct = rl = 0
    for x in range(24):
        col = C.colour(e[V.CENT[P.pc[x]]])
        a |= (col in "RL") << x
        if x < 16:
            ct |= (col in "UD") << x
        else:
            rl |= (col == "R") << (x - 16)
    return mask, a, ct, rl, V.parity(w)


def start_ok(e, mask, code):
    P = S.G["P"]
    mk, a, ct, rl, par = full_p2(e)
    return (a == 0xFF0000 and min(mk, mk ^ FULL) == mask and P.cn(ct, 16) == P.ct0 and P.cn(rl, 8) == P.rl_of_code[code]
            and par == 0)


def code_of_y(y):
    return W["code_of"][W["c3idx"][E10.e3_key(y)[1:]]]


def prod(els):
    e = C.identity
    for x in els:
        e = C.mul(e, x)
    return e


def akey(h, yref, k0bit):
    """(action, dbit) of h, dbit read on the reference; None if h leaves the coordinate domain"""
    act = S.action(h)
    if act is None:
        return None
    k1 = E10.e3_key(C.mul(yref, h))
    if k1 is None:
        return None
    return (tuple(act[0]), tuple(act[1]), act[2], tuple(act[3]), k1[4] ^ k0bit)


def flips_of(word_names, axis_of, els, r):
    """flip H3 indices of the final syllable, or None if minimality is contradicted"""
    g = S.G
    rinv = C.inv(r)
    ax = axis_of[-1]
    out = []
    j = len(word_names) - 1
    while j >= 0 and axis_of[j] == ax:
        m = els[j]
        if g["h3perm"].get(tuple(C.mul(C.mul(rinv, m), r))) is not None:
            return None
        gi = g["h3perm"].get(tuple(C.mul(C.mul(rinv, C.mul(m, m)), r)))
        if gi is None:
            return None
        out.append(gi)
        j -= 1
    return sorted(set(out))


def subset_products(flips):
    H3P = W["H3P"]
    out = []
    n = len(flips)
    for s in range(1, 1 << n):
        e = C.identity
        for t in range(n):
            if s >> t & 1:
                e = C.mul(e, list(H3P[flips[t]]))
        out.append(e)
    return out


def twin_classes(recs, yref, k0bit):
    """recs: list of dict(h, key, flips); returns class id per word (union-find)"""
    n = len(recs)
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    keyidx = {}
    for i, r in enumerate(recs):
        keyidx.setdefault(r["key"], []).append(i)
    twin_of = [None] * n
    for i, r in enumerate(recs):
        for gS in subset_products(r["flips"]):
            k = akey(C.mul(r["h"], gS), yref, k0bit)
            for j in keyidx.get(k, []):
                if j != i:
                    par[f(j)] = f(i)
                    if twin_of[j] is None and j > i:
                        twin_of[j] = i
    return [f(i) for i in range(n)], twin_of


# ---------------------------------------------------------------- twins on E019's pilot words
def _twins_job(rec):
    init36()
    code, mask, b, k_file, W_file = rec
    g = S.G
    P = g["P"]
    start = (min(mask, mask ^ FULL), P.ct0, P.rl_of_code[code], 0)
    words = S.minimal_words(start, b)
    E1inv = C.inv(S.element(words[0]))
    seen, recs = {}, []
    for w in words:
        wi = S.word_info(w, E1inv)
        if wi is None:
            return dict(code=code, mask=mask, error="word_info")
        key = (tuple(wi["act"][0]), tuple(wi["act"][1]), wi["act"][2], tuple(wi["act"][3]), wi["dbit"], tuple(wi["flips"]))
        if key not in seen:
            seen[key] = len(recs)
            wi["h"] = C.mul(C.mul(E1inv, S.element(w)), g["rots"][wi["r"]])
            recs.append(wi)
    first, rest = recs[0], recs[1:]
    byflip, chosen = {tuple(first["flips"])}, [first]
    for wi in rest:
        if len(chosen) < 16 and tuple(wi["flips"]) not in byflip:
            chosen.append(wi); byflip.add(tuple(wi["flips"]))
    for wi in rest:
        if len(chosen) < 16 and wi not in chosen:
            chosen.append(wi)
    # exact reproduction of E019's chosen words
    rep = [(wi["act"][2], wi["dbit"], list(wi["act"][0]), list(wi["act"][1]), list(wi["act"][3]), wi["flips"]) for wi in chosen]
    same = rep == W_file
    k0bit = E10.e3_key(C.identity)[4]
    for wi in chosen:
        wi["key"] = akey(wi["h"], C.identity, k0bit)
    cls, twin_of = twin_classes(chosen, C.identity, k0bit)
    return dict(code=code, mask=mask, b=b, k=len(chosen), k_file=k_file, reproduced=same, k_eff=len(set(cls)),
                twins=sum(t is not None for t in twin_of))


def read_e019_masks(path):
    out, cur = [], None
    for line in open(path):
        p = line.split()
        if p[0] == "M":
            cur = [int(p[1]), int(p[2]), int(p[3]), int(p[5]), []]
            out.append(cur)
        else:
            fl = [] if p[7] == "-" else [int(x) for x in p[7].split(",")]
            cur[4].append((int(p[1]), int(p[2]), [int(x) for x in p[3].split(",")], [int(x) for x in p[4].split(",")],
                           [int(x) for x in p[5].split(",")], fl))
    return out


def cmd_twins(argv):
    mpath, vpath, th, out = argv[0], argv[1], int(argv[2]), argv[3]
    t0 = time.time()
    masks = read_e019_masks(mpath)
    verd = {}
    for l in open(vpath):
        p = l.split("\t")
        if p[0] == "code":
            continue
        verd[(int(p[0]), int(p[1]), int(p[2]))] = p[5]
    with Pool(th, initializer=init36) as pool:
        res = pool.map(_twins_job, [tuple(m) for m in masks], chunksize=8)
    err = [r for r in res if "error" in r]
    ok = [r for r in res if "error" not in r]
    words = sum(r["k"] for r in ok)
    twins = sum(r["twins"] for r in ok)
    by_keff, by_k = {}, {}
    for r in ok:
        v = verd[(r["code"], r["mask"], r["b"])]
        for dct, kk in ((by_keff, r["k_eff"]), (by_k, r["k"])):
            e = dct.setdefault(kk, [0, 0])
            e[0] += 1; e[1] += v == "SAFE"
    js = dict(masks=len(res), errors=len(err), reproduced_e019_words=sum(r["reproduced"] for r in ok),
              words=words, flip_twin_words=twins, flip_twin_fraction=round(twins / max(words, 1), 4),
              masks_with_twins=sum(r["twins"] > 0 for r in ok),
              mean_k=round(words / max(len(ok), 1), 3), mean_k_eff=round(sum(r["k_eff"] for r in ok) / max(len(ok), 1), 3),
              safe_by_k_eff={str(k): {"masks": v[0], "safe": v[1]} for k, v in sorted(by_keff.items())},
              safe_by_k={str(k): {"masks": v[0], "safe": v[1]} for k, v in sorted(by_k.items())},
              definition=("word j is a flip twin of an earlier chosen word i if (action, dbit) of h_j equals that of "
                          "h_i . g_S for a nonempty subset S of the flips of i; k_eff = number of twin classes"),
              seconds=round(time.time() - t0, 1))
    js["status"] = "PASS" if not err and js["reproduced_e019_words"] == len(res) else "FAIL"
    json.dump(js, open(out, "w"), indent=1)
    print(json.dumps({k: js[k] for k in ("masks", "errors", "reproduced_e019_words", "flip_twin_fraction", "mean_k", "mean_k_eff", "status")}))
    return 0 if js["status"] == "PASS" else 1


# ---------------------------------------------------------------- OBTM27 words -> scanner masks
def read_words(path):
    out, cur = [], None
    for line in open(path):
        p = line.split()
        if p[0] == "M":
            cur = dict(code=int(p[1]), mask=int(p[2]), d=int(p[3]), nwords=int(p[4]), ndistinct=int(p[5]),
                       capped=int(p[6]), words=[])
            out.append(cur)
        else:
            cur["words"].append((int(p[1]), int(p[2]), [int(x) for x in p[3].split(",")]))
    return out


def anchor(m, E0):
    """physical start cube X of the mask: first rotation r (identity first), then first code c', with
    X = Y_ref(c') . (E_0 r)^-1 passing the full stage-2 start check"""
    for r in S.G["rots"]:
        Erinv = C.inv(C.mul(E0, r))
        for c in CODES:
            X = C.mul(W["yref"][c], Erinv)
            if start_ok(X, m["mask"], m["code"]):
                return X
    return None


def mask_words(m):
    """all words of a mask with physical rotation, end code, flips and Y_i of the anchor start; None + reason on error"""
    w36 = W
    if any(k < 0 for _, k, _ in m["words"]):
        return None, "seed_info"
    els_l = [[w36["el27"][x] for x in w] for _, _, w in m["words"]]
    E = [prod(els) for els in els_l]
    X = anchor(m, E[0])
    if X is None:
        return None, "anchor"
    recs = []
    for (_, _, w), els, Ei in zip(m["words"], els_l, E):
        XE = C.mul(X, Ei)
        ri = next((i for i, r in enumerate(S.G["rots"]) if E10.e3_key(C.mul(XE, r)) is not None), None)
        if ri is None:
            return None, "no_rotation"
        r = S.G["rots"][ri]
        fl = flips_of([w36["names27"][x] for x in w], [w36["axis"][x] for x in w], els, r)
        if fl is None or not fl:
            return None, "syllable"
        y = C.mul(XE, r)
        recs.append(dict(w=w, end_code=code_of_y(y), rot=ri, Er=C.mul(Ei, r), flips=fl, y=y))
    return recs, None


def fsize(code, flips):
    """exact per-code |F[code][g]| (results/E020/failure_set_sizes.json); min over the flips as the size proxy of a
    multi-flip word (its exact F is an intersection, far smaller than any single set)"""
    fs = W.get("fsize")
    if not fs:
        return 0
    return min(fs[(code, g)] for g in flips)


def choose(recs, K):
    """base = the word with the smallest F_1: most flips first, then the smallest per-code failure set; merge equal
    actions (union of flips); twin classes; keep up to K"""
    best = min(range(len(recs)), key=lambda i: (-len(recs[i]["flips"]), fsize(recs[i]["end_code"], recs[i]["flips"]), i))
    base = recs[best]
    yref = base["y"]  # Y_b of the anchor start: an E3 state of the base word's end code
    k0bit = E10.e3_key(yref)[4]
    Ebinv = C.inv(base["Er"])
    merged = {}
    order = [best] + [i for i in range(len(recs)) if i != best]
    for i in order:
        r = recs[i]
        h = C.mul(Ebinv, r["Er"])
        key = akey(h, yref, k0bit)
        if key is None:
            return None, "domain"
        pred = S.predict(E10.e3_key(yref), (list(key[0]), list(key[1]), key[2], list(key[3])), key[4])
        if pred != E10.e3_key(C.mul(yref, h)):
            return None, "predict"
        if key in merged:
            merged[key]["flips"] = sorted(set(merged[key]["flips"]) | set(r["flips"]))
            merged[key]["n"] += 1
        else:
            merged[key] = dict(h=h, key=key, flips=list(r["flips"]), w=r["w"], n=1)
    words = list(merged.values())
    cls, twin_of = twin_classes(words, yref, k0bit)
    # representatives: per class the word with most flips (the base word's class keeps the base)
    reps = {}
    for i, c in enumerate(cls):
        if c not in reps or (i == 0) or (reps[c] != 0 and len(words[i]["flips"]) > len(words[reps[c]]["flips"])):
            if c in reps and reps[c] == 0:
                continue
            reps[c] = i
    rep_idx = sorted(reps.values(), key=lambda i: (i != 0, -len(words[i]["flips"]), i))
    chosen = rep_idx[:K]
    # fill with non-representatives that add multi-flip information (multi-move syllables), most flips first
    if len(chosen) < K:
        extra = sorted((i for i in range(len(words)) if i not in reps.values() and len(words[i]["flips"]) >= 2),
                       key=lambda i: (-len(words[i]["flips"]), i))
        chosen += extra[:K - len(chosen)]
    return dict(base_end_code=base["end_code"], words=[words[i] for i in chosen], n_actions=len(words),
                k_eff=len(set(cls)), multi_syllable=sum(len(w["flips"]) >= 2 for w in words)), None


def _prep_job(m):
    if m["d"] < 0:
        return dict(code=m["code"], mask=m["mask"], error="not_found")
    recs, err = mask_words(m)
    if err:
        return dict(code=m["code"], mask=m["mask"], error=err)
    ch, err = choose(recs, W["K"])
    if err:
        return dict(code=m["code"], mask=m["mask"], error=err)
    lines = ["M %d %d %d %d %d" % (m["code"], m["mask"], m["d"], ch["base_end_code"], len(ch["words"]))]
    for w in ch["words"]:
        k = w["key"]
        lines.append("W %d %d %s %s %s %d %s" % (k[2], k[4], ",".join(map(str, k[0])), ",".join(map(str, k[1])),
                                                 ",".join(map(str, k[3])), len(w["flips"]),
                                                 ",".join(map(str, w["flips"])) if w["flips"] else "-"))
    return dict(code=m["code"], mask=m["mask"], d=m["d"], nwords=m["nwords"], ndistinct=m["ndistinct"],
                capped=m["capped"], n_actions=ch["n_actions"], k_eff=ch["k_eff"], k=len(ch["words"]),
                multi_syllable=ch["multi_syllable"], uses_wide_quarter=any(
                    W["names27"][x] in ("Uw", "Uw'", "Fw", "Fw'") for e in m["words"] for x in e[2]),
                text="\n".join(lines))


def _init_prep(tables, K, fsizes=None):
    init36(tables)
    W["K"] = K
    if fsizes:
        d = json.load(open(fsizes))
        ng = len(d["flip_gens"])
        W["fsize"] = {(c, g): d["per_code_sizes"][ci * ng + j] for ci, c in enumerate(CODES) for j, g in enumerate(d["flip_gens"])}


def cmd_prep(argv):
    tables, wpath, K, th, out_txt, out_json = argv[0], argv[1], int(argv[2]), int(argv[3]), argv[4], argv[5]
    fsizes = argv[6] if len(argv) > 6 else None
    t0 = time.time()
    ms = read_words(wpath)
    with Pool(th, initializer=_init_prep, initargs=(tables, K, fsizes)) as pool:
        res = pool.map(_prep_job, ms, chunksize=4)
    err = {}
    for r in res:
        if "error" in r:
            err[r["error"]] = err.get(r["error"], 0) + 1
    ok = [r for r in res if "error" not in r]
    with open(out_txt, "w") as f:
        for r in ok:
            f.write(r["text"] + "\n")
    hist = {}
    for r in ok:
        hist.setdefault(str(r["d"]), {}).setdefault(str(r["k_eff"]), 0)
        hist[str(r["d"])][str(r["k_eff"])] += 1
    js = dict(masks=len(res), ok=len(ok), errors=err, k_eff_hist_by_d=hist, K=K,
              base_rule="most flips, then smallest per-code |F| (%s)" % (fsizes or "no size table: index order"),
              capped=sum(r["capped"] for r in ok), mean_nwords=round(sum(r["nwords"] for r in ok) / max(len(ok), 1), 1),
              mean_actions=round(sum(r["n_actions"] for r in ok) / max(len(ok), 1), 2),
              mean_k_eff=round(sum(r["k_eff"] for r in ok) / max(len(ok), 1), 2),
              masks_with_multi_syllable=sum(r["multi_syllable"] > 0 for r in ok),
              masks_with_wide_quarter_words=sum(r["uses_wide_quarter"] for r in ok),
              per_mask=[{k: r[k] for k in ("code", "mask", "d", "nwords", "ndistinct", "n_actions", "k_eff", "k",
                                           "multi_syllable", "uses_wide_quarter")} for r in ok],
              seconds=round(time.time() - t0, 1))
    js["status"] = "PASS" if not err else "FAIL"
    json.dump(js, open(out_json, "w"))
    print(json.dumps({k: js[k] for k in ("masks", "ok", "errors", "mean_nwords", "mean_actions", "mean_k_eff", "status")}))
    return 0 if not err else 1


# ---------------------------------------------------------------- uniform pilot samples from the OBTM27 Good files
def load_good(root, b, code):
    with open(os.path.join(root, "d%d" % b, "good_masks_code%d.txt" % code)) as f:
        return [int(x, 16) for x in f if not x.startswith("#")]


def cmd_layer(argv):
    """all masks of the exact layer Good_b \\ Good_{b-1} of every code, as "code mask" lines"""
    root, b, out = argv[0], int(argv[1]), argv[2]
    n = {}
    with open(out, "w") as f:
        for code in CODES:
            lay = sorted(set(load_good(root, b, code)) - set(load_good(root, b - 1, code)))
            n[str(code)] = len(lay)
            for m in lay:
                f.write("%d %d\n" % (code, m))
    print(json.dumps(dict(b=b, masks=sum(n.values()), per_code=n)))
    return 0


def cmd_sample(argv):
    root, n, seed, out_txt, out_json = argv[0], int(argv[1]), int(argv[2]), argv[3], argv[4]
    rng = random.Random(seed)
    rows, sizes = [], {}
    for code in CODES:
        g5, g6, g7 = set(load_good(root, 5, code)), set(load_good(root, 6, code)), load_good(root, 7, code)
        p6 = sorted(g6 - g5)
        p7 = sorted(set(g7) - g6)
        sizes[str(code)] = {"good5": len(g5), "good6": len(g6), "good7": len(g7), "exact6": len(p6), "exact7": len(p7)}
        for b, pool in ((6, p6), (7, p7)):
            for m in rng.sample(pool, n):
                rows.append((code, m, b))
    with open(out_txt, "w") as f:
        for code, m, b in rows:
            f.write("%d %d\n" % (code, m))
    json.dump(dict(seed=seed, per_code_b=n, rows=len(rows), sizes=sizes,
                   sample=[list(r) for r in rows]), open(out_json, "w"))
    print(json.dumps(dict(rows=len(rows), sizes=sizes)))
    return 0


# ---------------------------------------------------------------- physical audit of OBTM27 shifts and flips
def _audit_job(args):
    m, seed, npairs = args
    rng = random.Random(seed)
    g = S.G
    P = g["P"]
    res = dict(pairs=0, shift_mismatch=0, flip_checks=0, flip_mismatch=0, domain_exits=0, start_mismatch=0,
               wide_pairs=0, multi_flip_pairs=0, errors=0)
    recs, err = mask_words(m)
    if err or len(recs) < 2:
        res["errors"] += err is not None
        return res
    H3E = [C.parse(n)[0] for n in S.H3N]
    b = 0
    base = recs[b]
    Ebinv = C.inv(base["Er"])
    yref = base["y"]
    k0bit = E10.e3_key(yref)[4]
    for _ in range(npairs):
        i = rng.randrange(1, len(recs))
        wi = recs[i]
        # random Y_b in E3 with the base word's end code
        y = yref
        while True:
            for _ in range(25):
                y = C.mul(y, rng.choice(H3E))
            if W["code_of"][W["c3idx"][E10.e3_key(y)[1:]]] == base["end_code"]:
                break
        X = C.mul(y, Ebinv)
        # full stage-2 start check: wing mask M, A = 0xFF0000, ct0, rl of the code, even wing parity
        if not start_ok(X, m["mask"], m["code"]):
            res["start_mismatch"] += 1
        h = C.mul(Ebinv, wi["Er"])
        key = akey(h, yref, k0bit)
        Yi = C.mul(X, wi["Er"])
        ki = E10.e3_key(Yi)
        if ki is None or key is None:
            res["domain_exits"] += 1
            continue
        pred = S.predict(E10.e3_key(y), (list(key[0]), list(key[1]), key[2], list(key[3])), key[4])
        res["pairs"] += 1
        res["shift_mismatch"] += pred != ki
        names = [W["names27"][x] for x in wi["w"]]
        res["wide_pairs"] += any(n in ("Uw", "Uw'", "Fw", "Fw'") for n in names)
        res["multi_flip_pairs"] += len(wi["flips"]) >= 2
        # flips: invert each move of the final syllable physically; the result must be Y_i . g for a recorded flip g
        ax = W["axis"][wi["w"][-1]]
        j = len(wi["w"]) - 1
        r = S.G["rots"][wi["rot"]]
        while j >= 0 and W["axis"][wi["w"][j]] == ax:
            w2 = list(wi["w"]); w2[j] = W["inv27"][w2[j]]
            Y2 = C.mul(C.mul(X, prod([W["el27"][x] for x in w2])), r)
            k2 = E10.e3_key(Y2)
            res["flip_checks"] += 1
            ok = k2 is not None and any(k2 == E10.e3_key(C.mul(Yi, list(W["H3P"][gg]))) for gg in wi["flips"])
            res["flip_mismatch"] += not ok
            j -= 1
    return res


def _init_audit(tables):
    init36(tables)


def cmd_audit(argv):
    tables, wpath, n, seed, th, out = argv[0], argv[1], int(argv[2]), int(argv[3]), int(argv[4]), argv[5]
    t0 = time.time()
    init36(tables)
    ms = [m for m in read_words(wpath) if m["d"] >= 0 and len(m["words"]) >= 2]
    # prefer masks whose words use wide quarter turns or multi-move syllables: put them first, then the rest
    names = W["names27"]

    def interesting(m):
        return any(names[x] in ("Uw", "Uw'", "Fw", "Fw'") for e in m["words"] for x in e[2])
    rng = random.Random(seed)
    rng.shuffle(ms)
    ms.sort(key=lambda m: not interesting(m))
    per = 4
    jobs = [(m, seed * 1000003 + q, per) for q, m in enumerate(ms[: (n + per - 1) // per])]
    with Pool(th, initializer=_init_audit, initargs=(tables,)) as pool:
        res = pool.map(_audit_job, jobs, chunksize=2)
    tot = {}
    for r in res:
        for k, v in r.items():
            tot[k] = tot.get(k, 0) + v
    tot["masks"] = len(jobs)
    tot["seconds"] = round(time.time() - t0, 1)
    tot["status"] = "PASS" if (tot.get("shift_mismatch", 0) == 0 and tot.get("flip_mismatch", 0) == 0 and
                               tot.get("domain_exits", 0) == 0 and tot.get("start_mismatch", 0) == 0 and
                               tot.get("errors", 0) == 0 and tot.get("pairs", 0) >= n) else "FAIL"
    json.dump(tot, open(out, "w"), indent=1)
    print(json.dumps(tot))
    return 0 if tot["status"] == "PASS" else 1


# ---------------------------------------------------------------- self-test of the physical stage-2 coordinates
def cmd_selftest(argv):
    """full_p2 against the p2 move tables (raw masks, no canonicalisation) on random cubes, and start_ok on Y_ref"""
    tables, n, seed, out = argv[0], int(argv[1]), int(argv[2]), argv[3]
    init36(tables)
    V = S.M13.V
    P = S.G["P"]
    mv = []
    for l in open(tables):
        if l.startswith("MOVE "):
            t = l.split()
            mv.append((int(t[3]), [int(x) for x in t[5].split(",")], [int(x) for x in t[6].split(",")]))

    def raw(e):
        w = V.piece_dest(e, V.WIDX)
        mk = sum(1 << W["pwinv"][w[P.pw[y]]] for y in range(12))
        a = ud = rr = 0
        for x in range(24):
            col = C.colour(e[V.CENT[P.pc[x]]])
            a |= (col in "RL") << x
            ud |= (col in "UD") << x
            rr |= (col == "R") << x
        return mk, a, ud, rr, V.parity(w)

    def mp(d, x):
        return sum(1 << d[i] for i in range(24) if x >> i & 1)
    rng = random.Random(seed)
    bad = checks = 0
    for _ in range(n):
        e = C.identity
        for _ in range(30):
            e = C.mul(e, W["el27"][rng.randrange(27)])
        st = raw(e)
        for m in range(27):
            par, cd, wd = mv[m]
            want = (mp(wd, st[0]), mp(cd, st[1]), mp(cd, st[2]), mp(cd, st[3]), st[4] ^ par)
            checks += 1
            bad += raw(C.mul(e, W["el27"][m])) != want
    ident = full_p2(C.identity)
    yref_ok = {str(c): start_ok(W["yref"][c], 0xFFF, c) for c in CODES}
    res = dict(random_cubes=n, move_checks=checks, mismatches=bad, identity=list(ident), yref_start_ok=yref_ok,
               identity_is_code0_seed=start_ok(C.identity, 0xFFF, 0))
    res["status"] = "PASS" if bad == 0 and all(yref_ok.values()) and res["identity_is_code0_seed"] else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res))
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    cmd = sys.argv[1]
    sys.exit({"twins": cmd_twins, "prep": cmd_prep, "sample": cmd_sample, "audit": cmd_audit, "layer": cmd_layer,
                     "selftest": cmd_selftest}[cmd](sys.argv[2:]))
