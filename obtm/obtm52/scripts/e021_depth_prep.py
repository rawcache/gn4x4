#!/usr/bin/env python3
"""E021 SafeU word layer at OBTM phase-1 depth 1 and 2 (over scripts/e020_words.py and scripts/e013_phys_verify.py).

    select <tag> <order> <batch> <out_prefix>          ordered candidate batches of U^(8) \\ U^(7,S6) (one mask per line)
    prep   <tag> <masks.txt> <threads> <out_masks.txt> <out.json>     fast_safegood input for the listed masks
    audit  <tag> <n_masks> <pairs_per_mask> <seed> <threads> <out.json>  random-start shift/flip/domain audit
    merge  <tag> <out_dir> <out.json> <verdicts.tsv> [...]    family U^(7,S6) u SAFE (bt7_pc / indep_pc2_fast format)
    optimistic <tag> <out_dir> <out.json> <verdicts.tsv> [...]  U^(8) minus UNSAFE so far (failure test, not a certificate)

Inputs: results/E021/depth12_words_run.json (class representative y0 = r54 (a, b, c, parity)), artifacts/E021/dw/
sigs_<tag>.txt (prefix signatures (L, code, phi) and their prefix words u, r54 OBTM move indices), artifacts/E021/dw/
cand_<tag>.bin (records (M, sid, g): mask g of the exact layer Good_{8-L}(code) \\ Good_{7-L} with M = canon(phi(g)), M not
in U^(7)), artifacts/E021/dw/fam/<tag>_U7S6 (U^(7) u inherited 2+SafeGood_6: already certified, never rescanned),
artifacts/E021/tmp/w/layer<b>_words.txt (build/e020/p2_obtm36 words: every minimal stage-2 word of each layer mask).

Words of a mask M at the representative y0 are 8-words u.v: u a prefix of length L to a literal target t (code c),
v a minimal stage-2 word (length 8 - L) of the code-frame mask g = phi_u^-1(M) at c.  Physical anchor (no frame
conventions assumed, everything checked on geom): T = the E020 anchor of (c_b, g_b) for the first item (start check
passed), then the first rotation R with X = T R^-1 U_b^-1 having r54 coordinate canon(y0) and row-frame mask M
(TPR slots of the wings with home index < 12, up to complement).  For every item (prefix u, mask g, code c):
Z = X U, R_j = the first rotation with Z R_j passing the full E020 stage-2 start check (mask g, code c, A, ct0, rl,
even wing parity); a missing R_j is a prefix mismatch (counted, must be 0).  Word element E = U R_j E_v, r_i = the first
rotation with X E r_i in E3, flips from v's final syllable (E020 flips_of), Y_i = X E r_i.  Twin merging, base choice
and the K = 16 cap are E020's choose(); the scanner semantics (F_i, SAFE iff no Y_1 in F_1 has Y_1 h_i in F_i for all
i >= 2) are unchanged, and SAFE certifies: every cube at y0 with mask M has an 8-move word to E3 escaping B16.
Caps per mask (recorded): items (prefix signatures) <= SCAP, ordered L = 1, 2, 3 then sid; one prefix word per signature;
<= WCAP minimal words v per (c, g).  Caps only drop words, so SAFE stays a certificate (UNSAFE = not certified).
"""
import json
import os
import random
import struct
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src", "geometry"))
import e020_words as EW  # noqa: E402
import e013_phys_verify as PV  # noqa: E402

S, C, E10, W = EW.S, EW.C, EW.E10, EW.W
FULL = 0xFFFFFF
A = lambda *p: os.path.join(ROOT, *p)  # noqa: E731
TABLES = A("artifacts/E020/p2_tables.txt")
FSIZES = A("results/E020/failure_set_sizes.json")
DW = os.environ.get("E21_DW") or A("artifacts/E021/dw")
WDIR = A("artifacts/E021/tmp/w")
K = 16
SCAP = int(os.environ.get("E21_SCAP", "12"))
WCAP = int(os.environ.get("E21_WCAP", "6"))
G = {}


def canon_state(st):
    a, b, c, p = st
    out = FULL ^ a
    return (a, min(b, out ^ b), min(c, a ^ c), p)


def class_info(tag):
    d = json.load(open(A("results/E021/depth12_words_run.json")))
    c = next(x for x in d["classes"] if x["tag"] == tag)
    return c


def read_sigs(tag):
    sigs = {}
    cur = None
    for l in open(os.path.join(DW, "sigs_%s.txt" % tag)):
        p = l.split()
        if not p or p[0] == "#":
            continue
        if p[0] == "S":
            cur = dict(sid=int(p[1]), L=int(p[2]), code=int(p[3]), b=int(p[4]), phi=[int(x) for x in p[5].split(",")], u=[])
            sigs[cur["sid"]] = cur
        else:
            cur["u"].append((int(p[1]), [int(x) for x in p[2].split(",")]))
    return sigs


def read_cand(tag):
    """dict M -> list of (sid, g) (sorted by sid)"""
    out = {}
    with open(os.path.join(DW, "cand_%s.bin" % tag), "rb") as f:
        data = f.read()
    for M, sid, _, g in struct.iter_unpack("<IHHI", data):
        out.setdefault(M, []).append((sid, g))
    return out


def read_family(path):
    s = set()
    for l in open(path):
        if l and l[0] != "#":
            s.add(int(l, 16))
    return s


def load_words(keys):
    """keys: set of (b, code, g) -> dict (b, code, g) -> list of move lists"""
    out = {}
    for b in sorted({k[0] for k in keys}):
        for l in open(os.path.join(WDIR, "layer%d_words.txt" % b)):
            if l[0] == "M":
                p = l.split()
                key = (b, int(p[1]), int(p[2]))
                cur = out.setdefault(key, []) if key in keys else None
                if cur is not None:
                    require(int(p[3]) == b, "word depth")
            elif cur is not None:
                cur.append([int(x) for x in l.split()[3].split(",")])
    return out


def require(c, msg):
    if not c:
        raise RuntimeError(msg)


def _init(tag):
    EW._init_prep(TABLES, K, FSIZES)
    G["X13"] = PV.Ctx(A("results/E013/sym_tables.txt"), A("results/E007/verify/geomcheck.json"))
    r54 = json.load(open(A("artifacts/E012/r54_moves.json")))
    G["el36"] = [C.parse(m["name"])[0] for m in r54["obtm"]]
    G["rots"] = S.G["rots"]
    G["rinv"] = [C.inv(r) for r in G["rots"]]
    ci = class_info(tag)
    G["y0c"] = canon_state(tuple(ci["y0"]))
    G["code"] = 100 * ci["depth"] + int(tag.split("_z")[1])
    G["Ucache"] = {}


def U_of(moves):
    key = tuple(moves)
    u = G["Ucache"].get(key)
    if u is None:
        u = EW.prod([G["el36"][m] for m in moves])
        G["Ucache"][key] = u
    return u


def rowmask(lab):
    h = 0
    for i in range(24):
        if lab[i] < 12:
            h |= 1 << i
    return min(h, h ^ FULL)


def anchor_at_y0(M, item):
    _, L, code, g, pres, words = item
    E0 = EW.prod([W["el27"][x] for x in words[0]])
    T = EW.anchor(dict(mask=g, code=code), E0)
    if T is None:
        return None, "anchor"
    Uinv = C.inv(U_of(pres[0]))
    for Ri in G["rinv"]:
        X = C.mul(C.mul(T, Ri), Uinv)
        st, lab = G["X13"].coord(X)
        if st == G["y0c"] and rowmask(lab) == M:
            return X, None
    return None, "anchor_frame"


def mask_records(M, items, X):
    rots = G["rots"]
    recs, mism, used = [], 0, 0
    for sid, L, code, g, pres, words in items:
        for pm in pres:
            U = U_of(pm)
            Z = C.mul(X, U)
            Rj = next((R for R in rots if EW.start_ok(C.mul(Z, R), g, code)), None)
            if Rj is None:
                mism += 1
                continue
            used += 1
            UR = C.mul(U, Rj)
            for w in words:
                els = [W["el27"][x] for x in w]
                E = C.mul(UR, EW.prod(els))
                XE = C.mul(X, E)
                ri = next((i for i, r in enumerate(rots) if E10.e3_key(C.mul(XE, r)) is not None), None)
                if ri is None:
                    return None, "no_rotation", mism
                r = rots[ri]
                fl = EW.flips_of([W["names27"][x] for x in w], [W["axis"][x] for x in w], els, r)
                if not fl:
                    return None, "syllable", mism
                y = C.mul(XE, r)
                recs.append(dict(w=(sid, tuple(pm), tuple(w)), end_code=EW.code_of_y(y), rot=ri, Er=C.mul(E, r), flips=fl,
                                 y=y, L=L))
    return recs, None, mism


def _prep_job(args):
    M, items, ntg = args
    X, err = anchor_at_y0(M, items[0])
    if err:
        return dict(mask=M, error=err)
    recs, err, mism = mask_records(M, items, X)
    if err:
        return dict(mask=M, error=err, prefix_mismatch=mism)
    if mism:
        return dict(mask=M, error="prefix_mismatch", prefix_mismatch=mism)
    ch, err = EW.choose(recs, K)
    if err:
        return dict(mask=M, error=err)
    lines = ["M %d %d %d %d %d" % (G["code"], M, 8, ch["base_end_code"], len(ch["words"]))]
    for w in ch["words"]:
        k = w["key"]
        lines.append("W %d %d %s %s %s %d %s" % (k[2], k[4], ",".join(map(str, k[0])), ",".join(map(str, k[1])),
                                                 ",".join(map(str, k[3])), len(w["flips"]),
                                                 ",".join(map(str, w["flips"])) if w["flips"] else "-"))
    return dict(mask=M, items=len(items), targets=ntg, words=len(recs), n_actions=ch["n_actions"],
                k_eff=ch["k_eff"], k=len(ch["words"]), Ls=sorted({it[1] for it in items}), text="\n".join(lines))


def build_items(tag, masks):
    sigs = read_sigs(tag)
    cand = read_cand(tag)
    ci = class_info(tag)
    budget = 8
    plan, keys = [], set()
    for M in masks:
        rs = cand[M]
        its = sorted(((sigs[sid]["L"], sid, g) for sid, g in rs))[:SCAP]
        lst = []
        for L, sid, g in its:
            b = budget - L
            keys.add((b, sigs[sid]["code"], g))
            lst.append((sid, L, sigs[sid]["code"], g, [sigs[sid]["u"][0][1]], b, sigs[sid]["u"][0][0]))
        plan.append((M, lst))
    words = load_words(keys)
    jobs = []
    for M, lst in plan:
        items = []
        for sid, L, code, g, pres, b, t in lst:
            ws = words.get((b, code, g))
            require(ws, "missing words for %s" % ((b, code, g),))
            items.append((sid, L, code, g, pres, ws[:WCAP]))
        jobs.append((M, items, len({x[6] for x in lst})))
    return jobs, ci


def cmd_select(argv):
    tag, order, batch, prefix = argv[0], argv[1], int(argv[2]), argv[3]
    cand = read_cand(tag)
    inh = read_family(os.path.join(DW, "fam", "%s_U7S6" % tag, "good_masks_code0.txt"))
    ms = [M for M in cand if M not in inh]
    if order == "mult":
        ms.sort(key=lambda M: (-len(cand[M]), M))
    elif order.startswith("sample:"):
        _, n, seed = order.split(":")
        ms.sort()
        random.Random(int(seed)).shuffle(ms)
        ms = ms[:int(n)]
    else:
        raise SystemExit("order")
    nb = 0
    for i in range(0, len(ms), batch):
        with open("%s_%03d.txt" % (prefix, nb), "w") as f:
            f.write("\n".join(str(M) for M in ms[i:i + batch]) + "\n")
        nb += 1
    info = dict(tag=tag, order=order, candidates=len(cand), inherited_excluded=len(cand) - len([M for M in cand if M not in inh]),
                selected=len(ms), batches=nb, batch=batch)
    print(json.dumps(info))
    json.dump(info, open(prefix + "_select.json", "w"))
    return 0


def cmd_prep(argv):
    tag, mpath, th, out_txt, out_json = argv[0], argv[1], int(argv[2]), argv[3], argv[4]
    t0 = time.time()
    masks = [int(l) for l in open(mpath) if l.strip()]
    jobs, ci = build_items(tag, masks)
    t1 = time.time()
    with Pool(th, initializer=_init, initargs=(tag,)) as pool:
        res = pool.map(_prep_job, jobs, chunksize=8)
    err = {}
    for r in res:
        if "error" in r:
            err[r["error"]] = err.get(r["error"], 0) + 1
    ok = [r for r in res if "error" not in r]
    with open(out_txt, "w") as f:
        for r in ok:
            f.write(r["text"] + "\n")
    hk = {}
    for r in ok:
        hk[str(r["k_eff"])] = hk.get(str(r["k_eff"]), 0) + 1
    js = dict(tag=tag, masks=len(res), ok=len(ok), errors=err, K=K, SCAP=SCAP, WCAP=WCAP, k_eff_hist=hk,
              mean_items=round(sum(r["items"] for r in ok) / max(len(ok), 1), 2),
              mean_words=round(sum(r["words"] for r in ok) / max(len(ok), 1), 2),
              mean_k_eff=round(sum(r["k_eff"] for r in ok) / max(len(ok), 1), 3),
              multi_target=sum(r["targets"] > 1 for r in ok),
              per_mask=[[r["mask"], r["k_eff"], r["k"], r["items"]] for r in ok],
              load_s=round(t1 - t0, 1), seconds=round(time.time() - t0, 1))
    js["status"] = "PASS" if not err else "FAIL"
    json.dump(js, open(out_json, "w"))
    print(json.dumps({k: js[k] for k in ("tag", "masks", "ok", "errors", "mean_items", "mean_words", "mean_k_eff", "multi_target",
                                         "seconds", "status")}))
    return 0 if not err else 1


def _audit_job(args):
    M, items, seed, npairs = args
    rng = random.Random(seed)
    res = dict(pairs=0, shift_mismatch=0, flip_checks=0, flip_mismatch=0, domain_exits=0, start_mismatch=0,
               prefix_mismatch=0, multi_target_pairs=0, errors=0)
    X, err = anchor_at_y0(M, items[0])
    if err:
        res["errors"] += 1
        return res
    recs, err, mism = mask_records(M, items, X)
    res["prefix_mismatch"] += mism
    if err or len(recs) < 2:
        res["errors"] += err is not None
        return res
    H3E = [C.parse(n)[0] for n in S.H3N]
    base = recs[0]
    Ebinv = C.inv(base["Er"])
    yref = base["y"]
    k0bit = E10.e3_key(yref)[4]
    for _ in range(npairs):
        i = rng.randrange(1, len(recs))
        wi = recs[i]
        y = yref
        while True:
            for _ in range(25):
                y = C.mul(y, rng.choice(H3E))
            if EW.code_of_y(y) == base["end_code"]:
                break
        Xr = C.mul(y, Ebinv)
        st, lab = G["X13"].coord(Xr)  # the scanner domain: every Y_b of the base code slice is a start at y0 with mask M
        if st != G["y0c"] or rowmask(lab) != M:
            res["start_mismatch"] += 1
        h = C.mul(Ebinv, wi["Er"])
        key = EW.akey(h, yref, k0bit)
        Yi = C.mul(Xr, wi["Er"])
        ki = E10.e3_key(Yi)
        if ki is None or key is None:
            res["domain_exits"] += 1
            continue
        pred = S.predict(E10.e3_key(y), (list(key[0]), list(key[1]), key[2], list(key[3])), key[4])
        res["pairs"] += 1
        res["shift_mismatch"] += pred != ki
        res["multi_target_pairs"] += wi["w"][0] != base["w"][0]
        # flips of word i: invert each move of v's final syllable physically
        sid, pm, w = wi["w"]
        r = G["rots"][wi["rot"]]
        ax = W["axis"][w[-1]]
        j = len(w) - 1
        UR = C.mul(wi["Er"], C.inv(C.mul(EW.prod([W["el27"][x] for x in w]), r)))  # = U R_j
        while j >= 0 and W["axis"][w[j]] == ax:
            w2 = list(w); w2[j] = W["inv27"][w2[j]]
            Y2 = C.mul(C.mul(C.mul(Xr, UR), EW.prod([W["el27"][x] for x in w2])), r)
            k2 = E10.e3_key(Y2)
            res["flip_checks"] += 1
            res["flip_mismatch"] += not (k2 is not None and any(k2 == E10.e3_key(C.mul(Yi, list(W["H3P"][gg]))) for gg in wi["flips"]))
            j -= 1
    return res


def cmd_audit(argv):
    tag, n, per, seed, th, out = argv[0], int(argv[1]), int(argv[2]), int(argv[3]), int(argv[4]), argv[5]
    t0 = time.time()
    cand = read_cand(tag)
    ms = sorted(cand)
    rng = random.Random(seed)
    # multi-target masks first (records from >= 2 signatures), then uniform
    multi = [M for M in ms if len(cand[M]) >= 2]
    rng.shuffle(multi)
    pick = multi[:n]
    jobs_items, _ = build_items(tag, pick)
    jobs = [(M, items, seed * 1000003 + q, per) for q, (M, items, _) in enumerate(jobs_items)]
    with Pool(th, initializer=_init, initargs=(tag,)) as pool:
        res = pool.map(_audit_job, jobs, chunksize=2)
    tot = {}
    for r in res:
        for k, v in r.items():
            tot[k] = tot.get(k, 0) + v
    tot.update(tag=tag, masks=len(jobs), seconds=round(time.time() - t0, 1))
    tot["status"] = "PASS" if all(tot.get(k, 0) == 0 for k in ("shift_mismatch", "flip_mismatch", "domain_exits", "start_mismatch",
                                                                 "prefix_mismatch", "errors")) and tot["pairs"] > 0 else "FAIL"
    json.dump(tot, open(out, "w"), indent=1)
    print(json.dumps(tot))
    return 0 if tot["status"] == "PASS" else 1


def cmd_merge(argv):
    tag, out_dir, out_json, vfiles = argv[0], argv[1], argv[2], argv[3:]
    ci = class_info(tag)
    code = 100 * ci["depth"] + int(tag.split("_z")[1])
    base = read_family(os.path.join(DW, "fam", "%s_U7S6" % tag, "good_masks_code0.txt"))
    cand = set(read_cand(tag))
    safe, unsafe, rows = set(), set(), 0
    for vf in vfiles:
        for l in open(vf):
            p = l.rstrip("\n").split("\t")
            if p[0] == "code":
                continue
            rows += 1
            require(int(p[0]) == code and int(p[2]) == 8, "verdict row of another class / budget")
            M = int(p[1])
            require(M in cand and M not in base, "verdict mask outside U8 \\ U7S6")
            (safe if p[5] == "SAFE" else unsafe).add(M)
    require(not (safe & unsafe), "contradictory verdicts")
    fam = sorted(base | safe)
    os.makedirs(out_dir, exist_ok=True)
    for c in (0, 18, 28, 46, 54, 56):
        with open(os.path.join(out_dir, "good_masks_code%d.txt" % c), "w") as f:
            f.write("# E021 SafeU %s = U^(7) u inherited 2+SafeGood_6 u SAFE (row frame), %d masks\n" % (tag, len(fam) if c == 0 else 0))
            if c == 0:
                f.write("".join("%06x\n" % h for h in fam))
    js = dict(tag=tag, inherited=len(base), scanned_rows=rows, safe=len(safe), unsafe=len(unsafe), family=len(fam), verdict_files=vfiles)
    json.dump(js, open(out_json, "w"), indent=1)
    print(json.dumps(js))
    return 0


def cmd_optimistic(argv):
    """optimistic family U^(8) \\ UNSAFE-so-far (an upper bound for every outcome of the unscanned masks: if its bt7_pc core
    is nonempty, no completion of the scan can close the class, because family growth only shrinks the core)"""
    tag, out_dir, out_json, vfiles = argv[0], argv[1], argv[2], argv[3:]
    ci = class_info(tag)
    code = 100 * ci["depth"] + int(tag.split("_z")[1])
    u8 = read_family(os.path.join(DW, "fam", "%s_U8" % tag, "good_masks_code0.txt"))
    base = read_family(os.path.join(DW, "fam", "%s_U7S6" % tag, "good_masks_code0.txt"))
    safe, unsafe = set(), set()
    for vf in vfiles:
        for l in open(vf):
            p = l.rstrip("\n").split("\t")
            if p[0] == "code":
                continue
            require(int(p[0]) == code and int(p[2]) == 8, "verdict row of another class / budget")
            M = int(p[1])
            require(M in u8 and M not in base, "verdict mask outside U8 \\ U7S6")
            (safe if p[5] == "SAFE" else unsafe).add(M)
    require(not (safe & unsafe), "contradictory verdicts")
    fam = sorted(u8 - unsafe)
    os.makedirs(out_dir, exist_ok=True)
    for c in (0, 18, 28, 46, 54, 56):
        with open(os.path.join(out_dir, "good_masks_code%d.txt" % c), "w") as f:
            f.write("# E021 optimistic %s = U^(8) minus UNSAFE so far (row frame; NOT certified), %d masks\n" % (tag, len(fam) if c == 0 else 0))
            if c == 0:
                f.write("".join("%06x\n" % h for h in fam))
    js = dict(tag=tag, U8=len(u8), unsafe=len(unsafe), safe=len(safe), family=len(fam), verdict_files=vfiles)
    json.dump(js, open(out_json, "w"), indent=1)
    print(json.dumps(js))
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1]
    sys.exit({"select": cmd_select, "prep": cmd_prep, "audit": cmd_audit, "merge": cmd_merge,
              "optimistic": cmd_optimistic}[cmd](sys.argv[2:]))
