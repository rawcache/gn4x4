#!/usr/bin/env python3
"""E019-C stage-2 side: minimal OBTM MOVE2 words, physical shift elements and their O(1) stage-3 coordinate action.

    pilot <n_per_code_b7> <n_per_code_b6> <K> <seed> <threads> <out_masks.txt> <out.json>
    audit <seed> <n_pairs> <out.json>
    c3code <out.json>

Stage 2 (E007/E013 p2 coordinates, scripts/e013_phys_verify.P2): state = (canonical wing mask, ct, rl, parity); MOVE2 =
the first 23 moves of artifacts/E012/p2_moves.json (OBTM); targets T = {(0xFFF, ct0, rl_c, 0)} for the 6 codes.  T is
closed under exactly the 17 MOVE2 moves that lie in H3 (checked), so a minimal word never ends in one of them: its final
syllable is a set of commuting quarter turns among R, L, Rw (each at most once).  Flipping one of them (m -> m^-1) keeps
the length and moves the stage-3 entry Y to Y . g, g = r^-1 m^2 r (r = finishing rotation), an H3 move.

A word w (MOVE2 indices) is an element E_w = prod geom(m).  For the start (M, ct0, rl_c, 0) the reference cube
X0 = E_1^-1 has X0 . E_1 = identity in E3.  For word i, r_i = the first proper rotation (identity first) with
X0 . E_i . r_i in E3, and h_i = E_1^-1 E_i r_i, so Y_i = Y_1 . h_i for every X = Y_1 . E_1^-1 (Y_1 in E3).  The
coordinate action of h (Y -> Y . h on e010_geomcheck.e3_key) is (alpha, beta, swap, sigma, dbit):
  pi' = beta o pi o alpha (swap = 0) or beta o pi^-1 o alpha (swap = 1);  centre mask bit (axis, rank) of Y.h = bit
  sigma[axis*8 + rank] of Y (raw masks), then the e3_key K4 normalisation;  bit' = bit ^ dbit.
Words of one mask are deduplicated by (action, flips) ("Stage-3-distinct"); up to K are kept, distinct flip sets first.
audit: for random masks / word pairs and random Y_1 (random H3 words, rejection on the p2 end target), the predicted key
of Y_1 . h_i and of every flip Y_1 . h_i . g must equal e3_key of the physical cubes X . E_i . r_i and X . E_i' . r_i.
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
sys.path.insert(0, os.path.join(ROOT, "src", "geometry"))
import e013_phys_verify as M13  # noqa: E402

C, E10 = M13.C, M13.E10
A = lambda *p: os.path.join(ROOT, *p)  # noqa: E731
FULL = 0xFFFFFF
N2 = 23
H3N = ["U", "U2", "U'", "F", "F2", "F'", "D", "D2", "D'", "B", "B2", "B'", "R2", "L2", "Uw2", "Rw2", "Fw2", "Dw2",
       "Lw2", "Bw2"]
FLIPPABLE = {"R": "R2", "R'": "R2", "L": "L2", "L'": "L2", "Rw": "Rw2", "Rw'": "Rw2"}
CODES = (0, 18, 28, 46, 54, 56)
G = {}


def init():
    if G:
        return G
    P = M13.P2(A("artifacts/E012/p2_moves.json"))
    names = P.names[:N2]
    assert all(P.invm[m] < N2 for m in range(N2))
    T = {(0xFFF, P.ct0, P.rl_of_code[c], 0): c for c in CODES}
    keep = [names[m] for m in range(N2) if all(P.step(t, m) in T for t in T)]
    assert sorted(keep) == sorted(set(H3N) & set(names)), keep
    dist = {t: 0 for t in T}
    fr = list(T)
    for d in range(1, 5):
        nx = []
        for s in fr:
            for m in range(N2):
                s2 = P.step(s, P.invm[m])
                if s2 not in dist:
                    dist[s2] = d
                    nx.append(s2)
        fr = nx
    gt = json.load(open(A("artifacts/E016/geom/geom_tables.json")))
    h3perm = {tuple(gt["move_perm"][i]): i for i in range(20)}
    assert gt["moves"][:20] == H3N
    X = M13.Ctx(A("results/E013/sym_tables.txt"), A("results/E007/verify/geomcheck.json"))
    rots = [C.identity] + [X.sel[r] for r in range(48) if X.prop[r] and X.sel[r] != C.identity]
    assert len(rots) == 24
    G.update(P=P, names=names, T=T, dist=dist, h3perm=h3perm, rots=rots, el=P.el[:N2])
    return G


def p2_dist(start, b_max=7):
    """exact p2 distance of start to T if <= b_max (forward <= 3 levels + backward ball <= 4), else None"""
    g = init(); P, dist = g["P"], g["dist"]
    if start in dist:
        return dist[start]
    best = None
    fr = {start}
    seen = {start}
    for j in range(1, 4):
        nx = set()
        for s in fr:
            for m in range(N2):
                s2 = P.step(s, m)
                if s2 in seen:
                    continue
                seen.add(s2)
                nx.add(s2)
                d = dist.get(s2)
                if d is not None and (best is None or j + d < best):
                    best = j + d
        if best is not None and best <= j + 1:
            break
        fr = nx
    return best if best is not None and best <= b_max else None


def minimal_words(start, b, cap=20000):
    """all minimal words (MOVE2 index tuples) of length b from start, up to cap"""
    g = init(); P, dist = g["P"], g["dist"]
    out = []
    lp = b - 4 if b > 4 else 0

    def suffix(s, d, acc):
        if len(out) >= cap:
            return
        if d == 0:
            out.append(tuple(acc))
            return
        for m in range(N2):
            s2 = P.step(s, m)
            if dist.get(s2) == d - 1:
                acc.append(m); suffix(s2, d - 1, acc); acc.pop()

    def prefix(s, j, acc):
        if len(out) >= cap:
            return
        if j == lp:
            if dist.get(s) == b - lp:
                suffix(s, b - lp, acc)
            return
        for m in range(N2):
            acc.append(m); prefix(P.step(s, m), j + 1, acc); acc.pop()

    prefix(start, 0, [])
    return out


def element(w):
    g = init()
    e = C.identity
    for m in w:
        e = C.mul(e, g["el"][m])
    return e


def posmap(h, positions):
    return {p: C.slots[h[C.piece_slots[p][0]]][0] for p in positions}


CPOS = None


def action(h):
    """(alpha, beta, swap, sigma) of Y -> Y.h on e3_key coordinates (dbit is measured separately)"""
    global CPOS
    if CPOS is None:
        _, c0, _ = E10.pieces(C.identity)
        CPOS = sorted(c0)
    E = {ed: i for i, ed in enumerate(E10.EDGES)}
    s = posmap(h, E10.WPOS)
    sinv = {v: k for k, v in s.items()}
    lo = [s[E10.LOWBYEDGE[ed]] for ed in E10.EDGES]
    sw = {q not in E10.LOW for q in lo}
    if len(sw) != 1:
        return None
    swap = int(sw.pop())
    alpha = [E[E10.edge_of(q)] for q in lo]
    src = E10.HIGHBYEDGE if not swap else E10.LOWBYEDGE
    back = [sinv[src[ed]] for ed in E10.EDGES]
    if any(q in E10.LOW for q in back):
        return None
    beta = [E[E10.edge_of(q)] for q in back]
    sc = posmap(h, CPOS)
    sigma = [0] * 24
    for p in CPOS:
        q = sc[p]
        if E10.axis_of_pos(p) != E10.axis_of_pos(q):
            return None
        sigma[E10.axis_of_pos(p) * 8 + E10.CRANK[p]] = E10.axis_of_pos(q) * 8 + E10.CRANK[q]
    return alpha, beta, swap, sigma


def predict(key, act, dbit):
    alpha, beta, swap, sigma = act
    pi, ud, fb, rl, bit = key
    if swap:
        q = [0] * 12
        for e in range(12):
            q[pi[e]] = e
        pi = q
    pi2 = tuple(beta[pi[alpha[e]]] for e in range(12))
    raw = rl | ud << 8 | fb << 16  # axis 0 = rl, 1 = ud, 2 = fb (e3_key masks[0..2])
    out = 0
    for t in range(24):
        out |= (raw >> sigma[t] & 1) << t
    rl2, ud2, fb2 = out & 255, out >> 8 & 255, out >> 16 & 255
    a, b = not (ud2 & 1), not (fb2 & 1)
    if a:
        ud2 ^= 0xFF
    if b:
        fb2 ^= 0xFF
    if a ^ b:
        rl2 ^= 0xFF
    return (pi2, ud2, fb2, rl2, bit ^ dbit)


def word_info(w, E1inv):
    """rotation r, element h = E1^-1 E_w r, action, flips (H3 indices) of word w"""
    g = init()
    Ew = element(w)
    base = C.mul(E1inv, Ew)
    r = next((r for r in g["rots"] if E10.e3_key(C.mul(base, r)) is not None), None)
    if r is None:
        return None
    h = C.mul(base, r)
    act = action(h)
    if act is None:
        return None
    k0, k1 = E10.e3_key(C.identity), E10.e3_key(h)
    dbit = k1[4] ^ k0[4]
    # sanity on the identity: predicted key of identity.h equals e3_key(h)
    if predict(k0, act, dbit) != k1:
        return None
    flips = []
    j = len(w) - 1
    syl = []
    while j >= 0 and g["names"][w[j]] in ("R", "R'", "L", "L'", "Rw", "Rw'", "R2", "L2", "Rw2"):
        syl.append(w[j]); j -= 1
    rinv = C.inv(r)
    for m in syl:
        nm = g["names"][m]
        if nm not in FLIPPABLE:
            return None  # a half turn in the final syllable contradicts minimality
        sq = C.mul(g["el"][m], g["el"][m])
        gi = g["h3perm"].get(tuple(C.mul(C.mul(rinv, sq), r)))
        if gi is None:
            return None
        flips.append(gi)
    return dict(w=list(w), r=g["rots"].index(r), act=act, dbit=dbit, flips=sorted(set(flips)))


def mask_record(code, mask, b, K):
    g = init()
    start = (min(mask, mask ^ FULL), g["P"].ct0, g["P"].rl_of_code[code], 0)
    words = minimal_words(start, b)
    E1inv = C.inv(element(words[0]))
    seen, recs = {}, []
    nwords = len(words)
    for w in words:
        wi = word_info(w, E1inv)
        if wi is None:
            return dict(code=code, mask=mask, b=b, error="word_info", w=list(w))
        key = (tuple(wi["act"][0]), tuple(wi["act"][1]), wi["act"][2], tuple(wi["act"][3]), wi["dbit"], tuple(wi["flips"]))
        if key not in seen:
            seen[key] = len(recs)
            recs.append(wi)
    # keep up to K: word 1 first, then distinct flip sets first, then the rest
    first = recs[0]
    rest = recs[1:]
    byflip, chosen = set([tuple(first["flips"])]), [first]
    for wi in rest:
        if len(chosen) < K and tuple(wi["flips"]) not in byflip:
            chosen.append(wi); byflip.add(tuple(wi["flips"]))
    for wi in rest:
        if len(chosen) < K and wi not in chosen:
            chosen.append(wi)
    end_t = g["P"].step  # noqa: F841
    # end target of word 1 (code), for the Y_1 slice
    s = start
    for m in words[0]:
        s = g["P"].step(s, m)
    return dict(code=code, mask=mask, b=b, n_words=nwords, n_distinct=len(recs), end_code=g["T"][s], words=chosen)


def good_set(d, code):
    with open(A("artifacts/E008/good/d%d/good_masks_code%d.txt" % (d, code))) as f:
        return {int(x, 16) for x in f if not x.startswith("#")}


def _sample(args):
    """b = 6: uniform without replacement from Good_6(c) minus Good_5(c) (E008 tables); b = 7: uniform rejection over
    all canonical masks, keeping exact p2 distance 7 (masks in Good_6(c) rejected by table).  Every kept mask has its
    exact distance re-checked by p2_dist."""
    code, b, n, seed, K = args
    init()
    rng = random.Random(seed)
    g6 = good_set(6, code)
    out, trials, bad = [], 0, 0
    if b == 6:
        pool = sorted(g6 - good_set(5, code))
        rng.shuffle(pool)
        for m in pool[:n]:
            trials += 1
            start = (m, G["P"].ct0, G["P"].rl_of_code[code], 0)
            if p2_dist(start, 6) != 6:
                bad += 1
                continue
            out.append(mask_record(code, m, b, K))
        return code, b, trials, out, bad, len(pool)
    while len(out) < n:
        trials += 1
        bits = rng.sample(range(24), 12)
        m = sum(1 << x for x in bits)
        m = min(m, m ^ FULL)
        if m in g6:
            continue
        start = (m, G["P"].ct0, G["P"].rl_of_code[code], 0)
        if p2_dist(start, 7) != 7:
            continue
        out.append(mask_record(code, m, b, K))
    return code, b, trials, out, bad, None


def cmd_c3code(argv):
    """exact map Center3 index (artifacts/E016/geom c3_states order) -> p2 end code (or -1) by a physical BFS over the
    20 H3 moves from the identity; the code of each Center3 value must be the same for every visiting cube (checked
    on all 29,400 x 20 edges: the code of a cube depends only on its centre colouring)."""
    out = argv[0]
    init(); P = G["P"]
    gt = json.load(open(A("artifacts/E016/geom/geom_tables.json")))
    idx = {tuple(c): i for i, c in enumerate(gt["c3_states"])}
    h3 = [C.parse(n)[0] for n in H3N]
    code_of = [None] * 29400
    rep = {}
    k0 = E10.e3_key(C.identity)
    q = [C.identity]
    rep[idx[k0[1:]]] = C.identity
    viol = 0
    i = 0
    while i < len(q):
        y = q[i]; i += 1
        ci = idx[E10.e3_key(y)[1:]]
        st = P.state_of(y, 0xFFF, 0)
        code = G["T"].get((0xFFF, st[1], st[2], 0), -1)
        if code_of[ci] is None:
            code_of[ci] = code
        elif code_of[ci] != code:
            viol += 1
        for m in h3:
            z = C.mul(y, m)
            cz = idx[E10.e3_key(z)[1:]]
            if cz not in rep:
                rep[cz] = z
                q.append(z)
            else:
                st2 = P.state_of(z, 0xFFF, 0)
                c2 = G["T"].get((0xFFF, st2[1], st2[2], 0), -1)
                if code_of[cz] is not None and code_of[cz] != c2:
                    viol += 1
    assert len(rep) == 29400 and all(c is not None for c in code_of)
    hist = {}
    for c in code_of:
        hist[c] = hist.get(c, 0) + 1
    json.dump(dict(code_of_c3=code_of, violations=viol, hist={str(k): v for k, v in sorted(hist.items())},
                   status="PASS" if viol == 0 else "FAIL"), open(out, "w"))
    print("c3code", "violations", viol, hist)
    return 0 if viol == 0 else 1


def cmd_pilot(argv):
    n7, n6, K, seed, th, out_txt, out_json = int(argv[0]), int(argv[1]), int(argv[2]), int(argv[3]), int(argv[4]), argv[5], argv[6]
    t0 = time.time()
    init()
    jobs = [(c, 7, n7, seed * 100 + i, K) for i, c in enumerate(CODES)] + [(c, 6, n6, seed * 100 + 50 + i, K) for i, c in enumerate(CODES)]
    with Pool(th, initializer=init) as pool:
        res = pool.map(_sample, jobs, chunksize=1)
    stats, nerr = {}, 0
    with open(out_txt, "w") as f:
        for code, b, trials, recs, bad, pool in res:
            nerr += bad
            hist = {}
            for r in recs:
                if "error" in r:
                    nerr += 1
                    continue
                k = min(len(r["words"]), 5)
                hist[k] = hist.get(k, 0) + 1
                f.write("M %d %d %d %d %d\n" % (code, r["mask"], b, r["end_code"], len(r["words"])))
                for wi in r["words"]:
                    al, be, sw, sg = wi["act"]
                    f.write("W %d %d %s %s %s %d %s\n" % (sw, wi["dbit"], ",".join(map(str, al)), ",".join(map(str, be)),
                                                          ",".join(map(str, sg)), len(wi["flips"]), ",".join(map(str, wi["flips"])) or "-"))
            stats["%d_b%d" % (code, b)] = dict(sampled=len(recs), trials=trials, exact_depth_rate=len(recs) / trials,
                                               good6_minus_good5=pool, table_depth_mismatch=bad,
                                               distinct_word_hist={str(k): v for k, v in sorted(hist.items())},
                                               mean_minimal_words=sum(r.get("n_words", 0) for r in recs) / max(1, len(recs)),
                                               mean_distinct=sum(r.get("n_distinct", 0) for r in recs) / max(1, len(recs)))
    json.dump(dict(stats=stats, errors=nerr, K=K, seed=seed,
                   seconds=round(time.time() - t0, 1)), open(out_json, "w"), indent=1)
    print("pilot masks written; errors", nerr, "%.0fs" % (time.time() - t0))
    return 0 if nerr == 0 else 1


def cmd_audit(argv):
    """physical check of predicted shift and flip actions (C.1)"""
    seed, n, out = int(argv[0]), int(argv[1]), argv[2]
    init()
    g = G; P = g["P"]
    rng = random.Random(seed)
    gt = json.load(open(A("artifacts/E016/geom/geom_tables.json")))
    h3 = [tuple(x) for x in gt["move_perm"][:20]]
    H3P = [C.parse(nm)[0] for nm in H3N]
    res = dict(pairs=0, shift_mismatch=0, flip_checks=0, flip_mismatch=0, domain_exits=0, start_centre_mismatch=0,
               masks=0, by_b={})
    pool_y = []
    y = C.identity
    t0 = time.time()
    while res["pairs"] < n:
        code = rng.choice(CODES); b = rng.choice((6, 7))
        bits = rng.sample(range(24), 12); m = sum(1 << x for x in bits); m = min(m, m ^ FULL)
        start = (m, P.ct0, P.rl_of_code[code], 0)
        if p2_dist(start, b) != b:
            continue
        rec = mask_record(code, m, b, 16)
        if "error" in rec or len(rec["words"]) < 2:
            continue
        res["masks"] += 1
        w1 = rec["words"][0]["w"]
        E1 = element(w1)
        s = start
        for mv in w1:
            s = P.step(s, mv)
        for wi in rec["words"][1:]:
            # random Y1 in E3 whose p2 state is the end target of w1
            while True:
                for _ in range(30):
                    y = C.mul(y, rng.choice(H3P))
                if P.state_of(y, 0xFFF, 0)[1:] == s[1:]:
                    break
            Xc = C.mul(y, C.inv(E1))
            if P.state_of(Xc, 0, 0)[1:3] != start[1:3]:
                res["start_centre_mismatch"] += 1
            Ei = element(wi["w"])
            Yi = C.mul(C.mul(Xc, Ei), g["rots"][wi["r"]])
            ki = E10.e3_key(Yi)
            if ki is None:
                res["domain_exits"] += 1
                continue
            pred = predict(E10.e3_key(y), wi["act"], wi["dbit"])
            res["pairs"] += 1
            res["shift_mismatch"] += pred != ki
            for gi in wi["flips"]:
                res["flip_checks"] += 1
                # physical flip: Y_i . g must equal the physical cube with that move of the final syllable inverted
                yg = C.mul(Yi, h3[gi])
                found = False
                for j in range(len(wi["w"]) - 1, -1, -1):
                    nm = g["names"][wi["w"][j]]
                    if nm not in FLIPPABLE:
                        break
                    w2 = list(wi["w"]); w2[j] = P.invm[w2[j]]
                    Y2 = C.mul(C.mul(Xc, element(w2)), g["rots"][wi["r"]])
                    if E10.e3_key(Y2) == E10.e3_key(yg):
                        found = True
                res["flip_mismatch"] += not found
            if res["pairs"] >= n:
                break
    res["seconds"] = round(time.time() - t0, 1)
    res["status"] = "PASS" if (res["shift_mismatch"] == 0 and res["flip_mismatch"] == 0 and res["domain_exits"] == 0
                               and res["start_centre_mismatch"] == 0) else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(res)
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    cmd = sys.argv[1]
    sys.exit({"pilot": cmd_pilot, "audit": cmd_audit, "c3code": cmd_c3code}[cmd](sys.argv[2:]))
