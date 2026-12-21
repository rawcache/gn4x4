#!/usr/bin/env python3
"""E022-A2: audit of the cross-cut SwitchShift formula on physical cube3d cubes (before anything is built on it).

    e022_switch_audit.py cases <n> <seed> <cases.json> <masks.txt>
    e022_switch_audit.py check <cases.json> <words.txt> <n_cov> <seed> <threads> <out.json>

Setting.  X is a random legal physical 4x4x4 cube at the canonical stage-2 start of code c (scripts/e013_phys_verify
build_cube on the phase-1 coordinate of the code's E3 reference: random corners and twists, random wings, random hidden
U/D and F/B centre splits; R/L centres in the code's literal arrangement).  Its wing pairing P(X) (slots holding the two
identical wings of an edge) has 1,024 legal cuts: relabel the identical wings of an even number of pairs (every
sticker colour unchanged, coordinate parity kept).  M1 != M2 are two such cuts in Good_<=7^OBTM36(c)
(artifacts/E020/good36/d7, cumulative; every second case draws M1 from the exact layer 7 = d7 minus d6 when possible); X_i is X relabelled to cut M_i; w_i = the E020 base word of M_i (most
flips, then smallest per-code |F|) among all minimal words (build/e020/p2_obtm36 words); r_i = the first proper
rotation with X_i.E_i.r_i in E3; Y_i = X_i.E_i.r_i.

Claim audited (SwitchShift).  With h = (E_1 r_1)^-1 (E_2 r_2) (a cube3d element), the stage-3 key of Y_2 (cube3d key,
scripts/e017_cube3d_key.py: psi, ud, fb, rl, bit) is a function of key(Y_1) and h alone:
  * pairing:  P(Y_2) = h^-1 P(Y_1) h: the HIGH slot q of edge i in Y_2 is paired with dst(pp_1(src(q))), which must be a
    LOW slot (else outside E3); psi_2[i] = its edge.  psi_2 must be even.
  * centres:  mask bit of position p in Y_2 = bit of src(p) in Y_1 (src(p) on the same axis), then the K4 normal form
    (normal forms commute with the position map, so the normalised masks of Y_1 suffice).
  * bit:      bit_2 = bit_1 ^ par(corner perm of h) ^ par(beta), beta(i) = k if src(HIGH_i) = HIGH_k, = psi_1^-1(k) if
    src(HIGH_i) = LOW_k.  Directive form: par(alpha), alpha(j) = i where src(LOW_j) in {LOW_i, HIGH slot paired with
    LOW_i}, norm_bit = 0 for this (raw-bit) key; par(alpha) = par(beta) ^ par(psi_1) ^ par(psi_2) (both are checked).
  (src(p) = position whose cubie h moves to p; relabelling identical wings changes neither psi, nor the centres, nor D,
  so key(Y_2) = key(Y_1.h) on these fields although Y_1.h itself may carry the other flip parity.)
Checks per case: Y_1, Y_2 in E3; predicted key == physical key(Y_2); for every flip g of w_2 (final-syllable
half turn, r_2^-1 m^2 r_2 in H3, recomputed on cube3d), predicted key(Y_1, h.g) == key(Y_2.g); the geom (E016) e3_key
of Y_2 equals the geom prediction route as a cross-model sanity check (keys compared field by field via cube3d).
Mutations (must disagree somewhere): drop the corner-parity term; drop the beta term; use h without r_2.
Covariance (n_cov cases): a random symmetry k with the calibrated physical realisation T_k(X) = (H^-1 X H) R
(artifacts/E021/audit/transport2.json); the words are transported move by move (R^-1 H^-1 m H R, each must be one of
the 81 cube3d block moves), rotations re-chosen on cube3d; the formula must predict key(Y_2') from key(Y_1') and h'.
Cases where T_k leaves no proper rotation into E3 are counted (not failures) and replaced by fresh draws."""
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
import e021_depth_prep as P  # noqa: E402
import e020_phys_check as PC  # noqa: E402
import e017_cube3d as K3  # noqa: E402
import e017_cube3d_key as KK  # noqa: E402

EW, C, E10, S, PV = P.EW, P.C, P.E10, P.S, P.PV
A = P.A
FULL = P.FULL
CODES = EW.CODES
G = {}


def init():
    if G:
        return G
    EW._init_prep(P.TABLES, 16, P.FSIZES)
    G["X13"] = PV.Ctx(A("results/E013/sym_tables.txt"), A("results/E007/verify/geomcheck.json"))
    G["rots"] = S.G["rots"]
    beta = json.load(open(A("artifacts/E017/cube3d_tables/beta_geom.json")))["beta_cube3d_to_geom"]
    binv = [0] * 96
    for j, g in enumerate(beta):
        binv[g] = j
    G["beta"], G["binv"] = beta, binv
    G["good"] = {}
    for c in CODES:
        lay = []
        for d in range(8):  # cumulative files: d<t> = Good_<=t
            lay.append({int(l, 16) for l in open(A("artifacts/E020/good36/d%d/good_masks_code%d.txt" % (d, c)))
                        if l[0] != "#"})
        G["good"][c] = (lay[7], lay[7] - lay[6])
    G["el3"] = {n: K3.BT81[PC.CUBE3D[n]] for n in PC.CUBE3D}
    G["c3"] = set(KK.c3_orbit())
    G["rot3"] = KK.ROT_EL
    G["H3EL"] = {tuple(e) for e in KK.H3EL}
    G["BT81"] = {tuple(e) for e in K3.BT81.values()}
    return G


def to3(X):
    b, bi = G["beta"], G["binv"]
    return tuple(bi[X[b[j]]] for j in range(96))


def inv3(e):
    out = [0] * len(e)
    for j, v in enumerate(e):
        out[v] = j
    return tuple(out)


def mul3(a, b):
    return K3.Cube.mul(a, b)


# ---------------------------------------------------------------- the formula (cube3d key)
WPOS = KK.WPOS
HIGHIDX = {p: i for i, p in KK.HIGHPOS.items()}
LOWIDX = {p: i for i, p in KK.LOWPOS.items()}
KIDX = {p: i for i, p in enumerate(KK.KPOS)}


def face_axis(p):
    return [k for k in range(3) if abs(p[k]) == 3][0]


def shift_key(k1, h, mut=None):
    """predicted key of Y_2 from key(Y_1) and the cube3d element h; None if the pairing / centre structure leaves E3.
    mut: None | 'nocorner' | 'nobeta' | 'alpha' (directive form)"""
    psi1, ud, fb, rl, bit1 = k1
    src = {p: KK.pos_src(h, p) for p in WPOS + KK.CPOS + KK.KPOS}
    pp1 = {}
    for i in range(12):
        a, b = KK.HIGHPOS[i], KK.LOWPOS[psi1[i]]
        pp1[a], pp1[b] = b, a
    dst = {src[p]: p for p in WPOS}
    psi2 = []
    for i in range(12):
        t = dst[pp1[src[KK.HIGHPOS[i]]]]
        if t not in KK.LOW:
            return None
        psi2.append(KK.EIDX[KK.edge_of(t)])
    raw1 = {1: ud, 2: fb, 0: rl}
    m2 = [0, 0, 0]
    for a in range(3):
        for p in KK.CAX[a]:
            s = src[p]
            if face_axis(s) != a:
                return None
            if raw1[a] >> KK.CRANK[s] & 1:
                m2[a] |= 1 << KK.CRANK[p]
    ud2, fb2, rl2 = KK.normalise(m2[1], m2[2], m2[0])
    parK = KK.parity([KIDX[src[p]] for p in KK.KPOS])
    if mut == "alpha":
        alpha = []
        for j in range(12):
            q = src[KK.LOWPOS[j]]
            alpha.append(LOWIDX[q] if q in LOWIDX else psi1[HIGHIDX[q]])
        pb = KK.parity(alpha)
    else:
        inv1 = [0] * 12
        for m, k in enumerate(psi1):
            inv1[k] = m
        beta = []
        for i in range(12):
            s = src[KK.HIGHPOS[i]]
            beta.append(HIGHIDX[s] if s in HIGHIDX else inv1[LOWIDX[s]])
        pb = KK.parity(beta)
    bit2 = bit1 ^ (0 if mut == "nocorner" else parK) ^ (0 if mut == "nobeta" else pb)
    return (tuple(psi2), ud2, fb2, rl2, bit2)


def in_e3(y):
    return KK.in_e3(y, G["c3"])


def first_rot3(y):
    return next((r for r in G["rot3"] if in_e3(mul3(y, r))), None)


# ---------------------------------------------------------------- physical cases
def pairs_and_cuts(X):
    X13 = G["X13"]
    st, lab = X13.coord(X)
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
    return st, lab, pairs, legal


def relabel(X, lab, pairs, s):
    X13 = G["X13"]
    pos_of = {i: p for p, i in X13.WHOME.items()}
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
    return tuple(rel.get(l, l) for l in X)


def make_cube(code, seed):
    init()
    rng = random.Random(seed)
    st = G["X13"].coord(EW.W["yref"][code])[0]
    return PV.build_cube(G["X13"], st, rng), st


def cmd_cases(a):
    n, seed, out_json, out_masks = int(a[0]), int(a[1]), a[2], a[3]
    init()
    rng = random.Random(seed)
    cases, need = [], set()
    t = 0
    while len(cases) < n:
        code = CODES[len(cases) % 6]
        cs = rng.randrange(1 << 62)
        X, st = make_cube(code, cs)
        st2, lab, pairs, legal = pairs_and_cuts(X)
        if st2 != st or not EW.start_ok(X, min(EW.full_p2(X)[0], EW.full_p2(X)[0] ^ FULL), code):
            raise RuntimeError("start cube")
        good, lay7 = G["good"][code]
        cov = sorted(m for m in legal if m in good)
        t += 1
        if len(cov) < 2:
            continue
        c7 = [m for m in cov if m in lay7]
        m1 = rng.choice(c7) if (c7 and len(cases) % 2 == 0) else rng.choice(cov)
        m2 = rng.choice([m for m in cov if m != m1])
        cases.append(dict(code=code, cube_seed=cs, m1=m1, m2=m2, s1=legal[m1], s2=legal[m2], covered=len(cov),
                          legal=len(legal)))
        need |= {(code, m1), (code, m2)}
    json.dump(dict(n=n, seed=seed, cubes_drawn=t, cases=cases), open(out_json, "w"))
    with open(out_masks, "w") as f:
        for c, m in sorted(need):
            f.write("%d %d\n" % (c, m))
    print(json.dumps(dict(cases=len(cases), cubes_drawn=t, masks=len(need))))
    return 0


def base_word(Xr, rec):
    """E020 base rule (most flips, then smallest per-code |F|, then index) on the physical start Xr (geom)"""
    W = EW.W
    best = None
    for idx, (_, _, w) in enumerate(rec["words"]):
        els = [W["el27"][x] for x in w]
        E = EW.prod(els)
        XE = C.mul(Xr, E)
        r = next((r for r in G["rots"] if E10.e3_key(C.mul(XE, r)) is not None), None)
        if r is None:
            continue
        fl = EW.flips_of([W["names27"][x] for x in w], [W["axis"][x] for x in w], els, r)
        if not fl:
            continue
        ec = EW.code_of_y(C.mul(XE, r))
        key = (-len(fl), EW.fsize(ec, fl), idx)
        if best is None or key < best[0]:
            best = (key, w, r, fl)
    return best


def word3(w):
    W = EW.W
    e = tuple(range(96))
    for x in w:
        e = mul3(e, G["el3"][W["names27"][x]])
    return e


def flips3(w, r3):
    """cube3d flips of the final syllable: r^-1 m^2 r for each trailing move on the last axis (must be in H3)"""
    W = EW.W
    ax = W["axis"][w[-1]]
    out = []
    j = len(w) - 1
    ri = inv3(r3)
    while j >= 0 and W["axis"][w[j]] == ax:
        m = G["el3"][W["names27"][w[j]]]
        g = mul3(mul3(ri, mul3(m, m)), r3)
        if g not in G["H3EL"]:
            return None
        out.append(g)
        j -= 1
    return out


def one_case(cs, words, cov=None):
    """returns a dict of check outcomes for one case; cov = (H, Hi, R, Rinv) geom elements for the transported run"""
    res = dict(ok=0, key_mismatch=0, y1_not_e3=0, y2_not_e3=0, psi2_odd=0, flip_checks=0, flip_mismatch=0,
               alpha_mismatch=0, mut_nocorner=0, mut_nobeta=0, mut_norot=0, word_geom_cube3d_mismatch=0,
               no_base_word=0, not_applicable=0, move_not_block=0, rec=None)
    code = cs["code"]
    X, st = make_cube(code, cs["cube_seed"])
    _, lab, pairs, legal = pairs_and_cuts(X)
    X1, X2 = relabel(X, lab, pairs, cs["s1"]), relabel(X, lab, pairs, cs["s2"])
    for Xi, m in ((X1, cs["m1"]), (X2, cs["m2"])):
        if P.rowmask(G["X13"].coord(Xi)[1]) != m or any(C.colour(p) != C.colour(q) for p, q in zip(X, Xi)):
            raise RuntimeError("relabel")
    b1, b2 = base_word(X1, words[(code, cs["m1"])]), base_word(X2, words[(code, cs["m2"])])
    if b1 is None or b2 is None:
        res["no_base_word"] = 1
        return res
    w1, w2 = b1[1], b2[1]
    E1, E2 = word3(w1), word3(w2)
    res["word_geom_cube3d_mismatch"] += (to3(EW.prod([EW.W["el27"][x] for x in w1])) != E1) + \
        (to3(EW.prod([EW.W["el27"][x] for x in w2])) != E2)
    Z1, Z2 = to3(X1), to3(X2)
    if cov is not None:  # transported frame: Z = T_k(X) = H^-1 X H R, moves R^-1 H^-1 m H R
        H3, Hi3, R3, Ri3 = cov
        Z1, Z2 = mul3(mul3(mul3(Hi3, Z1), H3), R3), mul3(mul3(mul3(Hi3, Z2), H3), R3)
        conj = lambda e: mul3(mul3(mul3(mul3(Ri3, Hi3), e), H3), R3)  # noqa: E731
        bt = G["BT81"]
        res["move_not_block"] = sum(conj(G["el3"][EW.W["names27"][x]]) not in bt for x in list(w1) + list(w2))
        E1, E2 = conj(E1), conj(E2)
    r1, r2 = first_rot3(mul3(Z1, E1)), first_rot3(mul3(Z2, E2))
    if r1 is None or r2 is None:
        if cov is not None:
            res["not_applicable"] = 1
            return res
        res["y1_not_e3" if r1 is None else "y2_not_e3"] = 1
        return res
    Y1, Y2 = mul3(mul3(Z1, E1), r1), mul3(mul3(Z2, E2), r2)
    k1, k2 = KK.key(Y1), KK.key(Y2)
    h = mul3(inv3(mul3(E1, r1)), mul3(E2, r2))
    pred = shift_key(k1, h)
    if pred is None or pred != k2:
        res["key_mismatch"] = 1
    if pred is not None and KK.parity(pred[0]):
        res["psi2_odd"] = 1
    res["alpha_mismatch"] = int(shift_key(k1, h, "alpha") != k2)
    res["mut_nocorner"] = int(shift_key(k1, h, "nocorner") != k2)
    res["mut_nobeta"] = int(shift_key(k1, h, "nobeta") != k2)
    res["mut_norot"] = int(shift_key(k1, mul3(inv3(mul3(E1, r1)), E2)) != k2)
    fl = flips3(w2, r2) if cov is None else None
    if cov is None:
        if fl is None:
            res["flip_mismatch"] += 1
        else:
            for g in fl:
                res["flip_checks"] += 1
                pg = shift_key(k1, mul3(h, g))
                res["flip_mismatch"] += pg is None or pg != KK.key(mul3(Y2, g))
    res["ok"] = int(res["key_mismatch"] == 0 and res["flip_mismatch"] == 0 and res["psi2_odd"] == 0)
    res["rec"] = dict(code=code, m1=cs["m1"], m2=cs["m2"], w1=w1, w2=w2, k1=k1, k2=k2, nflips=len(fl or []))
    return res


def _job(args):
    cs, words, cov = args
    init()
    return one_case(cs, words, cov)


def cmd_check(a):
    cpath, wpath, ncov, seed, th, out = a[0], a[1], int(a[2]), int(a[3]), int(a[4]), a[5]
    t0 = time.time()
    init()
    cases = json.load(open(cpath))
    words = {(m["code"], m["mask"]): m for m in EW.read_words(wpath)}
    jobs = [(cs, {(cs["code"], cs["m1"]): words[(cs["code"], cs["m1"])],
                  (cs["code"], cs["m2"]): words[(cs["code"], cs["m2"])]}, None) for cs in cases["cases"]]
    with Pool(th, initializer=init) as pool:
        res = pool.map(_job, jobs, chunksize=8)
    keys = [k for k in res[0] if k != "rec"]
    tot = {k: sum(r[k] for r in res) for k in keys}
    # covariance: transported frames
    cal = json.load(open(A("artifacts/E021/audit/transport2.json")))["calibration"]["rule"]
    MIR = PV.V.mirror_el()
    rng = random.Random(seed)
    cres, attempts, ks = [], 0, []
    while len(cres) < ncov and attempts < 20 * ncov:
        attempts += 1
        cs = cases["cases"][rng.randrange(len(cases["cases"]))]
        k = rng.randrange(48)
        H = C.identity if cal[k]["H"] == "I" else MIR
        R = G["rots"][cal[k]["rot"]]
        cov = (to3(H), to3(C.inv(H)), to3(R), to3(C.inv(R)))
        r = one_case(cs, {(cs["code"], cs["m1"]): words[(cs["code"], cs["m1"])],
                          (cs["code"], cs["m2"]): words[(cs["code"], cs["m2"])]}, cov)
        if r["not_applicable"]:
            continue
        cres.append(r)
        ks.append(k)
    ctot = {k: sum(r[k] for r in cres) for k in keys}
    js = dict(tool="e022_switch_audit", cases=len(res), cubes_drawn=cases["cubes_drawn"], totals=tot,
              agree=tot["ok"], flips_checked=tot["flip_checks"],
              mutations_detected=dict(nocorner=tot["mut_nocorner"], nobeta=tot["mut_nobeta"], norot=tot["mut_norot"]),
              directive_alpha_form_mismatches=tot["alpha_mismatch"],
              covariance=dict(cases=len(cres), attempts=attempts, symmetries_used=len(set(ks)),
                              improper_used=sum(cal[k]["H"] != "I" for k in ks), totals=ctot, agree=ctot.get("ok", 0)),
              m1_layer7=sum(r["rec"] is not None and r["rec"]["m1"] in G["good"][r["rec"]["code"]][1] for r in res),
              covered_cuts=dict(min=min(c["covered"] for c in cases["cases"]),
                                median=sorted(c["covered"] for c in cases["cases"])[len(cases["cases"]) // 2],
                                max=max(c["covered"] for c in cases["cases"])),
              legal_cuts=sorted({c["legal"] for c in cases["cases"]}),
              examples=[r["rec"] for r in res[:3]], seconds=round(time.time() - t0, 1))
    ok = (tot["ok"] == len(res) == cases["n"] and tot["alpha_mismatch"] == 0 and tot["word_geom_cube3d_mismatch"] == 0
          and min(tot["mut_nocorner"], tot["mut_nobeta"], tot["mut_norot"]) > 0 and len(cres) == ncov
          and ctot.get("ok", 0) == ncov and ctot.get("move_not_block", 0) == 0 and js["legal_cuts"] == [1024])
    js["status"] = "PASS" if ok else "FAIL"
    json.dump(js, open(out, "w"), indent=1, default=str)
    print(json.dumps({k: js[k] for k in ("cases", "agree", "flips_checked", "mutations_detected",
                                        "directive_alpha_form_mismatches", "covariance", "status")}, default=str))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit({"cases": cmd_cases, "check": cmd_check}[sys.argv[1]](sys.argv[2:]))
