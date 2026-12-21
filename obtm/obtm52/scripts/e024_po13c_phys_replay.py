#!/usr/bin/env python3
"""E024-A3: physical end-to-end depth-10 replays through all 9 closed depth-1 classes (PO-13c composition).

    e024_po13c_phys_replay.py collect <walks.tsv> <cuts_per_cube> <seed> <plan.json> <masks.txt>
    e024_po13c_phys_replay.py replay  <plan.json> <words.txt> <tabdir> <seed> <out.json>

Inputs: walks.tsv rows of build/e021/d10_walks (a depth-10 class x0, 9 nib-descending r54 OBTM moves to a raw depth-1
state z of a certified class, the symmetry k with S_k(y0) = z); words.txt = build/e020/p2_obtm36 words for the
(code, mask) pairs listed by collect; tabdir = the stage-3 tables (cls/csym, scripts/e024_s3_build.sh keep).
Physical model and checks as E021-D (scripts/e021_phys_check.py replay: geom + cube3d, calibrated transport
T_k(X) = (H^-1 X H) R, relabelling of identical wings), plus E023's SwitchShift (scripts/e023_prefix_audit.py,
e023_phys_check.py), all in Python (numpy only for the stage-3 table lookups).  Per cube X10 (a random legal physical
cube of the depth-10 class):
  1. Z = X10 . U9 must have coordinate z; X' = T_k^-1(Z) must have the representative coordinate y0.
  2. The wing pairing of X' has exactly 1,024 legal cuts; at least one lies in the certified family F(class) (E021:
     U7S6 or SafeU1 file; E023: A_sw).  Up to <cuts_per_cube> covered cuts are CHECKED (each must work: every covered
     cut is certified, so a failure of any is a soundness failure); for d1_z2 / d1_z6 cuts from A_sw \\ SafeU1 (the
     SwitchSafe pull-backs) are preferred.
  3. Route of a cut h0 by its provenance (first that applies; signatures sorted by (L, sid)):
       U7   g = phi^-1(h0) in Good_{<= 7-L}(c): a minimal word reaches E3 (stage 1+2 <= 9+7 = 16, stage 3 <= 16);
       S6   L = 2, g in E020 SafeGood_6(c): some word (or final-syllable variant) ends outside B16;
       SW   (d1_z2, d1_z6 only) L = 1, g in SwitchSafe_7(c) (E022 + E023 streamed), or L = 2, g in E022
            SwitchSafe_6(c): some word of g escapes, else SWITCHSHIFT: at the landed start X1 another legal cut M2 in
            Good_{<= 8-L}(c) is realised by relabelling identical wings and M2's base word (or a final-syllable variant)
            ends outside B16;
       SAFE the E021 scanned SAFE items of h0 (artifacts/E021/dw/cand_<tag>.bin, SCAP = 4 signatures, WCAP = 4 words):
            some word escapes.
  4. The chosen word (9 + L + |w| <= 17 moves) is transported to the X10 frame (every move an r54 OBTM move) and
     replayed from scratch on geom and cube3d from the (relabelled) X10: the end state is in E3 (some proper rotation;
     E3 includes the even wing-parity condition) and outside B16 (stage 3 <= 15; U7 routes: any E3 state, stage 3 <=
     16), both engines agree, and stage 1+2+3 <= 32.
Mutations (each must be rejected by the same checks): m1 the transport T_k dropped (the y0-frame word applied to Z
directly); m2a one move of the 9-move descent replaced; m2b SwitchShift disabled on a switch-triggered cube (the base
route of g must not escape).
"""
import collections
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e021_phys_check as R21  # noqa: E402  (sets E21_SCAP = E21_WCAP = 4)
import e022_switch_audit as AU  # noqa: E402
import e022_switch_prep as SP  # noqa: E402

P, PC, K3, KK = R21.P, R21.PC, R21.K3, R21.KK
EW, C, E10, S, PV = P.EW, P.C, P.E10, P.S, P.PV
A = P.A
FULL = P.FULL
CODES = (0, 18, 28, 46, 54, 56)
E020 = A("artifacts/E020")
E021 = A("artifacts/E021")
E022 = A("artifacts/E022")
E023 = A("artifacts/E023")
CERT = {12: "d1_z0", 16: "d1_z1", 27295: "d1_z2", 27307: "d1_z3", 27311: "d1_z4", 362340839: "d1_z5",
        362340847: "d1_z6", 362340857: "d1_z7", 362340861: "d1_z8"}
SWCLS = ("d1_z2", "d1_z6")


def load_set(p):
    return P.read_family(p)


def family_of(tag):
    if tag == "d1_z2":
        return load_set(os.path.join(E023, "pivot/fam_stream/d1_z2_Asw/good_masks_code0.txt"))
    if tag == "d1_z6":
        return load_set(os.path.join(E023, "pivot/fam/d1_z6_Asw/good_masks_code0.txt"))
    sc = os.path.join(E021, "safe_u1", tag, "good_masks_code0.txt")
    if os.path.exists(sc):
        return load_set(sc)
    return load_set(os.path.join(E021, "dw/fam/%s_U7S6/good_masks_code0.txt" % tag))


class Ctx:
    """class-independent data: Good layers, SafeGood_6, SwitchSafe_7 / _6 sets, calibration, r54 / cube3d moves"""

    def __init__(self):
        self.G = {}
        for b in range(8):
            for c in CODES:
                self.G[(b, c)] = load_set(os.path.join(E020, "good36/d%d/good_masks_code%d.txt" % (b, c)))
        self.layer = {}  # (c, g) -> minimal layer
        for (b, c), s in self.G.items():
            for g in s:
                if (c, g) not in self.layer or b < self.layer[(c, g)]:
                    self.layer[(c, g)] = b
        self.S6 = {c: load_set(os.path.join(E020, "safegood6/d6/good_masks_code%d.txt" % c)) for c in CODES}
        # SwitchSafe_7 (code 0: E022 verdict family incl. Good_<=6, plus E023 streamed SWITCH_SAFE); the SWITCH sets
        self.SW7 = {0: load_set(os.path.join(E022, "switchsafe7/d7_switch_c0/good_masks_code0.txt"))}
        self.SWITCH7 = {0: set()}
        with open(os.path.join(E022, "switchsafe7/d7_switch_c0/verdicts.tsv")) as f:
            hd = f.readline().rstrip("\n").split("\t")
            for line in f:
                r = dict(zip(hd, line.rstrip("\n").split("\t")))
                if r["verdict"] == "SWITCH_SAFE":
                    self.SWITCH7[0].add(int(r["mask"]))
        for b in range(4):
            p = os.path.join(E023, "stream/cap7_c0_b%d.tsv" % b)
            with open(p) as f:
                hd = f.readline().rstrip("\n").split("\t")
                for line in f:
                    r = dict(zip(hd, line.rstrip("\n").split("\t")))
                    if r["verdict"] == "SWITCH_SAFE":
                        self.SW7[0].add(int(r["mask"]))
                        self.SWITCH7[0].add(int(r["mask"]))
        self.SW6 = {c: load_set(os.path.join(E022, "switchsafe6/d6/good_masks_code%d.txt" % c)) for c in CODES}
        self.SWITCH6 = {c: set() for c in CODES}
        for c in CODES:
            with open(os.path.join(E022, "switchsafe6/out/c%d.tsv" % c)) as f:
                hd = f.readline().rstrip("\n").split("\t")
                for line in f:
                    r = dict(zip(hd, line.rstrip("\n").split("\t")))
                    if r["verdict"] == "SWITCH_SAFE":
                        self.SWITCH6[c].add(int(r["mask"]))
        self.cal = json.load(open(A("results/E021/depth12_shift_audit.json")))["transport"]["calibration"]["rule"]
        run = json.load(open(A("results/E021/depth12_words_run.json")))
        self.tag_of = {c["dense_id"]: c["tag"] for c in run["classes"] if c["depth"] == 1}
        r54 = json.load(open(A("artifacts/E012/r54_moves.json")))
        self.names36 = [m["name"] for m in r54["obtm"]]
        beta = json.load(open(A("artifacts/E017/cube3d_tables/beta_geom.json")))["beta_cube3d_to_geom"]
        self.beta = beta
        self.binv = [0] * 96
        for j, g in enumerate(beta):
            self.binv[g] = j
        self.el3 = {m: K3.BT81[R21.CUBE3D36[nm]] for m, nm in enumerate(self.names36)}
        self.fams, self.sigs, self.u7s6, self.cand = {}, {}, {}, {}

    def to3(self, X):
        return tuple(self.binv[X[self.beta[j]]] for j in range(96))

    def cls(self, tag):
        R21.set_tag(tag)
        if tag not in self.fams:
            self.fams[tag] = family_of(tag)
            self.sigs[tag] = P.read_sigs(tag)
            self.u7s6[tag] = load_set(os.path.join(E021, "dw/fam/%s_U7S6/good_masks_code0.txt" % tag))
            sc = os.path.join(E021, "safe_u1", tag, "good_masks_code0.txt")
            self.safeu1 = getattr(self, "safeu1", {})
            self.safeu1[tag] = load_set(sc) if os.path.exists(sc) else set(self.u7s6[tag])
            cp = os.path.join(E021, "dw", "cand_%s.bin" % tag)
            self.cand[tag] = P.read_cand(tag) if os.path.exists(cp) else {}
        return self.fams[tag], self.sigs[tag]


def phi_inv(phi, M):
    return R21.phi_inv(phi, M)


def legal_cuts(X13, lab):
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
    return pos_of, pairs, legal


def relabel_at(Xp, X13, lab, pos_of, pairs, s):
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
    return tuple(rel.get(l, l) for l in Xp)


def setup_cube(X, row, rng):
    """steps 1-2: X10, Z, transport, X' and its legal cuts; returns dict or (None, error)"""
    x0 = tuple(int(v) for v in row["x0"])
    moves9 = row["moves9"]
    z = tuple(row["z"])
    k = row["k"]
    tag = row["tag"]
    fam, sigs = X.cls(tag)
    X13, el36, rots = P.G["X13"], P.G["el36"], P.G["rots"]
    X10 = PV.build_cube(X13, x0, rng)
    st10, _ = X13.coord(X10)
    if st10 != P.canon_state(x0):
        return None, "start_coord"
    U9 = P.U_of(moves9)
    Z = C.mul(X10, U9)
    if X13.coord(Z)[0] != P.canon_state(z):
        return None, "prefix_coord"
    hname, ri = X.cal[k]["H"], X.cal[k]["rot"]
    R = rots[ri]
    MIR = PV.V.mirror_el()
    H, Hi = (C.identity, C.identity) if hname == "I" else (MIR, C.inv(MIR))
    Xp = C.mul(C.mul(H, C.mul(Z, C.inv(R))), Hi)
    stp, lab = X13.coord(Xp)
    if stp != P.G["y0c"]:
        return None, "transport_coord"
    pos_of, pairs, legal = legal_cuts(X13, lab)
    if len(legal) != 1024:
        return None, "legal_cuts_not_1024"
    cov = sorted(h for h in legal if h in fam)
    return dict(z=z, X10=X10, st10=st10, U9=U9, Z=Z, R=R, H=H, Hi=Hi, Xp=Xp, lab=lab, pos_of=pos_of, pairs=pairs, legal=legal,
                cov=cov, tag=tag, moves9=moves9, improper=hname != "I", k=k), None


def pick_cuts(X, cube, n, rng):
    tag = cube["tag"]
    cov = list(cube["cov"])
    rng.shuffle(cov)
    if tag in SWCLS:
        new = [h for h in cov if h not in X.safeu1[tag]]
        old = [h for h in cov if h in X.safeu1[tag]]
        half = min(len(new), max(n // 2, n - len(old)))
        return new[:half] + old[:n - half]
    return cov[:n]


def provenance(X, tag, h0):
    """[(kind, sid, L, code, g)] in priority order (first applicable decides)"""
    sigs = X.sigs[tag]
    out = []
    order = sorted(sigs, key=lambda q: (sigs[q]["L"], q))
    if tag in SWCLS and h0 not in X.safeu1[tag]:
        sw = []
        for sid in order:
            sg = sigs[sid]
            L, c = sg["L"], sg["code"]
            g = phi_inv(sg["phi"], h0)
            lay = X.layer.get((c, g), 99)
            if L + lay <= 7:
                sw.append(("U7", sid, L, c, g, False))
            elif L == 1 and c in X.SW7 and g in X.SW7[c]:
                sw.append(("SW", sid, L, c, g, g in X.SWITCH7[c]))
            elif L == 2 and g in X.SW6[c]:
                sw.append(("SW", sid, L, c, g, g in X.SWITCH6[c]))
        sw.sort(key=lambda t: (not t[5], t[2], t[1]))  # a SWITCH_SAFE g first (exercise SwitchShift)
        return [t[:5] for t in sw]
    for sid in order:
        sg = sigs[sid]
        L, c = sg["L"], sg["code"]
        g = phi_inv(sg["phi"], h0)
        if L + X.layer.get((c, g), 99) <= 7:
            out.append(("U7", sid, L, c, g))
    for sid in order:
        sg = sigs[sid]
        if sg["L"] == 2:
            g = phi_inv(sg["phi"], h0)
            if g in X.S6[sg["code"]]:
                out.append(("S6", sid, 2, sg["code"], g))
    if h0 not in X.u7s6[tag] and h0 in X.safeu1[tag]:
        its = sorted((sigs[sid]["L"], sid, g) for sid, g in X.cand[tag].get(h0, []))[:4]
        for L, sid, g in its:
            out.append(("SAFE", sid, L, sigs[sid]["code"], g))
    return out


def needed_masks(X, cube, cuts):
    """(code, mask) pairs whose words the replay may need, for the chosen cuts"""
    need = set()
    tag = cube["tag"]
    rots = P.G["rots"]
    for h0 in cuts:
        Xpr = realise_cut(cube, h0)
        if Xpr is None:
            continue
        for kind, sid, L, c, g in provenance(X, tag, h0):
            need.add((c, g))
            if kind == "SW":
                pm = X.sigs[tag][sid]["u"][0][1]
                Zc = C.mul(Xpr, P.U_of(pm))
                Rj = next((Rr for Rr in rots if EW.start_ok(C.mul(Zc, Rr), g, c)), None)
                if Rj is None:
                    continue
                X1 = C.mul(Zc, Rj)
                _, lab1, pairs1, legal1 = AU.pairs_and_cuts(X1)
                b = 8 - L
                for M2 in legal1:
                    if M2 != g and X.layer.get((c, M2), 99) <= b:
                        need.add((c, M2))
    return need


def realise_cut(cube, h0):
    s = cube["legal"][h0]
    X13 = P.G["X13"]
    Xpr = relabel_at(cube["Xp"], X13, cube["lab"], cube["pos_of"], cube["pairs"], s)
    st, labr = X13.coord(Xpr)
    if st != P.G["y0c"] or P.rowmask(labr) != h0:
        return None
    return Xpr


def variants(w):
    """w and every combination of inverted final-syllable moves (same length)"""
    ax = P.W["axis"][w[-1]]
    j = len(w) - 1
    idx = []
    while j >= 0 and P.W["axis"][w[j]] == ax:
        idx.append(j)
        j -= 1
    out = []
    for s in range(1 << len(idx)):
        v = list(w)
        for q, jj in enumerate(idx):
            if s >> q & 1:
                v[jj] = P.W["inv27"][v[jj]]
        out.append(v)
    return out


def end_status(Tb, Yp):
    rots = P.G["rots"]
    rr = next((r for r in rots if E10.e3_key(C.mul(Yp, r)) is not None), None)
    if rr is None:
        return None, None
    kk = E10.e3_key(C.mul(Yp, rr))
    return rr, not Tb.in_B16(kk)


def try_words(Tb, Xs, U, Rj, words, need_escape):
    """Xs . U . Rj is a stage-2 start; first word (variant) that reaches E3 (and escapes if need_escape)"""
    for w in words:
        for v in variants(w):
            Ev = EW.prod([P.W["el27"][x] for x in v])
            Yp = C.mul(C.mul(C.mul(Xs, U), Rj), Ev)
            rr, esc = end_status(Tb, Yp)
            if rr is None:
                continue
            if esc or not need_escape:
                return v, rr, esc
    return None


def solve_cut(X, Tb, WD, cube, h0, allow_switch=True):
    """route for cut h0: dict(kind, L, prefix, Rj, word, switch(M2 info), esc, Xs) or (None, reason)"""
    tag = cube["tag"]
    rots = P.G["rots"]
    Xpr = realise_cut(cube, h0)
    if Xpr is None:
        return None, "relabel"
    prov = provenance(X, tag, h0)
    if not prov:
        return None, "no_provenance"
    kind, sid, L, c, g = prov[0]
    pm = X.sigs[tag][sid]["u"][0][1]
    U = P.U_of(pm)
    Rj = next((Rr for Rr in rots if EW.start_ok(C.mul(C.mul(Xpr, U), Rr), g, c)), None)
    if Rj is None:
        return None, "start_" + kind
    rec = WD.get((c, g))
    if rec is None:
        return None, "words_missing"
    words = [w for _, _, w in rec["words"]]
    if kind == "SAFE":
        words = words[:4]
    need_esc = kind != "U7"
    got = try_words(Tb, Xpr, U, Rj, words, need_esc)
    base = dict(kind=kind, sid=sid, L=L, code=c, g=g, prefix=pm, U=U, Rj=Rj, Xs=Xpr, switch=None)
    if got:
        v, rr, esc = got
        base.update(word=v, rr=rr, esc=esc)
        return base, None
    if kind != "SW" or not allow_switch:
        return None, "no_escape_" + kind
    # SwitchShift: another legal cut M2 of the landed start X1 in Good_<=b(c), base word of M2
    X1 = C.mul(C.mul(Xpr, U), Rj)
    _, lab1, pairs1, legal1 = AU.pairs_and_cuts(X1)
    b = 8 - L
    for M2 in sorted(legal1):
        if M2 == g or X.layer.get((c, M2), 99) > b:
            continue
        rec2 = WD.get((c, M2))
        if rec2 is None:
            return None, "switch_words_missing"
        X2 = AU.relabel(X1, lab1, pairs1, legal1[M2])
        if any(C.colour(p) != C.colour(q) for p, q in zip(X1, X2)):
            return None, "switch_relabel_colours"
        if not EW.start_ok(X2, M2, c):
            return None, "switch_start"
        recs2, err = SP.mask_words_f0(rec2)
        if err:
            return None, "switch_words_" + err
        bi2 = min(range(len(recs2)), key=lambda i: (-len(recs2[i]["flips"]), EW.fsize(recs2[i]["end_code"], recs2[i]["flips"]), i))
        w2 = list(recs2[bi2]["w"])
        I = C.identity
        got2 = try_words(Tb, X2, I, I, [w2], True)
        if got2:
            v, rr, esc = got2
            # the switched cube in the X' frame (a relabelling of Xpr)
            Xs = C.mul(C.mul(X2, C.inv(Rj)), C.inv(U))
            base.update(word=v, rr=rr, esc=esc, Xs=Xs, switch=dict(M2=M2, layer=X.layer[(c, M2)]))
            return base, None
    return None, "switch_no_rescue"


def replay_route(X, Tb, cube, route, frame=True, moves9=None):
    """step 4: full word transported to the X10 frame, replayed on geom and cube3d.  Returns (ok, info)."""
    el36 = P.G["el36"]
    H, Hi, R = cube["H"], cube["Hi"], cube["R"]
    Rinv = C.inv(R)
    Rj = route["Rj"]
    gm = [el36[m] for m in route["prefix"]] + [C.mul(C.mul(Rj, P.W["el27"][x]), C.inv(Rj)) for x in route["word"]]
    tm = []
    idx36 = X.idx36
    for gg in gm:
        t_ = C.mul(C.mul(Rinv, C.mul(C.mul(Hi, gg), H)), R) if frame else gg
        mi = idx36.get(tuple(t_))
        if mi is None:
            return False, "move_not_obtm"
        tm.append(mi)
    # the relabelled X10 (identical-wing relabelling of the chosen cut and, if any, of the switch)
    Xs = route["Xs"]
    Zr = C.mul(C.mul(C.mul(Hi, Xs), H), R)
    X10r = C.mul(Zr, C.inv(cube["U9"]))
    if any(C.colour(p) != C.colour(q) for p, q in zip(cube["X10"], X10r)):
        return False, "relabel_colour"
    if P.G["X13"].coord(X10r)[0] != cube["st10"]:
        return False, "relabel_coord"
    full = list(moves9 if moves9 is not None else cube["moves9"]) + tm
    Y = X10r
    for m in full:
        Y = C.mul(Y, el36[m])
    rr, esc = end_status(Tb, Y)
    if rr is None:
        return False, "geom_not_e3"
    if route["kind"] != "U7" and not esc:
        return False, "geom_in_B16"
    Y3 = X.to3(X10r)
    for m in full:
        Y3 = K3.Cube.mul(Y3, X.el3[m])
    if Y3 != X.to3(Y):
        return False, "cube3d_state"
    if KK.key(K3.Cube.mul(Y3, X.to3(rr))) is None:
        return False, "cube3d_not_e3"
    return True, dict(moves=len(full), esc=esc, s3_bound=15 if esc else 16)


def read_walks(paths):
    rows = []
    for p in paths:
        for l in open(p):
            if not l.strip():
                continue
            t = l.rstrip("\n").split("\t")
            rows.append(dict(id=int(t[0]), x0=[int(v) for v in t[1:5]], moves9=[int(v) for v in t[5].split(",")],
                             eid=int(t[6]), z=[int(v) for v in t[7:11]], k=int(t[11]), src=os.path.basename(p)))
    return rows


def cmd_collect(a):
    walks, ncut, seed, planp, masksp = a[0].split(","), int(a[1]), int(a[2]), a[3], a[4]
    t0 = time.time()
    SP.init()
    AU.init()
    X = Ctx()
    rows = read_walks(walks)
    rng = random.Random(seed)
    need = set()
    plan = []
    for i, row in enumerate(rows):
        row["tag"] = CERT[row["eid"]]
        crng = random.Random(seed * 1000 + i)
        cube, err = setup_cube(X, row, crng)
        if err:
            plan.append(dict(row=row, error=err))
            continue
        cuts = pick_cuts(X, cube, ncut, rng)
        need |= needed_masks(X, cube, cuts)
        plan.append(dict(row=row, cube_seed=seed * 1000 + i, covered=len(cube["cov"]), cuts=cuts))
    with open(masksp, "w") as f:
        f.write("".join("%d %d\n" % cm for cm in sorted(need)))
    json.dump(dict(seed=seed, cuts_per_cube=ncut, walks=walks, plan=plan), open(planp, "w"), indent=1)
    print(json.dumps(dict(cubes=len(plan), errors=sum("error" in p for p in plan), masks=len(need),
                          seconds=round(time.time() - t0, 1))))
    return 0


def cmd_replay(a):
    planp, wpath, tabdir, seed, out = a[0], a[1], a[2], int(a[3]), a[4]
    t0 = time.time()
    SP.init()
    AU.init()
    X = Ctx()
    X.idx36 = {tuple(e): m for m, e in enumerate(P.G["el36"])} if "el36" in P.G else None
    Tb = PC.Tab(tabdir)
    plan = json.load(open(planp))
    WD = {}
    for m in EW.read_words(wpath):
        WD[(m["code"], m["mask"])] = m
    rng = random.Random(seed)
    res = dict(seed=plan["seed"], cuts_per_cube=plan["cuts_per_cube"], cases_total=0, cases_passed=0, by_d1_class={},
               cuts_checked=0, cuts_passed=0, routes=collections.Counter(), switch_triggered=0, improper_transport=0,
               covered_cuts=[], max_s12_len=0, max_s123_len=0, errors=collections.Counter(), examples=[])
    mut_pool_m1, mut_pool_m2a, mut_pool_m2b = [], [], []
    for p in plan["plan"]:
        row = p["row"]
        tag = row["tag"]
        res["cases_total"] += 1
        bc = res["by_d1_class"].setdefault(tag, dict(cases=0, passed=0, cuts_checked=0, switch_triggered=0))
        bc["cases"] += 1
        if "error" in p:
            res["errors"]["collect_" + p["error"]] += 1
            continue
        crng = random.Random(p["cube_seed"])
        cube, err = setup_cube(X, row, crng)
        if X.idx36 is None:
            X.idx36 = {tuple(e): m for m, e in enumerate(P.G["el36"])}
        if err:
            res["errors"][err] += 1
            continue
        res["improper_transport"] += cube["improper"]
        res["covered_cuts"].append(len(cube["cov"]))
        if not cube["cov"]:
            res["errors"]["closure_violation"] += 1
            continue
        ok_all = True
        first_ok = None
        for h0 in p["cuts"]:
            res["cuts_checked"] += 1
            bc["cuts_checked"] += 1
            route, why = solve_cut(X, Tb, WD, cube, h0)
            if route is None:
                res["errors"]["route_" + why] += 1
                ok_all = False
                continue
            good, info = replay_route(X, Tb, cube, route)
            if not good:
                res["errors"]["replay_" + info] += 1
                ok_all = False
                continue
            s12 = info["moves"]
            if s12 > 17 or (route["kind"] == "U7" and s12 > 16):
                res["errors"]["too_long"] += 1
                ok_all = False
                continue
            res["cuts_passed"] += 1
            res["routes"][route["kind"] + ("+switch" if route["switch"] else "")] += 1
            if route["switch"]:
                res["switch_triggered"] += 1
                bc["switch_triggered"] += 1
                mut_pool_m2b.append((cube, h0))
            res["max_s12_len"] = max(res["max_s12_len"], s12)
            res["max_s123_len"] = max(res["max_s123_len"], s12 + info["s3_bound"])
            if first_ok is None:
                first_ok = route
                if len(res["examples"]) < 6 or (route["switch"] and len(res["examples"]) < 9):
                    res["examples"].append(dict(tag=tag, depth10_id=row["id"], cut="%06x" % h0, kind=route["kind"],
                                                L=route["L"], code=route["code"], g="%06x" % route["g"],
                                                switch_M2=("%06x" % route["switch"]["M2"]) if route["switch"] else None,
                                                s12=s12, escape=info["esc"]))
        if ok_all and first_ok is not None:
            res["cases_passed"] += 1
            bc["passed"] += 1
            if X.cal[cube["k"]]["H"] != "I" or X.cal[cube["k"]]["rot"] != 0:
                mut_pool_m1.append((cube, first_ok))
            mut_pool_m2a.append((cube, first_ok))
    # mutations
    muts = dict(m1=dict(checked=0, rejected=0), m2a=dict(checked=0, rejected=0), m2b=dict(checked=0, rejected=0))
    mrng = random.Random(seed + 1)
    for cube, route in mut_pool_m1[:5]:
        # m1: no transport T_k; the y0-frame word applied to Z directly (moves not conjugated by H, R)
        muts["m1"]["checked"] += 1
        good, info = replay_route(X, Tb, cube, route, frame=False)
        muts["m1"]["rejected"] += not good
    nb = min(2, len(mut_pool_m2b))
    for cube, route in mut_pool_m2a[:5 - nb]:
        # m2a: one move of the 9-move descent replaced by a different move
        muts["m2a"]["checked"] += 1
        m9 = list(cube["moves9"])
        j = mrng.randrange(9)
        m9[j] = (m9[j] + 1 + mrng.randrange(35)) % 36
        Zm = C.mul(cube["X10"], P.U_of(m9))
        coord_ok = P.G["X13"].coord(Zm)[0] == P.canon_state(cube["z"])
        good, info = replay_route(X, Tb, cube, route, moves9=m9)
        muts["m2a"]["rejected"] += not (good and coord_ok)
    for cube, h0 in mut_pool_m2b[:nb]:
        # m2b: SwitchShift disabled: the base route of g must not escape
        muts["m2b"]["checked"] += 1
        route, why = solve_cut(X, Tb, WD, cube, h0, allow_switch=False)
        muts["m2b"]["rejected"] += route is None
    mt = sum(v["checked"] for v in muts.values())
    mr = sum(v["rejected"] for v in muts.values())
    cc = res["covered_cuts"]
    res["covered_cuts"] = dict(min=min(cc), median=sorted(cc)[len(cc) // 2], max=max(cc)) if cc else {}
    res["routes"] = dict(res["routes"])
    res["errors"] = dict(res["errors"])
    res["mutations"] = muts
    res["mutations_total"] = mt
    res["mutations_rejected"] = mr
    res["seconds"] = round(time.time() - t0, 1)
    res["status"] = "PASS" if (res["cases_passed"] == res["cases_total"] > 0 and res["cuts_passed"] == res["cuts_checked"]
                               and not res["errors"] and res["max_s12_len"] <= 17 and res["max_s123_len"] <= 32
                               and mt == 10 and mr == mt) else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("cases_total", "cases_passed", "by_d1_class", "cuts_checked", "cuts_passed", "routes",
                                          "switch_triggered", "max_s12_len", "max_s123_len", "mutations", "errors", "status",
                                          "seconds")}))
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    if len(sys.argv) == 7 and sys.argv[1] == "collect":
        sys.exit(cmd_collect(sys.argv[2:]))
    if len(sys.argv) == 7 and sys.argv[1] == "replay":
        sys.exit(cmd_replay(sys.argv[2:]))
    sys.exit(__doc__)
