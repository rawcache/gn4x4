#!/usr/bin/env python3
"""E035: finite facts behind the self-contained Bridge 1 / Bridge 2 proofs of Appendix C of the OBTM <= 52 paper and
behind the domain statements of Section 6.1 / Appendix A (physical states and twin relabellings).

    e035_bridge_facts.py <out.json> [n_random]

Read only: the sticker model (scripts/e017_cube3d.py, e017_cube3d_key.py), the r54 slot bijections and tables as built
by scripts/e034_transport_check.py (r54 source text parsed as data, artifacts/E012/r54_moves.json,
results/E013/sym_tables.txt, artifacts/E028/obtm_clean_targets.bin) and the stage-2 seed lines of
artifacts/E020/p2_tables.txt.  sigtab is refused by the E034 open guard.  Every item is exhaustive except (G), a
regression.

 (A) wing orbits: G = <36 OBTM moves, 24 rotations> has four orbits of 24 slots on the 96 sticker slots (centres,
     corners, two wing orbits); every wing position carries one slot of each wing orbit; (q, n) and (partner(q), n) lie
     in different wing orbits (48/48).  Hence no twin relabelling lambda_P with P nonempty lies in G (all 4,095 P).
 (B) low cut: in the r54 / stage-2 wing numbering, the LOW positions form the mask 0xFFF000 (canonical 0xFFF, the seed
     mask of the stage-2 tables) and f(P0, H_low) = 0 for the solved pairing P0.
 (C) centre entry: for each of the 6 stage-2 seeds (A, B, C), each of its 4 literal readings (B or its complement in
     the 16 non-A slots, C or its complement in A) and each of the 70 x 70 placements of the U and F colours, some
     rotation r puts every centre on its own colour's axis with centre normal form in C3' (the centre part of C3).
     C3 = C3' x {0, 1}.
 (D) K4 alignment: exactly 4 rotations (id and the three half turns about the axes) have solved centre normal form;
     their centre masks are the K4 orbit of the solved masks, and each permutes the 6 faces evenly.
 (E) collapse: the collapse map commutes with the 18 outer face turns and the 24 rotations on all 96 slots.
 (F) corners: each of the 36 OBTM moves acts on the 24 corner slots as the outer face turn of its face; the three
     quarter-turn rotations act on corners as (R L'), (U D'), (F B'); every rotation is a product of them.
 (H) self-containment of the definitions: LOW and C3, defined in E017 with the 29 BT stage-3 moves, are the same
     sets when defined with the 20 moves of H3_OBTM only (orbit of the least wing position (-3,-3,-1); orbit of the
     solved centre key, 29,400).
 (G) regression: random states reached by outer face turns and the K4 rotations: the collapse is defined, its
     edge-flip parity equals nu (flipped-wing count) mod 2, and it is legal exactly when bit = 0."""
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e034_transport_check as T  # noqa: E402  (installs the sigtab guard; model objects and r54 tables)

K, C, KEY = T.K, T.C, T.KEY
mul, inv = C.mul, C.inv


def orbits(gens, n):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for g in gens:
        for j in range(n):
            a, b = f(j), f(g[j])
            if a != b:
                par[a] = b
    out = {}
    for j in range(n):
        out.setdefault(f(j), []).append(j)
    return list(out.values()), f


def part_a():
    gens = T.OB + [T.SYM[k] for k in T.ROTS]
    orb, find = orbits(gens, 96)
    kinds = sorted((C.kind(o[0]), len(o)) for o in orb)
    wing = [j for j in range(96) if C.kind(j) == "wing"]
    wo = sorted({find(j) for j in wing})
    tw = {j: C.index[(KEY.partner(C.stickers[j][0]), C.stickers[j][1])] for j in wing}
    swap = sum(find(j) != find(tw[j]) for j in wing)
    one_each = sum(len({find(j) for j in wing if C.stickers[j][0] == p}) == 2 for p in KEY.WPOS)
    # lambda_P for every nonempty P: some slot is sent to another orbit, so lambda_P is not in G
    E = KEY.EIDX
    not_in_g = 0
    colour_ok = 0
    for P in range(1, 1 << 12):
        lam = list(range(96))
        for j in wing:
            if P >> E[KEY.edge_of(C.stickers[j][0])] & 1:
                lam[j] = tw[j]
        not_in_g += any(find(lam[j]) != find(j) for j in range(96))
        colour_ok += all(C.stickers[lam[j]][1] == C.stickers[j][1] for j in range(96))
    out = {"orbit_kinds_sizes": kinds, "wing_orbits": len(wo), "twin_slot_in_other_orbit": "%d/48" % swap,
           "wing_positions_with_one_slot_per_orbit": "%d/24" % one_each,
           "relabellings_not_in_G": "%d/4095" % not_in_g, "relabellings_colour_preserving": "%d/4095" % colour_ok}
    ok = (kinds == [("centre", 24), ("corner", 24), ("wing", 24), ("wing", 24)] and swap == 48 and one_each == 24
          and not_in_g == 4095 and colour_ok == 4095)
    return out, ok, find


def fval(pairs, H):
    """f(P, H) = q(P) xor #{pairs (a < b) with b in H} mod 2, q = crossing parity."""
    pr = [tuple(sorted(p)) for p in pairs]
    q = sum(1 for (a, b) in pr for (c, d) in pr if a < c < b < d)
    return (q + sum(1 for (a, b) in pr if H >> b & 1)) & 1


def part_b(R):
    widx = {p: i for i, p in enumerate(KEY.WPOS)}
    d = R["delta"]
    hlow = sum(1 << d[widx[p]] for p in KEY.LOW)
    p0 = {frozenset((d[widx[p]], d[widx[KEY.partner(p)]])) for p in KEY.WPOS}
    seeds = [tuple(map(int, l.split()[1:])) for l in open(T.A("artifacts/E020/p2_tables.txt")) if l.startswith("SEED")]
    canon = min(hlow, hlow ^ T.W24)
    out = {"H_low_mask": hex(hlow), "H_low_canonical": hex(canon), "solved_pairing_pairs": len(p0),
           "f_P0_H_low": fval([tuple(p) for p in p0], hlow), "f_P0_H_high": fval([tuple(p) for p in p0], hlow ^ T.W24),
           "seed_wing_mask_is_canonical_H_low": canon == 0xFFF}
    ok = len(p0) == 12 and out["f_P0_H_low"] == 0 and out["f_P0_H_high"] == 0 and canon == 0xFFF
    return out, ok, seeds


def part_c(R, seeds, c3set):
    """Centre entry of the stage-2 seeds."""
    c3c = {k[:3] for k in c3set}
    bits = {}
    for k in c3set:
        bits.setdefault(k[:3], set()).add(k[3])
    CS = R["CS"]                                  # cube3d centre slots, r54 index i -> slot CS[i] via gamma
    gi = {R["gamma"][i]: CS[i] for i in range(24)}            # r54 centre slot -> cube3d centre slot
    pos_of = {x: C.stickers[gi[x]][0] for x in range(24)}     # r54 slot -> position
    axis = {p: [a for a in range(3) if abs(p[a]) == 3][0] for p in KEY.CPOS}
    # A = 0xFF0000 must be the R and L face positions
    a_is_rl = all(axis[pos_of[x]] == 0 for x in range(16, 24))
    rots = [T.SYM[k] for k in T.ROTS]
    rmaps = [{p: C.stickers[r[KEY.SLOT0[p]]][0] for p in KEY.CPOS} for r in rots]   # P(r)(q)
    sub16 = [x for x in range(24) if not 0xFF0000 >> x & 1]
    from itertools import combinations
    cases = ok_cases = 0
    rot_counts = {}
    used = set()
    for code, A, B, Cm in seeds:
        nonA = [x for x in range(24) if not A >> x & 1]
        for Bl in (B, sum(1 << x for x in nonA) ^ B):
            for Cl in (Cm, A ^ Cm):
                # colour axis and sign per r54 slot; U/D pair on Bl, F/B on the rest of non-A, R on Cl, L on A minus Cl
                ud = [x for x in range(24) if Bl >> x & 1]
                fb = [x for x in nonA if not Bl >> x & 1]
                # rotations that put every centre on its own axis (independent of the U / F placement)
                good_r = []
                for ri, f in enumerate(rmaps):
                    col_axis = {}
                    for x in range(24):
                        col_axis[pos_of[x]] = 0 if A >> x & 1 else 1 if Bl >> x & 1 else 2
                    if all(col_axis[f[q]] == axis[q] for q in KEY.CPOS):
                        good_r.append(ri)
                for U in combinations(ud, 4):
                    Us = set(U)
                    for F in combinations(fb, 4):
                        Fs = set(F)
                        plus = {}
                        for x in range(24):
                            plus[pos_of[x]] = (Cl >> x & 1) if A >> x & 1 else (x in Us) if Bl >> x & 1 else (x in Fs)
                        cases += 1
                        hit = 0
                        for ri in good_r:
                            f = rmaps[ri]
                            m = [0, 0, 0]
                            for q in KEY.CPOS:
                                if plus[f[q]]:
                                    m[axis[q]] |= 1 << KEY.CRANK[q]
                            if KEY.normalise(m[1], m[2], m[0]) in c3c:
                                hit += 1
                                used.add(T.ROTS[ri])
                        ok_cases += hit > 0
                        rot_counts[hit] = rot_counts.get(hit, 0) + 1
    both = all(v == {0, 1} for v in bits.values())
    out = {"A_slots_are_R_L_faces": a_is_rl, "seeds": len(seeds), "literal_readings_per_seed": 4,
           "cases": cases, "cases_entering_E3_after_some_rotation": ok_cases,
           "rotations_that_work_histogram": {str(k): v for k, v in sorted(rot_counts.items())},
           "rotations_used": sorted(K.SYM48[k] for k in used),
           "rotations_used_in_D4h": "%d/%d" % (sum(k in T.D4H for k in used), len(used)),
           "C3_size": len(c3set), "C3_centre_normal_forms": len(c3c), "C3_is_C3prime_times_both_bits": both}
    ok = all(k in T.D4H for k in used) and a_is_rl and len(seeds) == 6 and cases == 6 * 4 * 4900 and ok_cases == cases and both and len(c3c) * 2 == len(c3set)
    return out, ok


def part_d():
    solved = KEY.SOLVED[1:4]
    hits = []
    for k in T.ROTS:
        kk = KEY.key(T.SYM[k])
        if kk is not None and kk[1:4] == solved:
            hits.append(k)
    mats = [K.SYM48[k] for k in hits]
    # K4 orbit of the solved raw masks (complement two of the three)
    ud, fb, rl = 0xFF & solved[0], solved[1], solved[2]
    raw = []
    for k in hits:
        Y = T.SYM[k]
        m = [0, 0, 0]
        for p in KEY.CPOS:
            a = [i for i in range(3) if abs(p[i]) == 3][0]
            n = C.stickers[Y[KEY.SLOT0[p]]][1]
            b = [i for i in range(3) if n[i]][0]
            if b == a and n[a] > 0:
                m[a] |= 1 << KEY.CRANK[p]
        raw.append(tuple(m))
    sm = raw[[K.SYM48[k] for k in hits].index(((1, 0, 0), (0, 1, 0), (0, 0, 1)))]
    orbit = {sm, (sm[0], sm[1] ^ 255, sm[2] ^ 255), (sm[0] ^ 255, sm[1] ^ 255, sm[2]), (sm[0] ^ 255, sm[1], sm[2] ^ 255)}

    def face_perm_even(M):
        faces = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        img = [faces.index(K.apply(M, v)) for v in faces]
        return T.parity(img) == 0
    def cubie_parities(k):
        Y = T.SYM[k]
        cp = [KEY.KPOS.index(KEY.pos_src(Y, p)) for p in KEY.KPOS]
        ep = [KEY.EIDX[KEY.edge_of(KEY.pos_src(Y, KEY.HIGHPOS[i]))] for i in range(12)]   # dedge positions
        return T.parity(cp), T.parity(ep)
    cpar = [cubie_parities(k) for k in hits]
    out = {"rotations_with_solved_centre_normal_form": len(hits), "matrices": mats,
           "corner_edge_parities_equal": "%d/%d" % (sum(a == b for a, b in cpar), len(cpar)),
           "masks_equal_K4_orbit_of_solved": set(raw) == orbit,
           "face_permutations_even": "%d/%d" % (sum(face_perm_even(M) for M in mats), len(mats))}
    ok = len(hits) == 4 and set(raw) == orbit and all(face_perm_even(M) for M in mats) and all(a == b for a, b in cpar)
    del ud, fb, rl
    return out, ok


def part_e():
    col = K.COLLAPSE
    tot = bad = 0
    for f in "URFDLB":
        for e in (1, 2, 3):
            m4, m3 = K.outer(C, f, e), K.outer(K.C3, f, e)
            for j in range(96):
                tot += 1
                bad += col[m4[j]] != m3[col[j]]
    rt = rb = 0
    for k in T.ROTS:
        M = K.SYM48[k]
        r4, r3 = C.element(M), K.C3.element(M)
        for j in range(96):
            rt += 1
            rb += col[r4[j]] != r3[col[j]]
    # the wide and inner moves do not commute (they are never lifted)
    nw = sum(any(col[E[j]] != K.outer(K.C3, T.FACES[m // 3 % 6], m % 3 + 1)[col[j]] for j in range(96))
             for m, E in enumerate(T.OB) if m >= 18)
    st = K.C3.stickers
    pos3 = sorted({p for p, _ in st})
    edges = [p for p in pos3 if sum(c != 0 for c in p) == 2]

    def ref(p):
        for ax in (1, 2):
            r = [j for j in range(K.C3.size) if st[j][0] == p and st[j][1][ax] != 0]
            if r:
                return r[0]
    even = 0
    for k in T.ROTS:
        r3 = K.C3.element(K.SYM48[k])
        fl = sum(r3[ref(p)] != ref(st[r3[ref(p)]][0]) for p in edges)
        even += fl % 2 == 0
    out = {"outer_face_turn_checks": tot, "outer_violations": bad, "rotation_checks": rt, "rotation_violations": rb,
           "rotations_with_even_edge_flip_sum": "%d/24" % even,
           "wide_moves_not_commuting": "%d/18" % nw}
    return out, bad == 0 and rb == 0 and tot == 1728 and rt == 2304 and even == 24


def part_f():
    cs = [j for j in range(96) if C.kind(j) == "corner"]
    ok_moves = 0
    for m, E in enumerate(T.OB):
        O = K.outer(C, T.FACES[m // 3 % 6], m % 3 + 1)
        ok_moves += all(E[j] == O[j] for j in cs)
    mat = {tuple(map(tuple, K.SYM48[k])): k for k in range(48)}
    basic = {"x": (((1, 0, 0), (0, 0, -1), (0, 1, 0)), "R", "L"), "y": (((0, 0, 1), (0, 1, 0), (-1, 0, 0)), "U", "D"),
             "z": (((0, -1, 0), (1, 0, 0), (0, 0, 1)), "F", "B")}
    found = {}
    for name, (M, f1, f2) in basic.items():
        r = T.SYM[mat[M]]
        hit = None
        for e1 in (1, 3):
            P = mul(K.outer(C, f1, e1), K.outer(C, f2, 4 - e1))
            if all(r[j] == P[j] for j in cs):
                hit = "%s%s %s%s" % (f1, "" if e1 == 1 else "'", f2, "'" if e1 == 1 else "")
        found[name] = hit
    # every rotation is a product of x, y, z
    gen = [T.SYM[mat[basic[n][0]]] for n in "xyz"]
    seen, fr = {C.identity}, [C.identity]
    while fr:
        nx = []
        for a in fr:
            for g in gen:
                b = mul(a, g)
                if b not in seen:
                    seen.add(b)
                    nx.append(b)
        fr = nx
    rots = {T.SYM[k] for k in T.ROTS}
    out = {"obtm_moves_act_on_corners_as_outer_face_turn": "%d/36" % ok_moves, "quarter_rotations_on_corners": found,
           "rotations_generated_by_x_y_z": "%d/24" % len(seen & rots), "group_size": len(seen)}
    return out, ok_moves == 36 and all(found.values()) and len(seen) == 24 and seen == rots


def part_h():
    h3o = [K.BT81[n] for _, n in K.H3[:20]]
    o, fr = {KEY.WPOS[0]}, [KEY.WPOS[0]]
    while fr:
        nx = []
        for p in fr:
            for E in h3o:
                for q in KEY.WPOS:
                    if KEY.pos_src(E, q) == p and q not in o:
                        o.add(q)
                        nx.append(q)
        fr = nx
    saved = KEY.H3EL
    try:
        KEY.H3EL = h3o
        c3o = set(KEY.c3_orbit())
    finally:
        KEY.H3EL = saved
    c3b = set(KEY.c3_orbit())
    out = {"least_wing_position": list(KEY.WPOS[0]), "LOW_from_H3_OBTM_equals_LOW": o == set(KEY.LOW),
           "C3_from_H3_OBTM_size": len(c3o), "C3_from_H3_OBTM_equals_C3": c3o == c3b}
    return out, o == set(KEY.LOW) and c3o == c3b and len(c3o) == 29400


def nu(Y):
    return sum(KEY.home(Y, p) not in KEY.LOW for p in KEY.LOW)


def part_g(n, rng, c3set):
    gens = [K.outer(C, f, e) for f in "URFDLB" for e in (1, 2, 3)]
    mat = {tuple(map(tuple, K.SYM48[k])): k for k in range(48)}
    k4 = [T.SYM[mat[M]] for M in (((1, 0, 0), (0, -1, 0), (0, 0, -1)), ((-1, 0, 0), (0, 1, 0), (0, 0, -1)),
                                  ((-1, 0, 0), (0, -1, 0), (0, 0, 1)))]
    tot = defined = flip_eq = legal_eq = in_r = r_legal = 0
    for t in range(n):
        Y = C.identity
        for _ in range(30):
            Y = mul(Y, rng.choice(gens))
        if t % 2:
            Y = mul(Y, rng.choice(k4))
        tot += 1
        kk = KEY.key(Y)
        lit = None
        for q in KEY.ROT_EL:
            f = mul(Y, q)
            if KEY.centres_literal(f):
                lit = f
                break
        s3 = KEY.collapse(lit) if lit is not None else None
        if s3 is None or kk is None:
            continue
        defined += 1
        legal, det = KEY.legal3(s3)
        flip_eq += det["flip"] == nu(Y) % 2
        legal_eq += legal == (kk[4] == 0 and det["flip"] == 0 and det["twist"] == 0)
        if kk == KEY.SOLVED:
            in_r += 1
            r_legal += legal
    out = {"states": tot, "collapse_defined": defined, "flip_parity_equals_nu": flip_eq,
           "legal_iff_bit0_flip0_twist0": legal_eq, "states_in_R": in_r, "R_states_legal": r_legal}
    return out, defined == tot and flip_eq == tot and legal_eq == tot and r_legal == in_r


def main(out_path, n_random=1000):
    t0 = time.time()
    R = T.r54_objects()
    c3set = set(KEY.c3_orbit())
    res = {"note": "E035 local checks (one implementation, on the E017 sticker model) behind Appendix C and the "
                   "Section 6.1 domain statements; the clean-room checker scripts/e035_indep_transport_check.py "
                   "re-derives (A), (B) and C3 = C3' x {0,1} independently."}
    a, ga, _ = part_a()
    b, gb, seeds = part_b(R)
    c, gc = part_c(R, seeds, c3set)
    d, gd = part_d()
    e, ge = part_e()
    f, gf = part_f()
    g, gg = part_g(n_random, random.Random(20261220), c3set)
    h, gh = part_h()
    res.update({"A_wing_orbits_relabellings": a, "B_low_cut_legality": b, "C_seed_centre_entry": c,
                "D_K4_alignment": d, "E_collapse_commutation": e, "F_corner_actions": f, "G_collapse_regression": g,
                "H_definitions_with_H3_OBTM_only": h})
    res["checks_pass"] = {"A": ga, "B": gb, "C": gc, "D": gd, "E": ge, "F": gf, "G": gg, "H": gh}
    import hashlib
    res["inputs_sha256"] = {r: hashlib.sha256(open(T.A(r), "rb").read()).hexdigest() for r in (
        "artifacts/E020/p2_tables.txt", "artifacts/E012/r54_moves.json", "results/E013/sym_tables.txt",
        "artifacts/E028/obtm_clean_targets.bin")}
    res["inputs_pinned"] = res["inputs_sha256"]["artifacts/E020/p2_tables.txt"] == \
        "c044a0810514faec21a2d06146f8723a2715529704cb72b33e64b53ff4972c72"     # results/E020/MANIFEST.sha256
    res["sigtab_opened"] = any("sigtab" in os.path.basename(p).lower() for p in T._OPENED)
    ok = all(res["checks_pass"].values()) and not res["sigtab_opened"] and res["inputs_pinned"]
    res["status"] = "PASS" if ok else "FAIL"
    res["seconds"] = round(time.time() - t0, 1)
    with open(out_path, "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({"status": res["status"], "pass": res["checks_pass"], "seconds": res["seconds"]}))
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) == 3 else 1000))
