#!/usr/bin/env python3
"""E017-A: cube3d isomorphism audit (A1) and sigtab-free target audit (A2).

  e017_cube3d_audit.py <tables_dir> <cube3d_audit.json> <sigtab_free_audit.json> <n_e3_cubes> <seed>

A1  * cube3d internal: 81 distinct / inverse- and O_h-closed BT moves, 54 reduced, 38 MOVE2 (rule), 29 H3, 48 O_h
      (24 det +1), 48x48 multiplication table, 16 D4h, 3x3x3 collapse homomorphism on the 18 outer turns (96 stickers).
    * geom.py: all sticker bijections beta (cube3d slot -> geom slot) with geom_M[beta(j)] = beta(cube3d_M[j]) for all 81
      named BT moves are enumerated (orbit propagation); counts under: moves only, moves + 48 symmetries, moves +
      normal preservation.  With the colour-preserving beta: 81 / 54 / 38 / 29 (E016 tables) / 16 (E016 D4h) / 48 equal.
    * r54 anchoring without geom: the centre slots and wing slots of r54 are read from the cycle4 definitions in the
      pinned r54 sources (text parse, nothing executed); the bijections cube3d -> r54 are enumerated on the 36 OBTM
      moves.  r54-format tables (54 BT centre/parity, 54 BT wing, 48 symmetries in r54 order) are written from cube3d
      and compared byte for byte with the geom-derived E012/E013 files.
A2  * the 18 literal targets (3 blocks x r54 kTargetRanks) are built on cube3d, raw ids by an own implementation of
      the r54 raw encoding; finish rotations rho_t are the proper rotations taking the target's a-colours to the R/L
      faces and its b-colours to a U/D-F/B face pair, with code = 2 * relative rank of c; compared 18/18 with sigtab.
    * improper symmetries: r^-1 m r is a BT move for all 24 reflections x 81 moves, and r^-1 X r is in E3.Rot (some
      proper rotation q gives (r^-1 X r) q in E3) for n random X in E3.Rot x 24 reflections."""
import itertools
import json
import os
import random
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e017_cube3d as K  # noqa: E402
import e017_cube3d_key as Q  # noqa: E402

R54 = os.path.join(ROOT, "third_party/4x4x4-obtm-54-research/research/phase1")
C = K.C4
mul, inv = K.Cube.mul, K.Cube.inv


# ---------------------------------------------------------------- generic bijection search
def orbits(gens, n):
    seen, out = [False] * n, []
    for s in range(n):
        if seen[s]:
            continue
        orb, fr = [s], [s]
        seen[s] = True
        while fr:
            nx = []
            for j in fr:
                for E in gens:
                    k = E[j]
                    if not seen[k]:
                        seen[k] = True
                        orb.append(k)
                        nx.append(k)
            fr = nx
        out.append(orb)
    return out


def propagate(A, B, base, img):
    """Partial bijection on the A-orbit of base with B[beta(j)] = beta(A[j]); None if inconsistent."""
    beta = {base: img}
    fr = [base]
    while fr:
        nx = []
        for j in fr:
            for Ea, Eb in zip(A, B):
                k, v = Ea[j], Eb[beta[j]]
                if k in beta:
                    if beta[k] != v:
                        return None
                else:
                    beta[k] = v
                    nx.append(k)
        fr = nx
    return beta


def all_bijections(A, B, n, m):
    """All bijections beta: [0,n) -> [0,m) (n == m) conjugating the A generators into the B generators by index."""
    per = []
    for orb in orbits(A, n):
        sols = []
        for img in range(m):
            b = propagate(A, B, orb[0], img)
            if b is not None and len(set(b.values())) == len(b):
                sols.append(b)
        per.append(sols)
    out = []
    for combo in itertools.product(*per):
        beta = {}
        for b in combo:
            beta.update(b)
        if len(beta) == n and len(set(beta.values())) == n:
            out.append([beta[j] for j in range(n)])
    return out


def transport(beta, E):
    """beta E beta^-1 as a source array on the target side."""
    r = [0] * len(E)
    for j, s in enumerate(E):
        r[beta[j]] = beta[s]
    return tuple(r)


# ---------------------------------------------------------------- r54 sources (text only)
def r54_cycles(fname, func):
    src = open(os.path.join(R54, fname)).read()
    body = src[src.index(f"void {func}("):]
    body = body[:body.index("\n}\n")]
    cases = {}
    for mt in re.finditer(r"case (\d+):(.*?)(?=case \d+:|default:)", body, re.S):
        cases[int(mt.group(1))] = [tuple(map(int, c)) for c in re.findall(r"cycle4\(values, (\d+), (\d+), (\d+), (\d+), turn\)", mt.group(2))]
    return cases


def cycle_apply(values, cyc, turn):
    i, j, k, l = cyc
    a, b, c, d = values[i], values[j], values[k], values[l]
    if turn == 0:
        values[i], values[j], values[k], values[l] = d, a, b, c
    elif turn == 1:
        values[i], values[j], values[k], values[l] = c, d, a, b
    else:
        values[i], values[j], values[k], values[l] = b, c, d, a


def r54_move(cases, m):
    v = list(range(24))
    for cyc in cases[m // 3]:
        cycle_apply(v, cyc, m % 3)
    return tuple(v)


def r54_target_ranks():
    src = open(os.path.join(R54, "enhanced_dense_bfs_mt.cpp")).read()
    return [int(x) for x in re.search(r"kTargetRanks = \{([^}]*)\}", src).group(1).split(",")]


CH = [[0] * 25 for _ in range(25)]
for n in range(25):
    CH[n][0] = CH[n][n] = 1
    for k in range(1, n):
        CH[n][k] = CH[n - 1][k] + CH[n - 1][k - 1]


def rank_mask(mask, n, k):
    r, rem = 0, k
    for p in range(n - 1, -1, -1):
        if mask >> p & 1:
            r += CH[p][rem]
            rem -= 1
    return r


def positions(mask):
    return [p for p in range(24) if mask >> p & 1]


def relative_rank(container, sel, k):
    pos = positions(container)
    ref = sel >> pos[-1] & 1
    r, rem = 0, k
    for idx in range(len(pos) - 2, -1, -1):
        if (sel >> pos[idx] & 1) != ref:
            r += CH[idx][rem]
            rem -= 1
    return r


def relative_unrank(r, pos, k):
    sel, rem = 0, k
    for idx in range(len(pos) - 2, -1, -1):
        if r >= CH[idx][rem]:
            r -= CH[idx][rem]
            rem -= 1
            sel |= 1 << pos[idx]
    return sel


def raw_encode(a, b, c, par):
    full = (1 << 24) - 1
    return rank_mask(a, 24, 8) * 450450 + ((relative_rank(full ^ a, b, 8) * 35 + relative_rank(a, c, 4)) << 1 | par)


def parity(p):
    return Q.parity(list(p))


# ---------------------------------------------------------------- main
def main(tdir, out_a1, out_a2, n_e3, seed):
    t0 = time.time()
    a1 = {"cube3d": {}, "geom": {}, "r54": {}}
    ok = True
    # ---- cube3d internal
    names = list(K.BT81)
    els = [K.BT81[n] for n in names]
    elset = set(els)
    a1["cube3d"]["bt81_distinct"] = len(elset) == 81
    a1["cube3d"]["bt81_inverse_closed"] = all(inv(E) in elset for E in els)
    a1["cube3d"]["bt81_Oh_conjugation_closed"] = all(mul(mul(inv(S), E), S) in elset for S in K.SYMEL for E in els)
    a1["cube3d"]["bt54"] = len(K.BT54)
    a1["cube3d"]["move2"] = len(K.MOVE2)
    a1["cube3d"]["h3"] = len(K.H3)
    symidx = {E: k for k, E in enumerate(K.SYMEL)}
    table = [[symidx.get(mul(K.SYMEL[a], K.SYMEL[b]), -1) for b in range(48)] for a in range(48)]
    a1["cube3d"]["sym48_distinct"] = len(symidx) == 48
    a1["cube3d"]["sym48_mult_table_closed"] = all(x >= 0 for r in table for x in r)
    a1["cube3d"]["sym48_proper"] = sum(K.det(M) == 1 for M in K.SYM48)
    # element of a matrix product: element(M1 M2) = element(M2) * element(M1) under the right-action convention
    a1["cube3d"]["sym48_matrix_homomorphism"] = all(
        C.element(K.matmul(K.SYM48[a], K.SYM48[b])) == mul(K.SYMEL[b], K.SYMEL[a]) for a in range(48) for b in range(48))
    a1["cube3d"]["d4h16"] = len(K.D4H16)
    a1["cube3d"]["d4h16_subgroup"] = all(table[a][b] in K.D4H16 for a in K.D4H16 for b in K.D4H16)
    col_bad = 0
    for nm, fc, e in K.OUTER18:
        E4, E3 = K.outer(C, fc, e), K.outer(K.C3, fc, e)
        col_bad += sum(K.COLLAPSE[E4[j]] != E3[K.COLLAPSE[j]] for j in range(96))
    a1["cube3d"]["collapse_homomorphism_checks"] = 18 * 96
    a1["cube3d"]["collapse_homomorphism_violations"] = col_bad
    a1["cube3d"]["collapse_surjective"] = len(set(K.COLLAPSE)) == 54
    ok &= all(a1["cube3d"][k] for k in ("bt81_distinct", "bt81_inverse_closed", "bt81_Oh_conjugation_closed",
                                         "sym48_distinct", "sym48_mult_table_closed", "sym48_matrix_homomorphism",
                                         "d4h16_subgroup", "collapse_surjective")) and col_bad == 0
    ok &= (len(K.BT54), len(K.MOVE2), len(K.H3), a1["cube3d"]["sym48_proper"], len(K.D4H16)) == (54, 38, 29, 24, 16)

    # ---- geom.py
    sys.path.insert(0, os.path.join(ROOT, "src", "geometry"))
    import e012_bt_verify as V12  # geom-based (comparison only)
    G = V12.C
    gels = [V12.block_el(n[0], tuple(int(x) for x in n[2:n.index("]")]), int(n[-1])) for n in names]
    sols = all_bijections(els, gels, 96, 96)
    grots = V12.closure([G.parse(t)[0] for t in ("x", "y", "z")])
    MIR = V12.mirror_el()
    gsyms = set(grots) | {G.mul(MIR, r) for r in grots}
    with_syms = [b for b in sols if {transport(b, S) for S in K.SYMEL} == gsyms]
    with_normals = [b for b in sols if all(G.slots[b[j]][1] == C.stickers[j][1] for j in range(96))]
    a1["geom"]["bijections_moves_only"] = len(sols)
    a1["geom"]["bijections_moves_and_48_symmetries"] = len(with_syms)
    a1["geom"]["bijections_moves_and_normals"] = len(with_normals)
    a1["geom"]["centraliser_note"] = ("moves alone fix beta up to the corner twist (Z3) and the wing sticker swap (Z2), "
                                      "both of which commute with every turn; the 24 reflections remove the twist but not "
                                      "the wing swap, which commutes with every isometry; colour (normal) preservation "
                                      "leaves exactly one beta")
    beta = with_normals[0] if len(with_normals) == 1 else None
    if beta is not None:
        a1["geom"]["beta_is_coordinate_identity"] = all(G.slots[beta[j]] == C.stickers[j] for j in range(96))
        a1["geom"]["beta_in_moves_and_syms_set"] = beta in with_syms
        a1["geom"]["bt81_equal"] = sum(transport(beta, K.BT81[n]) == g for n, g in zip(names, gels))
        e12 = json.load(open(os.path.join(ROOT, "results/E012/bt_moves.json")))
        a1["geom"]["move2_list_equal_E012"] = K.MOVE2 == e12["rl_preserving_reduced_moves"]
        gt = json.load(open(os.path.join(ROOT, "artifacts/E016/geom/geom_tables.json")))
        h3g = {n: tuple(p) for n, p in zip(gt["moves"], gt["move_perm"])}
        a1["geom"]["h3_29_equal_E016"] = sum(transport(beta, K.BT81[b]) == h3g[a] for a, b in K.H3)
        d16 = {tuple(p) for p in gt["sym_perm"]}
        a1["geom"]["d4h16_equal_E016"] = {transport(beta, K.SYMEL[k]) for k in K.D4H16} == d16
        a1["geom"]["sym48_equal_geom"] = {transport(beta, S) for S in K.SYMEL} == gsyms
        gidx = {transport(beta, S): k for k, S in enumerate(K.SYMEL)}
        a1["geom"]["sym48_mult_table_equal"] = all(gidx[G.mul(transport(beta, K.SYMEL[a]), transport(beta, K.SYMEL[b]))]
                                                   == table[a][b] for a in range(48) for b in range(48))
        a1["geom"]["rotations_det_plus1_equal_geom_rotations"] = {transport(beta, K.SYMEL[k]) for k in range(24)} == set(grots)
        ok &= (a1["geom"]["beta_is_coordinate_identity"] and a1["geom"]["bt81_equal"] == 81
               and a1["geom"]["move2_list_equal_E012"] and a1["geom"]["h3_29_equal_E016"] == 29
               and a1["geom"]["d4h16_equal_E016"] and a1["geom"]["sym48_equal_geom"]
               and a1["geom"]["sym48_mult_table_equal"] and a1["geom"]["rotations_det_plus1_equal_geom_rotations"])
    else:
        ok = False
    json.dump({"beta_cube3d_to_geom": beta}, open(os.path.join(tdir, "beta_geom.json"), "w"))

    # ---- r54 anchoring (no geom)
    cc = r54_cycles("full_orbit_index.cpp", "center_move")
    ec = r54_cycles("enhanced_dense_bfs_mt.cpp", "move_edges")
    fam = ["U", "R", "F", "D", "L", "B"]

    def obtm(m):
        f = fam[m // 3 % 6]
        return K.bt_move(C, f, (1, 2) if m >= 18 else (1,), m % 3 + 1)
    ob = [obtm(m) for m in range(36)]
    CS = [j for j in range(96) if C.kind(j) == "centre"]
    cidx = {j: i for i, j in enumerate(CS)}
    WP = Q.WPOS
    widx = {p: i for i, p in enumerate(WP)}

    def centre_src(E):
        return tuple(cidx[E[j]] for j in CS)

    def wing_src(E):
        return tuple(widx[Q.pos_src(E, p)] for p in WP)
    r54c = [r54_move(cc, m) for m in range(36)]
    r54w = [r54_move(ec, m) for m in range(36)]
    gam = all_bijections([centre_src(E) for E in ob], r54c, 24, 24)
    dlt = all_bijections([wing_src(E) for E in ob], r54w, 24, 24)
    a1["r54"]["centre_bijections_on_36_obtm"] = len(gam)
    a1["r54"]["wing_bijections_on_36_obtm"] = len(dlt)
    r54mv = json.load(open(os.path.join(ROOT, "artifacts/E012/r54_moves.json")))
    a1["r54"]["r54_centre_move_text_parse_equals_r54_dump"] = all(list(r54c[m]) == r54mv["obtm"][m]["values"] for m in range(36))
    a1["r54"]["obtm_wing_parity_equals_r54"] = all(parity(wing_src(ob[m])) == r54mv["obtm"][m]["parity"] for m in range(36))
    ok &= len(gam) == 1 and len(dlt) == 1 and a1["r54"]["r54_centre_move_text_parse_equals_r54_dump"]
    gamma, delta = gam[0], dlt[0]

    def c54(E):
        return transport(gamma, centre_src(E))

    def w54(E):
        return transport(delta, wing_src(E))
    # 48 symmetries in r54 order
    r54syms = [tuple(s) for s in r54mv["symmetries"]]
    sym_of = {}
    for k in range(48):
        hits = [kk for kk in range(48) if c54(K.SYMEL[kk]) == r54syms[k]]
        sym_of[k] = hits
    a1["r54"]["r54_sym_matched_by_exactly_one_cube3d_sym"] = all(len(v) == 1 for v in sym_of.values())
    a1["r54"]["r54_sym_order_proper_flags"] = [int(K.det(K.SYM48[sym_of[k][0]]) == 1) for k in range(48)] if a1["r54"]["r54_sym_matched_by_exactly_one_cube3d_sym"] else None
    rdir = os.path.join(tdir, "r54")
    os.makedirs(rdir, exist_ok=True)
    btn = [m["name"] for m in r54mv["bt"]]
    lines_m, lines_w, bt_eq = [], [], 0
    for mi, n in enumerate(btn):
        E = K.BT81[n]
        src = c54(E)
        dest = [0] * 24
        for x in range(24):
            dest[src[x]] = x
        par = parity(w54(E))
        bt_eq += list(src) == r54mv["bt"][mi]["values"] and par == r54mv["bt"][mi]["parity"]
        lines_m.append(" ".join(map(str, [par] + dest)))
        lines_w.append(" ".join(map(str, [mi, par] + list(src) + list(w54(E)))))
    a1["r54"]["bt54_equal_r54_bt_tables"] = bt_eq
    open(os.path.join(rdir, "bt_moves_r54_cube3d.txt"), "w").write("\n".join(lines_m) + "\n")
    open(os.path.join(rdir, "bt_wing_cube3d.txt"), "w").write("\n".join(lines_w) + "\n")
    lines_s = []
    for k in range(48):
        S = K.SYMEL[sym_of[k][0]]
        lines_s.append(" ".join(map(str, [k, int(K.det(K.SYM48[sym_of[k][0]]) == 1)] + list(c54(S)) + list(w54(S)))))
    open(os.path.join(rdir, "sym_tables_cube3d.txt"), "w").write("\n".join(lines_s) + "\n")

    def same(a, b):
        return open(a).read().split() == open(b).read().split()
    a1["r54"]["bt_moves_equal_E012_geom_file"] = same(os.path.join(rdir, "bt_moves_r54_cube3d.txt"),
                                                      os.path.join(ROOT, "results/E012/bt_moves_r54_geom.txt"))
    a1["r54"]["bt_wing_equal_E013_geom_file"] = same(os.path.join(rdir, "bt_wing_cube3d.txt"),
                                                     os.path.join(ROOT, "results/E013/bt_wing_geom.txt"))
    a1["r54"]["sym_tables_equal_E013_geom_file"] = same(os.path.join(rdir, "sym_tables_cube3d.txt"),
                                                        os.path.join(ROOT, "results/E013/sym_tables.txt"))
    ok &= bt_eq == 54 and a1["r54"]["r54_sym_matched_by_exactly_one_cube3d_sym"]
    ok &= a1["r54"]["bt_moves_equal_E012_geom_file"] and a1["r54"]["bt_wing_equal_E013_geom_file"]
    ok &= a1["r54"]["sym_tables_equal_E013_geom_file"]
    json.dump({"gamma_centre_cube3d_to_r54": gamma, "delta_wing_cube3d_to_tpr": delta,
               "r54_sym_to_cube3d_sym": {k: v[0] for k, v in sym_of.items()}}, open(os.path.join(tdir, "r54_maps.json"), "w"))
    a1["seconds"] = round(time.time() - t0, 1)
    a1["status"] = "PASS" if ok else "FAIL"
    json.dump(a1, open(out_a1, "w"), indent=1)

    # ================================================================ A2
    t1 = time.time()
    a2 = {}
    ok2 = True
    ranks = r54_target_ranks()
    a2["r54_kTargetRanks"] = ranks
    full = (1 << 24) - 1
    tg = []
    for blk in range(3):
        a = sum(1 << p for p in range(8 * blk, 8 * blk + 8))
        b = relative_unrank(0, positions(full ^ a), 8)
        for cr in ranks:
            c = relative_unrank(cr, positions(a), 4)
            tg.append((raw_encode(a, b, c, 0), a, b, c))
    # sigtab (comparison only)
    sigpath = None
    for dp, _, fs in os.walk(os.path.join(ROOT, "artifacts/byun")):
        if "sigtab.bin" in fs:
            sigpath = os.path.join(dp, "sigtab.bin")
    buf = open(sigpath, "rb").read()
    n = int.from_bytes(buf[8 + 36 * 24: 12 + 36 * 24], "little")
    sigs = []
    off = 12 + 36 * 24
    for t in range(n):
        raw = int.from_bytes(buf[off:off + 8], "little")
        code = buf[off + 8]
        rho = list(buf[off + 9: off + 33])
        sigs.append((raw, code, rho))
        off += 33
    a2["sigtab_file"] = os.path.relpath(sigpath, ROOT)
    a2["sigtab_targets"] = n
    ok2 &= n == 18
    # physical colour roles on r54 slots: a-slots hold the "A" pair (c = A+), b-slots "B", rest "C"
    inv_gamma = {g: j for j, g in enumerate(gamma)}
    rots = list(range(24))
    blocks = [sum(1 << p for p in range(8 * k, 8 * k + 8)) for k in range(3)]
    rows, match_raw, match_code, rho_in, uniq = [], 0, 0, 0, []
    for t, (raw, a, b, c) in enumerate(tg):
        cands = []
        for r in rots:
            src = c54(K.SYMEL[r])
            a2m = sum(1 << x for x in range(24) if a >> src[x] & 1)
            b2m = sum(1 << x for x in range(24) if b >> src[x] & 1)
            c2m = sum(1 << x for x in range(24) if c >> src[x] & 1)
            if a2m == blocks[2] and b2m in (blocks[0], blocks[1]):
                cands.append((r, 2 * relative_rank(a2m, c2m, 4), w54(K.SYMEL[r])))
        sraw, scode, srho = sigs[t]
        match_raw += raw == sraw
        same_code = [x for x in cands if x[1] == scode]
        match_code += bool(same_code)
        hit = [x[0] for x in same_code if list(x[2]) == srho or list(inv(x[2])) == srho]
        rho_in += bool(hit)
        chosen = min(same_code)[0] if same_code else None
        uniq.append(len(same_code))
        rows.append({"t": t, "raw": raw, "sigtab_raw": sraw, "candidates_axis_frame": len(cands),
                     "candidates_with_code": [x[0] for x in same_code], "code": same_code[0][1] if same_code else None,
                     "sigtab_code": scode, "sigtab_rho_equals_wing_action_of": hit,
                     "rho_wing_even": all(parity(x[2]) == 0 for x in same_code),
                     "chosen_rotation_cube3d": chosen})
    a2["targets"] = rows
    a2["raw_ids_equal_sigtab"] = match_raw
    a2["codes_reproduced"] = match_code
    a2["sigtab_rho_is_wing_action_of_a_cube3d_frame_rotation"] = rho_in
    a2["frame_rotation_candidates_per_target"] = sorted(set(uniq))
    a2["all_candidate_rho_even"] = all(r["rho_wing_even"] for r in rows)
    ok2 &= match_raw == 18 and match_code == 18 and rho_in == 18 and a2["all_candidate_rho_even"]
    # rotation wing parities
    a2["rotation_wing_actions_even"] = sum(parity(w54(K.SYMEL[r])) == 0 for r in range(24))
    ok2 &= a2["rotation_wing_actions_even"] == 24
    # targets file for verify_bt10_nosigtab: t raw code rho[24] (the sigtab-matching candidate, chosen on cube3d)
    with open(os.path.join(rdir, "targets_cube3d.txt"), "w") as f:
        f.write("# t raw code rho[24]   (cube3d: r54 target construction, own raw encoding, frame rotation chosen as the\n"
                "# smallest cube3d rotation index whose code matches; rho = its wing source array in TPR numbering)\n")
        for row, (raw, a, b, c) in zip(rows, tg):
            r = row["chosen_rotation_cube3d"]
            f.write(" ".join(map(str, [row["t"], raw, row["code"]] + list(w54(K.SYMEL[r])))) + "\n")
    a2["chosen_rho_equals_sigtab_rho"] = sum(list(w54(K.SYMEL[row["chosen_rotation_cube3d"]])) == sigs[row["t"]][2]
                                             for row in rows)
    # improper symmetries
    impro = [k for k in range(48) if K.det(K.SYM48[k]) == -1]
    elset = set(K.BT81.values())
    a2["improper_conj_bt81"] = sum(mul(mul(inv(K.SYMEL[r]), E), K.SYMEL[r]) in elset for r in impro for E in K.BT81.values())
    ok2 &= a2["improper_conj_bt81"] == 24 * 81
    # Good_6 image invariance over all code-matching frame rotations (the frame choice cannot change any coverage set)
    W24 = (1 << 24) - 1

    def img(A, h):
        return sum(1 << A[j] for j in range(24) if h >> j & 1)

    def cn(h):
        return h ^ W24 if h & 0x800000 else h
    good = {c: [int(ln, 16) for ln in open(os.path.join(ROOT, f"artifacts/E012/good_bt/d6/good_masks_code{c}.txt"))
                if ln.strip() and ln[0] != "#"] for c in (0, 18, 28, 46, 54, 56)}
    inv_tot = inv_eq = 0
    for row in rows:
        t = row["t"]
        G0 = sorted(cn(img(sigs[t][2], h)) for h in good[sigs[t][1]])
        for r in row["candidates_with_code"]:
            inv_tot += 1
            inv_eq += sorted(cn(img(w54(K.SYMEL[r]), h)) for h in good[sigs[t][1]]) == G0
    a2["good6_image_equal_to_sigtab_rho_image_over_all_code_matching_frames"] = f"{inv_eq}/{inv_tot}"
    ok2 &= inv_eq == inv_tot
    # E3.Rot under the 24 reflections: invariant exactly for the 8 reflections fixing the R/L axis (frame-dependent
    # predicate); the proof uses conjugated words and the conjugation-invariance of the target set R (next test)
    c3 = Q.c3_orbit()
    rng = random.Random(seed)
    h3 = [K.BT81[b] for _, b in K.H3]
    per = {r: 0 for r in impro}
    for i in range(n_e3):
        Y = C.identity
        for _ in range(40):
            Y = mul(Y, rng.choice(h3))
        assert Q.in_e3(Y, c3)
        X = mul(Y, K.SYMEL[rng.randrange(24)])
        for r in impro:
            Z = mul(mul(inv(K.SYMEL[r]), X), K.SYMEL[r])
            per[r] += any(Q.in_e3(mul(Z, K.SYMEL[q]), c3) for q in range(24))
    d4 = [r for r in impro if r in K.D4H16]
    a2["E3Rot_reflection_test"] = {"cubes": n_e3, "d4h_reflections": len(d4),
                                   "d4h_reflection_pass": sum(per[r] for r in d4),
                                   "other_reflection_pass": sum(per[r] for r in impro if r not in d4),
                                   "other_reflection_tested": n_e3 * (24 - len(d4)),
                                   "note": "E3.Rot is a colour-named predicate, invariant under conjugation exactly by the "
                                           "8 R/L-fixing reflections (as E013 found for E3); for the other reflections the "
                                           "proof conjugates the stage-3 word and uses the next test"}
    ok2 &= len(d4) == 8 and a2["E3Rot_reflection_test"]["d4h_reflection_pass"] == 8 * n_e3
    # stage-3 target set R and 3x3x3 legality: invariant under conjugation by all 48 symmetries, up to a rotation
    outer = [K.outer(C, f, e) for _, f, e in K.OUTER18]
    rp = lp = rt = 0
    for i in range(n_e3):
        Y = C.identity
        for _ in range(30):
            Y = mul(Y, rng.choice(outer))
        for k in range(48):
            Z = mul(mul(inv(K.SYMEL[k]), Y), K.SYMEL[k])
            rt += 1
            rp += any(Q.key(mul(Z, K.SYMEL[q])) == Q.SOLVED for q in range(24))
            lp += Q.reduced_legal(Z)
    a2["target_R_conjugation_test"] = {"states": n_e3, "symmetries": 48, "tested": rt, "in_R_up_to_rotation": rp,
                                       "legal_collapse": lp}
    ok2 &= rp == lp == rt == 48 * n_e3
    a2["c3_orbit_size"] = len(c3)
    ok2 &= len(c3) == 29400
    a2["seconds"] = round(time.time() - t1, 1)
    a2["status"] = "PASS" if ok2 else "FAIL"
    json.dump(a2, open(out_a2, "w"), indent=1)
    print(json.dumps({"A1": a1["status"], "A2": a2["status"]}))
    sys.exit(0 if ok and ok2 else 1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
