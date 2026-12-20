"""Release check (E018): re-derive every model table the verifiers read, from the sticker model alone, and compare.

Shipped in the clean-room release as scripts/rel_cube3d_check.py.  Needs no geom.py, no sigtab, no network:
  1. cube3d internal checks (81 BT moves distinct, inverse- and O_h-closed; 48x48 table; matrix homomorphism;
     D4h subgroup; collapse commutes with the 18 outer turns; alphabet sizes 54 / 38 / 29 / 24 / 16);
  2. exports stickers/moves81/sym48/h3_29/cube3_outer18 tables and compares them byte for byte with the shipped
     artifacts/E017/cube3d_tables/*.tsv;
  3. anchors the model to the r54 slot numbering by text-parsing the two MIT-licensed r54 headers (nothing executed)
     and enumerating the centre and wing bijections on the 36 OBTM moves (must be unique);
  4. writes the r54-format BT move, wing and symmetry tables and compares them with the shipped cube3d tables AND the
     E012/E013 geom-derived files (results/E012/bt_moves_r54_geom.txt, results/E013/{bt_wing_geom,sym_tables}.txt);
  5. builds the 18 literal targets WITHOUT sigtab: raw ids by an own encoding of (block, r54 centre rank); for the
     recorded centre code of each target (the certificate convention pinned in the shipped targets file) it
     enumerates the model's frame rotations realising that code, takes the smallest, and regenerates the targets file
     byte for byte (artifacts/E017/cube3d_tables/r54/targets_cube3d.txt).
Usage: python3 -I scripts/rel_cube3d_check.py <outdir> <out.json>"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e017_cube3d as K  # noqa: E402
import e017_cube3d_audit as A  # noqa: E402  (helpers only; its main() needs historical inputs not shipped)
import e017_cube3d_key as Q  # noqa: E402

C = K.C4
mul, inv = K.Cube.mul, K.Cube.inv
TAB = os.path.join(ROOT, "artifacts/E017/cube3d_tables")


def rd(p):
    with open(p, "rb") as f:
        return f.read()


def main(outdir, outjson):
    t0 = time.time()
    os.makedirs(os.path.join(outdir, "r54"), exist_ok=True)
    res = {"cube3d": {}, "tables": {}, "r54": {}, "targets": {}}
    ok = True
    # 1. internal
    els = list(K.BT81.values())
    es = set(els)
    c = res["cube3d"]
    c["bt81_distinct"] = len(es) == 81
    c["bt81_inverse_closed"] = all(inv(E) in es for E in els)
    c["bt81_Oh_conjugation_closed"] = all(mul(mul(inv(S), E), S) in es for S in K.SYMEL for E in els)
    symidx = {E: k for k, E in enumerate(K.SYMEL)}
    table = [[symidx.get(mul(K.SYMEL[a], K.SYMEL[b]), -1) for b in range(48)] for a in range(48)]
    c["sym48_distinct"] = len(symidx) == 48
    c["sym48_mult_table_closed"] = all(x >= 0 for r in table for x in r)
    c["sym48_matrix_homomorphism"] = all(C.element(K.matmul(K.SYM48[a], K.SYM48[b])) == mul(K.SYMEL[b], K.SYMEL[a])
                                         for a in range(48) for b in range(48))
    c["d4h16_subgroup"] = all(table[a][b] in K.D4H16 for a in K.D4H16 for b in K.D4H16)
    bad = 0
    for _, fc, e in K.OUTER18:
        E4, E3 = K.outer(C, fc, e), K.outer(K.C3, fc, e)
        bad += sum(K.COLLAPSE[E4[j]] != E3[K.COLLAPSE[j]] for j in range(96))
    c["collapse_checks"] = 18 * 96
    c["collapse_violations"] = bad
    c["sizes_bt54_move2_h3_proper_d4h"] = [len(K.BT54), len(K.MOVE2), len(K.H3),
                                           sum(K.det(M) == 1 for M in K.SYM48), len(K.D4H16)]
    ok &= all(v for k, v in c.items() if isinstance(v, bool)) and bad == 0
    ok &= c["sizes_bt54_move2_h3_proper_d4h"] == [54, 38, 29, 24, 16]
    # 2. exported tables
    K.export(outdir)
    for f in ("stickers.tsv", "moves81.tsv", "sym48.tsv", "h3_29.tsv", "cube3_outer18.tsv", "summary.json"):
        eq = rd(os.path.join(outdir, f)) == rd(os.path.join(TAB, f))
        res["tables"][f] = eq
        ok &= eq
    # 3. r54 anchoring by text parse
    cc = A.r54_cycles("full_orbit_index.cpp", "center_move")
    ec = A.r54_cycles("enhanced_dense_bfs_mt.cpp", "move_edges")
    fam = ["U", "R", "F", "D", "L", "B"]
    ob = [K.bt_move(C, fam[m // 3 % 6], (1, 2) if m >= 18 else (1,), m % 3 + 1) for m in range(36)]
    CS = [j for j in range(96) if C.kind(j) == "centre"]
    cidx = {j: i for i, j in enumerate(CS)}
    widx = {p: i for i, p in enumerate(Q.WPOS)}

    def centre_src(E):
        return tuple(cidx[E[j]] for j in CS)

    def wing_src(E):
        return tuple(widx[Q.pos_src(E, p)] for p in Q.WPOS)
    gam = A.all_bijections([centre_src(E) for E in ob], [A.r54_move(cc, m) for m in range(36)], 24, 24)
    dlt = A.all_bijections([wing_src(E) for E in ob], [A.r54_move(ec, m) for m in range(36)], 24, 24)
    res["r54"]["centre_bijections"] = len(gam)
    res["r54"]["wing_bijections"] = len(dlt)
    ok &= len(gam) == 1 and len(dlt) == 1
    gamma, delta = gam[0], dlt[0]

    def c54(E):
        return A.transport(gamma, centre_src(E))

    def w54(E):
        return A.transport(delta, wing_src(E))
    r54mv = json.load(open(os.path.join(ROOT, "artifacts/E012/r54_moves.json")))
    res["r54"]["centre_text_parse_equals_r54_dump"] = all(list(A.r54_move(cc, m)) == r54mv["obtm"][m]["values"]
                                                          for m in range(36))
    ok &= res["r54"]["centre_text_parse_equals_r54_dump"]
    r54syms = [tuple(s) for s in r54mv["symmetries"]]
    sym_of = {k: [kk for kk in range(48) if c54(K.SYMEL[kk]) == r54syms[k]] for k in range(48)}
    ok &= all(len(v) == 1 for v in sym_of.values())
    # 4. r54-format tables
    lm, lw, bt_eq = [], [], 0
    for mi, mv in enumerate(r54mv["bt"]):
        E = K.BT81[mv["name"]]
        src = c54(E)
        dest = [0] * 24
        for x in range(24):
            dest[src[x]] = x
        par = A.parity(w54(E))
        bt_eq += list(src) == mv["values"] and par == mv["parity"]
        lm.append(" ".join(map(str, [par] + dest)))
        lw.append(" ".join(map(str, [mi, par] + list(src) + list(w54(E)))))
    ls = [" ".join(map(str, [k, int(K.det(K.SYM48[sym_of[k][0]]) == 1)] + list(c54(K.SYMEL[sym_of[k][0]]))
                     + list(w54(K.SYMEL[sym_of[k][0]])))) for k in range(48)]
    res["r54"]["bt54_equal_r54_dump"] = bt_eq
    ok &= bt_eq == 54
    for name, lines, geomfile in (("bt_moves_r54_cube3d.txt", lm, "results/E012/bt_moves_r54_geom.txt"),
                                  ("bt_wing_cube3d.txt", lw, "results/E013/bt_wing_geom.txt"),
                                  ("sym_tables_cube3d.txt", ls, "results/E013/sym_tables.txt")):
        p = os.path.join(outdir, "r54", name)
        open(p, "w").write("\n".join(lines) + "\n")
        e1 = rd(p) == rd(os.path.join(TAB, "r54", name))
        e2 = rd(p).split() == rd(os.path.join(ROOT, geomfile)).split()
        res["tables"]["r54/" + name] = {"byte_equal_shipped": e1, "equal_geom_derived": e2}
        ok &= e1 and e2
    # 5. targets without sigtab
    ranks = A.r54_target_ranks()
    full = (1 << 24) - 1
    blocks = [sum(1 << p for p in range(8 * k, 8 * k + 8)) for k in range(3)]
    rec = {}
    for line in open(os.path.join(TAB, "r54", "targets_cube3d.txt")):
        if not line.startswith("#"):
            v = line.split()
            rec[int(v[0])] = (int(v[1]), int(v[2]))
    rows = []
    for blk in range(3):
        a = blocks[blk]
        b = A.relative_unrank(0, A.positions(full ^ a), 8)
        for cr in ranks:
            cm = A.relative_unrank(cr, A.positions(a), 4)
            raw = A.raw_encode(a, b, cm, 0)
            cands = []
            for r in range(24):
                src = c54(K.SYMEL[r])
                a2 = sum(1 << x for x in range(24) if a >> src[x] & 1)
                b2 = sum(1 << x for x in range(24) if b >> src[x] & 1)
                c2 = sum(1 << x for x in range(24) if cm >> src[x] & 1)
                if a2 == blocks[2] and b2 in (blocks[0], blocks[1]):
                    cands.append((r, 2 * A.relative_rank(a2, c2, 4)))
            t = len(rows)
            code = rec[t][1]                      # the recorded centre code of target t (certificate convention)
            same = [x for x in cands if x[1] == code]
            res["targets"].setdefault("raw_id_own_encoding_equals_recorded", 0)
            res["targets"]["raw_id_own_encoding_equals_recorded"] += raw == rec[t][0]
            rows.append((t, raw, code, min(same)[0] if same else None, len(same)))
    res["targets"]["targets"] = len(rows)
    res["targets"]["code_matching_frames_per_target"] = sorted({r[4] for r in rows})
    res["targets"]["all_frames_even"] = all(A.parity(w54(K.SYMEL[r])) == 0 for r in range(24))
    ok &= all(r[3] is not None for r in rows) and res["targets"]["all_frames_even"]
    ok &= res["targets"]["raw_id_own_encoding_equals_recorded"] == 18
    p = os.path.join(outdir, "r54", "targets_cube3d.txt")
    with open(p, "w") as f:
        f.write("# t raw code rho[24]   (cube3d: r54 target construction, own raw encoding, frame rotation chosen as the\n"
                "# smallest cube3d rotation index whose code matches; rho = its wing source array in TPR numbering)\n")
        for t, raw, code, r, _ in rows:
            f.write(" ".join(map(str, [t, raw, code] + list(w54(K.SYMEL[r])))) + "\n")
    res["targets"]["byte_equal_shipped"] = rd(p) == rd(os.path.join(TAB, "r54", "targets_cube3d.txt"))
    ok &= res["targets"]["byte_equal_shipped"]
    res["seconds"] = round(time.time() - t0, 1)
    res["status"] = "PASS" if ok else "FAIL"
    json.dump(res, open(outjson, "w"), indent=1)
    print(json.dumps({"status": res["status"], "seconds": res["seconds"]}))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
