"""E012-0: BT move-set verification on the project's geometric engine (src/geometry/geom.py) and the exhaustive BT
Lemma-J syllable table.  Standard library only.

Usage: python3 -I scripts/e012_bt_verify.py <r54_moves.json from r54_bt_bfs dumpmoves> <geomcheck.json (E007)> <outdir>
Writes <outdir>/bt_moves.json and <outdir>/bt_lemma_j.json; exit 0 iff every check passes.

Conventions.  geom elements use the right action (a*b)[j] = a[b[j]] with M[j] = source slot of j.  A BT block on axis
U/R/F is a set of layers counted from that face (1 = outer); power e = quarter turns clockwise seen from that face.
r54 'values' arrays: content at slot p came from values[p]; E007's bijection pi_centre (r54 slot -> geom centre index,
turns 'cw', action 'values-as-source') is reused and re-validated on all 36 OBTM moves here.
"""
import itertools
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src", "geometry"))
from geom import Cube, FACES  # noqa: E402

C = Cube(4)
AXF = ["U", "R", "F"]  # BT axes, referenced to these faces
BLOCKS9 = [(1,), (2,), (3,), (4,), (1, 2), (2, 3), (3, 4), (1, 2, 3), (2, 3, 4)]
NAMES9 = ["[1]", "[2]", "[3]", "[4]", "[12]", "[23]", "[34]", "[123]", "[234]"]
RED6 = [0, 1, 2, 3, 4, 5]  # rotation-reduced blocks [1],[2],[3],[4],[12],[23] (r54_bt_bfs order)
CENT = [i for i, (p, n) in enumerate(C.slots) if C.piece_kind(p) == "centre"]
CIDX = {s: k for k, s in enumerate(CENT)}
WPOS = sorted(p for p in C.piece_slots if C.piece_kind(p) == "edge")
WIDX = {p: k for k, p in enumerate(WPOS)}
CPOS = sorted(p for p in C.piece_slots if C.piece_kind(p) == "corner")


def block_el(axis_face, layers, e):
    axis, sign = FACES[axis_face]
    coords = {sign * (3 - 2 * (k - 1)) for k in layers}
    return C.layer_turn(axis, coords, -sign * e)


def centre_dest(M):
    d = {}
    for j, i in enumerate(M):
        if i in CIDX:
            d[CIDX[i]] = CIDX[j]
    return [d[k] for k in range(24)]


def piece_dest(M, idx):
    d = {}
    for j, i in enumerate(M):
        pi, pj = C.slots[i][0], C.slots[j][0]
        if pi in idx:
            d.setdefault(idx[pi], idx[pj])
            assert d[idx[pi]] == idx[pj]
    return [d.get(k, k) for k in range(len(idx))]


def parity(perm):
    seen, par = set(), 0
    for s in range(len(perm)):
        if s in seen:
            continue
        ln, x = 0, s
        while x not in seen:
            seen.add(x)
            x = perm[x]
            ln += 1
        par ^= (ln - 1) & 1
    return par


def closure(gens):
    out = {C.identity}
    frontier = [C.identity]
    while frontier:
        nxt = []
        for a in frontier:
            for g in gens:
                b = C.mul(a, g)
                if b not in out:
                    out.add(b)
                    nxt.append(b)
        frontier = nxt
    return out


def mirror_el():
    """Reflection x -> -x as an element (an involution on sticker slots)."""
    m = [0] * C.size
    for j, (p, n) in enumerate(C.slots):
        m[j] = C.index[((-p[0], p[1], p[2]), (-n[0], n[1], n[2]))]
    return tuple(m)


def inverse(p):
    r = [0] * len(p)
    for i, x in enumerate(p):
        r[x] = i
    return r


def check_moves(r54, gc):
    res = {"checks": {}}
    ok = True
    pi = gc["result"]["pi_centre"]
    assert gc["result"]["turns"] == "t0=cw" and gc["result"]["action"] == "values-as-source"
    # 1. re-validate the E007 centre bijection on all 36 OBTM moves (r54 values arrays from r54_bt_bfs dumpmoves)
    fam = ["U", "R", "F", "D", "L", "B"]
    n_obtm = 0
    for m, mv in enumerate(r54["obtm"]):
        f = fam[m // 3 % 6] + ("w" if m >= 18 else "")
        G = C.parse(f + ["", "2", "'"][m % 3])[0]
        g = centre_dest(G)
        dest = inverse(mv["values"])
        n_obtm += all(pi[dest[x]] == g[pi[x]] for x in range(24)) and parity(piece_dest(G, WIDX)) == mv["parity"]
    res["checks"]["obtm36_centre_bijection_and_parity"] = f"{n_obtm}/36"
    ok &= n_obtm == 36
    # 2. 81 fixed-frame BT moves, rotations, reflections
    fixed = {}
    for a, F in enumerate(AXF):
        for b, L in enumerate(BLOCKS9):
            for e in (1, 2, 3):
                fixed[(a, b, e)] = block_el(F, L, e)
    rots = closure([C.parse(t)[0] for t in ("x", "y", "z")])
    MIR = mirror_el()
    syms = list(rots) + [C.mul(MIR, r) for r in rots]
    res["rotations"] = len(rots)
    res["symmetries"] = len(set(syms))
    ok &= len(rots) == 24 and len(set(syms)) == 48
    elset = {v: k for k, v in fixed.items()}
    ok81 = len(elset) == 81
    inv_ok = all(tuple(inverse(v)) in elset for v in fixed.values())
    conj_ok = True
    for s in syms:
        si = tuple(inverse(s))
        for v in fixed.values():
            if C.mul(C.mul(si, v), s) not in elset:
                conj_ok = False
    res["checks"]["fixed_frame_81_distinct"] = ok81
    res["checks"]["fixed_frame_inverse_closed"] = inv_ok
    res["checks"]["fixed_frame_Oh_conjugation_closed"] = conj_ok
    ok &= ok81 and inv_ok and conj_ok
    # 3. rotation reduction 81 -> 54: each fixed-frame move = (exactly one reduced move) * rotation
    red = {(a, b, e): fixed[(a, b, e)] for a in range(3) for b in RED6 for e in (1, 2, 3)}
    red_by_el = {}
    for k, v in red.items():
        for r in rots:
            red_by_el.setdefault(C.mul(v, r), []).append(k)
    reduction = {}
    red_ok = True
    for k, v in fixed.items():
        hits = red_by_el.get(v, [])
        if len(hits) != 1:
            red_ok = False
        else:
            reduction[f"{AXF[k[0]]}{NAMES9[k[1]]}{k[2]}"] = "{}{}{}".format(AXF[hits[0][0]], NAMES9[hits[0][1]], hits[0][2])
    distinct_mod_rot = len({frozenset(C.mul(v, r) for r in rots) for v in red.values()})
    res["checks"]["each_fixed_move_is_unique_reduced_move_times_rotation"] = red_ok
    res["checks"]["reduced_54_distinct_modulo_rotation"] = distinct_mod_rot
    res["reduction_map"] = reduction
    ok &= red_ok and distinct_mod_rot == 54
    # 4. wing parities (fixed frame) and rotation parities
    ptab = {}
    for (a, b, e), v in fixed.items():
        ptab.setdefault(NAMES9[b], {})[["quarter", "half", "quarter"][e - 1]] = parity(piece_dest(v, WIDX))
    rot_par = {parity(piece_dest(r, WIDX)) for r in rots}
    res["wing_parity_by_block"] = ptab
    res["rotation_wing_parities"] = sorted(rot_par)
    exp = {"[1]": (0, 0), "[4]": (0, 0), "[12]": (1, 0), "[2]": (1, 0), "[3]": (1, 0), "[23]": (0, 0)}
    par_ok = all(ptab[k]["quarter"] == q and ptab[k]["half"] == h for k, (q, h) in exp.items()) and rot_par == {0}
    res["checks"]["wing_parities_as_stated_and_rotations_even"] = par_ok
    ok &= par_ok
    # 5. rotations and the reflection act on centres as r54 symmetries (pi-transported)
    r54sym = {tuple(inverse(v)) for v in r54["symmetries"]}  # dest maps
    def to_r54(G):
        g = centre_dest(G)
        pinv = inverse(pi)
        return tuple(pinv[g[pi[x]]] for x in range(24))
    sym_c = {to_r54(s) for s in syms}
    res["checks"]["geom_48_symmetries_equal_r54_48_centre_symmetries"] = sym_c == r54sym
    ok &= sym_c == r54sym
    # 6. C++ BT move tables (r54 numbering, values arrays + parity) == geom reduced moves under pi
    nbt = 0
    for idx, mv in enumerate(r54["bt"]):
        a, rest = divmod(idx, 18)
        b, e1 = divmod(rest, 3)
        G = red[(a, b, e1 + 1)]
        nbt += tuple(inverse(mv["values"])) == to_r54(G) and parity(piece_dest(G, WIDX)) == mv["parity"]
    res["checks"]["cpp_bt54_centre_tables_and_parity_equal_geom"] = f"{nbt}/54"
    # geom-derived tables in r54 slot numbering for the independent Bellman verifier (one line per BT move index:
    # wing parity, then the 24-entry destination map: content of r54 slot x moves to slot dest[x])
    lines = []
    for idx in range(54):
        a, rest = divmod(idx, 18)
        b, e1 = divmod(rest, 3)
        G = red[(a, b, e1 + 1)]
        lines.append(" ".join(map(str, [parity(piece_dest(G, WIDX))] + list(to_r54(G)))))
    res["geom_tables_text"] = "\n".join(lines) + "\n"
    ok &= nbt == 54
    # 7. corners: every BT move is a product of OBTM moves (corner action of [2],[3],[23] is trivial)
    triv = all(piece_dest(fixed[(a, b, e)], {p: k for k, p in enumerate(CPOS)}) == list(range(8))
               for a in range(3) for b in (1, 2, 5) for e in (1, 2, 3))
    res["checks"]["inner_and_middle_blocks_fix_corners"] = triv
    ok &= triv
    # 8. MOVE2_BT: moves that keep the R/L-face centre slots as a set (stage-2 centre state space of p2bfs)
    rl = {CIDX[i] for i, (p, n) in enumerate(C.slots) if i in CIDX and n[0] != 0}
    keep = []
    for (a, b, e), v in red.items():
        d = centre_dest(v)
        if {d[x] for x in rl} == rl:
            keep.append(f"{AXF[a]}{NAMES9[b]}{e}")
    res["rl_preserving_reduced_moves"] = keep
    expect_keep = ([f"R{NAMES9[b]}{e}" for b in RED6 for e in (1, 2, 3)] +
                   [f"{ax}{NAMES9[b]}2" for ax in ("U", "F") for b in RED6] + [f"{ax}{NAMES9[b]}{e}" for ax in ("U", "F") for b in (0, 3) for e in (1, 3)])
    res["checks"]["rl_preserving_set_is_R_axis_all_plus_UF_halves_plus_UF_outer_quarters"] = sorted(keep) == sorted(expect_keep)
    ok &= sorted(keep) == sorted(expect_keep)
    res["status"] = "PASS" if ok else "FAIL"
    return res, ok, red, rots


# ---------------------------------------------------------------- Lemma J on (Z/4)^4 modulo rotation
def lemma_j():
    gens = []  # (block index, e, vector)
    for b, L in enumerate(BLOCKS9):
        for e in (1, 2, 3):
            gens.append((b, e, tuple(e if k + 1 in L else 0 for k in range(4))))
    add = lambda u, v: tuple((x + y) % 4 for x, y in zip(u, v))
    rot = lambda v, k: tuple((x + k) % 4 for x in v)
    canon = lambda v: min(rot(v, k) for k in range(4))

    def bfs(blocks):
        dist = {canon((0, 0, 0, 0)): 0}
        fr = [canon((0, 0, 0, 0))]
        while fr:
            nx = []
            for v in fr:
                for b, e, g in gens:
                    if b in blocks:
                        w = canon(add(v, g))
                        if w not in dist:
                            dist[w] = dist[v] + 1
                            nx.append(w)
            fr = nx
        return dist
    d9 = bfs(set(range(9)))
    d6 = bfs(set(RED6))
    out = {"vectors": 256, "classes_mod_rotation": len(d9), "reduced_alphabet_same_costs": d9 == d6}
    cost = {v: d9[canon(v)] for v in itertools.product(range(4), repeat=4)}
    hist = {}
    for v, k in cost.items():
        hist[k] = hist.get(k, 0) + 1
    out["cost_histogram_over_256_vectors"] = {str(k): hist[k] for k in sorted(hist)}
    # H3_BT: Byun's 29-move stage-3 set, reconstructed as U and F axes: [1],[4] all powers + half turns of [2],[3],[12],
    # [34],[23]; R axis: half turns of [1],[4],[2],[3],[12],[34],[23]  (11 + 11 + 7 = 29).
    h3 = {}
    for a, F in enumerate(AXF):
        for b in (0, 3, 1, 2, 4, 6, 5):
            for e in ((1, 2, 3) if (F in "UF" and b in (0, 3)) else (2,)):
                h3[(a, b, e)] = True
    out["H3_BT_size"] = len(h3)
    half_in_h3 = all((a, b, 2) in h3 for a in range(3) for b in RED6)
    out["all_reduced_block_half_turns_in_H3_BT_all_axes"] = half_in_h3
    # exhaustive syllable check over every minimal decomposition (reduced alphabet), per axis (H3_BT membership per axis)
    reduced_gens = [(b, e, g) for b, e, g in gens if b in RED6]
    per_axis = {}
    allok = half_in_h3 and d9 == d6
    for a, F in enumerate(AXF):
        nonzero = case_i_avail = case_ii_only = fail = decomp_total = decomp_block_fail = 0
        for v, k in cost.items():
            if k == 0:
                continue
            nonzero += 1
            ci = cii = False
            for b in RED6:
                if (a, b, 2) not in h3:
                    continue
                g = tuple(2 if j + 1 in BLOCKS9[b] else 0 for j in range(4))
                k2 = cost[add(v, g)]
                ci |= k2 <= k - 1
                cii |= k2 == k
            if ci:
                case_i_avail += 1
            elif cii:
                case_ii_only += 1
            else:
                fail += 1
            # every minimal decomposition: each block's half turn gives cost <= k (case i iff its exponent is 2)
            for combo in itertools.combinations(range(len(reduced_gens)), k):
                gs = [reduced_gens[i] for i in combo]
                if len({x[0] for x in gs}) < k:
                    continue
                s = (0, 0, 0, 0)
                for _, _, g in gs:
                    s = add(s, g)
                if canon(s) != canon(v):
                    continue
                decomp_total += 1
                for b, e, _ in gs:
                    g = tuple(2 if j + 1 in BLOCKS9[b] else 0 for j in range(4))
                    k2 = cost[add(v, g)]
                    if not ((e == 2 and k2 <= k - 1) or (e != 2 and k2 <= k)):
                        decomp_block_fail += 1
        per_axis[F] = {"nonzero_vectors": nonzero, "case_i_available": case_i_avail, "case_ii_only": case_ii_only,
                       "no_generator": fail, "minimal_decompositions_checked": decomp_total,
                       "decomposition_blocks_failing": decomp_block_fail}
        allok &= fail == 0 and decomp_block_fail == 0
    out["per_axis"] = per_axis
    out["status"] = "PASS" if allok else "FAIL"
    return out, allok


def h3_membership(red):
    """Each of the 29 H3_BT moves is a product of OBTM stage-3 (H3, 20 moves) generators: explicit words, geom equality."""
    words = {
        ("U", 1): "U2 Uw2", ("U", 2): "D2 Dw2", ("U", 4): "Uw2", ("U", 6): "Dw2", ("U", 5): "Uw2 U2 Dw2 D2",
        ("F", 1): "F2 Fw2", ("F", 2): "B2 Bw2", ("F", 4): "Fw2", ("F", 6): "Bw2", ("F", 5): "Fw2 F2 Bw2 B2",
        ("R", 0): "R2", ("R", 3): "L2", ("R", 1): "R2 Rw2", ("R", 2): "L2 Lw2", ("R", 4): "Rw2", ("R", 6): "Lw2",
        ("R", 5): "Rw2 R2 Lw2 L2",
    }
    n = 0
    for (F, b), w in words.items():
        n += block_el(F, BLOCKS9[b], 2) == C.word(w)
    quarters = all(block_el(F, BLOCKS9[b], e) == C.word({0: F, 3: {"U": "D", "F": "B"}[F]}[b] + {1: "", 2: "2", 3: "'"}[e] if b == 0
                   else {"U": "D", "F": "B"}[F] + {1: "'", 2: "2", 3: ""}[e])
                   for F in ("U", "F") for b in (0, 3) for e in (1, 2, 3))
    return {"half_turn_words_equal": f"{n}/{len(words)}", "outer_UF_quarters_equal": quarters,
            "status": "PASS" if n == len(words) and quarters else "FAIL"}, n == len(words) and quarters


def main():
    r54 = json.load(open(sys.argv[1]))
    gc = json.load(open(sys.argv[2]))
    out = sys.argv[3]
    mv, ok1, red, _ = check_moves(r54, gc)
    lj, ok2 = lemma_j()
    hm, ok3 = h3_membership(red)
    lj["H3_BT_in_OBTM_stage3_group"] = hm
    lj["labels"] = {"syllable_table": "LOCALLY CERTIFIED (exhaustive, 3 axes x 256 vectors)",
                    "H3_BT_move_list": "RECONSTRUCTED from the 29-move count (11 U + 11 F + 7 R); membership in <H3> checked on geom",
                    "BT_stage3_diameter_15_and_56_strict_maxima": "IMPORTED (Byun P3, not recomputed)",
                    "junction_bound_D4_le_K_plus_14_plus_20": "CONDITIONAL on the IMPORTED items and Theorem L2-BT"}
    mv["labels"] = {"bt_moves": "LOCALLY CERTIFIED (geom.py vs r54_bt_bfs tables)"}
    open(os.path.join(out, "bt_moves_r54_geom.txt"), "w").write(mv.pop("geom_tables_text"))
    json.dump(mv, open(os.path.join(out, "bt_moves.json"), "w"), indent=1)
    json.dump(lj, open(os.path.join(out, "bt_lemma_j.json"), "w"), indent=1)
    print(json.dumps({"bt_moves": mv["status"], "checks": mv["checks"], "lemma_j": lj["status"],
                      "per_axis": lj["per_axis"], "hist": lj["cost_histogram_over_256_vectors"], "h3": hm}))
    sys.exit(0 if ok1 and ok2 and ok3 else 1)


if __name__ == "__main__":
    main()
