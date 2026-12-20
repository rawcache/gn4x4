"""E018 value registry: every number printed in paper/bt50_paper.tex comes from here, and each entry names the
verified JSON (results/E012..E017) and field it is read from.  Nothing in this file is a hand-typed result: the only
literals are JSON paths, layer indices and formatting rules.

    VALUES[key] = (thunk, fmt)    thunk() reads the JSON; fmt is one of the formatters below.

scripts/e018_make_paper.py renders @@key@@ placeholders as \\dv{key}{<formatted value>}; scripts/e018_check_paper_numbers.py
re-reads the JSON through this registry and asserts that every \\dv payload in the generated .tex is exactly the
formatted value (and that no untagged multi-digit number is left in the text)."""
import functools
import hashlib
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@functools.lru_cache(maxsize=None)
def J(rel):
    with open(os.path.join(ROOT, "results", rel)) as f:
        return json.load(f)


def ledger(sess):
    """(cpu_s, wall_s, max_rss_bytes) over the guard ledger of results/<sess>/cpu_ledger.tsv (user_s + sys_s)."""
    cpu = wall = 0.0
    rss = 0
    with open(os.path.join(ROOT, "results", sess, "cpu_ledger.tsv")) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if not r.get("user_s"):
                continue
            cpu += float(r["user_s"]) + float(r["sys_s"])
            if not r["label"].endswith("#guard"):
                wall += float(r["wall_s"])
            rss = max(rss, int(float(r["maxrss_bytes"] or 0)), int(float(r["peak_agg_rss_bytes"] or 0)))
    return cpu, wall, rss


# ------------------------------------------------------------------ formatters (all produce LaTeX-safe text)
def f_int(v):
    assert isinstance(v, int) and not isinstance(v, bool), v
    s = f"{v:,}"
    return s.replace(",", "{,}")


def f_raw(v):           # small integers / strings without grouping (move counts, tags)
    return str(v).replace("_", r"\_")


def f_pct3(v):          # fraction -> percent with 3 decimals
    return f"{100 * v:.3f}"


def f_gb2(v):           # bytes -> decimal GB, 2 decimals
    return f"{v / 1e9:.2f}"


def f_mb1(v):           # bytes -> decimal MB, 1 decimal
    return f"{v / 1e6:.1f}"


def f_tb2(v):
    return f"{v / 1e12:.2f}"


def f_gib1(v):
    return f"{v / 2**30:.1f}"


def f_cpuh1(v):         # CPU-s -> CPU-h, 1 decimal
    return f"{v / 3600:.1f}"


def f_sci4(v):          # 43252003274489856000 -> 4.325\times 10^{19}
    e = len(str(v)) - 1
    return f"{v / 10**e:.3f}" + r"\times 10^{" + str(e) + "}"


def f_sha(v):           # 64 hex -> two 32-char halves with a break point
    assert len(v) == 64 and all(c in "0123456789abcdef" for c in v), v
    return r"\sha{" + v[:32] + "}{" + v[32:] + "}"


def f_ratio(v):         # (a, b) -> a/b
    return f"{v[0]:,}/{v[1]:,}".replace(",", "{,}")


VALUES = {}


def reg(key, fmt=f_int):
    def deco(fn):
        VALUES[key] = (fn, fmt)
        return fn
    return deco


def add(key, fn, fmt=f_int):
    VALUES[key] = (fn, fmt)


def by_depth(layers, d):
    (x,) = [l for l in layers if l["depth"] == d]
    return x


# ------------------------------------------------------------------ cube3d model (E017-A)
CA = "E017/cube3d_audit.json"
add("c3.bt81", lambda: J(CA)["geom"]["bt81_equal"], f_raw)
add("c3.bt54", lambda: J(CA)["cube3d"]["bt54"], f_raw)
add("c3.move2", lambda: J(CA)["cube3d"]["move2"], f_raw)
add("c3.h3", lambda: J(CA)["cube3d"]["h3"], f_raw)
add("c3.proper", lambda: J(CA)["cube3d"]["sym48_proper"], f_raw)
add("c3.d4h", lambda: J(CA)["cube3d"]["d4h16"], f_raw)
add("c3.bij_moves", lambda: J(CA)["geom"]["bijections_moves_only"], f_raw)
add("c3.bij_syms", lambda: J(CA)["geom"]["bijections_moves_and_48_symmetries"], f_raw)
add("c3.bij_colour", lambda: J(CA)["geom"]["bijections_moves_and_normals"], f_raw)
add("c3.collapse_checks", lambda: J(CA)["cube3d"]["collapse_homomorphism_checks"])
add("c3.collapse_viol", lambda: J(CA)["cube3d"]["collapse_homomorphism_violations"], f_raw)
add("c3.r54_bt_equal", lambda: J(CA)["r54"]["bt54_equal_r54_bt_tables"], f_raw)
add("c3.centre_bij", lambda: J(CA)["r54"]["centre_bijections_on_36_obtm"], f_raw)
add("c3.wing_bij", lambda: J(CA)["r54"]["wing_bijections_on_36_obtm"], f_raw)

SF = "E017/sigtab_free_audit.json"
add("sf.targets", lambda: J(SF)["sigtab_targets"], f_raw)
add("sf.raw_equal", lambda: J(SF)["raw_ids_equal_sigtab"], f_raw)
add("sf.frames_good6", lambda: J(SF)["good6_image_equal_to_sigtab_rho_image_over_all_code_matching_frames"], f_raw)
add("sf.improper_conj", lambda: J(SF)["improper_conj_bt81"])
add("sf.R_tested", lambda: J(SF)["target_R_conjugation_test"]["tested"])
add("sf.R_in", lambda: J(SF)["target_R_conjugation_test"]["in_R_up_to_rotation"])
add("sf.R_legal", lambda: J(SF)["target_R_conjugation_test"]["legal_collapse"])
add("sf.refl_d4h_pass", lambda: J(SF)["E3Rot_reflection_test"]["d4h_reflection_pass"])
add("sf.refl_other_pass", lambda: J(SF)["E3Rot_reflection_test"]["other_reflection_pass"])
add("sf.refl_other_tested", lambda: J(SF)["E3Rot_reflection_test"]["other_reflection_tested"])
add("sf.c3orbit", lambda: J(SF)["c3_orbit_size"])

# ------------------------------------------------------------------ phase 1 (E012, E015, E017)
P1 = "E012/bt_phase1_exact.json"
OB = "E015/obtm_phase1_exact.json"
add("p1.moves", lambda: J(P1)["moves"], f_raw)
add("p1.classes", lambda: J(P1)["classes_total"])
add("p1.raw", lambda: J(P1)["raw_total"])
add("p1.diameter", lambda: J(P1)["diameter"], f_raw)
add("p1.table_gb", lambda: J(P1)["table_bytes"], f_gb2)
add("p1.dmax_classes", lambda: by_depth(J(P1)["layers"], J(P1)["diameter"])["classes"])
add("p1.dmax_pct", lambda: by_depth(J(P1)["layers"], J(P1)["diameter"])["classes"] / J(P1)["classes_total"], f_pct3)
for _d in range(11):
    add(f"p1.L{_d}.classes", (lambda d: lambda: by_depth(J(P1)["layers"], d)["classes"])(_d))
    add(f"p1.L{_d}.raw", (lambda d: lambda: by_depth(J(P1)["layers"], d)["raw"])(_d))
add("ob.moves", lambda: J(OB)["moves"], f_raw)
add("ob.diameter", lambda: J(OB)["diameter"], f_raw)
add("ob.dmax_classes", lambda: by_depth(J(OB)["layers"], J(OB)["diameter"])["classes"])
for _d in range(13):
    add(f"ob.L{_d}.classes", (lambda d: lambda: by_depth(J(OB)["layers"], d)["classes"])(_d))

RA = "E017/r54_bijection_audit.json"
add("r54.a_subsets", lambda: J(RA)["a_subsets"])
add("r54.a_orbits", lambda: J(RA)["a_orbits"])
add("r54.raw_enum", lambda: J(RA)["raw_states_enumerated"])
add("r54.own_orbits", lambda: J(RA)["own_orbits"])
add("r54.ids_hit", lambda: J(RA)["ids_hit_popcount"])
add("r54.hit_twice", lambda: J(RA)["ids_hit_twice"], f_raw)
add("r54.sum_stab", lambda: J(RA)["sum_48_over_stab"])
add("r54.oh_states", lambda: J(RA)["oh_invariance_states"])
add("r54.oh_checks", lambda: J(RA)["oh_invariance_checks"])
add("r54.oh_viol", lambda: J(RA)["oh_invariance_violations"], f_raw)
add("r54.target_ids", lambda: ", ".join(map(str, J(RA)["target_ids"])), f_raw)

BF = "E017/bellman_cube3d_full.json"
BM = "E017/bellman_cube3d_mutation.json"
add("bell.orbits", lambda: J(BF)["orbits_checked"])
add("bell.classes", lambda: J(BF)["classes_checked"])
add("bell.edges", lambda: J(BF)["edges_checked"])
add("bell.viol", lambda: sum(J(BF)[k] for k in ("unvisited", "zero_not_target", "target_not_zero",
                                                 "no_descending_neighbour", "edge_gap_gt1")), f_raw)
add("bell.mut", lambda: (J(BM)["caught"], J(BM)["mutations_total"]), f_ratio)

# ------------------------------------------------------------------ stage 2 (E012, E014)
GT = "E012/bt_good_tables.json"
G7 = "E014/bt_good7.json"
CODES = [0, 18, 28, 46, 54, 56]
add("p2.masks", lambda: J(G7)["canonical_masks_total"])
add("p2.states", lambda: J(GT)["states_seen"])
add("p2.moves", lambda: len(J(GT)["move_names"]), f_raw)
for _b in range(7):
    for _c in CODES:
        add(f"good.{_b}.{_c}", (lambda b, c: lambda: J(GT)["good_bt_sizes"][str(b)][str(c)])(_b, _c))
for _c in CODES:
    add(f"good.7.{_c}", (lambda c: lambda: J(G7)["good7_sizes"][str(c)])(_c))
    add(f"good.7r.{_c}", (lambda c: lambda: J(G7)["good7_residual_sizes"][str(c)])(_c))
add("good.files_equal", lambda: J(G7)["good_0_6_files_equal_E012"], f_raw)
add("good.fwd_masks", lambda: J(G7)["good7_forward_recheck"]["masks"])
add("good.fwd_fail", lambda: J(G7)["good7_forward_recheck"]["failures"], f_raw)

B7 = "E014/b7_bt_proof.json"


def b7fam(c):
    (x,) = [f for f in J(B7)["families"] if f["family"] == f"code {c}"]
    return x


for _c in CODES:
    add(f"b7.{_c}.res", (lambda c: lambda: b7fam(c)["residual"])(_c))
    add(f"b7.{_c}.core", (lambda c: lambda: b7fam(c)["bt7_pc_core_peeling"]["core"])(_c))
    add(f"b7.{_c}.rounds", (lambda c: lambda: b7fam(c)["bt7_pc_core_peeling"]["rounds"])(_c), f_raw)
    add(f"b7.{_c}.pc", (lambda c: lambda: b7fam(c)["bt7_pc_verdict"].replace("_", r"\_"))(_c), str)
    add(f"b7.{_c}.ind0", (lambda c: lambda: b7fam(c)["indep_pc2_fast_stop_first"]["bit0"]["status"])(_c), f_raw)
    add(f"b7.{_c}.ind1", (lambda c: lambda: b7fam(c)["indep_pc2_fast_stop_first"]["bit1"]["status"])(_c), f_raw)
    add(f"b7.{_c}.nodes", (lambda c: lambda: b7fam(c)["indep_pc2_fast_stop_first"]["bit0"]["nodes"])(_c))
add("b7.selftest_cases", lambda: J(B7)["unsat_pc_selftest"]["cases"], f_raw)
add("b7.selftest_false", lambda: J(B7)["unsat_pc_selftest"]["false_unsat"], f_raw)

L2 = "E014/lemma2_check.json"
add("l2.move_checks", lambda: J(L2)["legality_invariant_move_checks"])
add("l2.transp", lambda: J(L2)["transposition_checks"])
add("l2.fail", lambda: J(L2)["legality_invariant_failures"] + J(L2)["transposition_failures"]
    + J(L2)["complement_cut_failures"] + J(L2)["complement_commutation_failures"], f_raw)

# ------------------------------------------------------------------ depth 10 (E013, E017)
CL = "E013/bt10_closure.json"
U4 = "E013/u4_stats.json"
NS = "E017/bt10_nosigtab.json"
add("d10.records", lambda: J(CL)["records"])
add("d10.pig", lambda: J(CL)["tags"]["PIG10"])
add("d10.open", lambda: J(CL)["tags"]["OPEN"], f_raw)
add("d10.prefixes", lambda: J(CL)["prefixes_total"])
add("d10.cert_mb", lambda: J(CL)["certificate_bytes"], f_mb1)
add("d10.cert_bytes", lambda: J(CL)["certificate_bytes"])
add("d10.cert_sha", lambda: J(CL)["certificate_sha256"], f_sha)
add("d10.pref_max", lambda: max(int(k) for k in J(CL)["prefixes_per_row_hist"]), f_raw)
add("u4.classes", lambda: J(U4)["u4"]["classes"])
add("u4.gb", lambda: J(U4)["u4"]["bytes"], f_gb2)
add("ns.records", lambda: J(NS)["records"])
add("ns.prefixes", lambda: J(NS)["prefixes_replayed"])
add("ns.rejected", lambda: J(NS)["rows_rejected"], f_raw)
add("ns.maxres", lambda: J(NS)["max_residual"])
add("ns.mut", lambda: (J(NS)["mutations"]["rejected"], J(NS)["mutations"]["of"]), f_ratio)
add("ns.u4words", lambda: J(NS)["u4_rebuild"]["words"])
add("ns.squares", lambda: J(NS)["move_squares"])
add("ns.covariance", lambda: J(NS)["target_covariance"])
PW = "E013/physical_witnesses.json"
PD = "E014/phys_d09_witnesses.json"
add("pw10.cubes", lambda: J(PW)["cubes"])
add("pw10.max", lambda: J(PW)["max_total_moves"], f_raw)
add("pw10.ok", lambda: min(J(PW)[k] for k in ("certificate_word_found", "stage2_word_found", "E3_reached")))
add("pw09.cubes", lambda: J(PD)["cubes"])
add("pw09.max", lambda: J(PD)["max_total_moves"], f_raw)
add("pw09.ok", lambda: min(J(PD)[k] for k in ("phase1_word_found", "stage2_word_found", "E3_reached")))
add("pw.total", lambda: J(PW)["cubes"] + J(PD)["cubes"])

# ------------------------------------------------------------------ stage 3 (E016, E017)
S16 = "E016/bt_stage3_exact.json"
S17 = "E017/indep_bt_stage3_exact.json"
for _d in range(16):
    add(f"s3.L{_d}.cells", (lambda d: lambda: by_depth(J(S17)["layers"], d)["cells"])(_d))
    add(f"s3.L{_d}.raw", (lambda d: lambda: by_depth(J(S17)["layers"], d)["raw"])(_d))
add("s3.cells", lambda: J(S17)["totals"]["cells"])
add("s3.raw", lambda: J(S17)["totals"]["raw"])
add("s3.classes", lambda: J(S17)["audit"]["classes"])
for _s in (1, 2, 4, 8, 16):
    add(f"s3.stab{_s}", (lambda s: lambda: J(S17)["audit"]["stab_hist"][str(s)])(_s))
add("s3.diameter", lambda: max(l["depth"] for l in J(S17)["layers"] if l["cells"] > 0), f_raw)
add("s3.d14", lambda: by_depth(J(S17)["layers"], 14)["cells"])
add("s3.d15_cells", lambda: by_depth(J(S17)["layers"], 15)["cells"], f_raw)
add("s3.d15_raw", lambda: by_depth(J(S17)["layers"], 15)["raw"], f_raw)
add("s3.e16_remaining", lambda: J(S16)["remaining_cells"], f_raw)
add("s3.e16_remaining_raw", lambda: J(S16)["remaining_raw"], f_raw)
add("s3.e16_strict", lambda: J(S16)["strict_maxima"], f_raw)
add("s3.descent", lambda: sum(l["descent_checked"] for l in J(S17)["layers"] if 1 <= l["depth"] <= 14))
add("s3.descent_fail", lambda: sum(l["descent_failures"] for l in J(S17)["layers"]), f_raw)
add("s3.io_tb", lambda: J(S17)["audit"]["io_read_bytes"], f_tb2)
add("s3.disk_gib", lambda: J(S17)["audit"]["disk_peak_bytes"], f_gib1)
add("s3.shards", lambda: J(S17)["audit"]["disk_shards"], f_raw)
add("s3.rank_checked", lambda: J(S17)["audit"]["rank_roundtrip_checked"])
add("s3.mut", lambda: J(S17)["mutation"]["caught"], f_raw)
add("s3.byun_match", lambda: sum(l["match"] for l in J(S16)["layers"]) + 0, f_raw)
add("s3.e17_match", lambda: sum(l["match"] for l in J(S17)["layers"]), f_raw)
NB = "E016/d15_neighbors_replay.json"
add("ida.cells", lambda: J(NB)["cells"], f_raw)
add("ida.cell_depth", lambda: max(J(NB)["cell_depth"]), f_raw)
add("ida.neigh", lambda: J(NB)["neighbours"], f_raw)
add("ida.neigh14", lambda: J(NB)["neighbour_depth_hist"]["14"], f_raw)
add("ida.words", lambda: J(NB)["words_total"], f_raw)
add("ida.nodes", lambda: J(NB)["nodes_total"])

# ------------------------------------------------------------------ junction and bridges (E012, E016, E017)
LJ = "E012/bt_lemma_j.json"
add("lj.vectors", lambda: J(LJ)["vectors"], f_raw)
for _k in range(4):
    add(f"lj.cost{_k}", (lambda k: lambda: J(LJ)["cost_histogram_over_256_vectors"][str(k)])(_k), f_raw)
add("lj.nonzero", lambda: J(LJ)["per_axis"]["U"]["nonzero_vectors"], f_raw)
add("lj.case_i", lambda: J(LJ)["per_axis"]["U"]["case_i_available"], f_raw)
add("lj.case_ii", lambda: J(LJ)["per_axis"]["U"]["case_ii_only"], f_raw)
add("lj.fail", lambda: sum(J(LJ)["per_axis"][a]["no_generator"] for a in "URF"), f_raw)
add("lj.axis_moves", lambda: 27, f_raw)  # 9 blocks x 3 powers per axis (definition, E012 section 4)
JE = "E017/junction_e2e_witnesses.json"
add("je.scen", lambda: J(JE)["scenarios"])
add("je.pass", lambda: J(JE)["pass"])
add("je.case_i", lambda: J(JE)["case_i"])
add("je.case_ii", lambda: J(JE)["case_ii"])
add("je.max", lambda: J(JE)["max_W_total"], f_raw)
add("je.len29", lambda: J(JE)["W_total_length_hist"]["29"])
add("je.len30", lambda: J(JE)["W_total_length_hist"]["30"])
add("je.mut", lambda: (J(JE)["mutations"]["rejected"], J(JE)["mutations"]["mutated"]), f_ratio)
add("je.neigh", lambda: J(JE)["e016_neighbour_words_replayed_on_cube3d"], f_raw)
add("je.keys56_equal", lambda: sorted(map(tuple, J(JE)["depth15_keys56_cube3d"]))
    == sorted(map(tuple, J(S17)["depth15_raw_states"])), f_raw)
E2 = "E016/e2e_30bt_witnesses.json"
add("e2e.cubes", lambda: J(E2)["cubes"], f_raw)
add("e2e.pass", lambda: J(E2)["pass"], f_raw)
add("e2e.max", lambda: J(E2)["max_total"], f_raw)
add("e2e.max3", lambda: J(E2)["max_stage3"], f_raw)
CO = "E016/collapse_audit.json"
add("b2.order", lambda: J(CO)["cube_group_order_schreier_sims"])
add("b2.order_sci", lambda: J(CO)["cube_group_order_schreier_sims"], f_sci4)
add("b2.outer", lambda: J(CO)["outer_turn_commutation"]["turns"], f_raw)
add("b2.comm_checks", lambda: J(CO)["outer_turn_commutation"]["checks"])
add("b2.lift_checks", lambda: J(CO)["lift"]["checks"])
add("b2.states", lambda: J(CO)["lemma_B2star"]["states"])
add("b2.viol", lambda: J(CO)["lemma_B2star"]["violations"] + J(CO)["outer_turn_commutation"]["violations"]
    + J(CO)["lift"]["violations"], f_raw)

# ------------------------------------------------------------------ headline bound (derived, each term from JSON)
STAGE12 = lambda: J(P1)["diameter"] + 6            # d <= 10 closes with Good_6 (10 + 6) and B_7 = empty (d + 7 <= 16)
STAGE3J = lambda: (max(l["depth"] for l in J(S17)["layers"] if l["cells"] > 0)) - 1   # junction: 15 -> 14
add("bound.s12", STAGE12, f_raw)
add("bound.s3", lambda: max(l["depth"] for l in J(S17)["layers"] if l["cells"] > 0), f_raw)
add("bound.s3j", STAGE3J, f_raw)
add("bound.s123", lambda: STAGE12() + STAGE3J(), f_raw)
add("bound.rokicki", lambda: 20, f_raw)   # cited theorem [R], not a computed value
add("bound.total", lambda: STAGE12() + STAGE3J() + 20, f_raw)
add("p1.dm1", lambda: J(P1)["diameter"] - 1, f_raw)

# ------------------------------------------------------------------ TCB (E017-E)
TC = "E017/proof_tcb_audit.json"
for _i in list(range(14)) + ["R"]:
    _cid = f"C{_i}" if _i != "R" else "R"
    add(f"tcb.{_cid}", (lambda cid: lambda: [c for c in J(TC)["components"] if c["id"] == cid][0]["tag"]
                        .replace("_", r"\_"))(_cid), str)
add("tcb.n", lambda: len(J(TC)["components"]), f_raw)
for _t in ("PROVED", "INDEPENDENTLY_REPRODUCED", "CITED_EXTERNAL"):
    add(f"tcb.count.{_t}", (lambda t: lambda: J(TC)["tag_counts"][t])(_t), f_raw)

# ------------------------------------------------------------------ compute (guard ledgers)
for _s in ("E012", "E013", "E014", "E016", "E017"):
    add(f"cpu.{_s}.h", (lambda s: lambda: ledger(s)[0])(_s), f_cpuh1)
    add(f"cpu.{_s}.rss", (lambda s: lambda: ledger(s)[2])(_s), f_gib1)
add("cpu.total.h", lambda: sum(ledger(s)[0] for s in ("E012", "E013", "E014", "E016", "E017")), f_cpuh1)

# ------------------------------------------------------------------ hashes (appendix)
SI = "E017/stage12_inputs.json"
add("sha.nib", lambda: J(SI)["pins"]["artifacts/E012/bt_r54_depth.nib"]["sha256"], f_sha)
add("sha.maxids", lambda: J(SI)["pins"]["artifacts/E012/bt_max_layer_ids.bin"]["sha256"], f_sha)
add("sha.certs", lambda: J(SI)["pins"]["artifacts/E013/certs/bt10_certs.bin"]["sha256"], f_sha)
add("sha.p2bt", lambda: J(SI)["p2bt_cube3d_sha256"], f_sha)
for _c in CODES:
    add(f"sha.g6.{_c}", (lambda c: lambda: J(SI)["good6_sha256"][f"artifacts/E012/good_bt/d6/good_masks_code{c}.txt"])(_c), f_sha)
    add(f"sha.g7.{_c}", (lambda c: lambda: J(SI)["e014_indep_p2_bt_record"]["good7_files_sha256"][str(c)])(_c), f_sha)


def keys56_sha():
    """SHA-256 of the canonical serialisation of the 56 depth-15 keys recorded in junction_e2e_witnesses.json:
    json.dumps(sorted list of [psi12..., ud, fb, rl, bit]), separators (',', ':')."""
    ks = sorted(list(map(int, k)) for k in J(JE)["depth15_keys56_cube3d"])
    return hashlib.sha256(json.dumps(ks, separators=(",", ":")).encode()).hexdigest()


add("sha.keys56", keys56_sha, f_sha)
add("keys56.n", lambda: len(J(JE)["depth15_keys56_cube3d"]), f_raw)


def render(key):
    fn, fmt = VALUES[key]
    return fmt(fn())


if __name__ == "__main__":
    bad = 0
    for k in VALUES:
        try:
            render(k)
        except Exception as e:  # noqa: BLE001
            bad += 1
            print("ERR", k, repr(e))
    print(json.dumps({"keys": len(VALUES), "errors": bad}))
