"""E033 value registry: every number printed in paper/obtm52_paper.tex comes from here, and each entry names the
verified JSON (results/E012..E034) and the field it is read from.  Nothing in this file is a hand-typed result: the
only literals are JSON paths, layer indices, formatting rules and the cited 3x3x3 diameter 20 (Rokicki et al. 2013,
a cited theorem, not a computed value).

    VALUES[key] = (thunk, fmt)    thunk() reads the JSON; fmt is one of the formatters of scripts/e018_paper_values.py

scripts/e033_make_paper.py renders @@key@@ placeholders as \\dv{key}{<formatted value>}; scripts/e033_check_paper_numbers.py
re-reads the JSON through this registry and asserts that every \\dv payload in the generated .tex is exactly the
formatted value (and that no untagged multi-digit number is left in the text).

Shared model facts (sticker model, r54 index audit, Bridge 2, BT <= 50 bound) are re-exported from the BT <= 50
registry scripts/e018_paper_values.py under the same keys, so both papers print them from the same JSON fields."""
import functools
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e018_paper_values as V18  # noqa: E402
from e018_paper_values import f_int, f_raw, f_pct3, f_gb2, f_tb2, f_gib1, f_cpuh1, f_sci4, f_sha, f_ratio  # noqa: E402,F401

ROOT = os.path.dirname(HERE)
CODES = [0, 18, 28, 46, 54, 56]
SESSIONS = ["E015", "E019", "E020", "E021", "E022", "E023", "E024", "E025", "E026", "E027", "E028", "E029", "E030",
            "E031", "E032", "E035", "E036"]
# E035 kept no guard ledger: its compute jobs were re-run and timed under the E036 guard (stage E035-R, outputs in
# scratch); those rows form the E035 row and are excluded from the E036 row.
LEDGER_SRC = {"E035": ("E036", lambda st: st == "E035-R"), "E036": ("E036", lambda st: st != "E035-R")}


@functools.lru_cache(maxsize=None)
def J(rel):
    with open(os.path.join(ROOT, "results", rel)) as f:
        return json.load(f)


def ledger(sess):
    """(cpu_s, peak_rss_bytes) over results/<sess>/cpu_ledger.tsv; CPU per line = max(user_s + sys_s, live_cpu_s), the
    rule of the session guards (live_cpu_s also counts children that were still running when a cap fired)."""
    cpu = 0.0
    rss = 0
    src, keep = LEDGER_SRC.get(sess, (sess, lambda st: True))
    with open(os.path.join(ROOT, "results", src, "cpu_ledger.tsv")) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if not r.get("user_s") or not keep(r.get("stage", "")):
                continue
            cpu += max(float(r["user_s"]) + float(r["sys_s"]), float(r.get("live_cpu_s") or 0))
            rss = max(rss, int(float(r["maxrss_bytes"] or 0)), int(float(r["peak_agg_rss_bytes"] or 0)))
    return cpu, rss


def f_cpud2(v):          # CPU-s -> CPU-days, 2 decimals
    return f"{v / 86400:.2f}"


def f_days2(v):          # seconds -> days, 2 decimals
    return f"{v / 86400:.2f}"


def f_fix2(v):
    return f"{v:.2f}"


def f_fix1(v):
    return f"{v:.1f}"


def f_tag(v):            # evidence tags / labels: underscores escaped
    return str(v).replace("_", r"\_")


def f_list(v):           # list of small ints -> "a, b, c"
    return ", ".join(str(int(x)) for x in v)


def f_pow2(v):           # 33554432 -> 2^{25}
    e = v.bit_length() - 1
    assert 1 << e == v, v
    return "2^{" + str(e) + "}"


VALUES = {}


def add(key, fn, fmt=f_int):
    assert key not in VALUES, key
    VALUES[key] = (fn, fmt)


def by_depth(layers, d):
    (x,) = [l for l in layers if l["depth"] == d]
    return x


# ------------------------------------------------------------------ shared with BT <= 50 (re-exported unchanged)
SHARED = ["c3.bt81", "c3.proper", "c3.d4h", "c3.collapse_checks", "c3.collapse_viol", "c3.bij_colour",
          "r54.a_subsets", "r54.a_orbits", "r54.raw_enum", "r54.own_orbits", "r54.ids_hit", "r54.hit_twice",
          "r54.sum_stab", "r54.oh_checks", "r54.oh_viol", "r54.target_ids", "sf.c3orbit", "sf.R_tested", "sf.R_in",
          "b2.order", "b2.order_sci", "b2.outer", "b2.comm_checks", "b2.lift_checks", "b2.states", "b2.viol",
          "p2.masks", "l2.move_checks", "l2.transp", "l2.fail"]
for _k in SHARED:
    add(_k, *V18.VALUES[_k])
add("bt50.total", V18.VALUES["bound.total"][0], f_raw)          # the companion BT <= 50 bound, from E012-E017

# ------------------------------------------------------------------ the global certificate and the headline bound
GC = "E036/obtm52_global_certificate.json"      # E036 (same composition as E034; E032/E034/E035 kept as records)
S32 = "E032/indep_obtm_stage3_exact.json"
S19 = "E019/obtm_stage3_exact.json"


def s12_max():
    """Maximal certified stage-1+2 length over the three strata (each stratum JSON is re-read in the checker)."""
    return max(s["stage12_max"] for s in J(GC)["strata"])


def s3_diam():
    """Stage-3 diameter: the largest non-empty layer of the independent E032 BFS (equal to E019's)."""
    return max(l["depth"] for l in J(S32)["layers"] if l["cells"] > 0)


ROKICKI = 20     # cited theorem [rokicki2013] (PO-9), not a computed value
add("bound.s12", s12_max, f_raw)
add("bound.s12m1", lambda: s12_max() - 1, f_raw)
add("bound.s3all", s3_diam, f_raw)
add("bound.s3out", lambda: s3_diam() - 1, f_raw)
add("bound.case17", lambda: s12_max() + s3_diam() - 1, f_raw)
add("bound.case16", lambda: s12_max() - 1 + s3_diam(), f_raw)
add("bound.s123", lambda: max(s12_max() + s3_diam() - 1, s12_max() - 1 + s3_diam()), f_raw)
add("bound.rokicki", lambda: ROKICKI, f_raw)
add("bound.total", lambda: max(s12_max() + s3_diam() - 1, s12_max() - 1 + s3_diam()) + ROKICKI, f_raw)
add("bound.cert_total", lambda: J(GC)["bound"]["total"], f_raw)
add("label", lambda: J(GC)["label"], f_tag)
add("gc.status", lambda: J(GC)["status"], f_raw)
add("gc.strata_cover", lambda: J(GC)["strata_cover_all_classes"], f_raw)
for _i, _n in enumerate(("0..10", "11", "12")):
    add(f"gc.stratum{_i}.classes", (lambda n: lambda: [s for s in J(GC)["strata"] if s["stratum"] == n][0]["classes"])(_n))
add("gc.strata_sum", lambda: sum(s["classes"] for s in J(GC)["strata"]))

# ------------------------------------------------------------------ TCB (E034; supersedes E032-D)
TC = "E036/obtm52_proof_tcb_audit.json"   # E036: O4, O6 INDEPENDENTLY_REPRODUCED (E035: O15)
TCB_IDS = [f"O{i}" for i in range(16)] + ["R"]


def tcb_tag(cid):
    (c,) = [c for c in J(TC)["components"] if c["id"] == cid]
    return c["tag"]


for _cid in TCB_IDS:
    add(f"tcb.{_cid}", (lambda cid: lambda: tcb_tag(cid))(_cid), f_tag)
add("tcb.n", lambda: len(J(TC)["components"]), f_raw)
for _t in ("PROVED", "INDEPENDENTLY_REPRODUCED", "LOCAL_CERTIFIED", "AUDITED", "REPORTED_CONDITION",
           "ARGUED_CONDITION", "CITED_EXTERNAL"):
    add(f"tcb.count.{_t}", (lambda t: lambda: J(TC)["tag_counts"].get(t, 0))(_t), f_raw)
add("tcb.conditions", lambda: len(J(TC)["literature_conditions"]), f_raw)
add("tcb.cited", lambda: len(J(TC)["cited_external"]), f_raw)

# ------------------------------------------------------------------ E034: transport (T1), Lemma D, Lemma SS
TT = "E034/obtm_transport_check.json"
TI = "E034/e3_r_d4h_invariance.json"


def full(s):
    """'n/n' -> n; any partial count is an error (every E034 finite hypothesis must hold on its whole set)."""
    a, b = (int(x) for x in str(s).split("/"))
    assert a == b, s
    return b


_A = lambda: J(TT)["a_alphabet_and_squares"]  # noqa: E731
_B = lambda: J(TT)["b_targets_frames_parity"]  # noqa: E731
_F = lambda: {k: v for k, v in J(TT)["c_family_covariance"].items() if isinstance(v, dict)}  # noqa: E731
_D = lambda: J(TT)["d_H3_and_flip_merge"]  # noqa: E731
_T = lambda: J(TT)["T_physical_realisation"]  # noqa: E731
_I = lambda: J(TI)["summary"]  # noqa: E731
add("t1.status", lambda: J(TT)["status"] if all(J(TT)["checks_pass"].values()) else "FAIL", f_raw)
add("t1.oh", lambda: full(_A()["conj_bijection_on_36_obtm"]), f_raw)
add("t1.oh_proper", lambda: _A()["conj_bijection_proper_improper"][0], f_raw)
add("t1.oh_improper", lambda: _A()["conj_bijection_proper_improper"][1], f_raw)
add("t1.power_blocks", lambda: len(_A()["conj_power_block_map"]), f_raw)
add("t1.power_block_size", lambda: (lambda v: v[0] if len(set(v)) == 1 else None)(
    list(_A()["conj_power_block_map"].values())), f_raw)
add("t1.rot_closed", lambda: full(_A()["rotations_closed_under_conjugation"]), f_raw)
add("t1.squares", lambda: full(_A()["r54_squares_kprime_eq_k_unique"]))
add("t1.sq_bij", lambda: full(_A()["r54_squares_bijective_per_k"]), f_raw)
add("t1.sq_parity", lambda: full(_A()["r54_squares_parity_equal"]))
add("t1.sq_extra", lambda: _A()["r54_square_solutions_with_kprime_ne_k"] if
    _A()["r54_square_kprime_ne_k_are_exactly_wide_x48"] else None, f_raw)
add("t1.sq_wide", lambda: len(_A()["r54_square_kprime_ne_k_moves"]), f_raw)
add("t1.sq_conj", lambda: full(_A()["cube3d_conjugate_equals_sigma_inverse"]))
add("t1.o36_cover", lambda: full(_A()["obtm36_cover_36_up_to_rotation"]), f_raw)
add("t1.o36_closed", lambda: full(_A()["obtm36_closed_up_to_rotation_under"]), f_raw)
add("t1.targets", lambda: full(_B()["targets_regenerated_equal_G4OBTM1"]), f_raw)
add("t1.wk_even", lambda: full(_B()["sym_wing_actions_even"]), f_raw)
add("t1.rho_even", lambda: full(_B()["target_frames_rho_even"]), f_raw)
add("t1.lm_parity", lambda: full(_B()["lm_parity_equals_r54_parity"]), f_raw)
add("t1.target_images", lambda: full(_B()["target_images_are_targets"]), f_raw)
add("t1.frames", lambda: full(_B()["frame_change_Phi_in_D4h_wing_actions"]), f_raw)
add("t1.frames_proper", lambda: full(_B()["frame_change_properness_matches_k"]), f_raw)
add("t1.frame_maps", lambda: _B()["frame_change_distinct_maps"] if _B()["frame_change_maps_equal_D4h_set"] else None,
    f_raw)
add("t1.families", lambda: len(_F()), f_raw)
add("t1.fam_pairs", lambda: (lambda v: v[0] if len(set(v)) == 1 else None)(
    [full(f["covariant"]) for f in _F().values()]), f_raw)
add("t1.fam_proper", lambda: (lambda v: v[0] if len(set(v)) == 1 else None)([f["proper"] for f in _F().values()]),
    f_raw)
add("t1.fam_diff", lambda: sum(f["symmetric_difference_masks"] + f["failing_pairs"] for f in _F().values()), f_raw)
add("t1.fam_comp", lambda: J(TT)["c_family_covariance"]["distinct_(Phi,c,c')_computations"], f_raw)
add("t1.fam_d7_masks", lambda: sum(_F()["Good36_d7"]["sizes"].values()))
add("t1.h3", lambda: _D()["H3_OBTM_moves"], f_raw)
add("t1.h3_closed", lambda: full(_D()["H3_OBTM_closed_under_D4h"]) if _D()["H3_OBTM_closed_symmetries_equal_D4h"]
    else None, f_raw)
add("t1.flip_d4h", lambda: full(_D()["flip_merge_square_in_H3_D4h_rotations"]), f_raw)
add("t1.flip_all", lambda: full(_D()["flip_merge_square_in_H3_all_rotations"]), f_raw)
add("t1.gk", lambda: full(_T()["g_k_unique_per_symmetry"]) if _T()["g_k_bijective"] else None, f_raw)
add("t1.gk_proper", lambda: full(_T()["g_k_properness_matches_r54_flag"]), f_raw)
add("t1.rot_even", lambda: full(_T()["rotation_wing_actions_even"]), f_raw)
add("t1.refl_even", lambda: _T()["all_O_h_wing_parities"]["improper_even"], f_raw)
add("t1.rr4", lambda: full(_T()["relative_rank_complement_invariant"]["c_in_a_patterns"]), f_raw)
add("t1.rr8", lambda: full(_T()["relative_rank_complement_invariant"]["b_in_complement_patterns"]))
add("t1.reg_coord", lambda: full(_T()["regression_coord_T_k_equals_S_k"]))
add("t1.reg_word", lambda: full(_T()["regression_word_transport_identity"]))
add("t1.sigtab_opened", lambda: J(TT)["sigtab_opened"] or J(TI)["sigtab_opened"], f_raw)
_K = lambda: J(TT)["K_colour_complement_preimages"]  # noqa: E731
add("t1.k_status", lambda: "PASS" if J(TT)["checks_pass"]["K"] is True else "FAIL", f_raw)
add("t1.k_rot", lambda: full(_K()["K_in_D4h_and_rotations"]) if _K()["K_size"] == 4 else None, f_raw)
add("t1.k_even", lambda: full(_K()["K_wing_actions_even"]), f_raw)
add("t1.k_fix_a", lambda: full(_K()["K_fixes_A"]), f_raw)
add("t1.k_trans", lambda: full(_K()["K_simply_transitive_on_4_choices"].split()[0])
    if _K()["K_transversal_of_kernel"] and not _K()["K_is_subgroup"] else None, f_raw)
add("t1.k_sub4", lambda: _K()["order4_subgroups_of_D4h_rotations"], f_raw)
add("t1.k_sub4_st", lambda: _K()["order4_subgroups_simply_transitive"], f_raw)
add("t1.rr4_fib", lambda: int(_K()["relative_rank_fibres_are_complement_pairs"]["c_in_a"].split()[0])
    if _K()["relative_rank_fibres_are_complement_pairs"]["c_in_a"].endswith("True") else None, f_raw)
add("t1.rr8_fib", lambda: int(_K()["relative_rank_fibres_are_complement_pairs"]["b_in_complement"].split()[0])
    if _K()["relative_rank_fibres_are_complement_pairs"]["b_in_complement"].endswith("True") else None)
add("t1.k_reg", lambda: full(_K()["regression_sX_colour_sets"]) if full(_K()["regression_word_identity_X_W_s"]) ==
    full(_K()["regression_sX_colour_sets"]) else None)
_S = lambda: J(TT)["SS_switchshift_regression"]  # noqa: E731
add("ss.cases", lambda: _S()["cases"] if _S()["key_equal"] == _S()["cases"] ==
    _S()["alpha_beta_parity_identity_and_bijective"] else None)
add("ss.flipped", lambda: _S()["cases_with_flipped_wings"], f_raw)
add("ss.relabel", lambda: _S()["relabelling_ok"] if _S()["relabelling_ok"] == _S()["relabelling_cases"] else None)
add("d4h.n", lambda: _I()["D4h_elements"], f_raw)
add("d4h.refl", lambda: _I()["reflections"], f_raw)
add("d4h.low_low", lambda: _I()["LOW_to_LOW"], f_raw)
add("d4h.low_high", lambda: _I()["LOW_to_HIGH"], f_raw)
add("d4h.wing", lambda: full(_I()["wing_structure_preserved"]), f_raw)
add("d4h.axis", lambda: full(_I()["centre_axis_consistent"]), f_raw)
add("d4h.colourings", lambda: (lambda v: v[0] if len(set(v)) == 1 else None)(
    [s["centre_colourings_checked"] for s in J(TI)["symmetries"] if s["in_D4h"]]))
add("d4h.checks", lambda: _I()["centre_key_checks"])
add("d4h.viol", lambda: _I()["C3_membership_violations"], f_raw)
add("d4h.solved", lambda: full(_I()["solved_key_fixed"]), f_raw)
add("d4h.e3", lambda: full(_I()["E3_invariant"]), f_raw)
add("d4h.r", lambda: full(_I()["R_invariant"]), f_raw)
add("d4h.outside", lambda: _I()["outside_D4h_wing_and_centre_structure"]["LOW_mixed"] if
    _I()["outside_D4h_wing_and_centre_structure"]["LOW_mixed"] ==
    _I()["outside_D4h_wing_and_centre_structure"]["count"] else None, f_raw)
add("d4h.reg", lambda: (lambda v: v[0] if len(set(v)) == 1 else None)(
    [int(s["regression_E3_states"].split("/")[0]) for s in J(TI)["symmetries"] if s["in_D4h"]]), f_raw)
add("d4h.c3", lambda: J(TI)["C3_size"])
add("tcb.forbidden", lambda: J(TC)["forbidden_tags_present"], f_raw)
add("tcb.status", lambda: J(TC)["status"], f_raw)
add("tcb.sampled", lambda: J(TC)["sampled_second_implementation_checks"], f_raw)

# ------------------------------------------------------------------ phase 1 (E015, E017, E028, E032)
OB = "E015/obtm_phase1_exact.json"
add("p1.moves", lambda: J(OB)["moves"], f_raw)
add("p1.classes", lambda: J(OB)["classes_total"])
add("p1.raw", lambda: J(OB)["raw_total"])
add("p1.diameter", lambda: J(OB)["diameter"], f_raw)
add("p1.table_bytes", lambda: J(OB)["table_bytes"])
add("p1.table_gb", lambda: J(OB)["table_bytes"], f_gb2)
add("p1.published", lambda: J(OB)["published_histogram_match"], f_raw)
for _d in range(13):
    add(f"p1.L{_d}.classes", (lambda d: lambda: by_depth(J(OB)["layers"], d)["classes"])(_d))
    add(f"p1.L{_d}.raw", (lambda d: lambda: by_depth(J(OB)["layers"], d)["raw"])(_d))
add("p1.d11_pct", lambda: by_depth(J(OB)["layers"], 11)["classes"] / J(OB)["classes_total"], f_pct3)

CT = "E028/clean_obtm_targets.json"
add("tg.n", lambda: J(CT)["targets_unique_code"], f_raw)
add("tg.bytes", lambda: J(CT)["bytes"])
add("tg.sha", lambda: J(CT)["sha256"], f_sha)
add("tg.rho_even", lambda: J(CT)["rho_even"], f_raw)
add("tg.lm", lambda: J(CT)["lm_equal_r54_text_move_edges"], f_raw)
add("tg.sym", lambda: J(CT)["symmetries_equal_E013_sym_tables"], f_raw)
add("tg.frames", lambda: J(CT)["family_image_frame_invariance"], f_raw)
add("tg.e017", lambda: J(CT)["targets_equal_E017_targets_cube3d"], f_raw)
add("tg.sigtab_opened", lambda: J(CT)["sigtab_opened"], f_raw)

PC = "E032/po13c_nosigtab.json"
add("pc.classes", lambda: J(PC)["classes_depth1_to_10"])
add("pc.missing", lambda: J(PC)["missing_descent_total"], f_raw)
add("pc.lip", lambda: J(PC)["lipschitz_violations"], f_raw)
add("pc.depth0", lambda: J(PC)["depth0_ids"], f_list)
add("pc.depth1", lambda: J(PC)["depth1_ids"], f_list)
add("pc.spot", lambda: J(PC)["spot_check"], f_raw)
add("pc.d0_up", lambda: J("E024/po13c_nib_check.json")["depth0_without_depth1_neighbour"]
    if J(PC)["identical_to_E024_sigtab_run"]["depth0_without_depth1_neighbour"] else None, f_raw)
add("pc.d1_down", lambda: J("E024/po13c_nib_check.json")["depth1_without_depth0_neighbour"]
    if J(PC)["identical_to_E024_sigtab_run"]["depth1_without_depth0_neighbour"] else None, f_raw)
add("pc.targets", lambda: J(PC)["targets_depth0"], f_raw)
add("pc.lm", lambda: J(PC)["LM_equal_r54_move_edges"], f_raw)
add("pc.identical", lambda: sum(J(PC)["identical_to_E024_sigtab_run"].values()), f_raw)
add("pc.identical_of", lambda: len(J(PC)["identical_to_E024_sigtab_run"]), f_raw)
add("pc.fam_files", lambda: J(PC)["family_checks"]["E021_depth_words_rebuild"]["fam_files"])
add("pc.anc2", lambda: J(PC)["family_checks"]["E024_d3_sigs_and_ancestor_families"]["depth2"]["family_sha256_equal"], f_raw)
add("pc.anc3", lambda: J(PC)["family_checks"]["E024_d3_sigs_and_ancestor_families"]["depth3"]["family_sha256_equal"], f_raw)
add("pc.nib_sha", lambda: J(PC)["inputs"]["nib_sha256"], f_sha)

D1 = "E023/depth1_switch_closure.json"
add("d1.closed21", lambda: len(J(D1)["depth1_status"]["closed_e021"]), f_raw)
add("d1.closed23", lambda: len(J(D1)["depth1_status"]["closed_e023"]), f_raw)
add("d1.open", lambda: len(J(D1)["depth1_status"]["open"]), f_raw)
PP = "E024/depth1_py_peel_certs.json"
add("pp.removals", lambda: J(PP)["totals"]["removals_verified"])
add("pp.steps", lambda: J(PP)["totals"]["witness_steps_replayed"])
add("pp.families", lambda: len(J(PP)["families"]), f_raw)
A24 = "E024/po13c_audit.json"
add("a24.cases", lambda: J(A24)["cases_passed"], f_raw)
add("a24.cuts", lambda: J(A24)["cuts_passed"], f_raw)
add("a24.max12", lambda: J(A24)["max_s12_len"], f_raw)
add("a24.max123", lambda: J(A24)["max_s123_len"], f_raw)
add("a24.improper", lambda: J(A24)["improper_transport"], f_raw)
add("a24.mut", lambda: (J(A24)["mutations_rejected"], J(A24)["mutations_total"]), f_ratio)

# ------------------------------------------------------------------ stage 2 tables (E020)
P2 = "E020/p2_obtm36_stats.json"
add("o36.moves", lambda: J("E020/p2_tables.json")["moves"], f_raw)
add("o36.move2", lambda: J("E020/p2_tables.json")["move2_inside"], f_raw)
add("o36.rotcov", lambda: J(P2)["bfs"]["obtm27_B7"]["rotation_covariance"]["mask_checks"])
add("o36.subset_files", lambda: J(P2)["move2_subset_obtm36_b0_6"]["files_checked"], f_raw)
for _c in CODES:
    for _b in range(8):
        add(f"o36.{_b}.{_c}", (lambda b, c: lambda: J(P2)["good_sizes_cumulative"][str(c)]["good_obtm36"][b])(_b, _c))

# ------------------------------------------------------------------ switch-safe families (E022, E026, E027, E032-C)
SS5 = "E026/switchsafe5.json"
add("ss5.family", lambda: J(SS5)["totals"]["family"])
add("ss5.layer5", lambda: J(SS5)["totals"]["layer5"])
SW = "E032/indep_switch_stream_audit.json"
_R5 = lambda: J(SW)["runs"]["SS5_complete"]  # noqa: E731
add("sw5.masks", lambda: _R5()["masks"])
add("sw5.safe", lambda: _R5()["verdicts"]["SAFE"])
add("sw5.switch", lambda: _R5()["verdicts"]["SWITCH_SAFE"])
add("sw5.und", lambda: _R5()["verdicts"]["UNSAFE_UNDISCHARGED"])
add("sw5.mism", lambda: _R5()["reference"]["verdict_mismatches"], f_raw)
add("sw5.sw_wit", lambda: _R5()["witness_replay"]["switch_reproduced"])
add("sw5.und_wit", lambda: _R5()["witness_replay"]["undischarged_reproduced"])
add("sw5.fail", lambda: _R5()["failure_set_entries"])
add("sw5.b16raw", lambda: _R5()["b16_raw_states_enumerated"])
add("sw5.rebuilt", lambda: sum(v["rebuilt"] for v in J(SW)["ss5_family_check"].values()))
add("sw5.codes_equal", lambda: sum(v["equal"] for v in J(SW)["ss5_family_check"].values()), f_raw)
for _r, _p in (("SS6_sample", "sw6"), ("SwitchSafe7_c0_sample", "sw7")):
    add(f"{_p}.masks", (lambda r: lambda: J(SW)["runs"][r]["masks"])(_r), f_raw)
    add(f"{_p}.safe", (lambda r: lambda: J(SW)["runs"][r]["verdicts"]["SAFE"])(_r), f_raw)
    add(f"{_p}.switch", (lambda r: lambda: J(SW)["runs"][r]["verdicts"]["SWITCH_SAFE"])(_r), f_raw)
    add(f"{_p}.und", (lambda r: lambda: J(SW)["runs"][r]["verdicts"]["UNSAFE_UNDISCHARGED"])(_r), f_raw)
    add(f"{_p}.mism", (lambda r: lambda: J(SW)["runs"][r]["reference"]["verdict_mismatches"])(_r), f_raw)
    add(f"{_p}.sw_wit", (lambda r: lambda: J(SW)["runs"][r]["witness_replay"]["switch_reproduced"])(_r))
    add(f"{_p}.und_wit", (lambda r: lambda: J(SW)["runs"][r]["witness_replay"]["undischarged_reproduced"])(_r), f_raw)


def not_covered(i):
    """The two sizes named in the audit's not_covered field (E023 k_eff >= 2 rows, E027 k_eff = 1 masks)."""
    nums = [int(x.replace(",", "")) for x in re.findall(r"\d[\d,]{3,}", J(SW)["not_covered"])]
    return nums[i]


add("sw.nc_rows", lambda: not_covered(0))
add("sw.nc_masks", lambda: not_covered(1))
add("sw.seed", lambda: int(re.search(r"seed (\d+)", J(SW)["coverage"]["SS6_sample"]).group(1)), f_raw)
SA = "E022/switch_shift_audit.json"
add("shift.cases", lambda: J(SA)["agree"])
add("shift.flips", lambda: J(SA)["flips_checked"])
add("shift.alpha", lambda: J(SA)["directive_alpha_form_mismatches"], f_raw)
SP = "E022/switch_phys_check.json"
add("shift.phys", lambda: J(SP)["switch_safe"]["pass"] + J(SP)["unsafe"]["pass"], f_raw)
add("shift.phys_mut", lambda: (J(SP)["mutations"]["rejected"], J(SP)["mutations"]["checked"]), f_ratio)
ST = "E025/po13c_switch_targeted.json"
add("shift.cubes", lambda: J(ST)["cases_passed"], f_raw)
add("shift.m2b", lambda: (J(ST)["m2b"]["rejected"], J(ST)["m2b"]["checked"]), f_ratio)
add("shift.max123", lambda: J(ST)["max_s123_len"], f_raw)

# ------------------------------------------------------------------ depth 11 (E028, E030, E031)
D11 = "E031/d11_full_certified.json"
CEN = "E031/d11_census.json"
_C = lambda: J(D11)["census"]  # noqa: E731
add("d11.classes", lambda: _C()["depth11_classes"])
add("d11.chunks", lambda: _C()["chunks"], f_raw)
add("d11.dual", lambda: _C()["dual_verified"])
add("d11.resid", lambda: _C()["residual_certified"])
add("d11.peel", lambda: _C()["residual_verdicts"]["PEEL"])
add("d11.pig", lambda: _C()["residual_verdicts"]["PIG"])
STATUSES = ["CLOSED_C46_ONLY", "CLOSED_11_MIXED", "CLOSED_12_SS5", "CLOSED_C18_ONLY", "CLOSED_18_MIXED",
            "CLOSED_18_SS5", "FALLBACK_RESIDUAL"]
for _s in STATUSES:
    add(f"d11.st.{_s}", (lambda s: lambda: J(CEN)["status_counts"][s])(_s))
add("d11.zero", lambda: sum(_C()[k] for k in ("missing", "extra", "duplicates", "open", "rejected")), f_raw)
add("d11.audit_ids", lambda: _C()["audit_ids"]["records"])
add("d11.ledger_lines", lambda: J(D11)["ledger"]["ok_lines"], f_raw)
add("d11.ledger_sha", lambda: J(D11)["ledger"]["sha256"], f_sha)
for _k in ("produce_dual", "produce_residual", "verify_dual", "verify_residual"):
    add(f"d11.cpu.{_k}", (lambda k: lambda: J(D11)["ledger"]["stage_cpu_s"][k])(_k), f_cpuh1)
add("d11.cpu.total", lambda: sum(J(D11)["ledger"]["stage_cpu_s"].values()), f_cpuh1)
add("d11.cpu.total_days", lambda: sum(J(D11)["ledger"]["stage_cpu_s"].values()), f_cpud2)
add("d11.wall_days", lambda: sum(J(D11)["ledger"]["stage_wall_s"].values()), f_days2)
AH = lambda: J(D11)["audit_hash_vs_cuts"]  # noqa: E731
add("d11.audit_n", lambda: AH()["certificates"])
add("d11.audit_mism", lambda: AH()["mismatches"], f_raw)
add("d11.audit_seed", lambda: AH()["seed"], f_raw)
add("d11.audit_hash_ok", lambda: AH()["hash_counts"]["VERIFIED"])
add("d11.audit_cuts_ok", lambda: AH()["cuts_counts"]["VERIFIED"])
PR = lambda: J(D11)["phys_replay"]  # noqa: E731
RR = lambda: J(D11)["residual_phys"]  # noqa: E731
add("d11.phys_rows", lambda: PR()["rows_ok"], f_raw)
add("d11.phys_c46", lambda: PR()["totals"]["anchor_codes"]["46"], f_raw)
add("d11.phys_c18", lambda: PR()["totals"]["anchor_codes"]["18"], f_raw)
add("d11.phys_words", lambda: PR()["totals"]["words"], f_raw)
add("d11.phys_cuts", lambda: PR()["totals"]["cuts_checked"])
add("d11.phys_mut", lambda: PR()["mutations_rejected"], f_raw)
add("d11.rphys_rows", lambda: RR()["rows_ok"], f_raw)
add("d11.rphys_pig", lambda: RR()["verdicts"]["CERTIFIED_PIG"], f_raw)
add("d11.rphys_peel", lambda: RR()["verdicts"]["CERTIFIED_PEEL"], f_raw)
add("d11.rphys_sigs", lambda: RR()["signatures"])
add("d11.rphys_cuts", lambda: RR()["cuts_checked"])
add("d11.rphys_rmax", lambda: RR()["R_range"][1])
add("d11.rphys_mut", lambda: RR()["mutations_rejected"], f_raw)
add("d11.py_rows", lambda: PR()["rows_ok"] + RR()["rows_ok"], f_raw)
add("d11.dual_pct", lambda: _C()["dual_verified"] / _C()["depth11_classes"], f_pct3)
add("d11.resid_pct", lambda: _C()["residual_certified"] / _C()["depth11_classes"], f_pct3)
B46 = "E028/b46_exact.json"
add("b46.p0", lambda: J(B46)["parities"]["p0"]["pairings"], f_raw)
add("b46.p1", lambda: J(B46)["parities"]["p1"]["pairings"], f_raw)
add("b46.cand", lambda: J(B46)["parities"]["p0"]["pairings"] + J(B46)["parities"]["p1"]["pairings"])
add("b46.family", lambda: J(B46)["family_masks"])
add("b46.ballots", lambda: J(B46)["parities"]["p0"]["ballot_sets_done"])
add("b46.sha0", lambda: J(B46)["parities"]["p0"]["sha256"], f_sha)
add("b46.sha1", lambda: J(B46)["parities"]["p1"]["sha256"], f_sha)
B18 = "E030/b18_exact.json"
add("b18.p0", lambda: J(B18)["equality_p0"]["bset_indep_enum"])
add("b18.p0b", lambda: J(B18)["equality_p0"]["enum_bset"])
add("b18.p1", lambda: J(B18)["bset_indep_enum"]["pairings"][1])
add("b18.family", lambda: J(B18)["family_masks"])
add("b18.sha0", lambda: J(B18)["equality_p0"]["file_sha256_p0"], f_sha)
add("b18.sha1", lambda: J(B18)["equality_p0"]["file_sha256_p1"], f_sha)
add("b18.py", lambda: J(B18)["python_recheck"]["p0"]["passed"])
ZB = "E031/zobrist_speedup_bench.json"
add("zb.pairs", lambda: J(ZB)["zobrist_bloom"]["pairs"], f_raw)
add("zb.bits", lambda: J(ZB)["zobrist_bloom"]["bits"])
add("zb.bits_pow", lambda: J(ZB)["zobrist_bloom"]["bits"], f_pow2)
add("zb.probes", lambda: J(ZB)["zobrist_bloom"]["probes"], f_raw)
add("zb.set_bits", lambda: J(ZB)["zobrist_bloom"]["set_bits"])
add("zb.speedup", lambda: J(ZB)["timings"]["producer"]["fallback102_1thread"]["speedup"], f_fix2)
add("zb.cand", lambda: J(ZB)["selftests"]["self102"]["cand"])
add("zb.b0", lambda: J(ZB)["selftests"]["self102"]["b0_realisable"])
add("zb.b1", lambda: J(ZB)["selftests"]["self102"]["b1_realisable"], f_raw)
DA = "E028/d11_dual_anchor_bench.json"
add("proj.primal_days", lambda: J(DA)["projection"]["wall_days_10cores_e027_primal"], f_fix1)
add("proj.dual_days", lambda: J(DA)["projection"]["wall_days_10cores_dual_plus_fallback"], f_fix1)
add("proj.speedup", lambda: J(DA)["projection"]["speedup_vs_e027_primal_10threads"], f_fix1)

# ------------------------------------------------------------------ depth 12 (E029)
D12 = "E029/d12_full_certified.json"


def d12_counts(kind):
    return sum(r["producer_counts"].get(kind, 0) for r in J(D12)["runs"])


add("d12.classes", lambda: J(D12)["census"]["depth12_classes"])
add("d12.cert", lambda: J(D12)["rows_certified"])
add("d12.rej", lambda: J(D12)["rows_rejected"], f_raw)
add("d12.pig", lambda: d12_counts("PIG"), f_raw)
add("d12.peel", lambda: d12_counts("PEEL"))
add("d12.zero", lambda: sum(J(D12)["census"][k] for k in ("missing", "extra", "duplicates")), f_raw)
add("d12.mut", lambda: J(D12)["mutations_rejected"], f_raw)
add("d12.py", lambda: J(D12)["python_recheck"]["certified"], f_raw)
add("d12.agree", lambda: J(D12)["agreement_with_e027"]["verdict"], f_raw)

# ------------------------------------------------------------------ stage 3 (E019, E032-B)
for _d in range(17):
    add(f"s3.L{_d}.cells", (lambda d: lambda: by_depth(J(S32)["layers"], d)["cells"])(_d))
    add(f"s3.L{_d}.raw", (lambda d: lambda: by_depth(J(S32)["layers"], d)["raw"])(_d))
add("s3.cells", lambda: J(S32)["totals"]["cells"])
add("s3.raw", lambda: J(S32)["totals"]["raw"])
add("s3.b16cells", lambda: J(S32)["depth16"]["cells"])
add("s3.b16raw", lambda: J(S32)["depth16"]["raw"])
add("s3.b16_bytes", lambda: J(S32)["indep_b16_dump"]["bytes"])
add("s3.b16_sha", lambda: J(S32)["indep_b16_dump"]["sha256"], f_sha)
add("s3.e19_b16_sha", lambda: [l.split()[0] for l in open(os.path.join(ROOT, "results/E019/MANIFEST.sha256"))
                               if l.rstrip().endswith("artifacts/E019/obtm_b16_cells.bin")][0], f_sha)
add("s3.moves", lambda: int(re.fullmatch(r"OBTM stage 3, (\d+) H3 moves", J(S19)["metric"]).group(1)), f_raw)
add("s3.classes", lambda: J("E032/indep_obtm_stage3_bfs_raw.json")["audit"]["classes"])
add("s3.rank", lambda: J("E032/indep_obtm_stage3_bfs_raw.json")["audit"]["rank_roundtrip_checked"])
add("s3.descent", lambda: sum(l["descent_checked"] for l in J(S32)["layers"] if l["depth"] >= 1))
add("s3.descent_fail", lambda: sum(l["descent_failures"] for l in J(S32)["layers"]), f_raw)
add("s3.e19_match", lambda: sum(l["equal_e019"] for l in J(S32)["layers"]), f_raw)
add("s3.pub_match", lambda: sum(l["published_match"] for l in J(S32)["layers"]), f_raw)
add("s3.e19_layers_pub", lambda: J(S19)["all_17_layers_match_published"], f_raw)
add("s3.e19_bellman", lambda: J(S19)["bellman_depth16_samples"])
add("s3.io_tb", lambda: J("E032/indep_obtm_stage3_bfs_raw.json")["audit"]["io_read_bytes"], f_tb2)
add("s3.disk_gib", lambda: J("E032/indep_obtm_stage3_bfs_raw.json")["audit"]["disk_peak_bytes"], f_gib1)
add("s3.shards", lambda: J("E032/indep_obtm_stage3_bfs_raw.json")["audit"]["disk_shards"], f_raw)
add("s3.rss_gib", lambda: J(S32)["peak_rss_bytes"], f_gib1)
add("s3.mut", lambda: J(S32)["mutation"]["caught"], f_raw)
XM = lambda: J(S32)["b16_xmap"]  # noqa: E731
add("xm.edges", lambda: XM()["gamma_edges_checked"])
add("xm.edge_fail", lambda: XM()["gamma_edge_failures"], f_raw)
add("xm.only19", lambda: XM()["only_in_e019_mapped"], f_raw)
add("xm.onlyindep", lambda: XM()["only_in_indep"], f_raw)
add("xm.classes", lambda: XM()["e017_classes"])
add("xm.syms", lambda: len(XM()["sym_map_geom_to_e017"]), f_raw)

# ------------------------------------------------------------------ E035: Appendix C bridge facts (F20-F26)
BF = "E035/bridge_facts.json"
_BF = lambda part: J(BF)[part]  # noqa: E731


def bf_ok():
    d = J(BF)
    if d["status"] != "PASS" or not all(d["checks_pass"].values()) or d["sigtab_opened"]:
        raise ValueError("E035 bridge facts did not all pass")
    return d


add("bf.status", lambda: bf_ok()["status"], f_raw)
add("bf.relab", lambda: full(_BF("A_wing_orbits_relabellings")["relabellings_not_in_G"])
    if full(_BF("A_wing_orbits_relabellings")["twin_slot_in_other_orbit"]) == 48 else None)
add("bf.hlow", lambda: _BF("B_low_cut_legality")["H_low_mask"] if _BF("B_low_cut_legality")["f_P0_H_low"] == 0
    and _BF("B_low_cut_legality")["seed_wing_mask_is_canonical_H_low"] else None, f_raw)
add("bf.hlow_canon", lambda: _BF("B_low_cut_legality")["H_low_canonical"], f_raw)
add("bf.seed_cases", lambda: _BF("C_seed_centre_entry")["cases_entering_E3_after_some_rotation"]
    if _BF("C_seed_centre_entry")["cases_entering_E3_after_some_rotation"] == _BF("C_seed_centre_entry")["cases"]
    and full(_BF("C_seed_centre_entry")["rotations_used_in_D4h"]) else None)
add("bf.c3c", lambda: _BF("C_seed_centre_entry")["C3_centre_normal_forms"]
    if _BF("C_seed_centre_entry")["C3_is_C3prime_times_both_bits"] else None)
add("bf.comm_outer", lambda: _BF("E_collapse_commutation")["outer_face_turn_checks"]
    if _BF("E_collapse_commutation")["outer_violations"] == 0 else None)
add("bf.comm_rot", lambda: _BF("E_collapse_commutation")["rotation_checks"]
    if _BF("E_collapse_commutation")["rotation_violations"] == 0 else None)

# ------------------------------------------------------------------ E035: clean-room second transport checker
IT = "E035/indep_transport_check.json"


def e35():
    d = J(IT)
    ag = d["agreement_with_E034"]
    if d["status"] != "PASS" or d["failed_checks"] or d["sigtab_opened"] or ag["status"] != "PASS" \
            or ag["n_mismatches"] != 0 or len(ag["mismatches"]) != 0:
        raise ValueError("E035 independent transport check did not pass")
    return d


add("e35.status", lambda: e35()["status"], f_raw)
add("e35.sigtab_opened", lambda: e35()["sigtab_opened"], f_raw)
add("e35.agree", lambda: e35()["agreement_with_E034"]["n_compared"], f_raw)
add("e35.mismatch", lambda: e35()["agreement_with_E034"]["n_mismatches"], f_raw)
add("e35.excluded", lambda: e35()["agreement_with_E034"]["n_excluded"], f_raw)
add("e35.d4h_checks", lambda: e35()["facts"]["F9"]["centre_key_checks"]
    if e35()["facts"]["F9"]["C3_membership_violations"] == 0
    and e35()["facts"]["F9"]["centre_key_checks"] == J(TI)["summary"]["centre_key_checks"] else None)

# ------------------------------------------------------------------ E036: zero-SAMPLED closeout
S2I = "E036/indep_stage2_obtm36.json"


def s2i():
    d = J(S2I)
    t = d["totals"]
    if d["status"] != "PASS" or t["layers_equal"] != t["layers_compared"] or t["missing_masks"] or t["extra_masks"]:
        raise ValueError("E036 clean-room stage-2 tables do not equal E020")
    return d


add("e36.s2.layers", lambda: s2i()["totals"]["layers_equal"], f_raw)
add("e36.s2.files", lambda: s2i()["totals"]["files_bit_for_bit"], f_raw)
add("e36.s2.masks", lambda: s2i()["totals"]["masks_compared"])
add("e36.s2.l7", lambda: sum(v["indep_layer"] for v in s2i()["layer7"].values()))
BF2 = "E036/indep_bridge_facts.json"
add("e36.bf.fields", lambda: J(BF2)["comparison"]["fields_compared"] if J(BF2)["status"] == "PASS" else None, f_raw)
add("e36.bf.mism", lambda: J(BF2)["comparison"]["mismatches"], f_raw)
SWC = "E036/indep_switch_complete.json"


def swc():
    d = J(SWC)
    if d["status"] != "PASS":
        raise ValueError("E036 complete switch re-check did not pass")
    return d


for _p in ("sw6", "sw7"):
    add(f"e36.{_p}.masks", (lambda p: lambda: swc()["layers"][p]["masks"])(_p))
    for _k, _v in (("safe", "SAFE"), ("switch", "SWITCH_SAFE"), ("und", "UNSAFE_UNDISCHARGED")):
        add(f"e36.{_p}.{_k}", (lambda p, v: lambda: swc()["layers"][p]["verdicts"].get(v, 0))(_p, _v))
add("e36.sw.masks", lambda: swc()["totals"]["masks"])
add("e36.sw.mism", lambda: swc()["totals"]["verdict_mismatches"], f_raw)
add("e36.sw.smism", lambda: swc()["totals"]["survivor_count_mismatches"], f_raw)
add("e36.sw.err", lambda: swc()["totals"]["errors"], f_raw)
add("e36.sw.wit", lambda: swc()["totals"]["switch_witnesses_reproduced"]
    if swc()["totals"]["switch_witnesses_reproduced"] == swc()["totals"]["switch_witnesses_checked"] else None)
add("e36.sw.fams", lambda: sum(v["equal"] for v in swc()["family_rebuild"].values()), f_raw)
add("e36.sw.cpu_h", lambda: swc()["totals"]["cpu_s"], f_cpuh1)
E2E = "E036/e2e_physical_test.json"
add("e36.e2e.n", lambda: J(E2E)["scrambles"] if J(E2E)["status"] == "PASS" and J(E2E)["passed"] == J(E2E)["scrambles"]
    else None)
add("e36.e2e.maxcost", lambda: J(E2E)["max_stage12_cost"], f_raw)
add("e36.e2e.b16", lambda: J(E2E)["cost17_b16_hits"], f_raw)

# ------------------------------------------------------------------ compute (guard ledgers)
for _s in SESSIONS:
    add(f"cpu.{_s}.h", (lambda s: lambda: ledger(s)[0])(_s), f_cpuh1)
    add(f"cpu.{_s}.rss", (lambda s: lambda: ledger(s)[1])(_s), f_gib1)
add("cpu.total.h", lambda: sum(ledger(s)[0] for s in SESSIONS), f_cpuh1)
add("cpu.total.days", lambda: sum(ledger(s)[0] for s in SESSIONS), f_cpud2)

# ------------------------------------------------------------------ hashes (appendix)
add("sha.nib", lambda: J(PC)["inputs"]["nib_sha256"], f_sha)
add("sha.targets", lambda: J(PC)["inputs"]["target_table_sha256"], f_sha)
add("sha.ss6_46", lambda: J(B46)["family_sha256"], f_sha)
add("sha.ss6_18", lambda: J(B18)["family_sha256"], f_sha)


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
