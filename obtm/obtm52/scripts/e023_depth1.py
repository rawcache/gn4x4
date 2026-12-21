#!/usr/bin/env python3
"""E023-B pivot: SwitchSafe pull-back families for the open E021 depth-1 classes (d1_z2, d1_z6) and their
optimistic CAP oracle.

    e023_depth1.py selfcheck <tag> <out.json>
        Recomputes E021's U^(7), U^(8) and U^(7,S6) of class <tag> from the signature file
        (artifacts/E021/dw/sigs_<tag>.txt) and the E020 Good / SafeGood_6 roots, and requires equality with the
        E021 family files (artifacts/E021/dw/fam/<tag>_{U7,U8,U7S6}/good_masks_code0.txt).  This fixes the
        direction of phi (bit i of the code-frame mask g -> bit phi[i] of the row-frame mask) before it is used.
    e023_depth1.py build <tag> <outroot> <out.json> [<override7.tsv>[,...]]
        A_sw(y0)  = SafeU1_E021(y0) u U_{L=1} phi(SwitchSafe_7(c)) u U_{L=2} phi(SwitchSafe_6(c))
        Opt_sw(y0) = A_sw(y0) u U_{L=1} phi(UNSAFE_CAP_7(c)) u U_{L=2} phi(UNSAFE_CAP_6(c))
                     (for a landing code c without layer-7 verdicts: U_{L=1} phi(Good_<=7(c)), the upper-bound oracle)
        SafeU1_E021 = artifacts/E021/safe_u1/<tag>/good_masks_code0.txt (U^(7,S6) u E021 SAFE); SwitchSafe_7(c) =
        artifacts/E022/switchsafe7/d7_switch_c<c> (codes with a full scan; code 46 only partial, so its unscanned
        masks go to the oracle as Good_<=7), SwitchSafe_6(c) = artifacts/E022/switchsafe6/d6 (all codes).
        Override TSVs (build/e023/switch_stream verdicts) replace E022 UNSAFE_CAP verdicts of layer-7 masks (only CAP
        masks may be overridden; SWITCH_SAFE joins SwitchSafe_7, CAP stays in the oracle, UNDISCHARGED leaves it).
        Partial oracles A_sw u 1+CAP_7 (<tag>_Opt7) and A_sw u 2+CAP_6 (<tag>_Opt6) locate which unknown masks matter.
        Writes <outroot>/<tag>_{Asw,Optsw,Opt7,Opt6}/good_masks_code0.txt (+ header-only files for the other codes: the bt7_pc
        layout E021 used) and a JSON record with sizes, per-source contributions and hashes.

Soundness of the pull-back (the E021 argument for 2 + SafeGood_6, applied to SwitchSafe): a prefix u of length L from
the class representative y0 ends at a literal target t of code c with signature phi_u (E021-A: transport and shift
audits on physical cubes).  For a physical cube X with row-frame cut M, X.u is a canonical stage-2 start of code c with
cut phi_u^-1(M); relabelling identical wings commutes with the prefix moves, so the legal cuts of X.u are exactly the
images of the legal cuts of X.  SWITCH_SAFE_b(c) is a statement about every physical start of code c (every survivor of
the mask is rescued by another legal cut of the same cube in Good_<=b(c)), so it holds for X.u, and X is solved in
<= L + b + 15 OBTM moves through stages 2 + 3.  The oracle adds masks whose status is unknown (UNSAFE_CAP: more than 256
survivors), so a nonempty core under it is final for this family type; an UNSAT_PC under it certifies nothing.
"""
import hashlib
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODES = (0, 18, 28, 46, 54, 56)
FULL = 0xFFFFFF
E020 = os.path.join(ROOT, "artifacts/E020")
E021 = os.path.join(ROOT, "artifacts/E021")
E022 = os.path.join(ROOT, "artifacts/E022")
SW7_FULL = (0, 18)          # codes whose layer-7 SwitchSafe scan is complete (E022-B)
SW7_PARTIAL = (46,)         # scanned batches only


def canon(h):
    if bin(h).count("1") != 12 or h > FULL:
        raise ValueError("bad mask %06x" % h)
    return h ^ FULL if h >> 23 & 1 else h


def load(path):
    out = set()
    with open(path) as f:
        for s in f:
            s = s.strip()
            if s and s[0] != "#":
                out.add(canon(int(s, 16)))
    return out


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sigs(tag):
    """[(L, code, bit, phi)] for every signature of the class."""
    out = []
    with open(os.path.join(E021, "dw", "sigs_%s.txt" % tag)) as f:
        for s in f:
            if s.startswith("S "):
                t = s.split()
                phi = [int(x) for x in t[5].split(",")]
                if sorted(phi) != list(range(24)):
                    raise ValueError("phi is not a permutation")
                out.append((int(t[2]), int(t[3]), int(t[4]), tuple(phi)))
    return out


def apply(phi, masks):
    out = set()
    for g in masks:
        m = 0
        for i in range(24):
            if g >> i & 1:
                m |= 1 << phi[i]
        out.add(canon(m))
    return out


def pull(sg, per_code, Ls):
    """U over signatures with L in Ls of phi(per_code[L][code])."""
    out = set()
    for L, c, _b, phi in sg:
        if L in Ls:
            out |= apply(phi, per_code[L][c])
    return out


def good(b, c):
    return load(os.path.join(E020, "good36", "d%d" % b, "good_masks_code%d.txt" % c))


def fam_file(path):
    return load(path)


def selfcheck(tag, out):
    sg = sigs(tag)
    if any(b != 0 for _L, _c, b, _p in sg):
        raise ValueError("a prefix with legality bit 1")
    G = {b: {c: good(b, c) for c in CODES} for b in (4, 5, 6, 7)}
    S6 = {c: load(os.path.join(E020, "safegood6", "d6", "good_masks_code%d.txt" % c)) for c in CODES}
    U7 = pull(sg, {1: G[6], 2: G[5], 3: G[4]}, (1, 2, 3))
    U8 = pull(sg, {1: G[7], 2: G[6], 3: G[5]}, (1, 2, 3))
    U7S6 = U7 | pull(sg, {2: S6}, (2,))
    res = {"tag": tag, "signatures": len(sg)}
    ok = True
    for name, mine in (("U7", U7), ("U8", U8), ("U7S6", U7S6)):
        ref = fam_file(os.path.join(E021, "dw", "fam", "%s_%s" % (tag, name), "good_masks_code0.txt"))
        res[name] = {"recomputed": len(mine), "e021": len(ref), "equal": mine == ref}
        ok &= mine == ref
    res["status"] = "PASS" if ok else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res))
    if not ok:
        sys.exit(1)


def verdict_sets(path, layer_masks):
    """{verdict: set(masks)} from an E022 switch_safegood verdict TSV."""
    out = {}
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(head)}
        for line in f:
            r = line.rstrip("\n").split("\t")
            m = canon(int(r[ix["mask"]]))
            if m not in layer_masks:
                raise ValueError("verdict mask %06x outside the layer (%s)" % (m, path))
            out.setdefault(r[ix["verdict"]], set()).add(m)
    return out


def write_fam(d, title, fam):
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, "good_masks_code0.txt")
    with open(p, "w") as f:
        f.write("# %s, %d masks\n" % (title, len(fam)))
        for h in sorted(fam):
            f.write("%06x\n" % h)
    for c in CODES[1:]:
        with open(os.path.join(d, "good_masks_code%d.txt" % c), "w") as f:
            f.write("# %s (row frame, code-0 file only), 0 masks\n" % title)
    return p


def read_overrides(paths):
    """{code: {verdict: set(masks)}} from switch_stream verdict TSVs; a mask may appear once"""
    out, seen = {}, set()
    for p in paths:
        with open(p) as f:
            head = f.readline().rstrip("\n").split("\t")
            ix = {k: i for i, k in enumerate(head)}
            for line in f:
                r = line.rstrip("\n").split("\t")
                c, m = int(r[ix["code"]]), canon(int(r[ix["mask"]]))
                if (c, m) in seen:
                    raise ValueError("duplicate override %d %06x" % (c, m))
                seen.add((c, m))
                out.setdefault(c, {}).setdefault(r[ix["verdict"]], set()).add(m)
    return out


def build(tag, outroot, out, override_paths=()):
    sg = sigs(tag)
    override7 = read_overrides(override_paths)
    over_stats = {}
    land = {L: sorted({c for l, c, _b, _p in sg if l == L}) for L in (1, 2, 3)}
    g6 = {c: good(6, c) for c in CODES}
    g7 = {c: good(7, c) for c in CODES}
    g5 = {c: good(5, c) for c in CODES}
    # layer 7: SwitchSafe_7 (family files include Good_<=6) and CAP_7; oracle for codes without full verdicts
    sw7, cap7, src7 = {}, {}, {}
    for c in land[1]:
        if c in SW7_FULL or c in SW7_PARTIAL:
            d = os.path.join(E022, "switchsafe7", "d7_switch_c%d" % c)
            v = verdict_sets(os.path.join(d, "verdicts.tsv"), g7[c] - g6[c])
            if v.get("UNSAFE_UNDISCHARGED"):
                raise ValueError("undischarged masks in code %d" % c)
            sw7[c] = load(os.path.join(d, "good_masks_code%d.txt" % c))
            if sw7[c] != g6[c] | v.get("SAFE", set()) | v.get("SWITCH_SAFE", set()):
                raise ValueError("SwitchSafe_7(%d) file does not match its verdicts" % c)
            if c in override7:
                # switch_stream verdicts (E023) replace E022 UNSAFE_CAP verdicts of the same masks
                ov = override7[c]
                cap = v.get("UNSAFE_CAP", set())
                allm = set().union(*ov.values())
                if not allm <= cap:
                    raise ValueError("override of a mask that was not UNSAFE_CAP in E022 (code %d)" % c)
                if ov.get("SAFE"):
                    raise ValueError("override SAFE for an E022 CAP mask (code %d)" % c)
                over_stats[str(c)] = {k: len(x) for k, x in ov.items()}
                v = dict(v)
                v["UNSAFE_CAP"] = (cap - allm) | ov.get("UNSAFE_CAP", set())
                v["SWITCH_SAFE"] = v.get("SWITCH_SAFE", set()) | ov.get("SWITCH_SAFE", set())
                v["UNSAFE_UNDISCHARGED"] = ov.get("UNSAFE_UNDISCHARGED", set())
                sw7[c] = sw7[c] | ov.get("SWITCH_SAFE", set())
            scanned = set().union(*v.values())
            cap7[c] = v.get("UNSAFE_CAP", set()) | ((g7[c] - g6[c] - scanned) if c in SW7_PARTIAL else set())
            src7[c] = "E022 verdicts (%s)" % ("partial: unscanned masks counted in the oracle" if c in SW7_PARTIAL
                                             else "full")
        else:
            sw7[c] = set(g6[c])
            cap7[c] = g7[c] - g6[c]
            src7[c] = "no layer-7 scan: A_sw uses Good_<=6, the oracle Good_<=7"
    # layer 6: SwitchSafe_6 for all codes (family files include Good_<=5) and CAP_6
    sw6, cap6 = {}, {}
    for c in land[2]:
        sw6[c] = load(os.path.join(E022, "switchsafe6", "d6", "good_masks_code%d.txt" % c))
        v = verdict_sets(os.path.join(E022, "switchsafe6", "out", "c%d.tsv" % c), g6[c] - g5[c])
        if v.get("UNSAFE_UNDISCHARGED"):
            raise ValueError("undischarged layer-6 masks in code %d" % c)
        if sw6[c] != g5[c] | v.get("SAFE", set()) | v.get("SWITCH_SAFE", set()):
            raise ValueError("SwitchSafe_6(%d) file does not match its verdicts" % c)
        cap6[c] = v.get("UNSAFE_CAP", set())
    base = load(os.path.join(E021, "safe_u1", tag, "good_masks_code0.txt"))
    u8 = load(os.path.join(E021, "dw", "fam", "%s_U8" % tag, "good_masks_code0.txt"))
    p_sw7 = pull(sg, {1: sw7}, (1,))
    p_sw6 = pull(sg, {2: sw6}, (2,))
    p_cap7 = pull(sg, {1: cap7}, (1,))
    p_cap6 = pull(sg, {2: cap6}, (2,))
    A = base | p_sw7 | p_sw6
    O = A | p_cap7 | p_cap6
    if not O <= u8:
        raise ValueError("oracle family not inside U^(8)")
    pa = write_fam(os.path.join(outroot, "%s_Asw" % tag), "E023 A_sw %s = SafeU1_E021 u 1+SwitchSafe_7 u 2+SwitchSafe_6 "
                   "(row frame)" % tag, A)
    po = write_fam(os.path.join(outroot, "%s_Optsw" % tag), "E023 Opt_sw %s = A_sw u 1+CAP_7 u 2+CAP_6 (row frame)" % tag, O)
    O7, O6 = A | p_cap7, A | p_cap6
    p7 = write_fam(os.path.join(outroot, "%s_Opt7" % tag), "E023 A_sw u 1+CAP_7 only %s (row frame)" % tag, O7)
    p6 = write_fam(os.path.join(outroot, "%s_Opt6" % tag), "E023 A_sw u 2+CAP_6 only %s (row frame)" % tag, O6)
    rec = {"tag": tag, "layer7_overrides": {"files": list(override_paths), "verdicts": over_stats},
           "signatures_by_L_code": {str(L): land[L] for L in land}, "layer7_sources": {str(c): src7[c] for c in src7},
           "sizes": {"U8": len(u8), "SafeU1_E021": len(base), "pull_SwitchSafe7_L1": len(p_sw7),
                     "pull_SwitchSafe6_L2": len(p_sw6), "pull_CAP7_L1": len(p_cap7), "pull_CAP6_L2": len(p_cap6),
                     "A_sw": len(A), "A_sw_new_over_SafeU1": len(A - base), "Opt_sw": len(O),
                     "Opt_sw_new_over_A_sw": len(O - A), "U8_outside_Opt_sw": len(u8 - O)},
           "files": {"A_sw": {"path": os.path.relpath(pa, ROOT), "sha256": sha(pa)},
                     "Opt_sw": {"path": os.path.relpath(po, ROOT), "sha256": sha(po)},
                     "Opt7_only": {"path": os.path.relpath(p7, ROOT), "sha256": sha(p7), "size": len(O7)},
                     "Opt6_only": {"path": os.path.relpath(p6, ROOT), "sha256": sha(p6), "size": len(O6)}}}
    json.dump(rec, open(out, "w"), indent=1)
    print(json.dumps(rec["sizes"]))


if __name__ == "__main__":
    a = sys.argv
    if len(a) == 4 and a[1] == "selfcheck":
        selfcheck(a[2], a[3])
    elif len(a) in (5, 6) and a[1] == "build":
        build(a[2], a[3], a[4], a[5].split(",") if len(a) == 6 else ())
    else:
        sys.exit(__doc__)
