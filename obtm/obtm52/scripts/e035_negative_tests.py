#!/usr/bin/env python3
"""E035 negative / mutation tests of the OBTM <= 52 verifiers (standard library only).

    python3 -I scripts/e035_negative_tests.py [--fast] [--threads N] [--workdir DIR] [--keep] [--nib PATH] [OUT_JSON]

Run from the research repository root or from the release bundle root (paths relative to the working directory,
binaries under build/, run `make` first).  Mutated inputs are written to --workdir (default: a fresh temporary
directory, removed afterwards unless --keep).  OUT_JSON defaults to results/E035/negative_tests.json.

Every NEGATIVE case must end with a deterministic nonzero exit status (1 = fatal input error, 2 / 3 = verification
FAIL; a crash by a signal does not count) AND the verifier's message must name the intended reason (substring of
stderr), so that a case cannot pass by failing for an unrelated reason (e.g. the absent phase-1 table).  POSITIVE
controls must exit 0.  Cases that need the 3.4 GB phase-1 table (the OBTM depth nib) are SKIPPED when it is absent
or with --fast; a skipped case is not a pass and is reported separately.  Inputs used:
  * G4OBTM1 target table artifacts/E028/obtm_clean_targets.bin, B-sets, SS6_complete / SS5 families, sigma;
  * depth-11 dual certificates artifacts/E031/c/pick.cert (80 rows) with build/e031/d11_dual_verify_v3 --mode hash;
  * depth-12 certificates (G4D12C1): artifacts/E029/c2/*.json.cert (repository) or zenodo_staging/files/d12/
    (bundle); where absent, small synthetic but well-framed G4D12C1 files (cases that stop before the nib);
  * depth-11 residual certificates (G4D11R1): artifacts/E031/d11/chunk_000000/res.json.cert or the staged copy;
  * the production ledger artifacts/E031/d11/ledger.jsonl with scripts/e035_ledger_check.py.
Exit status 0 iff no case failed (skips allowed and listed), else 1.
"""
import hashlib
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import time

TAB = "artifacts/E028/obtm_clean_targets.bin"
D11 = ["--tab", TAB, "--b46", "artifacts/E028/b46_p0.u64", "--b18", "artifacts/E030/b18_p0.u64",
       "--sigma", "results/E030/sigma_18_56.txt", "--d6", "artifacts/E027/ss6_complete/d6", "--d5", "artifacts/E026/ss5/d5"]
D5, D6 = "artifacts/E026/ss5/d5", "artifacts/E027/ss6_complete/d6"
PICK = "artifacts/E031/c/pick.cert"
LEDGER = "artifacts/E031/d11/ledger.jsonl"
NIBS = ["artifacts/E015/obtm_r54_depth.nib", "out_full/obtm_r54_depth.nib", "zenodo_staging/files/obtm_r54_depth.nib"]
D12_NAMES = ["pilot", "s00a"] + ["s%02d" % i for i in range(1, 23)]
D12_DIRS = ["artifacts/E029/c2", "zenodo_staging/files/d12"]
RES_CERTS = ["artifacts/E031/d11/chunk_000000/res.json.cert", "zenodo_staging/files/d11/chunk_000000/res.json.cert"]
CHUNK_DIRS = ["artifacts/E031/d11", "zenodo_staging/files/d11"]
NCLS = 6902491710
TAB_LM, TAB_N, TAB_REC = 8, 8 + 36 * 24, 8 + 36 * 24 + 4  # offsets in G4OBTM1: magic, LM[36][24], u32 n, 18 x 33 B


def first(paths, isdir=False):
    for p in paths:
        if (os.path.isdir(p) if isdir else os.path.isfile(p)):
            return p
    return None


# ---- certificate file framing (read-only parsing of the real files; independent of the C++ readers) ----
def d12_rows(b):
    assert b[:8] == b"G4D12C1\0"
    pos, rows = 8, []
    while pos < len(b):
        s = pos
        _, _, _, rounds = struct.unpack_from("<QBIH", b, pos)
        pos += 15
        for _ in range(rounds):
            _, _, nb = struct.unpack_from("<BII", b, pos)
            pos += 9 + nb
        rows.append(b[s:pos])
    assert pos == len(b)
    return rows


def d11c_rows(b):
    assert b[:8] == b"G4D11C1\0"
    pos, rows = 8, []
    while pos < len(b):
        s = pos
        _, _, nw = struct.unpack_from("<QBH", b, pos)
        pos += 11
        for _ in range(nw):
            pos += 1 + b[pos]
        rows.append(b[s:pos])
    assert pos == len(b)
    return rows


def synthetic_d12(ids):
    """well-framed G4D12C1 rows: verdict PIG (1), |R| = 0, no rounds (cases that must stop before the nib)"""
    return b"G4D12C1\0" + b"".join(struct.pack("<QBIH", i, 1, 0, 0) for i in ids)


class Runner:
    def __init__(self, work, threads, fast):
        self.work, self.th, self.fast = work, str(threads), fast
        self.cases, self.skipped = [], []
        self.nib = None

    def w(self, name, data):
        p = os.path.join(self.work, name)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "wb") as f:
            f.write(data)
        return p

    def show(self, cmd):
        return " ".join("python3" if c == sys.executable else c.replace(self.work, "$WORK") for c in cmd)

    def skip(self, name, program, why):
        self.skipped.append({"name": name, "program": program, "status": "SKIPPED: " + why})
        print(f"  SKIP {name}: {why}", flush=True)

    def run(self, name, program, cmd, expect_reason=None, positive=False, needs_nib=False, timeout=900):
        if needs_nib and (self.fast or self.nib is None):
            return self.skip(name, program, "--fast mode" if self.fast else "phase-1 table absent")
        if not os.path.isfile(cmd[0]) and cmd[0] != sys.executable:
            rec = {"name": name, "program": program, "command": self.show(cmd), "exit_code": None,
                   "expected": "0" if positive else "nonzero", "pass": False, "seconds": 0, "error": "binary missing (run make)"}
            self.cases.append(rec)
            print(f"  FAIL {name}: binary missing {cmd[0]}", flush=True)
            return rec
        t0 = time.time()
        try:
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
            rc, err = p.returncode, p.stderr
        except subprocess.TimeoutExpired:
            rc, err = None, "TIMEOUT"
        dt = round(time.time() - t0, 2)
        if positive:
            ok = rc == 0
        else:  # deterministic clean failure: 1 (fatal input), 2 or 3 (verification FAIL); not a signal / timeout
            ok = rc in (1, 2, 3) and (expect_reason is None or expect_reason in err)
        tail = [l for l in err.strip().splitlines() if l.startswith(("FATAL", "FAIL", "UNGUARDED"))][-2:]
        rec = {"name": name, "program": program, "command": self.show(cmd), "exit_code": rc,
               "expected": "0" if positive else "nonzero", "expected_reason": expect_reason,
               "message": " | ".join(t.replace(self.work, "$WORK") for t in tail)[:300], "pass": ok, "seconds": dt}
        self.cases.append(rec)
        print(f"  {'ok  ' if ok else 'FAIL'} {name}: exit {rc} ({dt} s) {rec['message'][:120]}", flush=True)
        return rec


def main(argv):
    a = list(argv)

    def opt(k, d=None):
        if k in a:
            i = a.index(k)
            v = a[i + 1]
            del a[i:i + 2]
            return v
        return d

    fast = "--fast" in a
    keep = "--keep" in a
    a = [x for x in a if x not in ("--fast", "--keep")]
    threads = int(opt("--threads", "4"))
    work = opt("--workdir")
    nib_opt = opt("--nib")
    out = a[0] if a else "results/E035/negative_tests.json"
    layout = "repository" if os.path.isfile("release/obtm52/Makefile") else "bundle"
    own = work is None
    work = tempfile.mkdtemp(prefix="e035_neg_") if own else os.path.abspath(work)
    os.makedirs(work, exist_ok=True)
    R = Runner(work, threads, fast)
    R.nib = nib_opt if nib_opt and os.path.isfile(nib_opt) else first(NIBS)
    nib_arg = R.nib or os.path.join(work, "absent.nib")
    B12, B11R, B11D, PO = "build/e029/d12_cert_verify", "build/e030/d11_residual_verify", "build/e031/d11_dual_verify_v3", "build/e032/po13c_nosigtab"
    PY = sys.executable
    t_all = time.time()
    tab = open(TAB, "rb").read()
    assert len(tab) == 1470 and tab[:8] == b"G4OBTM1\0", "unexpected target table"
    pick = open(PICK, "rb").read()
    pick_rows = d11c_rows(pick)
    d12dir = first(D12_DIRS, isdir=True)
    d12files = [os.path.join(d12dir, n + ".json.cert") for n in D12_NAMES] if d12dir else []
    have_d12 = bool(d12files) and all(os.path.isfile(f) for f in d12files)
    small12 = None
    if have_d12:
        rows22 = d12_rows(open(d12files[-1], "rb").read())  # s22: 81 rows
        small12 = R.w("d12_small.cert", b"G4D12C1\0" + rows22[0] + rows22[1])
    resc = first(RES_CERTS)
    one12 = small12 or R.w("d12_one.cert", synthetic_d12([7]))  # distinct ids: table cases must not stop at the duplicate check

    print(f"e035_negative_tests: layout {layout}, phase-1 table {'present' if R.nib else 'absent'}, fast={fast}", flush=True)
    # ---------------- positive controls ----------------
    R.run("positive_d11_dual_pick_hash", B11D, [B11D, "check", "--mode", "hash"] + D11 + ["--threads", R.th, "--cert", PICK,
          "--out", os.path.join(work, "pos_pick.json")], positive=True)
    R.run("positive_ledger_check", "scripts/e035_ledger_check.py", [PY, "-I", "scripts/e035_ledger_check.py",
          os.path.join(work, "pos_ledger.json")], positive=True)
    if have_d12:
        R.run("positive_d12_census_full", B12, [B12, "census", nib_arg, os.path.join(work, "pos_census.json")] + d12files,
              positive=True, needs_nib=True)
        R.run("positive_d12_check_small", B12, [B12, "check", nib_arg, D5, TAB, R.th, os.path.join(work, "pos_d12_check.json"), small12],
              positive=True, needs_nib=True)
    else:
        R.skip("positive_d12_census_full", B12, "depth-12 certificate files absent")
    if resc:
        R.run("positive_d11_residual_check_chunk0", B11R, [B11R, "check", nib_arg, D6, D5, TAB, R.th, os.path.join(work, "pos_res.json"), resc],
              positive=True, needs_nib=True)

    # ---------------- 1. census with 100 certificates removed ----------------
    if have_d12:
        rows01 = d12_rows(open(d12files[2], "rb").read())  # s01: 1,080 rows
        m100 = R.w("d12_s01_minus100.cert", b"G4D12C1\0" + b"".join(rows01[100:]))
        files = list(d12files)
        files[2] = m100
        R.run("d12_census_100_missing", B12, [B12, "census", nib_arg, os.path.join(work, "c100.json")] + files,
              expect_reason="100 depth-12 classes without a certificate", needs_nib=True)
        extra = R.w("d12_extra_depth0.cert", synthetic_d12([0]))  # class 0 is a depth-0 class
        R.run("d12_census_extra_id", B12, [B12, "census", nib_arg, os.path.join(work, "cextra.json")] + d12files + [extra],
              expect_reason="not depth-12 classes", needs_nib=True)
    else:
        R.skip("d12_census_100_missing", B12, "depth-12 certificate files absent")

    # ---------------- 2. duplicate depth-12 certificate id (stops before the nib) ----------------
    if have_d12:
        dupf = R.w("d12_dup.cert", open(d12files[0], "rb").read() + d12_rows(open(d12files[0], "rb").read())[0])
        dup_in = "real (pilot + its first row repeated)"
    else:
        dupf = R.w("d12_dup.cert", synthetic_d12([12345, 67890, 12345]))
        dup_in = "synthetic"
    r = R.run("d12_census_duplicate_id", B12, [B12, "census", nib_arg, os.path.join(work, "cdup.json"), dupf], expect_reason="duplicate certificate ids")
    r["input"] = dup_in
    r = R.run("d12_check_duplicate_id", B12, [B12, "check", nib_arg, D5, TAB, R.th, os.path.join(work, "kdup.json"), dupf], expect_reason="duplicate certificate ids")
    r["input"] = dup_in
    dupc = R.w("d11c_dup.cert", pick + pick_rows[0])
    R.run("d11_dual_duplicate_id", B11D, [B11D, "check", "--mode", "hash"] + D11 + ["--threads", R.th, "--cert", dupc,
          "--out", os.path.join(work, "ddup.json")], expect_reason="duplicate certificate ids")

    # ---------------- 3. truncated binary certificate ----------------
    tr = R.w("pick_truncated.cert", pick[:-5])
    R.run("d11_dual_truncated_cert", B11D, [B11D, "check", "--mode", "hash"] + D11 + ["--threads", R.th, "--cert", tr,
          "--out", os.path.join(work, "dtr.json")], expect_reason="truncated certificate file")
    src12 = open(d12files[0], "rb").read() if have_d12 else synthetic_d12([1, 2, 3])
    tr12 = R.w("d12_truncated.cert", src12[:-3])
    R.run("d12_census_truncated_cert", B12, [B12, "census", nib_arg, os.path.join(work, "ctr.json"), tr12], expect_reason="truncated certificate file")
    tr12b = R.w("d12_partial_id.cert", src12 + b"\x01\x02\x03")  # a partial row id after the last complete row
    R.run("d12_census_trailing_partial_row", B12, [B12, "census", nib_arg, os.path.join(work, "ctr2.json"), tr12b], expect_reason="truncated certificate file")
    if resc:
        rr = open(resc, "rb").read()
        R.run("d11_residual_truncated_cert", B11R, [B11R, "check", nib_arg, D6, D5, TAB, R.th, os.path.join(work, "rtr.json"),
              R.w("res_truncated.cert", rr[:-7])], expect_reason="truncated certificate file")

    # ---------------- 4. empty / missing input files ----------------
    empty = R.w("empty.bin", b"")
    R.run("d12_census_empty_cert", B12, [B12, "census", nib_arg, os.path.join(work, "cem.json"), empty], expect_reason="empty certificate file")
    R.run("d12_check_empty_cert", B12, [B12, "check", nib_arg, D5, TAB, R.th, os.path.join(work, "kem.json"), empty], expect_reason="empty certificate file")
    R.run("d11_residual_empty_cert", B11R, [B11R, "check", nib_arg, D6, D5, TAB, R.th, os.path.join(work, "rem.json"), empty], expect_reason="empty certificate file")
    R.run("d11_dual_empty_cert", B11D, [B11D, "check", "--mode", "hash"] + D11 + ["--threads", R.th, "--cert", empty,
          "--out", os.path.join(work, "dem.json")], expect_reason="empty certificate file")
    R.run("d11_dual_empty_target_table", B11D, [B11D, "check", "--mode", "hash", "--tab", empty] + D11[2:] + ["--threads", R.th,
          "--cert", PICK, "--out", os.path.join(work, "dtem.json")], expect_reason="not a G4OBTM1 table")
    R.run("d11_dual_missing_cert", B11D, [B11D, "check", "--mode", "hash"] + D11 + ["--threads", R.th, "--cert",
          os.path.join(work, "no_such.cert"), "--out", os.path.join(work, "dmiss.json")], expect_reason="cannot open certificate file")
    R.run("d12_census_magic_only_cert", B12, [B12, "census", nib_arg, os.path.join(work, "cmo.json"), R.w("magic_only.cert", b"G4D12C1\0")],
          expect_reason="has no rows")
    R.run("po13c_empty_nib", PO, [PO, empty, TAB, "results/E013/sym_tables.txt", R.th, "3", "10", "1", os.path.join(work, "pem.json")],
          expect_reason="nib size")
    R.run("po13c_truncated_nib", PO, [PO, R.w("short.nib", b"\0" * 4096), TAB, "results/E013/sym_tables.txt", R.th, "3", "10", "1",
          os.path.join(work, "ptr.json")], expect_reason="nib size")
    R.run("d12_census_out_of_range_id", B12, [B12, "census", nib_arg, os.path.join(work, "coor.json"), R.w("oor.cert", synthetic_d12([NCLS]))],
          expect_reason="out of range")

    # ---------------- 5. corrupted witness word ----------------
    row = bytearray(pick_rows[0])
    nw = struct.unpack_from("<H", row, 9)[0]
    pos = 11
    for _ in range(nw - 1):  # last word of row 0: change its middle move (as the mutate mode does)
        pos += 1 + row[pos]
    ln = row[pos]
    row[pos + 1 + ln // 2] = (row[pos + 1 + ln // 2] + 1) % 36
    cw = R.w("pick_corrupt_word.cert", pick[:8] + bytes(row) + b"".join(pick_rows[1:]))
    R.run("d11_dual_corrupted_witness_word", B11D, [B11D, "check", "--mode", "hash"] + D11 + ["--threads", R.th, "--cert", cw,
          "--out", os.path.join(work, "dcw.json")], expect_reason="certificates not VERIFIED")
    row = bytearray(pick_rows[0])
    row[12] = 36  # first move of word 0 out of range
    R.run("d11_dual_move_out_of_range", B11D, [B11D, "check", "--mode", "hash"] + D11 + ["--threads", R.th, "--cert",
          R.w("pick_move36.cert", pick[:8] + bytes(row) + b"".join(pick_rows[1:])), "--out", os.path.join(work, "dmv.json")],
          expect_reason="move out of range")
    if have_d12:
        rows22 = d12_rows(open(d12files[-1], "rb").read())
        r0 = bytearray(rows22[0])
        struct.pack_into("<I", r0, 9, struct.unpack_from("<I", r0, 9)[0] + 1)  # claimed |R| + 1
        R.run("d12_check_corrupted_witness_R", B12, [B12, "check", nib_arg, D5, TAB, R.th, os.path.join(work, "kcw.json"),
              R.w("d12_badR.cert", b"G4D12C1\0" + bytes(r0) + rows22[1])], expect_reason="not certified", needs_nib=True)
    if resc:
        rr = open(resc, "rb").read()
        rb = bytearray(rr)
        struct.pack_into("<I", rb, 8 + 9, struct.unpack_from("<I", rb, 8 + 9)[0] + 1)  # first row: claimed |R| + 1
        R.run("d11_residual_corrupted_witness_R", B11R, [B11R, "check", nib_arg, D6, D5, TAB, R.th, os.path.join(work, "rcw.json"),
              R.w("res_badR.cert", bytes(rb))], expect_reason="not certified", needs_nib=True)

    # ---------------- 6. bad parity bit (target raw id bit 0 = EnhancedState parity) ----------------
    tb = bytearray(tab)
    tb[TAB_REC + 3 * 33] ^= 1  # target 3 (code 46): raw id bit 0
    badpar = R.w("tab_parity.bin", bytes(tb))
    R.run("d11_dual_target_parity_bit", B11D, [B11D, "check", "--mode", "hash", "--tab", badpar] + D11[2:] + ["--threads", R.th,
          "--cert", PICK, "--out", os.path.join(work, "dpar.json")], expect_reason="target parity bit")
    R.run("d12_check_target_parity_bit", B12, [B12, "check", nib_arg, D5, badpar, R.th, os.path.join(work, "kpar.json"), one12],
          expect_reason="target parity bit")
    R.run("po13c_target_parity_bit", PO, [PO, nib_arg, badpar, "results/E013/sym_tables.txt", R.th, "3", "10", "1",
          os.path.join(work, "ppar.json")], expect_reason="target parity bit", needs_nib=True)

    # ---------------- 7. corrupted G4OBTM1 target table ----------------
    magic = R.w("tab_magic.bin", b"G4OBTM2\0" + tab[8:])
    R.run("d11_dual_table_bad_magic", B11D, [B11D, "check", "--mode", "hash", "--tab", magic] + D11[2:] + ["--threads", R.th,
          "--cert", PICK, "--out", os.path.join(work, "dmag.json")], expect_reason="not a G4OBTM1 table")
    R.run("d12_check_table_bad_magic", B12, [B12, "check", nib_arg, D5, magic, R.th, os.path.join(work, "kmag.json"), one12],
          expect_reason="not a G4OBTM1 table")
    tb = bytearray(tab)
    tb[TAB_REC + 5 * 33 + 9 + 3] ^= 1  # target 5: one byte of rho flipped
    flip_rho = R.w("tab_flip_rho.bin", bytes(tb))
    R.run("d11_dual_table_flipped_rho_byte", B11D, [B11D, "check", "--mode", "hash", "--tab", flip_rho] + D11[2:] + ["--threads", R.th,
          "--cert", PICK, "--out", os.path.join(work, "drho.json")], expect_reason="rho not a permutation")
    tb = bytearray(tab)
    tb[TAB_LM + 7 * 24 + 4] ^= 1  # LM[7][4] flipped
    flip_lm = R.w("tab_flip_lm.bin", bytes(tb))
    R.run("d11_dual_table_flipped_lm_byte", B11D, [B11D, "check", "--mode", "hash", "--tab", flip_lm] + D11[2:] + ["--threads", R.th,
          "--cert", PICK, "--out", os.path.join(work, "dlm.json")], expect_reason="LM")
    R.run("d11_residual_table_flipped_rho_byte", B11R, [B11R, "check", nib_arg, D6, D5, flip_rho, R.th, os.path.join(work, "rrho.json"),
          resc or R.w("res_one.cert", b"G4D11R1\0" + struct.pack("<QBIH", 7, 1, 0, 0))], expect_reason="rho not a permutation")
    tb = bytearray(tab)
    tb[TAB_REC + 0 * 33 + 8] = 47  # target 0: code byte outside the six codes
    R.run("d11_dual_table_bad_code", B11D, [B11D, "check", "--mode", "hash", "--tab", R.w("tab_code.bin", bytes(tb))] + D11[2:] +
          ["--threads", R.th, "--cert", PICK, "--out", os.path.join(work, "dcode.json")], expect_reason="code outside")
    R.run("d11_dual_table_trailing_byte", B11D, [B11D, "check", "--mode", "hash", "--tab", R.w("tab_trail.bin", tab + b"\0")] + D11[2:] +
          ["--threads", R.th, "--cert", PICK, "--out", os.path.join(work, "dtrail.json")], expect_reason="trailing bytes")
    R.run("po13c_table_trailing_byte", PO, [PO, nib_arg, R.w("tab_trail2.bin", tab + b"\0"), "results/E013/sym_tables.txt", R.th, "3", "10",
          "1", os.path.join(work, "ptrail.json")], expect_reason="target table size" if R.nib else None)
    R.cases[-1]["note"] = "with the nib absent the nib size check fires first (still a deterministic exit 1)" if not R.nib else ""

    # ---------------- 8. bad ledger hash ----------------
    led_lines = open(LEDGER).read().splitlines(True)
    e0 = json.loads(led_lines[0])
    h = e0["audit"]["sha256"]
    e0["audit"]["sha256"] = ("0" if h[0] != "0" else "1") + h[1:]  # one recorded hex digit changed
    led_dir = os.path.join(work, "d11")
    os.makedirs(led_dir, exist_ok=True)
    bad_led = os.path.join(led_dir, "ledger.jsonl")
    with open(bad_led, "w") as f:
        f.write(json.dumps(e0, sort_keys=True) + "\n" + "".join(led_lines[1:]))
    R.run("ledger_recorded_hash_vs_pin", "scripts/e035_ledger_check.py", [PY, "-I", "scripts/e035_ledger_check.py", "--ledger", bad_led,
          os.path.join(work, "led1.json")], expect_reason="ledger SHA-256 differs from its pin")
    # the per-chunk certificate pin: the ledger's own pin is set to the mutated ledger, so only the file check can fail
    chunk_src = first([os.path.join(d, "chunk_000000", "audit.cert") for d in CHUNK_DIRS])
    os.makedirs(os.path.join(led_dir, "chunk_000000"), exist_ok=True)
    if chunk_src:
        shutil.copyfile(chunk_src, os.path.join(led_dir, "chunk_000000", "audit.cert"))
        cin = "real chunk_000000/audit.cert"
    else:
        with open(os.path.join(led_dir, "chunk_000000", "audit.cert"), "wb") as f:
            f.write(b"G4D11C1\0")
        cin = "synthetic chunk_000000/audit.cert (chunk files not staged)"
    hb = hashlib.sha256(open(bad_led, "rb").read()).hexdigest()
    r = R.run("ledger_recorded_hash_vs_chunk_file", "scripts/e035_ledger_check.py", [PY, "-I", "scripts/e035_ledger_check.py", "--ledger",
              bad_led, "--expect-sha", hb, os.path.join(work, "led2.json")], expect_reason="differ from the ledger's recorded SHA-256")
    r["input"] = cin

    neg = [c for c in R.cases if c["expected"] == "nonzero"]
    pos = [c for c in R.cases if c["expected"] == "0"]
    res = {"experiment": "E035 negative / mutation tests of the OBTM <= 52 verifiers",
           "tool": "scripts/e035_negative_tests.py (standard library only)", "layout": layout, "fast": fast,
           "phase1_table": "present" if R.nib else "absent", "threads": threads,
           "rule": "negative: exit status in {1, 2, 3} (no signal / timeout) and the expected reason in stderr; positive: exit 0",
           "cases": R.cases, "skipped": R.skipped,
           "negative_cases": len(neg), "negative_passed": sum(c["pass"] for c in neg),
           "positive_controls": len(pos), "positive_passed": sum(c["pass"] for c in pos),
           "skipped_count": len(R.skipped), "failed": [c["name"] for c in R.cases if not c["pass"]],
           "wall_s": round(time.time() - t_all, 1)}
    res["status"] = "PASS" if not res["failed"] and R.cases else "FAIL"
    if res["skipped_count"]:
        res["status_note"] = f"{res['skipped_count']} case(s) SKIPPED (not passed): see 'skipped'"
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w") as fo:
        json.dump(res, fo, indent=1)
        fo.write("\n")
    print(json.dumps({k: res[k] for k in ("negative_cases", "negative_passed", "positive_controls", "positive_passed",
                                          "skipped_count", "failed", "status")}))
    if own and not keep:
        shutil.rmtree(work, ignore_errors=True)
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
