#!/usr/bin/env python3
"""E035 hash check of the depth-11 production ledger (standard library only; no nib, no numpy).

    python3 -I scripts/e035_ledger_check.py [--ledger L] [--chunks DIR] [--manifest M | --expect-sha HEX]
                                            [--require-files] [OUT_JSON]

  1. PIN: SHA-256(L) must equal the recorded pin: the line "artifacts/E031/d11/ledger.jsonl" of M
     (default results/E031/MANIFEST.sha256), or HEX if --expect-sha is given.
  2. LEDGER: one line per chunk 0..860, each status OK, count_check PASS, every recorded digest (sha256.* and
     audit.sha256) a 64-hex string, dual_verified + residual_certified == chunk_rows, dual_certs == dual_verified,
     residual_rows == residual_certified, open == rejected == 0, sum of chunk_rows == 860,329,718 (the depth-11 layer).
  3. FILES: for every chunk directory present under DIR (default: the directory of L), SHA-256(chunk_NNNNNN/audit.cert)
     == audit.sha256 and SHA-256(chunk_NNNNNN/res.json.cert) == sha256.residual_cert of that chunk's line.  Absent
     chunk files are counted (and are an error only with --require-files).
Exit status 0 iff all checks pass, 1 otherwise (status "FAIL" and the reasons in OUT_JSON).  Defaults are relative
to the working directory (research repository root or release bundle root).  This is the narrowest standalone
enforcement of the ledger's recorded hashes; the census scripts/e031_d11_census.py ties the ledger to the nib.
"""
import hashlib
import json
import os
import re
import sys

N11, NCHUNK = 860329718, 861
HEX = re.compile(r"^[0-9a-f]{64}$")
LEDGER = "artifacts/E031/d11/ledger.jsonl"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(argv):
    a = list(argv)

    def opt(k, d=None):
        if k in a:
            i = a.index(k)
            v = a[i + 1]
            del a[i:i + 2]
            return v
        return d

    led = opt("--ledger", LEDGER)
    chunks = opt("--chunks", None)
    man = opt("--manifest", "results/E031/MANIFEST.sha256")
    expect = opt("--expect-sha", None)
    req = "--require-files" in a
    if req:
        a.remove("--require-files")
    out = a[0] if a else None
    chunks = chunks or os.path.dirname(led) or "."
    errs = []
    res = {"experiment": "E035 hash check of the depth-11 production ledger", "tool": "scripts/e035_ledger_check.py",
           "ledger": led}
    # 1. pin
    if not os.path.isfile(led):
        errs.append("ledger missing")
        h = None
    else:
        h = sha(led)
    if expect is None:
        pins = []
        if os.path.isfile(man):
            for line in open(man):
                if line.strip() and not line.startswith("#"):
                    hh, p = line.rstrip("\n").split("  ", 1)
                    if p == LEDGER:
                        pins.append(hh)
        if len(pins) != 1:
            errs.append(f"no unique pin for {LEDGER} in {man}")
        expect = pins[0] if pins else None
        res["pin_source"] = man
    else:
        res["pin_source"] = "--expect-sha"
    res["ledger_sha256"], res["ledger_sha256_expected"] = h, expect
    if h is not None and expect is not None and h != expect:
        errs.append("ledger SHA-256 differs from its pin")
    # 2. ledger content
    L = []
    if h is not None:
        for k, line in enumerate(open(led)):
            if not line.strip():
                continue
            try:
                L.append(json.loads(line))
            except ValueError:
                errs.append(f"ledger line {k + 1} is not JSON")
    by = {}
    bad_lines = []
    rows = 0
    for e in L:
        try:
            c, s = e["counts"], e["sha256"]
            digests = list(s.values()) + [e["audit"]["sha256"]]
            ok = (e["status"] == "OK" and e["count_check"] == "PASS" and all(HEX.match(str(x)) for x in digests)
                  and c["dual_verified"] + c["residual_certified"] == c["chunk_rows"] and c["dual_certs"] == c["dual_verified"]
                  and c["residual_rows"] == c["residual_certified"] and c["open"] == 0 and c["rejected"] == 0)
            if e["chunk"] in by:
                errs.append(f"duplicate ledger line for chunk {e['chunk']}")
            by[e["chunk"]] = e
            rows += c["chunk_rows"]
        except (KeyError, TypeError, AttributeError):
            ok = False
        if not ok:
            bad_lines.append(e.get("chunk") if isinstance(e, dict) else None)
    if bad_lines:
        errs.append(f"{len(bad_lines)} malformed / inconsistent ledger lines (first chunks {bad_lines[:5]})")
    if sorted(by) != list(range(NCHUNK)):
        errs.append(f"ledger chunks are not exactly 0..{NCHUNK - 1} ({len(by)} distinct)")
    if rows != N11:
        errs.append(f"ledger rows {rows} != {N11}")
    # 3. files
    checked, absent, mism = 0, 0, []
    for i, e in sorted(by.items()):
        d = os.path.join(chunks, "chunk_%06d" % i)
        for f, want in (("audit.cert", (e.get("audit") or {}).get("sha256")), ("res.json.cert", (e.get("sha256") or {}).get("residual_cert"))):
            p = os.path.join(d, f)
            if not os.path.isfile(p):
                absent += 1
                continue
            checked += 1
            if sha(p) != want:
                mism.append("chunk_%06d/%s" % (i, f))
    if mism:
        errs.append(f"{len(mism)} chunk certificate files differ from the ledger's recorded SHA-256 (first {mism[:3]})")
    if req and absent:
        errs.append(f"{absent} chunk certificate files absent (--require-files)")
    res.update(ledger_lines=len(L), chunks=len(by), rows=rows, files_checked=checked, files_absent=absent,
               file_mismatches=mism[:50], errors=errs, status="PASS" if not errs else "FAIL")
    if out:
        os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
        with open(out, "w") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")
    print(json.dumps({k: res[k] for k in ("ledger_lines", "chunks", "rows", "files_checked", "files_absent", "status")}))
    for e in errs:
        print("FAIL " + e, file=sys.stderr)
    return 0 if not errs else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
