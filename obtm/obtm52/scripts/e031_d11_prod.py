#!/usr/bin/env python3
"""E031-B production driver for the depth-11 layer (860,329,718 classes): scripts/e030_d11_prod.py with the E031 dual
producer / verifier (build/e031/d11_dual_v3, build/e031/d11_dual_verify_v3; Zobrist-edge Bloom fast path) and the E030
residual tools (build/e030/d11_residual_cert, build/e030/d11_residual_verify), and chunk ranges a-b in --chunks.
A failing chunk keeps all its raw files (prod / ver / residual certificates, row logs, id list) and stops the run.
Original header follows.

E030-C2 deterministic, crash-resumable chunked production driver for the depth-11 layer (860,329,718 classes).

    e030_d11_prod.py --workdir D --chunk-size S --chunks i,j,a-b,...|all [--threads T] [--resume]
                     [--crash-after POS:STAGE] [--keep-every 100]

Chunk i = the depth-11 class ids with ordinals [i*S, min((i+1)*S, 860,329,718)) in the ascending id order of the E015
OBTM depth nib (build/e030/d11_dual_v2 chunk mode; it also writes the chunk's id list).  Per chunk, in a fresh
directory D/chunk_<i>:
  1. PRODUCE  build/e030/d11_dual_v2 chunk (reaches_c46 pruning at depths 5-8, code-46 anchor, then the secondary
              code-18/56 anchor) -> G4D11C1 certificates + residual id list (FALLBACK_RESIDUAL; OPEN / ENUM_CAP => FAIL);
              build/e030/d11_residual_cert on the residual ids -> G4D11R1 certificates (PIG / PEEL; else FAIL).
  2. VERIFY   build/e030/d11_dual_verify_v2 check --mode hash (independent: r54 + G4OBTM1 + B-sets + raw families) and
              build/e030/d11_residual_verify check (independent residual rebuild + peel re-derivation).
  3. COUNT    dual VERIFIED + residual CERTIFIED == chunk size, 0 open, 0 rejected, and the sorted union of certificate
              ids equals the chunk id list exactly (full comparison, no hashes alone).
  4. LEDGER   one JSON line appended to D/ledger.jsonl (fsync'd): chunk, ordinals, first/last id, counts, SHA-256 of
              every certificate file and of its id-sorted record stream (deterministic across thread schedules),
              per-stage wall / CPU seconds.
  5. PRUNE    the raw dual certificate, the per-row JSONL files and the id list are deleted (their SHA-256 are in the
              ledger); kept: every 100th dual record in id order (audit.cert, G4D11C1), the residual certificates and
              the stage JSON summaries, so the disk stays well below 1 GiB.
--resume skips chunks whose ledger line says OK and redoes any other chunk from scratch (its directory is wiped first).
--crash-after POS:STAGE (test only) exits with status 17 right after STAGE (produce|verify|count) of the POS-th chunk
in this invocation, before its ledger line is written.
Clean-room: every input path is checked to contain no byun / sigtab / third_party component.
"""
import argparse
import hashlib
import json
import os
import resource
import shutil
import struct
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N11 = 860329718
INP = dict(
    nib="artifacts/E015/obtm_r54_depth.nib", d6="artifacts/E027/ss6_complete/d6", d5="artifacts/E026/ss5/d5",
    tab="artifacts/E028/obtm_clean_targets.bin", sym="results/E013/sym_tables.txt", b46="artifacts/E028/b46_p0.u64",
    b18="artifacts/E030/b18_p0.u64", reach="artifacts/E030/b1/reach678.bin", sigma="results/E030/sigma_18_56.txt")
BIN = dict(prod="build/e031/d11_dual_v3", rcert="build/e030/d11_residual_cert", ver="build/e031/d11_dual_verify_v3",
           rver="build/e030/d11_residual_verify")


def clean(p):
    for bad in ("byun", "sigtab", "third_party"):
        if bad in p:
            raise SystemExit("refusing a %s path: %s" % (bad, p))
    return p


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def cpu_children():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def run(cmd, log):
    t0, c0 = time.time(), cpu_children()
    with open(log, "w") as f:
        rc = subprocess.call([clean(c) for c in cmd], stdout=f, stderr=subprocess.STDOUT, cwd=ROOT)
    return rc, time.time() - t0, cpu_children() - c0


def read_records(p, magic):
    """list of (id, raw record bytes) of a G4D11C1 (dual) or G4D11R1 (residual) certificate file"""
    with open(p, "rb") as f:
        b = f.read()
    if b[:8] != magic:
        raise RuntimeError("bad magic " + p)
    pos, out = 8, []
    while pos < len(b):
        st = pos
        if magic == b"G4D11C1\0":
            rid, _, nw = struct.unpack_from("<QBH", b, pos)
            pos += 11
            for _ in range(nw):
                pos += 1 + b[pos]
        else:
            rid, _, _, rounds = struct.unpack_from("<QBIH", b, pos)
            pos += 15
            for _ in range(rounds):
                _, _, nb = struct.unpack_from("<BII", b, pos)
                pos += 9 + nb
        if pos > len(b):
            raise RuntimeError("truncated " + p)
        out.append((rid, b[st:pos]))
    return out


def sorted_sha(recs):
    h = hashlib.sha256()
    for _, r in sorted(recs):
        h.update(r)
    return h.hexdigest()


def do_chunk(a, i, pos, ledger):
    d = os.path.join(a.workdir, "chunk_%06d" % i)
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    j = lambda n: os.path.join(d, n)  # noqa: E731
    E = dict(chunk=i, size=a.chunk_size, ordinal_lo=i * a.chunk_size, ordinal_hi=min((i + 1) * a.chunk_size, N11), stages={})
    fail = lambda why: dict(E, status="FAIL", why=why)  # noqa: E731
    # 1. produce
    common = ["--nib", INP["nib"], "--d6", INP["d6"], "--d5", INP["d5"], "--tab", INP["tab"], "--sym", INP["sym"], "--b46", INP["b46"],
              "--threads", str(a.threads), "--node-cap", "50000000"]
    rc, w, c = run([BIN["prod"], "chunk"] + common + ["--chunk", "%d:%d" % (a.chunk_size, i), "--prune", "1", "--reach", INP["reach"],
                                                       "--secondary", "1", "--b18", INP["b18"], "--ids-out", j("ids.u64"),
                                                       "--out", j("prod.json")], j("prod.log"))
    E["stages"]["produce_dual"] = dict(rc=rc, wall_s=round(w, 2), cpu_s=round(c, 2))
    if rc != 0:
        return fail("produce rc %d" % rc)
    P = json.load(open(j("prod.json")))
    E["first_id"], E["last_id"] = P["chunk"]["first_id"], P["chunk"]["last_id"]
    E["prod_counts"] = P["counts"]
    resid = []
    for line in open(j("prod.json.residual.txt")):
        rid, v = line.split()
        if v != "FALLBACK_RESIDUAL":
            return fail("row %s %s" % (rid, v))
        resid.append(int(rid))
    resid.sort()
    with open(j("resid_ids.txt"), "w") as f:
        f.write("".join("%d\n" % x for x in resid))
    nres_cert = 0
    if resid:
        rc, w, c = run([BIN["rcert"], INP["nib"], INP["d6"], INP["d5"], INP["tab"], j("resid_ids.txt"), str(a.threads), "50000000",
                        j("res.json")], j("res.log"))
        E["stages"]["produce_residual"] = dict(rc=rc, wall_s=round(w, 2), cpu_s=round(c, 2), rows=len(resid))
        if rc != 0:
            return fail("residual producer rc %d" % rc)
        RC = json.load(open(j("res.json")))
        E["residual_counts"] = RC["counts"]
        nres_cert = RC["counts"].get("PIG", 0) + RC["counts"].get("PEEL", 0)
        if nres_cert != len(resid):
            return fail("residual not all certified")
    if a.crash_after == (pos, "produce"):
        os._exit(17)
    # 2. verify
    rc, w, c = run([BIN["ver"], "check", "--mode", "hash", "--tab", INP["tab"], "--b46", INP["b46"], "--b18", INP["b18"], "--sigma",
                    INP["sigma"], "--d6", INP["d6"], "--d5", INP["d5"], "--cert", j("prod.json.cert"), "--threads", str(a.threads),
                    "--out", j("ver.json")], j("ver.log"))
    E["stages"]["verify_dual"] = dict(rc=rc, wall_s=round(w, 2), cpu_s=round(c, 2))
    if rc != 0:
        return fail("dual verifier rc %d" % rc)
    V = json.load(open(j("ver.json")))
    nver = V["counts"].get("VERIFIED", 0)
    nrv = 0
    if resid:
        rc, w, c = run([BIN["rver"], "check", INP["nib"], INP["d6"], INP["d5"], INP["tab"], str(a.threads), j("rver.json"),
                        j("res.json.cert")], j("rver.log"))
        E["stages"]["verify_residual"] = dict(rc=rc, wall_s=round(w, 2), cpu_s=round(c, 2))
        if rc != 0:
            return fail("residual verifier rc %d" % rc)
        RV = json.load(open(j("rver.json")))
        nrv = RV["certified"]
    if a.crash_after == (pos, "verify"):
        os._exit(17)
    # 3. count + exact id-set check
    with open(j("ids.u64"), "rb") as f:
        ids = list(struct.unpack("<%dQ" % (os.path.getsize(j("ids.u64")) // 8), f.read()))
    drecs = read_records(j("prod.json.cert"), b"G4D11C1\0")
    rrecs = read_records(j("res.json.cert"), b"G4D11R1\0") if resid else []
    union = sorted([r[0] for r in drecs] + [r[0] for r in rrecs])
    E["counts"] = dict(chunk_rows=len(ids), dual_certs=len(drecs), dual_verified=nver, residual_rows=len(resid),
                       residual_certified=nrv, open=0, rejected=V["certificates"] - nver + (len(rrecs) - nrv))
    ok = (len(ids) == E["ordinal_hi"] - E["ordinal_lo"] and nver == len(drecs) and nrv == len(rrecs) == len(resid)
          and nver + nrv == len(ids) and union == sorted(ids) and E["counts"]["rejected"] == 0)
    E["count_check"] = "PASS" if ok else "FAIL"
    if a.crash_after == (pos, "count"):
        os._exit(17)
    if not ok:
        return fail("count / id-set check")
    # 4. hashes, audit sample, prune
    E["sha256"] = dict(dual_cert=sha(j("prod.json.cert")), dual_cert_sorted=sorted_sha(drecs), ids=sha(j("ids.u64")),
                       prod_rows_jsonl=sha(j("prod.json.rows.jsonl")), ver_rows_jsonl=sha(j("ver.json.rows.jsonl")))
    if resid:
        E["sha256"]["residual_cert"] = sha(j("res.json.cert"))
        E["sha256"]["residual_cert_sorted"] = sorted_sha(rrecs)
    sd = sorted(drecs)
    with open(j("audit.cert"), "wb") as f:
        f.write(b"G4D11C1\0")
        for k in range(0, len(sd), a.keep_every):
            f.write(sd[k][1])
    E["audit"] = dict(records=(len(sd) + a.keep_every - 1) // a.keep_every, every=a.keep_every, sha256=sha(j("audit.cert")))
    E["dual_cert_bytes"] = os.path.getsize(j("prod.json.cert"))
    for n in ("prod.json.cert", "prod.json.rows.jsonl", "ver.json.rows.jsonl", "ids.u64", "res.json.rows.jsonl", "rver.json.rows.jsonl"):
        if os.path.exists(j(n)):
            os.remove(j(n))
    E["kept_bytes"] = sum(os.path.getsize(j(n)) for n in os.listdir(d))
    E["status"] = "OK"
    return E


def parse_chunks(spec, nchunks):
    """'all' or a comma list of indices and inclusive ranges a-b (ascending, no repeats)"""
    if spec == "all":
        return list(range(nchunks))
    chunks = []
    for part in spec.split(","):
        if "-" in part:
            lo, hi = (int(x) for x in part.split("-"))
            if hi < lo:
                raise SystemExit("bad chunk range " + part)
            chunks += list(range(lo, hi + 1))
        else:
            chunks.append(int(part))
    if chunks != sorted(set(chunks)):
        raise SystemExit("chunk list must be ascending without repeats")
    return chunks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--chunk-size", type=int, required=True)
    ap.add_argument("--chunks", required=True)
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--crash-after", default=None)
    ap.add_argument("--keep-every", type=int, default=100)
    a = ap.parse_args()
    clean(a.workdir)
    for p in list(INP.values()) + list(BIN.values()):
        clean(p)
        if not os.path.exists(os.path.join(ROOT, p)):
            raise SystemExit("missing input " + p)
    if a.crash_after:
        p_, s_ = a.crash_after.split(":")
        a.crash_after = (int(p_), s_)
    nchunks = (N11 + a.chunk_size - 1) // a.chunk_size
    chunks = parse_chunks(a.chunks, nchunks)
    if any(not (0 <= c < nchunks) for c in chunks):
        raise SystemExit("chunk index out of range")
    os.makedirs(a.workdir, exist_ok=True)
    ledger = os.path.join(a.workdir, "ledger.jsonl")
    done = set()
    if os.path.exists(ledger):
        if not a.resume:
            raise SystemExit("ledger exists; use --resume")
        for line in open(ledger):
            e = json.loads(line)
            if e.get("status") == "OK" and e["size"] == a.chunk_size:
                done.add(e["chunk"])
    summary = dict(skipped=[], run=[], failed=[])
    for pos, i in enumerate(chunks):
        if i in done:
            summary["skipped"].append(i)
            continue
        E = do_chunk(a, i, pos, ledger)
        with open(ledger, "a") as f:
            f.write(json.dumps(E, sort_keys=True) + "\n")
            f.flush()
            os.fsync(f.fileno())
        (summary["run"] if E["status"] == "OK" else summary["failed"]).append(i)
        if E["status"] != "OK":
            print(json.dumps(E))
            break
    print(json.dumps(summary))
    return 0 if not summary["failed"] else 2


if __name__ == "__main__":
    sys.exit(main())
