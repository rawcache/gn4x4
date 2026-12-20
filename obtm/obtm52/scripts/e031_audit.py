#!/usr/bin/env python3
"""E031-C audits of the production depth-11 dual certificates (the retained 1-in-100 audit samples).

    e031_audit.py sample  <workdir> <n> <seed> <out.cert> <out_meta.json>
    e031_audit.py compare <hash.json> <cuts.json> <meta.json> <out.json>
    e031_audit.py pick    <cert> <phis_n46> <phis_n18> <seed> <out.cert>

sample: reads every chunk_*/audit.cert (G4D11C1) of the production workdir, groups the records by status
  (1 C46_ONLY, 2 11_MIXED, 3 12_SS5, 4 C18_ONLY, 5 18_MIXED, 6 18_SS5) and draws a seeded stratified sample of n
  records: every record of the rare statuses 3, 5, 6 up to 500 each, 1,500 each of statuses 2 and 4 (or all), the
  rest from status 1.  Writes the sample as one G4D11C1 file and the per-status population / sample counts.
compare: the build/e031/d11_dual_verify_v3 hash-mode and cuts-mode outputs on that sample must both be all VERIFIED
  with identical per-record verdicts (rows compared in file order).
pick: a seeded selection of records for the Python physical replay (statuses 1-3 and 4-6).

    e031_audit.py pick-residual <workdir> <n> <seed> <out.cert> <out_meta.json>

pick-residual: reads every chunk_*/res.json.cert (G4D11R1) of the production workdir and draws a seeded sample of n
  residual records for scripts/e031_residual_phys.py, stratified by verdict (quota fixed before the run: 5 PIG, the rest
  PEEL; a short stratum is filled from the other).  At least one PEEL row is required (the corrupted-witness mutation
  needs one).  The records are written in id order as one G4D11R1 file, byte-identical to the production records;
  the meta file lists the population and sample per verdict and the sampled ids with their chunk.
"""
import collections
import glob
import json
import os
import random
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import e030_d11_prod as PR  # noqa: E402

QUOTA = {3: 500, 5: 500, 6: 500, 2: 1500, 4: 1500}


def status_of(rec):
    return rec[8]


def cmd_sample(a):
    wd, n, seed, outc, outm = a[0], int(a[1]), int(a[2]), a[3], a[4]
    by = collections.defaultdict(list)
    files = sorted(glob.glob(os.path.join(wd, "chunk_*", "audit.cert")))
    for p in files:
        for rid, rec in PR.read_records(p, b"G4D11C1\0"):
            by[status_of(rec)].append(rec)
    rng = random.Random(seed)
    pick = []
    for st, q in QUOTA.items():
        v = by.get(st, [])
        pick += rng.sample(v, min(q, len(v)))
    rest = n - len(pick)
    v1 = by.get(1, [])
    pick += rng.sample(v1, min(rest, len(v1)))
    pick.sort()
    with open(outc, "wb") as f:
        f.write(b"G4D11C1\0" + b"".join(pick))
    meta = dict(audit_files=len(files), population={str(k): len(v) for k, v in sorted(by.items())}, sample=len(pick),
                sample_by_status={str(k): sum(status_of(r) == k for r in pick) for k in sorted(by)}, seed=seed, quota=QUOTA)
    with open(outm, "w") as f:
        json.dump(meta, f, indent=1)
    print(json.dumps(meta))
    return 0


def rows(p):
    with open(p) as f:
        return [json.loads(l) for l in f if l.strip()]


def cmd_compare(a):
    hp, cp, mp_, out = a
    H, Cc, M = json.load(open(hp)), json.load(open(cp)), json.load(open(mp_))
    rh, rc = rows(hp + ".rows.jsonl"), rows(cp + ".rows.jsonl")
    same = sum(x["id"] == y["id"] and x["v"] == y["v"] for x, y in zip(rh, rc))
    res = dict(sample=M, certificates=H["certificates"], by_status=H["by_status"], hash_counts=H["counts"], cuts_counts=Cc["counts"],
               identical_verdicts=same, mismatches=len(rh) - same, hash_ms=H["ms_per_cert"], cuts_ms=Cc["ms_per_cert"],
               words_by_len_code=H.get("verified_words_by_len_code"))
    ok = (H["counts"].get("VERIFIED") == Cc["counts"].get("VERIFIED") == H["certificates"] == len(rh) == len(rc) and same == len(rh))
    res["status"] = "PASS" if ok else "FAIL"
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({k: res[k] for k in ("certificates", "by_status", "mismatches", "status")}))
    return 0 if ok else 1


def cmd_pick(a):
    cert, n46, n18, seed, out = a[0], int(a[1]), int(a[2]), int(a[3]), a[4]
    recs = PR.read_records(cert, b"G4D11C1\0")
    rng = random.Random(seed)
    prim = [r for r in recs if status_of(r[1]) <= 3]
    sec = [r for r in recs if status_of(r[1]) >= 4]
    # make sure the mixed / 12-move statuses are represented
    pick = []
    for pool, k, rare in ((prim, n46, (2, 3)), (sec, n18, (5, 6))):
        rr = [r for r in pool if status_of(r[1]) in rare]
        take = rng.sample(rr, min(len(rr), k // 2))
        rest = [r for r in pool if r not in take]
        pick += take + rng.sample(rest, k - len(take))
    with open(out, "wb") as f:
        f.write(b"G4D11C1\0" + b"".join(r[1] for r in pick))
    print(json.dumps(dict(picked=len(pick), statuses=collections.Counter(status_of(r[1]) for r in pick))))
    return 0


RES_QUOTA = {1: 5}  # verdict 1 PIG: 5 rows; the rest of n from verdict 2 PEEL
VERDICT = {1: "PIG", 2: "PEEL"}


def res_verdict(rec):
    return rec[8]


def cmd_pick_residual(a):
    wd, n, seed, outc, outm = a[0], int(a[1]), int(a[2]), a[3], a[4]
    by = collections.defaultdict(list)  # verdict -> [(id, chunk, raw record)]
    files = sorted(glob.glob(os.path.join(wd, "chunk_*", "res.json.cert")))
    for p in files:
        ch = int(os.path.basename(os.path.dirname(p)).split("_")[1])
        for rid, rec in PR.read_records(p, b"G4D11R1\0"):
            if res_verdict(rec) not in VERDICT:
                raise SystemExit("unknown residual verdict %d in %s" % (res_verdict(rec), p))
            by[res_verdict(rec)].append((rid, ch, rec))
    for v in by.values():
        v.sort()
    rng = random.Random(seed)
    q1 = min(RES_QUOTA[1], len(by[1]), n)
    q2 = min(n - q1, len(by[2]))
    q1 = min(n - q2, len(by[1]))
    pick = rng.sample(by[1], q1) + rng.sample(by[2], q2)
    if len(pick) != n or q2 < 1:
        raise SystemExit("cannot draw %d residual rows with at least one PEEL (population %s)" % (n, {k: len(v) for k, v in by.items()}))
    pick.sort()
    if len({r[0] for r in pick}) != n:
        raise SystemExit("duplicate residual id in the sample")
    with open(outc, "wb") as f:
        f.write(b"G4D11R1\0" + b"".join(r[2] for r in pick))
    meta = dict(residual_files=len(files), population={VERDICT[k]: len(v) for k, v in sorted(by.items())}, sample=len(pick),
                sample_by_verdict={VERDICT[k]: sum(res_verdict(r[2]) == k for r in pick) for k in sorted(by)}, seed=seed,
                quota=dict(PIG=RES_QUOTA[1], PEEL="rest"),
                rows=[dict(id=r[0], chunk=r[1], verdict=VERDICT[res_verdict(r[2])], R=struct.unpack_from("<I", r[2], 9)[0],
                           rounds=struct.unpack_from("<H", r[2], 13)[0]) for r in pick])
    with open(outm, "w") as f:
        json.dump(meta, f, indent=1)
    print(json.dumps({k: meta[k] for k in ("residual_files", "population", "sample", "sample_by_verdict")}))
    return 0


if __name__ == "__main__":
    c = sys.argv[1]
    sys.exit({"sample": cmd_sample, "compare": cmd_compare, "pick": cmd_pick, "pick-residual": cmd_pick_residual}[c](sys.argv[2:]))
