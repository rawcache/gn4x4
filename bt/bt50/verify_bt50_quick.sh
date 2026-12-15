#!/usr/bin/env bash
# Quick audit of D4^BT <= 50 (a few minutes on a 10-core machine, < 8 GiB RAM, < 1 GB disk under out/).
# Rebuilds every program, re-derives the model tables from the 96-sticker model, recomputes the stage-2 tables with
# two independent programs and re-proves B_7 = empty, replays all 42,336 junction cases on the sticker model, runs
# the independent stage-3 search to depth 7 in RAM, audits a slice of the phase-1 index, checks the refusal of
# non-model inputs, re-hashes every shipped file and every staged Zenodo artifact.  Exit status 0 iff all PASS.
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
T="${THREADS:-$( (sysctl -n hw.ncpu 2>/dev/null || nproc) | head -1)}"; [ "$T" -gt 10 ] && T=10
OUT=out; rm -rf "$OUT"; mkdir -p "$OUT/logs"
fail=0
step() {  # step <name> <command...>: run quietly, log to out/logs/<name>.log
  local n="$1"; shift
  if "$@" > "$OUT/logs/$n.log" 2>&1; then echo "  ok   $n"; else echo "  FAIL $n (see $OUT/logs/$n.log)"; tail -20 "$OUT/logs/$n.log"; fail=1; fi
}
check() { if "$PY" -I -B scripts/rel_quick_checks.py "$1" "$OUT" | tee -a "$OUT/summary.jsonl"; then :; else fail=1; fi; }
echo "[1/9] build (make, $T jobs)";              step build make -j"$T"
step parity "$PY" -I -B scripts/check_parity.py
echo "[2/9] sticker model and r54 tables";      step cube3d "$PY" -I -B scripts/rel_cube3d_check.py "$OUT/cube3d" "$OUT/cube3d.json"
                                                tail -1 "$OUT/logs/cube3d.log" | tee -a "$OUT/summary.jsonl"
echo "[3/9] stage-3 coordinate tables";         step s3coord "$PY" -I -B scripts/e017_s3_coord.py "$OUT/s3coord" --checks 2000
                                                check s3coord
echo "[4/9] stage-3 search to depth 7 (RAM)";   step bfs7 build/indep_s3_bt_bfs --tables "$OUT/s3coord" --out "$OUT/bfs7.json" --workdir "$OUT" --threads "$T" --max-depth 7
                                                check bfs7
echo "[5/9] Good_0..7 by two programs";         step p2bfs build/p2bfs_bt bfs bt 6 "$T" 28 "$OUT/good_bt" "$OUT/p2bfs_bt.json"
                                                step indep_p2 build/indep_p2_bt artifacts/E017/cube3d_tables/p2bt_cube3d.txt "$OUT/good_bt" "$OUT/good_indep" "$T" "$OUT/indep_p2_bt.json"
                                                check good
echo "[6/9] B_7(c) = empty by core peeling";    for c in 0 18 28 46 54 56; do step "b7_$c" build/bt7_pc prove "$OUT/good_indep/d7" "$c" "$T" "$OUT/b7_$c.json" -; done
                                                check b7
echo "[7/9] all 42,336 junction cases";         step junction "$PY" -I -B scripts/e017_junction_e2e.py 17004 "$OUT/junction.json" "$OUT/keys56.json"
                                                check junction
echo "[8/9] verifier input refusal, r54 slice"; check refusal
                                                step r54small sh -c 'AUDIT_LIMIT_A=20 build/audit_r54_index artifacts/E017/cube3d_tables/r54/sym_tables_cube3d.txt artifacts/E017/cube3d_tables/r54/targets_cube3d.txt "$1" 500 3 "$2" || true; test -s "$2"' _ "$T" "$OUT/r54small.json"
                                                # (a 20-subset slice: its totals cannot equal the full index, so the binary's own status is FAIL by design; the check judges the slice invariants)
                                                check r54small
echo "[9/9] shipped files and Zenodo artifacts"; check recorded
                                                check zenodo
if [ "$fail" = 0 ]; then echo "verify_bt50_quick: PASS"; else echo "verify_bt50_quick: FAIL"; exit 1; fi
