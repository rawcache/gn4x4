#!/usr/bin/env bash
# Quick audit of the conditional bound D4^OBTM <= 52 (a few minutes on a 10-core machine, < 8 GiB RAM, < 1 GB disk
# under out/).  Rebuilds every program, re-derives the model tables from the 96-sticker model, regenerates the
# stage-3 coordinate tables and runs the independent stage-3 search to depth 7 in RAM, re-checks the coordinate
# bridge psi = pi^-1 in plain Python, re-verifies the 10,000-certificate depth-11 audit sample with the hash-mode
# verifier and its mutation test, checks the refusal of sigtab / Byun inputs, re-derives the composition
# max(17+15, 16+16) + 20 = 52 and the evidence label from the recorded results, re-checks every number of the paper,
# and re-hashes every shipped file and every staged Zenodo artifact.  Exit status 0 iff all PASS.
# The result stays GLOBAL_LITERATURE_CONDITIONAL: no script can discharge PO-13d, PO-15b or the cited PO-9.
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
D11=(--tab artifacts/E028/obtm_clean_targets.bin --b46 artifacts/E028/b46_p0.u64 --b18 artifacts/E030/b18_p0.u64
     --sigma results/E030/sigma_18_56.txt --d6 artifacts/E027/ss6_complete/d6 --d5 artifacts/E026/ss5/d5 --threads "$T")
echo "[1/9] build (make, $T jobs)";                  step build make -j"$T"
echo "[2/9] sticker model and r54 tables";          step cube3d "$PY" -I -B scripts/rel_cube3d_check.py "$OUT/cube3d" "$OUT/cube3d.json"
                                                    tail -1 "$OUT/logs/cube3d.log" | tee -a "$OUT/summary.jsonl"
echo "[3/9] stage-3 coordinate tables";             step s3coord "$PY" -I -B scripts/e017_s3_coord.py "$OUT/s3coord" --checks 2000
                                                    check s3coord
echo "[4/9] stage-3 OBTM search to depth 7 (RAM)";  step bfs7 build/e032/indep_s3_obtm_bfs --tables "$OUT/s3coord" --out "$OUT/bfs7.json" --workdir "$OUT" --threads "$T" --max-depth 7
                                                    check bfs7
echo "[5/9] coordinate bridge psi = pi^-1";         check bridge
echo "[6/9] depth-11 audit sample (hash mode)";     step d11audit build/e031/d11_dual_verify_v3 check --mode hash "${D11[@]}" --cert artifacts/E031/c/aud.cert --out "$OUT/d11_audit_hash.json"
                                                    check d11audit
                                                    step d11mutate build/e031/d11_dual_verify_v3 mutate --mode hash "${D11[@]}" --cert artifacts/E031/c/pick.cert --trials 20 --out "$OUT/d11_mutate.json"
                                                    check d11mutate
echo "[7/9] refusal of sigtab and Byun inputs";     check refusal
echo "[8/9] recorded results, composition, paper";  check recorded
                                                    check paper
echo "[9/9] Zenodo artifacts (if staged)";          check zenodo
if [ "$fail" = 0 ]; then echo "verify_obtm52_quick: PASS"; else echo "verify_obtm52_quick: FAIL"; exit 1; fi
