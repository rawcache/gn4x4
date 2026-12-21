#!/usr/bin/env bash
# Quick audit of the bound D4^OBTM <= 52 (a few minutes on a 10-core machine, < 8 GiB RAM, < 1 GB disk
# under out/).  Rebuilds every program, re-derives the model tables from the 96-sticker model, regenerates the
# stage-3 coordinate tables and runs the independent stage-3 search to depth 7 in RAM, re-checks the coordinate
# bridge psi = pi^-1 in plain Python, re-verifies the 10,000-certificate depth-11 audit sample with the hash-mode
# verifier and its mutation test, checks the refusal of sigtab / Byun inputs, runs the negative tests (every verifier,
# d12_cert_verify included, must exit nonzero on missing, truncated, empty, duplicated or corrupted input), re-runs the
# exhaustive checks of the finite facts of the transport theorem (PO-13d, PO-15b) by BOTH checkers (E034 and the
# clean-room E035 one, no shared code), the Appendix C facts (twice: E035 and the clean-room E036 checker), the E036
# clean-room OBTM36 stage-2 generator (Good_0..7 bit for bit), the E035 and E036 TCB audits, re-derives the composition
# max(17+15, 16+16) + 20 = 52 and the evidence label from the recorded results, re-checks every number of the paper,
# and re-hashes every shipped file and every staged Zenodo artifact.  Exit status 0 iff all PASS.
# The label GLOBAL_CERTIFIED (the author's classification) also rests on the author-written proofs (paper Section
# "Class transport" and Appendices A-C), which no script checks, and on the cited PO-9 (3x3x3 diameter 20).
# The Zenodo step runs in --mode quick and DISCLOSES how many archive files are not staged; after staging the archive,
# python3 -I scripts/rel_quick_checks.py zenodo out --mode archive  fails unless all 2,943 files are present and match.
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
echo "[1/13] build (make, $T jobs)";                  step build make -j"$T"
echo "[2/13] sticker model and r54 tables";         step cube3d "$PY" -I -B scripts/rel_cube3d_check.py "$OUT/cube3d" "$OUT/cube3d.json"
                                                    tail -1 "$OUT/logs/cube3d.log" | tee -a "$OUT/summary.jsonl"
echo "[3/13] stage-3 coordinate tables";            step s3coord "$PY" -I -B scripts/e017_s3_coord.py "$OUT/s3coord" --checks 2000
                                                    check s3coord
echo "[4/13] stage-3 OBTM search to depth 7 (RAM)";  step bfs7 build/e032/indep_s3_obtm_bfs --tables "$OUT/s3coord" --out "$OUT/bfs7.json" --workdir "$OUT" --threads "$T" --max-depth 7
                                                    check bfs7
echo "[5/13] coordinate bridge psi = pi^-1";        check bridge
echo "[6/13] depth-11 audit sample (hash mode)";    step d11audit build/e031/d11_dual_verify_v3 check --mode hash "${D11[@]}" --cert artifacts/E031/c/aud.cert --out "$OUT/d11_audit_hash.json"
                                                    check d11audit
                                                    step d11mutate build/e031/d11_dual_verify_v3 mutate --mode hash "${D11[@]}" --cert artifacts/E031/c/pick.cert --trials 20 --out "$OUT/d11_mutate.json"
                                                    check d11mutate
echo "[7/13] refusal of sigtab and Byun inputs";    check refusal
echo "[8/13] negative tests (nonzero exits)";      step negative "$PY" -I -B scripts/e035_negative_tests.py --fast "$OUT/negative_tests.json"
                                                    check negative
# explicit: d12_cert_verify must reject a missing and a truncated certificate file (nonzero exit, status FAIL)
d12neg() { local n="$1"; shift; if build/e029/d12_cert_verify census "$OUT/absent.nib" "$OUT/$n.json" "$@" > "$OUT/logs/$n.log" 2>&1; then
             echo "  FAIL $n: exit 0 on bad input"; fail=1
           elif grep -q '"status":"FAIL"' "$OUT/$n.json" 2>/dev/null; then echo "  ok   $n: nonzero exit, status FAIL"; else echo "  FAIL $n: no FAIL record"; fail=1; fi; }
printf 'G4D12C1\0\001\002' > "$OUT/d12_truncated.cert"
d12neg d12_missing_cert "$OUT/no_such.cert"
d12neg d12_truncated_cert "$OUT/d12_truncated.cert"
echo "[9/13] E034 transport facts (checker 1)";   step transport "$PY" -I -B scripts/e034_transport_check.py "$OUT/obtm_transport_check.json" "$OUT/e3_r_d4h_invariance.json" 300
                                                    check transport
echo "[10/13] E035 checker 2, Appendix C, TCB";  step indep "$PY" -I -B scripts/e035_indep_transport_check.py "$OUT/indep_transport_check.json"
                                                    check indep
                                                    step bridgefacts "$PY" -I -B scripts/e035_bridge_facts.py "$OUT/bridge_facts.json" 1000
                                                    check bridgefacts
                                                    step tcb "$PY" -I -B scripts/e035_tcb_audit.py "$OUT/obtm52_proof_tcb_audit.json" "$OUT/obtm52_global_certificate.json"
                                                    check tcb
echo "[11/13] E036 clean-room stage 2, Appendix C checker 2, TCB"; step stage2gen build/e036/indep_obtm36_stage2 artifacts/E012/p2_moves.json "$OUT/stage2" "$OUT/stage2_run.json"
                                                    step stage2cmp "$PY" -I -B scripts/e036_stage2_compare.py "$OUT/stage2_run.json" "$OUT/stage2" "$OUT/indep_stage2_obtm36.json"
                                                    check stage2indep
                                                    step bridgeindep "$PY" -I -B scripts/e036_indep_bridge_facts.py "$OUT/indep_bridge_facts.json"
                                                    check bridgeindep
                                                    step tcb36 "$PY" -I -B scripts/e036_tcb_audit.py "$OUT/e036_tcb_audit.json" "$OUT/e036_global_certificate.json"
                                                    check tcb36
echo "[12/13] recorded results, composition, paper"; check recorded
                                                    check paper
echo "[13/13] Zenodo artifacts (quick mode: unstaged files disclosed)"; check zenodo
if [ "$fail" = 0 ]; then echo "verify_obtm52_quick: PASS"; else echo "verify_obtm52_quick: FAIL"; exit 1; fi
