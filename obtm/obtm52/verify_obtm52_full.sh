#!/usr/bin/env bash
# Full re-verification of the bound D4^OBTM <= 52 (sessions E015-E032, E034, E035, E036).
#
#   bash verify_obtm52_full.sh                      print the stage plan and exit (no work is done)
#   bash verify_obtm52_full.sh --run                run every stage below (or RUN_FULL=1 bash verify_obtm52_full.sh)
#   bash verify_obtm52_full.sh --run --skip-heavy   run only the light stages (minutes)
#   bash verify_obtm52_full.sh --run --stages preflight,build,phase1,descent
#                                                   run the named stages only (preflight and build are always added)
# Options: --work DIR (default out_full)  --threads N (default 10)  --zenodo DIR (default zenodo_staging/files)
#          --switch-inputs DIR (stage switch)  --reach678 FILE (stage d11prod)  --python PY
#
# Every stage compares its output with the exact recorded count, status or pinned SHA-256 and aborts on the first
# difference; "verify_obtm52_full: PASS" is printed only after every selected stage has passed all its assertions.
# A stage whose inputs are absent FAILS (exit 2): a missing input is never a pass.  Heavy stages need about 3.5 GB
# for the phase-1 table, ~170 GiB free disk under --work for each stage-3 search and 24 GiB RAM.
# The label GLOBAL_CERTIFIED also rests on the author-written proofs (paper Section 6, Appendices A-C), which no
# script checks, and on the cited PO-9 (3x3x3 diameter 20).
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"; T="${THREADS:-10}"; WORK="${WORK:-out_full}"; Z=zenodo_staging/files
RUN="${RUN_FULL:-0}"; SKIP_HEAVY=0; STAGES=""; SWITCH_IN=""; REACH678=""
while [ $# -gt 0 ]; do
  case "$1" in
    --run) RUN=1 ;;
    --plan) RUN=0 ;;
    --skip-heavy) SKIP_HEAVY=1 ;;
    --stages) STAGES="$2"; shift ;;
    --stages=*) STAGES="${1#*=}" ;;
    --work) WORK="$2"; shift ;;
    --threads) T="$2"; shift ;;
    --zenodo) Z="$2"; shift ;;
    --switch-inputs) SWITCH_IN="$2"; shift ;;
    --reach678) REACH678="$2"; shift ;;
    --python) PY="$2"; shift ;;
    -h|--help) sed -n '2,19p' "$0"; exit 0 ;;
    *) echo "unknown option $1 (see --help)"; exit 2 ;;
  esac
  shift
done
TAB=artifacts/E028/obtm_clean_targets.bin; D6=artifacts/E027/ss6_complete/d6; D5=artifacts/E026/ss5/d5
GEOM=artifacts/E016/geom
# name:heavy:description (order = execution order)
ALL_STAGES="preflight:0:disk, RAM, compiler, Python, SHA-256 tool, writable temp
build:0:make: the 21 programs (GCC, Clang or Apple Clang; Linux or macOS)
model:0:rel_cube3d_check.py: sticker-model tables, r54 anchoring, 18 literal targets
transport:0:E034 and E035 transport checkers, Appendix C facts (two programs), E036 stage-2 generator, E035 and E036 TCB audits, composition and label
negative:0:e035_negative_tests.py --fast: every verifier exits nonzero on corrupted or incomplete input
anchors:1:b46_indep_enum + bset_indep_enum: B(46,s), B(18,s) re-enumerated, SHA-256 equal to the records
phase1:1:r54_bt_bfs: phase-1 table, 13 layers, 6902491710 classes, 331292911950 raw, SHA-256 pinned
descent:1:po13c_nosigtab: depths 1..10, 6042144518 classes, 0 missing descents
d12:1:d12_cert_verify census + check: 17470 classes, 0 missing / extra / duplicate / rejected
d11:1:d11_residual_verify + ledger census: 860329718 = 860058474 dual + 271244 residual, 0 open / rejected
stage3:1:e017_s3_coord + indep_s3_obtm_bfs: 440974716000 cells, 7041323520000 raw, B16 119610148 / 1909413996
s3e016:1:build_s3_tables + obtm_s3_bfs: stage 3 again in the E016 lineage, 17 layers equal
b16xmap:1:b16_xmap: the two B16 sets map onto each other exactly
switch:1:indep_switch_verify: SS5 complete (31278 masks) verdicts equal (needs --switch-inputs)
d11prod:1:e031_d11_prod.py: depth-11 dual certificates re-produced and verified (~803 CPU-h; needs --reach678)"
plan() {
  echo "Stages (heavy = 1; the composition max(17+15, 16+16) + 20 = 52 is asserted by stage transport):"
  echo "$ALL_STAGES" | awk -F: '{d = $0; sub(/^[^:]*:[^:]*:/, "", d); printf "  %-10s heavy=%s  %s\n", $1, $2, d}'
}
if [ "$RUN" != 1 ]; then echo "Full re-verification plan (run with --run; --skip-heavy, --stages a,b,c select stages):"; plan; exit 0; fi

# ---- stage selection ----
SEL=()
while IFS=: read -r name heavy _; do
  if [ -n "$STAGES" ]; then
    case ",preflight,build,$STAGES," in *",$name,"*) SEL+=("$name") ;; esac
  elif [ "$SKIP_HEAVY" = 1 ] && [ "$heavy" = 1 ]; then :; else SEL+=("$name"); fi
done <<< "$ALL_STAGES"
if [ -n "$STAGES" ]; then
  for s in ${STAGES//,/ }; do echo "$ALL_STAGES" | grep -q "^$s:" || { echo "unknown stage $s"; exit 2; }; done
fi
want() { local s; for s in "${SEL[@]}"; do [ "$s" = "$1" ] && return 0; done; return 1; }
echo "verify_obtm52_full: stages ${SEL[*]} (work $WORK, $T threads)"
mkdir -p "$WORK/logs"
NIB="$WORK/obtm_r54_depth.nib"
fail() { echo "FAIL [$STAGE] $*"; echo "verify_obtm52_full: FAIL"; exit 1; }
missing() { echo "FAIL [$STAGE] missing input $1${2:+ ($2)}"; echo "verify_obtm52_full: FAIL (missing input)"; exit 2; }
need() { [ -e "$1" ] || missing "$1" "${2:-stage the Zenodo archive into $Z}"; }
if command -v sha256sum >/dev/null 2>&1; then SHA() { sha256sum "$1" | cut -d' ' -f1; }; else SHA() { shasum -a 256 "$1" | cut -d' ' -f1; }; fi
pin() { local h; h="$(SHA "$1")"; [ "$h" = "$2" ] || fail "SHA-256 mismatch: $1 ($h != $2)"; echo "  sha ok $1"; }
M() { grep "  $2\$" "$1" | cut -d' ' -f1; }
# A <json> <python expression over d that must be True> <message>: exact assertions on an output file
A() { "$PY" -I -B -c 'import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if eval(sys.argv[2]) is True else 1)' "$1" "$2" \
      || fail "$3 ($1)"; echo "  ok   $3"; }
X() { local log="$WORK/logs/$STAGE.log"; echo "  run  $*" >> "$log"; "$@" >> "$log" 2>&1 || fail "command failed (exit $?): $* (see $log)"; }
STAGE=-

# ---------------------------------------------------------------- preflight
STAGE=preflight
echo "[preflight]"
DISK_GB=2; RAM_GB=4
want phase1 && { DISK_GB=$((DISK_GB + 4)); RAM_GB=8; }
want descent && RAM_GB=$((RAM_GB > 8 ? RAM_GB : 8))
want stage3 && { DISK_GB=$((DISK_GB + 170)); RAM_GB=24; }
want s3e016 && { DISK_GB=$((DISK_GB + 170)); RAM_GB=24; }
avail_kb=$(df -Pk "$WORK" | awk 'NR==2 {print $4}')
[ "$((avail_kb / 1048576))" -ge "$DISK_GB" ] || fail "free disk under $WORK: $((avail_kb / 1048576)) GiB < $DISK_GB GiB needed"
echo "  ok   disk: $((avail_kb / 1048576)) GiB free >= $DISK_GB GiB"
if [ "$(uname -s)" = Darwin ]; then mem_b=$(sysctl -n hw.memsize); else mem_b=$(( $(awk '/MemTotal/ {print $2}' /proc/meminfo) * 1024 )); fi
[ "$((mem_b / 1073741824))" -ge "$RAM_GB" ] || fail "RAM $((mem_b / 1073741824)) GiB < $RAM_GB GiB needed"
echo "  ok   RAM: $((mem_b / 1073741824)) GiB >= $RAM_GB GiB"
CXXBIN="${CXX:-c++}"; command -v "$CXXBIN" >/dev/null 2>&1 || fail "no C++ compiler ($CXXBIN)"
echo "  ok   compiler: $("$CXXBIN" --version 2>&1 | head -1)"
command -v make >/dev/null 2>&1 || fail "make not found"
"$PY" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)' || fail "Python >= 3.9 required ($PY)"
echo "  ok   python: $("$PY" --version 2>&1)"
command -v sha256sum >/dev/null 2>&1 || command -v shasum >/dev/null 2>&1 || fail "no sha256sum / shasum"
tmpf="$(mktemp "$WORK/.wtest.XXXXXX")" && rm -f "$tmpf" || fail "$WORK is not writable"
tmpd="$(mktemp -d "${TMPDIR:-/tmp}/obtm52.XXXXXX")" && rmdir "$tmpd" || fail "temporary directory ${TMPDIR:-/tmp} is not writable"
echo "  ok   writable: $WORK and ${TMPDIR:-/tmp}"

# ---------------------------------------------------------------- build
STAGE=build
echo "[build]"
X make -j"$T"
for b in r54_bt_bfs po13c_nosigtab d12_cert_verify d11_residual_verify indep_s3_obtm_bfs b46_indep_enum bset_indep_enum indep_obtm36_stage2; do
  ls build/*/"$b" >/dev/null 2>&1 || fail "program $b was not built"
done
echo "  ok   21 programs built"

# ---------------------------------------------------------------- model
if want model; then STAGE=model; echo "[model]"
  X "$PY" -I -B scripts/rel_cube3d_check.py "$WORK/cube3d" "$WORK/cube3d.json"
  A "$WORK/cube3d.json" 'd["status"] == "PASS"' "sticker model and r54 anchoring"
fi

# ---------------------------------------------------------------- transport, TCB, composition
if want transport; then STAGE=transport; echo "[transport]"
  X "$PY" -I -B scripts/e034_transport_check.py "$WORK/obtm_transport_check.json" "$WORK/e3_r_d4h_invariance.json" 300
  X "$PY" -I -B scripts/rel_quick_checks.py transport "$WORK"
  echo "  ok   E034 checker: F1-F19 equal to results/E034"
  X "$PY" -I -B scripts/e035_indep_transport_check.py "$WORK/indep_transport_check.json"
  X "$PY" -I -B scripts/rel_quick_checks.py indep "$WORK"
  A "$WORK/indep_transport_check.json" 'd["agreement_with_E034"]["n_mismatches"] == 0 and d["facts"]["F9"]["centre_key_checks"] == 10976000' \
    "E035 clean-room checker: F1-F22, 0 mismatches against E034, 10976000 centre-key checks"
  X "$PY" -I -B scripts/e035_bridge_facts.py "$WORK/bridge_facts.json" 1000
  X "$PY" -I -B scripts/rel_quick_checks.py bridgefacts "$WORK"
  echo "  ok   Appendix C facts F20-F26 equal to results/E035"
  X "$PY" -I -B scripts/e035_tcb_audit.py "$WORK/obtm52_proof_tcb_audit.json" "$WORK/obtm52_global_certificate.json"
  X "$PY" -I -B scripts/rel_quick_checks.py tcb "$WORK"
  A "$WORK/obtm52_global_certificate.json" 'd["label"] == "GLOBAL_CERTIFIED" and d["bound"]["total"] == 52 and sum(s["classes"] for s in d["strata"]) == 6902491710 and max(s["stage12_max"] for s in d["strata"]) == 17' \
    "composition max(17+15, 16+16) + 20 = 52 over 6902491710 classes; E035 TCB 6/4/6/1 (record)"
  X build/e036/indep_obtm36_stage2 artifacts/E012/p2_moves.json "$WORK/stage2" "$WORK/stage2_run.json"
  X "$PY" -I -B scripts/e036_stage2_compare.py "$WORK/stage2_run.json" "$WORK/stage2" "$WORK/indep_stage2_obtm36.json"
  X "$PY" -I -B scripts/rel_quick_checks.py stage2indep "$WORK"
  echo "  ok   E036 clean-room OBTM36 stage 2: Good_0..7 of 6 codes, 48/48 layers and files bit for bit"
  X "$PY" -I -B scripts/e036_indep_bridge_facts.py "$WORK/indep_bridge_facts.json"
  X "$PY" -I -B scripts/rel_quick_checks.py bridgeindep "$WORK"
  echo "  ok   E036 clean-room Appendix C checker: F23-F26, 0 mismatches against results/E035"
  X "$PY" -I -B scripts/e036_tcb_audit.py "$WORK/e036_tcb_audit.json" "$WORK/e036_global_certificate.json"
  X "$PY" -I -B scripts/rel_quick_checks.py tcb36 "$WORK"
  A "$WORK/e036_global_certificate.json" 'd["label"] == "GLOBAL_CERTIFIED" and d["bound"]["total"] == 52 and d["tcb_audit"]["tag_counts"] == {"PROVED": 6, "INDEPENDENTLY_REPRODUCED": 6, "LOCAL_CERTIFIED": 4, "CITED_EXTERNAL": 1} and d["tcb_audit"]["sampled_second_implementation_checks"] == 0' \
    "E036 TCB 6/6/4/1, 0 SAMPLED second-implementation checks"
  X "$PY" -I -B scripts/rel_quick_checks.py recorded "$WORK"
  echo "  ok   recorded results and RELEASE_MANIFEST.sha256"
fi

# ---------------------------------------------------------------- negative tests
if want negative; then STAGE=negative; echo "[negative]"
  X "$PY" -I -B scripts/e035_negative_tests.py --fast "$WORK/negative_tests.json"
  A "$WORK/negative_tests.json" 'd["status"] == "PASS" and d["failed"] == [] and all(c["pass"] and (c["exit_code"] == 0) == (c["expected"] == "0") for c in d["cases"])' \
    "every corrupted or incomplete input is rejected with a nonzero exit"
fi

# ---------------------------------------------------------------- anchor sets
if want anchors; then STAGE=anchors; echo "[anchors]"
  X build/e029/b46_indep_enum run "$D6/good_masks_code46.txt" "$T" "$WORK/b46_indep_enum.json" "$WORK/b46"
  A "$WORK/b46_indep_enum.json" 'd["status"] == "DONE" and d["pairings"] == [592, 487] and d["bases"] == 742900' "B(46,s): 592 / 487 pairings"
  pin "$WORK/b46_p0.u64" 18178b43452a0439fea55890437ef328dc8b937683f7af28f446b13d19d0edb6
  pin "$WORK/b46_p1.u64" 4077740cd86c223c7b51a1a25a998b853fb84f7cf2ac12a7661dc2fe1993dace
  X build/e030/bset_indep_enum run --family "$D6/good_masks_code18.txt" --threads "$T" --prefix "$WORK/b18" --out "$WORK/bset_indep_enum.json"
  A "$WORK/bset_indep_enum.json" 'd["status"] == "DONE" and d["pairings"] == [995192, 1004838]' "B(18,s): 995192 / 1004838 pairings"
  pin "$WORK/b18_p0.u64" "$("$PY" -I -B -c 'import json; print(json.load(open("results/E030/b18_exact.json"))["equality_p0"]["sha256_enum_bset"])')"
  pin "$WORK/b18_p1.u64" "$("$PY" -I -B -c 'import json; print(json.load(open("results/E030/b18_exact.json"))["equality_p0"]["file_sha256_p1"])')"
  pin artifacts/E030/b18_p0.u64 "$(SHA "$WORK/b18_p0.u64")"
fi

# ---------------------------------------------------------------- phase-1 table
NIB_SHA="$(M results/E015/MANIFEST.sha256 artifacts/E015/obtm_r54_depth.nib)"
if want phase1; then STAGE=phase1; echo "[phase1]"
  X build/e012/r54_bt_bfs bfs obtm "$T" -1 "$NIB" "$WORK/obtm_phase1_exact.json"
  A "$WORK/obtm_phase1_exact.json" 'd["classes_total"] == d["visited"] == 6902491710 and d["raw_total"] == d["raw_visited"] == 331292911950 and len(d["layers"]) == 13 and d["diameter"] == 12 and d["published_histogram_match"] is True' \
    "phase 1: 6902491710 classes, 331292911950 raw, 13 layers, diameter 12"
  A "$WORK/obtm_phase1_exact.json" '[x["classes"] for x in d["layers"]] == [x["classes"] for x in json.load(open("results/E015/obtm_phase1_exact.json"))["layers"]]' \
    "phase-1 layers equal results/E015"
  pin "$NIB" "$NIB_SHA"
fi
nib_ready() { [ -e "$NIB" ] || missing "$NIB" "run stage phase1 first"; [ -e "$WORK/.nib_pinned" ] || { pin "$NIB" "$NIB_SHA"; touch "$WORK/.nib_pinned"; }; }

# ---------------------------------------------------------------- depths 1..10
if want descent; then STAGE=descent; echo "[descent]"; nib_ready
  X build/e032/po13c_nosigtab "$NIB" $TAB results/E013/sym_tables.txt "$T" 10 100 1 "$WORK/po13c_nosigtab.json"
  A "$WORK/po13c_nosigtab.json" 'd["classes_depth1_to_dmax"] == 6042144518 and d["missing_descent_total"] == 0 and d["status"] == "PASS" and d["lipschitz_violations"] == 0' \
    "depths 1..10: 6042144518 classes, 0 missing descents"
fi

# ---------------------------------------------------------------- depth 12
if want d12; then STAGE=d12; echo "[d12]"; nib_ready
  D12=("$Z/d12/pilot.json.cert" "$Z/d12/s00a.json.cert"); for i in $(seq -w 1 22); do D12+=("$Z/d12/s$i.json.cert"); done
  for f in "${D12[@]}"; do need "$f"; done
  X build/e029/d12_cert_verify census "$NIB" "$WORK/d12_census.json" "${D12[@]}"
  A "$WORK/d12_census.json" 'd["depth12_classes"] == 17470 and d["missing"] == 0 and d["extra"] == 0 and d["duplicates"] == 0 and d["status"] == "PASS"' \
    "depth-12 census: 17470 classes, 0 missing / extra / duplicate"
  X build/e029/d12_cert_verify check "$NIB" $D5 $TAB "$T" "$WORK/d12_check.json" "${D12[@]}"
  A "$WORK/d12_check.json" 'd["status"] == "PASS" and d["certified"] == d["certificate_rows"] == 17470 and sum(d["counts"].values()) == 17470 and all(k.startswith("CERTIFIED") for k in d["counts"])' \
    "depth-12 check: 17470 certified, 0 rejected / missing / duplicate"
fi

# ---------------------------------------------------------------- depth 11
if want d11; then STAGE=d11; echo "[d11]"; nib_ready
  need "$Z/d11/ledger.jsonl"
  pin "$Z/d11/ledger.jsonl" "$(SHA artifacts/E031/d11/ledger.jsonl)"
  "$PY" -I -B - "$Z/d11/ledger.jsonl" > "$WORK/d11_ledger_census.json" <<'PYEOF' || fail "ledger census"
import json, sys
L = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
ch = sorted(e["chunk"] for e in L)
c = {k: sum(e["counts"][k] for e in L) for k in ("chunk_rows", "dual_verified", "residual_certified", "open", "rejected")}
ok = ch == list(range(861)) and all(e["count_check"] == "PASS" for e in L) and c["chunk_rows"] == 860329718 and \
    c["dual_verified"] == 860058474 and c["residual_certified"] == 271244 and c["open"] == c["rejected"] == 0 and \
    c["dual_verified"] + c["residual_certified"] == c["chunk_rows"]
print(json.dumps(dict(c, chunks=len(ch), status="PASS" if ok else "FAIL")))
PYEOF
  A "$WORK/d11_ledger_census.json" 'd["status"] == "PASS" and d["chunk_rows"] == 860329718 and d["dual_verified"] == 860058474 and d["residual_certified"] == 271244' \
    "depth-11 ledger: 860329718 = 860058474 dual + 271244 residual, 861 chunks, 0 open / rejected"
  RES=(); for i in $(seq 0 860); do f=$(printf "%s/d11/chunk_%06d/res.json.cert" "$Z" "$i"); [ -e "$f" ] && RES+=("$f"); done
  [ "${#RES[@]}" -gt 0 ] || missing "$Z/d11/chunk_*/res.json.cert"
  X build/e030/d11_residual_verify check "$NIB" $D6 $D5 $TAB "$T" "$WORK/d11_residual_check.json" "${RES[@]}"
  A "$WORK/d11_residual_check.json" 'd["status"] == "PASS" and d["certified"] == 271244 and sum(d["counts"].values()) == 271244 and all(k.startswith("CERTIFIED") for k in d["counts"])' \
    "depth-11 residual: 271244 rows certified, 0 rejected / duplicate"
fi

# ---------------------------------------------------------------- stage 3, E017 lineage
if want stage3; then STAGE=stage3; echo "[stage3]"
  X "$PY" -I -B scripts/e017_s3_coord.py "$WORK/s3coord"
  for f in s3coord.txt c3_move.u16 c3_sym.u16 c3_keys.tsv; do
    pin "$WORK/s3coord/$f" "$("$PY" -I -B -c "import json; print(json.load(open('data/expected_sha256.json'))['s3coord']['$f'])")"
  done
  X build/e032/indep_s3_obtm_bfs --tables "$WORK/s3coord" --out "$WORK/indep_obtm_stage3_exact.json" --workdir "$WORK/tmp32" \
    --threads "$T" --shards 24 --b16-out "$WORK/indep_b16_cells.u64"
  A "$WORK/indep_obtm_stage3_exact.json" 'd["status"] == "PASS" and max(x["depth"] for x in d["layers"] if x["cells"] > 0) == 16 and sum(x["cells"] for x in d["layers"]) == 440974716000 and sum(x["raw"] for x in d["layers"]) == 7041323520000' \
    "stage 3: 440974716000 cells, 7041323520000 raw, diameter 16"
  A "$WORK/indep_obtm_stage3_exact.json" '[x for x in d["layers"] if x["depth"] == 16][0]["cells"] == 119610148 and [x for x in d["layers"] if x["depth"] == 16][0]["raw"] == 1909413996' \
    "B16: 119610148 cells, 1909413996 raw"
  A "$WORK/indep_obtm_stage3_exact.json" '[(x["cells"], x["raw"]) for x in sorted(d["layers"], key=lambda r: r["depth"])] == [(x["cells"], x["raw"]) for x in sorted(json.load(open("results/E032/indep_obtm_stage3_exact.json"))["layers"], key=lambda r: r["depth"])]' \
    "stage-3 layers equal results/E032"
  pin "$WORK/indep_b16_cells.u64" "$("$PY" -I -B -c 'import json; print(json.load(open("results/E032/indep_obtm_stage3_exact.json"))["dev_b16_dump"]["sha256"])')"
fi

# ---------------------------------------------------------------- stage 3, E016 lineage
if want s3e016; then STAGE=s3e016; echo "[s3e016]"
  X build/e016/build_s3_tables "$GEOM" "$WORK/s3tab" "$T" 1000000 "$WORK/s3_tables.json"
  A "$WORK/s3_tables.json" 'd["status"] == "PASS"' "E016 class tables rebuilt"
  "$PY" -I -B -c 'import json,sys; d=json.load(open("results/E019/published_counts.json")); open(sys.argv[1],"w").write(",".join(map(str,d["chen_cells"]))+"\n"+",".join(map(str,d["rokicki_raw"]))+"\n%d\n%d\n" % (d["total_cells"], d["total_raw"]))' "$WORK/published.txt"
  MINI="$("$PY" -I -B -c 'import json; print(",".join(map(str, json.load(open("results/E019/mini_obtm_s3_bfs.json"))["cells"])))')"
  X build/e019/obtm_s3_bfs "$GEOM" "$WORK/s3tab" "$WORK/tmp19" "$T" "$MINI" "$WORK/published.txt" "$WORK/obtm_stage3_exact.json" "$WORK/obtm_b16_cells.bin"
  A "$WORK/obtm_stage3_exact.json" 'd["status"] == "PASS" and d["diameter"] == 16 and d["total_cells"] == 440974716000 and d["total_raw"] == 7041323520000 and d["b16_cells_written"] == 119610148 and d["b16_raw"] == 1909413996 and d["all_17_layers_match_published"] is True' \
    "stage 3 (E016 lineage): 440974716000 cells, 7041323520000 raw, B16 119610148 / 1909413996"
  pin "$WORK/obtm_b16_cells.bin" "$(M results/E019/MANIFEST.sha256 artifacts/E019/obtm_b16_cells.bin)"
fi

# ---------------------------------------------------------------- B16 coordinate map
if want b16xmap; then STAGE=b16xmap; echo "[b16xmap]"
  need "$WORK/s3tab" "run stage s3e016 first"; need "$WORK/obtm_b16_cells.bin" "run stage s3e016 first"
  need "$WORK/indep_b16_cells.u64" "run stage stage3 first"; need "$WORK/s3coord" "run stage stage3 first"
  X build/e032/b16_xmap "$GEOM" "$WORK/s3tab" "$WORK/s3coord" "$WORK/obtm_b16_cells.bin" "$WORK/indep_b16_cells.u64" "$T" "$WORK/b16_xmap.json"
  A "$WORK/b16_xmap.json" 'd["status"] == "PASS" and d["b16_set_equal"] is True and d["only_in_e019_mapped"] == 0 and d["only_in_indep"] == 0 and d["e019_cells"] == d["indep_cells"] == 119610148 and d["mapped_raw_weight"] == 1909413996' \
    "B16 sets of the two lineages equal (119610148 cells, 1909413996 raw)"
fi

# ---------------------------------------------------------------- switch verdicts (SS5 complete)
if want switch; then STAGE=switch; echo "[switch]"
  [ -n "$SWITCH_IN" ] || missing "--switch-inputs DIR" "c3_code.txt, scan5.txt, switch_le5.txt, ref_verdicts.tsv, ref_witness.tsv of E026 / E019"
  for f in c3_code.txt scan5.txt switch_le5.txt ref_verdicts.tsv ref_witness.tsv; do need "$SWITCH_IN/$f" "switch inputs"; done
  need "$WORK/indep_b16_cells.u64" "run stage stage3 first"
  X build/e032/indep_switch_verify "$WORK/s3coord" "$GEOM" "$SWITCH_IN/c3_code.txt" "$WORK/indep_b16_cells.u64" "$SWITCH_IN/scan5.txt" \
    "$SWITCH_IN/switch_le5.txt" "$T" 1 - "$SWITCH_IN/ref_verdicts.tsv" "$SWITCH_IN/ref_witness.tsv" "$WORK/switch_ss5.json" "$WORK/switch_ss5.tsv"
  A "$WORK/switch_ss5.json" 'd["status"] == "PASS" and d["masks"] == 31278 and d["verdicts"] == {"SAFE": 8414, "SWITCH_SAFE": 1672, "UNSAFE_UNDISCHARGED": 21192} and d["reference"]["verdict_mismatches"] == 0' \
    "SS5 complete: 31278 masks, 8414 / 1672 / 21192, 0 mismatches"
fi

# ---------------------------------------------------------------- depth-11 re-production
if want d11prod; then STAGE=d11prod; echo "[d11prod]"; nib_ready
  [ -n "$REACH678" ] || missing "--reach678 FILE" "the E030 pruning aid, see zenodo_staging/ZENODO_MANIFEST.json not_included"
  need "$REACH678"
  mkdir -p artifacts/E030/b1; [ -e artifacts/E030/b1/reach678.bin ] || ln -s "$(cd "$(dirname "$REACH678")" && pwd)/$(basename "$REACH678")" artifacts/E030/b1/reach678.bin
  X "$PY" -I -B scripts/e031_d11_prod.py --workdir "$WORK/d11prod" --chunk-size 1000000 --chunks all --threads "$T"
  "$PY" -I -B - "$WORK/d11prod/ledger.jsonl" > "$WORK/d11prod_census.json" <<'PYEOF' || fail "re-produced ledger census"
import json, sys
L = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
c = {k: sum(e["counts"][k] for e in L) for k in ("chunk_rows", "dual_verified", "residual_certified", "open", "rejected")}
ok = len(L) == 861 and c["chunk_rows"] == 860329718 and c["dual_verified"] == 860058474 and c["residual_certified"] == 271244 \
    and c["open"] == c["rejected"] == 0
print(json.dumps(dict(c, status="PASS" if ok else "FAIL")))
PYEOF
  A "$WORK/d11prod_census.json" 'd["status"] == "PASS"' "depth 11 re-produced: 860058474 dual + 271244 residual"
fi

echo "verify_obtm52_full: all assertions of stages ${SEL[*]} passed"
echo "verify_obtm52_full: PASS"
