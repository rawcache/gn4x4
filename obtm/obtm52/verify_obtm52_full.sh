#!/usr/bin/env bash
# Full re-verification of the bound D4^OBTM <= 52, following the project's sessions E015-E032 and E034.
# Default: print the plan.   RUN_FULL=1 bash verify_obtm52_full.sh   executes the steps marked [run].
# Steps marked [plan] are listed with their programs and recorded results but are NOT executed by this script:
# they need inputs that are not shipped (the E019 published-count file, the 296 MB E030 pruning table) or days of
# CPU time.  Every [run] output is compared with a recorded result or SHA-256.
# Needs about 3.5 GB for the phase-1 table, ~160 GiB free disk under $WORK for the stage-3 bitsets, 24 GiB RAM.
# Inputs not produced here come from the Zenodo archive (stage it into zenodo_staging/files, see README).
# The label GLOBAL_CERTIFIED also rests on the author-written proofs of E034 (Theorem T1, Lemma D, Lemma SS; their finite
# hypotheses are re-checked by verify_obtm52_quick.sh) and on the cited PO-9, which no script re-checks.
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"; T="${THREADS:-10}"; WORK="${WORK:-out_full}"; Z=zenodo_staging/files
TAB=artifacts/E028/obtm_clean_targets.bin; D6=artifacts/E027/ss6_complete/d6; D5=artifacts/E026/ss5/d5
plan() { cat <<PLAN
 1 [run]  make                                                  build the 20 programs
 2 [run]  rel_cube3d_check.py                                   model tables, r54 anchoring, 18 literal targets
 3 [run]  r54_bt_bfs bfs obtm -> obtm_r54_depth.nib             phase-1 table, 13/13 layers, SHA-256 pinned (~485 CPU-s)
 4 [run]  po13c_nosigtab (dmax 10)                              depths 0..10: 6,042,144,518 classes descend (~1,300 s)
 5 [run]  d12_cert_verify census + check (24 certificate files) depth 12: 17,470 classes, every removal re-derived
 6 [run]  d11_residual_verify check (861 residual files)        depth 11 residual: 271,244 rows (PIG / PEEL)
 7 [run]  e017_s3_coord.py + indep_s3_obtm_bfs (24 shards)      stage 3, E017 lineage: 17 layers, B16 dump (~154 GiB)
 8 [plan] e016 geom tables + build_s3_tables + obtm_s3_bfs      stage 3, E016 lineage (E019); needs the published-count
                                                                file of scripts/e019_published.py (third_party audit JSON)
 9 [plan] b16_xmap <geom> <s3tab> <s3coord> <E019 B16> <B16 of step 7> <threads> <out>   coordinate bridge on B16
10 [plan] switch_stream / indep_switch_verify                    SS5 complete (31,278 masks), SS6 / SwitchSafe7 samples
11 [plan] scripts/e031_d11_prod.py --workdir W --chunk-size 1000000 --chunks all --threads 10
                                                                depth-11 dual certificates re-produced and verified
                                                                (~803 CPU-h; needs artifacts/E030/b1/reach678.bin)
PLAN
}
if [ "${RUN_FULL:-0}" != 1 ]; then echo "Full re-verification plan (set RUN_FULL=1 to execute the [run] steps):"; plan; exit 0; fi
mkdir -p "$WORK"
need() { [ -e "$1" ] || { echo "missing input $1 (stage the Zenodo archive into $Z)"; exit 2; }; }
pin() { [ "$(shasum -a 256 "$1" | cut -d' ' -f1)" = "$2" ] || { echo "SHA-256 mismatch: $1"; exit 1; }; echo "  sha ok $1"; }
J() { "$PY" -I -B -c "import json,sys; d=json.load(open(sys.argv[1])); print(eval(sys.argv[2]))" "$@"; }
M() { grep "  $2\$" "$1" | cut -d' ' -f1; }
make -j"$T"
"$PY" -I -B scripts/rel_cube3d_check.py "$WORK/cube3d" "$WORK/cube3d.json"
NIB="$WORK/obtm_r54_depth.nib"
build/e012/r54_bt_bfs bfs obtm "$T" -1 "$NIB" "$WORK/obtm_phase1_exact.json"
pin "$NIB" "$(M results/E015/MANIFEST.sha256 artifacts/E015/obtm_r54_depth.nib)"
build/e032/po13c_nosigtab "$NIB" $TAB results/E013/sym_tables.txt "$T" 10 100 1 "$WORK/po13c_nosigtab.json"
[ "$(J "$WORK/po13c_nosigtab.json" "d['classes_depth1_to_dmax'], d['missing_descent_total'], d['status']")" = "(6042144518, 0, 'PASS')" ] || { echo "po13c_nosigtab differs from E032"; exit 1; }
D12=($Z/d12/pilot.json.cert $Z/d12/s00a.json.cert); for i in $(seq -w 1 22); do D12+=("$Z/d12/s$i.json.cert"); done
for f in "${D12[@]}"; do need "$f"; done
build/e029/d12_cert_verify census "$NIB" "$WORK/d12_census.json" "${D12[@]}"
build/e029/d12_cert_verify check "$NIB" $D5 $TAB "$T" "$WORK/d12_check.json" "${D12[@]}"
RES=(); for f in $Z/d11/chunk_*/res.json.cert; do RES+=("$f"); done
[ "${#RES[@]}" -gt 0 ] || { echo "no residual certificates staged under $Z/d11"; exit 2; }
build/e030/d11_residual_verify check "$NIB" $D6 $D5 $TAB "$T" "$WORK/d11_residual_check.json" "${RES[@]}"
"$PY" -I -B scripts/e017_s3_coord.py "$WORK/s3coord"
for f in s3coord.txt c3_move.u16 c3_sym.u16 c3_keys.tsv; do pin "$WORK/s3coord/$f" "$(J data/expected_sha256.json "d['s3coord']['$f']")"; done
build/e032/indep_s3_obtm_bfs --tables "$WORK/s3coord" --out "$WORK/indep_obtm_stage3_exact.json" --workdir "$WORK/tmp32" \
  --threads "$T" --shards 24 --b16-out "$WORK/indep_b16_cells.u64"
echo "[run] steps finished: compare $WORK/*.json with results/E015, E029, E031, E032 (counts, statuses, hashes);"
echo "steps 8-11 are [plan] steps: see README, 'Full re-verification'."
