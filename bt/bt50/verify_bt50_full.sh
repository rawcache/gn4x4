#!/usr/bin/env bash
# Full end-to-end reproduction of D4^BT <= 50, step for step as in the project's sessions E012-E017.
# Default: print the plan.  RUN_FULL=1 bash verify_bt50_full.sh   executes it.
# Needs about 40 CPU-hours, 24 GiB RAM, ~170 GiB free disk under $WORK (stage-3 bitsets) and ~4 GB for the
# phase-1 table.  Inputs not produced here come from the Zenodo archive (zenodo_staging/files, see README):
# bt10_certs.bin (the depth-10 certificates).  Every output is compared with the recorded result or SHA-256.
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"; T="${THREADS:-10}"; WORK="${WORK:-out_full}"; Z=zenodo_staging/files
TAB=artifacts/E017/cube3d_tables; R54T=$TAB/r54
plan() { cat <<PLAN
 1  make                                                                 build all 13 programs
 2  rel_cube3d_check.py                                                  model tables, r54 anchoring, targets
 3  audit_r54_index (full)                                               C1: own orbits vs r54 dense ids (~2,700 CPU-s)
 4  r54_bt_bfs bfs bt -> bt_r54_depth.nib                                phase-1 table, D1 = 10 (SHA-256 pinned)
 5  verify_bt_bellman (full + --mutate)                                  C3 on model move tables (~2,100 CPU-s)
 6  p2bfs_bt bfs / good7, indep_p2_bt                                    C4: Good_0..7 by two programs, hashes
 7  bt7_pc prove x6, indep_pc2_fast --stop-first x12                     C6: B_7(c) = empty, two solvers (~4,000 CPU-s)
 8  verify_bt10_nosigtab (all rows + --mutations)                        C7: depth-10 certificates (~22,400 CPU-s, 9 GiB)
 9  e017_s3_coord.py + indep_s3_bt_bfs (16 shards, disk)                 C10/C11: second stage-3 search (~12,300 CPU-s, 155 GiB)
10  e016_s3_bt_geom.py + build_s3_tables + bt_s3_bfs (disk)              C10/C11: first stage-3 search (~8,100 CPU-s, 157 GiB)
11  bt_s3_ida solve on the 5 cells + 145 neighbours                      C11: exact IDA* (~800 CPU-s, 15 GiB)
12  e017_junction_e2e.py                                                 C12: all 42,336 junction cases
PLAN
}
if [ "${RUN_FULL:-0}" != 1 ]; then echo "Full reproduction plan (set RUN_FULL=1 to execute):"; plan; exit 0; fi
mkdir -p "$WORK"
need() { [ -e "$1" ] || { echo "missing input $1 (stage the Zenodo archive into $Z)"; exit 2; }; }
pin() { [ "$(shasum -a 256 "$1" | cut -d' ' -f1)" = "$2" ] || { echo "SHA-256 mismatch: $1"; exit 1; }; echo "  sha ok $1"; }
J() { "$PY" -I -B -c "import json,sys; d=json.load(open(sys.argv[1])); print(eval(sys.argv[2]))" "$@"; }
make -j"$T"
"$PY" -I -B scripts/rel_cube3d_check.py "$WORK/cube3d" "$WORK/cube3d.json"
build/audit_r54_index $R54T/sym_tables_cube3d.txt $R54T/targets_cube3d.txt "$T" 100000 1 "$WORK/r54_audit.json"
build/r54_bt_bfs bfs bt "$T" -1 "$WORK/bt_r54_depth.nib" "$WORK/bt_phase1_exact.json"
pin "$WORK/bt_r54_depth.nib" "$(J results/E017/stage12_inputs.json "d['pins']['artifacts/E012/bt_r54_depth.nib']['sha256']")"
build/verify_bt_bellman "$WORK/bt_r54_depth.nib" $R54T/bt_moves_r54_cube3d.txt "$T" "$WORK/bellman_full.json"
build/verify_bt_bellman "$WORK/bt_r54_depth.nib" $R54T/bt_moves_r54_cube3d.txt "$T" "$WORK/bellman_mut.json" --mutate 1 5
build/p2bfs_bt bfs bt 6 "$T" 28 "$WORK/good_bt" "$WORK/p2bfs_bt.json"
build/p2bfs_bt good7 "$T" 27 "$WORK/good_bt_p2" "$WORK/p2bfs_bt_good7.json"
build/indep_p2_bt $TAB/p2bt_cube3d.txt "$WORK/good_bt" "$WORK/good_indep" "$T" "$WORK/indep_p2_bt.json"
for c in 0 18 28 46 54 56; do
  build/bt7_pc prove "$WORK/good_indep/d7" "$c" "$T" "$WORK/b7_$c.json" -
  for p in 0 1; do
    "$PY" -I -B -c "import struct,sys; open(sys.argv[1],'wb').write(b'G4SIGS01'+struct.pack('<QII',0,$p,1)+bytes([$c,$p])+bytes(range(24)))" "$WORK/id_c${c}_p$p.sig"
    build/indep_pc2_fast check --stop-first 20000000000 1 "$WORK/id_c${c}_p$p.sig" "$WORK/good_indep/d7" > "$WORK/indep_c${c}_p$p.log"
  done
done
need $Z/bt10_certs.bin; pin $Z/bt10_certs.bin "$(J results/E013/bt10_closure.json "d['certificate_sha256']")"
need $Z/bt_max_layer_ids.bin; pin $Z/bt_max_layer_ids.bin "$(J results/E017/stage12_inputs.json "d['pins']['artifacts/E012/bt_max_layer_ids.bin']['sha256']")"
build/verify_bt10_nosigtab "$WORK/bt_r54_depth.nib" $Z/bt_max_layer_ids.bin $Z/bt10_certs.bin "$WORK/good_bt" \
  $R54T/targets_cube3d.txt $R54T/bt_moves_r54_cube3d.txt $R54T/bt_wing_cube3d.txt $R54T/sym_tables_cube3d.txt "$T" "$WORK/bt10_nosigtab.json" --mutations
"$PY" -I -B scripts/e017_s3_coord.py "$WORK/s3coord"
build/indep_s3_bt_bfs --tables "$WORK/s3coord" --out "$WORK/indep_bt_stage3_exact.json" --workdir "$WORK/tmp17" --threads "$T"
"$PY" -I -B scripts/e016_s3_bt_geom.py "$WORK/geom16" "$WORK/geom16_audit.json"   # needs numpy; geom.py-based tables
build/build_s3_tables "$WORK/geom16" "$WORK/s3tab16" "$T" 2000 "$WORK/s3_tables.json"
build/bt_s3_bfs "$WORK/geom16" "$WORK/s3tab16" "$WORK/tmp16" "$T" "$(J results/E016/mini_s3_bfs.json "','.join(map(str, d['cells']))")" "$WORK/bt_stage3_exact.json"
build/bt_s3_ida solve "$WORK/geom16" "$WORK/s3tab16" 8 "$T" 15 artifacts/E016/b/junction/ida_targets.tsv "$WORK/ida_out.tsv" "$WORK/ida_stats.json"
"$PY" -I -B scripts/e017_junction_e2e.py 17004 "$WORK/junction.json" "$WORK/keys56.json"
echo "full reproduction finished: compare $WORK/*.json with results/E012..E017 (layer counts, statuses, hashes)"
