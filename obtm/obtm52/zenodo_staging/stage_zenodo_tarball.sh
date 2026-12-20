#!/usr/bin/env bash
# Stage the Zenodo upload set: hard-link (or copy) each file of ZENODO_MANIFEST.json from the project working tree,
# verify every SHA-256, and write obtm52_zenodo_v1.tar.  Usage: bash stage_zenodo_tarball.sh <path-to-project-g4>
# The 3.2 GB phase-1 table and the other entries of "not_included" are NOT staged: they are hashed references,
# rebuilt by verify_obtm52_full.sh.
set -euo pipefail; SRC="$(cd "${1:?usage: stage_zenodo_tarball.sh <path-to-project-g4>}" && pwd)"; cd "$(dirname "$0")"
python3 -I -c 'import json,os,sys
for f in json.load(open("ZENODO_MANIFEST.json"))["files"]:
    d=os.path.join("files",f["path"]); os.makedirs(os.path.dirname(d),exist_ok=True)
    os.path.exists(d) or (os.link if os.stat(sys.argv[1]).st_dev==os.stat(".").st_dev else __import__("shutil").copy2)(os.path.join(sys.argv[1],f["source"]),d)' "$SRC"
(cd files && shasum -a 256 -c --quiet ../SHA256SUMS.txt) && echo "all $(wc -l < SHA256SUMS.txt | tr -d ' ') staged files match SHA256SUMS.txt"
[ "${NO_TAR:-0}" = 1 ] && { echo "NO_TAR=1: files staged and verified, no tarball"; exit 0; }
tar -cf obtm52_zenodo_v1.tar -C files . && shasum -a 256 obtm52_zenodo_v1.tar
echo "staged: $(du -sh files | cut -f1) in files/, tarball obtm52_zenodo_v1.tar (upload manually when ready)"
