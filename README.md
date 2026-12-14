# gn4x4: Upper Bounds on God's Number for the 4×4×4 Rubik's Cube

Clean-room proofs, independent verification code, and reproducible computational certificates for upper bounds on the diameter of the 4×4×4 Rubik's Cube group.

## Proved Bounds

| Metric | Upper Bound | Directory | Release / Artifacts | Status |
|---|---|---|---|---|
| Block-Turn Metric (BT) | **50** (16 + 14 + 20) | [`bt/bt50/`](bt/bt50/) | Tag `bt50-v1.0` (`bt50_zenodo_v1.tar`, 258 MB) | Complete & verified |
| Outer Block-Turn Metric (OBTM) | *In progress* | `obtm/` | — | Active research |

## Quick Verification (`D4^BT <= 50`)

```bash
cd bt/bt50
make
bash verify_bt50_quick.sh
```

See [`bt/bt50/README.md`](bt/bt50/README.md) for full reproduction instructions, trusted computing base details, and SHA-256 verification of the large artifact archive (`bt50_zenodo_v1.tar`).
