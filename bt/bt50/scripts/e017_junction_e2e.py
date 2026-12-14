#!/usr/bin/env python3
"""E017-D: worst-case junction end-to-end physical replay on cube3d, for every depth-15 strict maximum.

  e017_junction_e2e.py <seed> <out.json> <keys56_out.json>

* The 56 raw depth-15 states Y: the 5 E016 cell cubes (artifacts/E016/b/junction/prep.json, geom slots) are carried
  to cube3d through the colour-preserving bijection beta (results/E017/cube3d_audit.json) and conjugated by the 16
  cube3d D4h symmetries; their distinct cube3d stage-3 keys must number 56 (written to keys56_out.json for the E017-C
  set-equality check).
* Syllables: on axis a in {U, R, F} a syllable is v in (Z/4)^4 (layer i turned v_i clockwise quarter turns seen from the
  axis face), modulo the whole-axis rotation (1,1,1,1).  c(v) = BFS distance over the 27 fixed-frame BT moves of the
  axis (9 blocks x 3 powers), with the 4 rotation vectors at cost 0; histogram must be 4/72/172/8.
* Every scenario (Y, a, v) with c(v) >= 1 (56 x 3 x 252 = 42,336):
  - w16 = P . S_v with S_v a minimal BT word of v and P a random prefix of 16 - c(v) BT moves (last move off axis a);
    X = Y . S_v^-1 . P^-1 is an actual cube with X . w16 = Y (checked sticker for sticker);
  - junction: g = B^2 for the axis-a block B (7 per axis, each an H3_BT half turn) minimising c(v + g); Lemma J needs
    c(v+g) <= c(v) (case i: <, case ii: =); w' = P . S_{v+g}; entry E = X . w' = (Y . g) . rho for a whole-axis
    rotation rho (cost 0), found by sticker comparison;
  - stage 3: Y . g is a neighbour of a strict maximum (depth 14).  Y = S^-1 X_i S for an E016 cell cube X_i and a D4h
    symmetry S, so Y . g = S^-1 (X_i . m*) S with m* = S g S^-1 in H3_BT, and E016's verified 14-move word W for
    X_i . m* gives W' = S^-1 W S; the fixed-frame stage-3 word from E is rho^-1 W' rho;
  - W_total = P . S_{v+g} . rho^-1 W' rho, replayed from X on cube3d: |W_total| <= 30, the end is in R up to a whole-cube
    rotation (cube3d key == solved key) and its 3x3x3 collapse is legal (first-principles legality).
* 10 mutations: one stage-3 move replaced by an H3_BT move that changes the stage-3 key at that step; all must fail."""
import collections
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e017_cube3d as K  # noqa: E402
import e017_cube3d_key as Q  # noqa: E402

C = K.C4
mul, inv = K.Cube.mul, K.Cube.inv
AXF = ["U", "R", "F"]
H3EL = [K.BT81[b] for _, b in K.H3]
H3IDX = {E: i for i, E in enumerate(H3EL)}
BTNAME = {E: n for n, E in K.BT81.items()}
ROTS = K.SYMEL[:24]


def word_el(names):
    E = C.identity
    for n in names:
        E = mul(E, K.BT81[n])
    return E


def syllable_tables():
    moves = []
    for b in K.BLOCKS:
        for e in (1, 2, 3):
            moves.append((b, e, tuple(e if (i + 1) in b else 0 for i in range(4))))
    start = [tuple([r] * 4) for r in range(4)]
    dist, par = {s: 0 for s in start}, {s: None for s in start}
    fr = list(start)
    while fr:
        nx = []
        for v in fr:
            for b, e, d in moves:
                w = tuple((x + y) % 4 for x, y in zip(v, d))
                if w not in dist:
                    dist[w], par[w] = dist[v] + 1, (v, b, e)
                    nx.append(w)
        fr = nx

    def word(v, face):
        out = []
        while par[v] is not None:
            u, b, e = par[v]
            out.append(K.bt_name(face, b, e))
            v = u
        return out[::-1]
    return dist, word


def main(seed, out, keys_out):
    t0 = time.time()
    rng = random.Random(seed)
    res = {}
    ok = True
    beta = json.load(open(os.path.join(ROOT, "artifacts/E017/cube3d_tables/beta_geom.json")))["beta_cube3d_to_geom"]
    binv = [0] * 96
    for j, g in enumerate(beta):
        binv[g] = j
    prep = json.load(open(os.path.join(ROOT, "artifacts/E016/b/junction/prep.json")))
    cells = []
    for c in prep["cells"]:
        Xg = c["X"]
        cells.append(tuple(binv[Xg[beta[j]]] for j in range(96)))
    c3 = Q.c3_orbit()
    res["cells_in_E3"] = sum(Q.in_e3(X, c3) for X in cells)
    raw = {}
    for i, X in enumerate(cells):
        for s in K.D4H16:
            S = K.SYMEL[s]
            Y = mul(mul(inv(S), X), S)
            raw.setdefault(Q.key(Y), (Y, i, s))
    res["raw_states"] = len(raw)
    ok &= res["cells_in_E3"] == 5 and len(raw) == 56
    keys56 = sorted(list(k[0]) + list(k[1:]) for k in raw)     # flat [psi[12], ud, fb, rl, bit]
    json.dump({"keys56": keys56}, open(keys_out, "w"))
    res["depth15_keys56_cube3d"] = keys56
    # E016 neighbour words (replayed here on cube3d)
    rep = json.load(open(os.path.join(ROOT, "results/E016/d15_neighbors_replay.json")))
    h3n = {a: K.BT81[b] for a, b in K.H3}
    words = {w["id"]: [h3n[n] for n in w["word"]] for w in rep["words"]}
    nb_ok = 0
    for i, X in enumerate(cells):
        for m in range(29):
            E = mul(X, H3EL[m])
            for w in words[f"cell{i}_m{m}"]:
                E = mul(E, w)
            nb_ok += Q.key(E) == Q.SOLVED and len(words[f"cell{i}_m{m}"]) == 14
    res["e016_neighbour_words_replayed_on_cube3d"] = f"{nb_ok}/145"
    ok &= nb_ok == 145
    dist, sword = syllable_tables()
    hist = collections.Counter(dist.values())
    res["syllable_cost_histogram"] = {str(k): hist[k] for k in sorted(hist)}
    ok &= [hist[k] for k in range(4)] == [4, 72, 172, 8]
    gblocks = [(1,), (2,), (3,), (4,), (1, 2), (2, 3), (3, 4)]
    st = {"scenarios": 0, "pass": 0, "case_i": 0, "case_ii": 0, "lemma_J_fail": 0, "prefix_ok": 0, "total_hist": collections.Counter(),
          "by_axis": collections.Counter(), "by_cost": collections.Counter(), "Y_covered": set()}
    fails, mpool = [], []
    for key in sorted(raw):
        Y, ci, s = raw[key]
        S = K.SYMEL[s]
        for ai, face in enumerate(AXF):
            axis_moves = {K.bt_name(face, b, e) for b in K.BLOCKS for e in (1, 2, 3)}
            others = [n for n in K.BT81 if n not in axis_moves]
            for v, cv in dist.items():
                if cv == 0:
                    continue
                st["scenarios"] += 1
                best = None
                for b in gblocks:
                    gv = tuple(2 if (i + 1) in b else 0 for i in range(4))
                    w = tuple((x + y) % 4 for x, y in zip(v, gv))
                    if best is None or dist[w] < best[0]:
                        best = (dist[w], b, w)
                cw, b, w = best
                if cw > cv:
                    st["lemma_J_fail"] += 1
                    fails.append({"key": str(key), "axis": face, "v": v})
                    continue
                st["case_i" if cw < cv else "case_ii"] += 1
                P = [rng.choice(list(K.BT81)) for _ in range(16 - cv - 1)] + [rng.choice(others)] if cv < 16 else []
                Sv, Sw = sword(v, face), sword(w, face)
                Xc = mul(mul(Y, inv(word_el(Sv))), inv(word_el(P)))
                pre = mul(Xc, word_el(P + Sv)) == Y
                st["prefix_ok"] += pre
                G = K.BT81[K.bt_name(face, b, 2)]
                Yg = mul(Y, G)
                E = mul(Xc, word_el(P + Sw))
                rho = [R for R in ROTS if mul(E, inv(R)) == Yg]
                mstar = mul(mul(S, G), inv(S))
                m = H3IDX.get(mstar)
                if not rho or m is None:
                    fails.append({"key": str(key), "axis": face, "v": v, "why": "rho/m*"})
                    continue
                R = rho[0]
                W1 = [mul(mul(inv(S), x), S) for x in words[f"cell{ci}_m{m}"]]
                W2 = [BTNAME[mul(mul(inv(R), x), R)] for x in W1]
                Wt = P + Sw + W2
                F = mul(Xc, word_el(Wt))
                inR = any(Q.key(mul(F, q)) == Q.SOLVED for q in ROTS)
                leg = Q.reduced_legal(F)
                good = pre and inR and leg and len(Wt) <= 30
                st["pass"] += good
                st["total_hist"][len(Wt)] += 1
                st["by_axis"][face] += good
                st["by_cost"][cv] += good
                st["Y_covered"].add(key)
                if not good:
                    fails.append({"key": str(key), "axis": face, "v": v, "pre": pre, "inR": inR, "legal": leg, "len": len(Wt)})
                if len(mpool) < 10 and rng.random() < 0.002:
                    mpool.append((Xc, P + Sw, Yg, W1, R))
    # mutations in the stage-3 part (key-changing at the mutated step, evaluated in the Y.g frame)
    rej, mlog = 0, []
    for Xc, head, Yg, W1, R in mpool:
        W = list(W1)
        while True:
            q = rng.randrange(len(W))
            A = Yg
            for x in W[:q]:
                A = mul(A, x)
            k0 = Q.key(mul(A, W[q]))
            cand = [x for x in H3EL if x != W[q] and Q.key(mul(A, x)) != k0]
            if cand:
                break
        old = W[q]
        W[q] = rng.choice(cand)
        Wt = head + [BTNAME[mul(mul(inv(R), x), R)] for x in W]
        F = mul(Xc, word_el(Wt))
        bad = not any(Q.key(mul(F, qq)) == Q.SOLVED for qq in ROTS)
        rej += bad
        mlog.append({"pos_in_stage3": q, "from": BTNAME[old], "to": BTNAME[W[q]], "rejected": bad})
    res.update({"scenarios": st["scenarios"], "pass": st["pass"], "case_i": st["case_i"], "case_ii": st["case_ii"],
                "lemma_J_fail": st["lemma_J_fail"], "prefix_reconstructs_Y": st["prefix_ok"],
                "depth15_states_covered": len(st["Y_covered"]), "axes": AXF,
                "W_total_length_hist": {str(k): v for k, v in sorted(st["total_hist"].items())},
                "max_W_total": max(st["total_hist"]), "pass_by_axis": dict(st["by_axis"]),
                "pass_by_syllable_cost": {str(k): v for k, v in sorted(st["by_cost"].items())},
                "mutations": {"mutated": len(mpool), "rejected": rej, "log": mlog}, "failures": fails[:20],
                "seconds": round(time.time() - t0, 1)})
    ok &= (st["pass"] == st["scenarios"] == 56 * 3 * 252 and st["lemma_J_fail"] == 0 and len(st["Y_covered"]) == 56
           and res["max_W_total"] <= 30 and rej == len(mpool) == 10)
    res["status"] = "PASS" if ok else "FAIL"
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("failures", "mutations")}))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3])
