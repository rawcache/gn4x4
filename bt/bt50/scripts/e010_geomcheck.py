#!/usr/bin/env python3
"""E010 independent Stage-3 checks on src/geometry/geom.py (no C++ tables are read except for the comparison input).

  e010_geomcheck.py moves <moves_cpp.txt>         compare C++ move permutations with geom.py
  e010_geomcheck.py ball <depth>                  pinned H3 backward-ball counts with an independent Python coset key
  e010_geomcheck.py witness <witness.jsonl> <out.jsonl>
        each line {"id":..,"start":{"pi":[12],"ud":m,"fb":m,"rl":m,"bit":b} | "start_word": "...", "word": "...",
                   "claim_len": n, "target": "K4"|"O", "alphabet": "H3"|"A24"|"A36"}
        rebuilds the start state physically from the coordinate (or the word), checks it is in E3, applies the word
        geometrically (Cube.apply_geometric) and checks the end state lies in the target coset, the word length and
        the alphabet.
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "geometry"))
import geom  # noqa: E402

C = geom.Cube(4)
FO = "URFDLB"
NAMES = [f + w + s for w in ("", "w") for f in FO for s in ("", "2", "'")]
H3 = [m for m in NAMES if ("w" in m and m.endswith("2")) or ("w" not in m and (m[0] in "UFDB" or m.endswith("2")))]
A24 = H3 + ["R", "R'", "L", "L'"]
assert len(H3) == 20 and len(A24) == 24

POS = sorted(C.piece_slots)
WPOS = [p for p in POS if sum(abs(c) == 3 for c in p) == 2]
CPOS = [p for p in POS if sum(abs(c) == 3 for c in p) == 1]
KPOS = [p for p in POS if sum(abs(c) == 3 for c in p) == 3]


def partner(p):
    return tuple(-c if abs(c) == 1 else c for c in p)


def edge_of(p):
    return tuple(0 if abs(c) == 1 else c for c in p)


EDGES = sorted({edge_of(p) for p in WPOS})


def face_of_slot(i):
    return C.colour(i)


def pieces(e):
    """position -> home position (wings, corners) and position -> colour (centres)."""
    w = {p: C.slots[e[C.piece_slots[p][0]]][0] for p in WPOS}
    k = {p: C.slots[e[C.piece_slots[p][0]]][0] for p in KPOS}
    c = {p: face_of_slot(e[C.piece_slots[p][0]]) for p in CPOS}
    return w, c, k


# wing classes: orbits under H3 (union-find)
_par = {p: p for p in WPOS}


def _f(x):
    while _par[x] != x:
        x = _par[x]
    return x


for mname in H3:
    el = C.parse(mname)[0]
    wmap, _, _ = pieces(el)  # position -> home of the piece now there; piece from home h moved to position p
    for p, h in wmap.items():
        _par[_f(p)] = _f(h)
roots = sorted({_f(p) for p in WPOS})
assert len(roots) == 2, roots
LOW = {p for p in WPOS if _f(p) == _f(WPOS[0])}
assert len(LOW) == 12 and all((partner(p) in LOW) != (p in LOW) for p in WPOS)
LOWBYEDGE = {edge_of(p): p for p in LOW}
HIGHBYEDGE = {edge_of(p): p for p in WPOS if p not in LOW}
AXIS = {"U": 1, "D": 1, "R": 0, "L": 0, "F": 2, "B": 2}
PLUS = set("URF")


def axis_of_pos(p):
    return [i for i in range(3) if abs(p[i]) == 3][0]


CRANK = {}
for a in range(3):
    for r, p in enumerate([q for q in CPOS if axis_of_pos(q) == a]):
        CRANK[p] = r


def perm_parity(seq):
    seq = list(seq)
    seen, par = [False] * len(seq), 0
    for i in range(len(seq)):
        if not seen[i]:
            j, l = i, 0
            while not seen[j]:
                seen[j] = True
                j = seq[j]
                l += 1
            par ^= (l + 1) & 1
    return par


def e3_key(e):
    """Independent E3 coset key of a physical state, or None if the coset is not in E3 (structure only)."""
    w, c, k = pieces(e)
    where = {h: p for p, h in w.items()}
    pi, D, wrong = [], {}, 0
    for ei, ed in enumerate(EDGES):
        l = LOWBYEDGE[ed]
        h = w[l]
        q = where[partner(h)]
        if q in LOW:
            return None
        wrong += h not in LOW
        pi.append(EDGES.index(edge_of(q)))
        D[EDGES.index(edge_of(h))] = ei
    if wrong % 2:
        return None
    masks = [0, 0, 0]
    for p, col in c.items():
        if AXIS[col] != axis_of_pos(p):
            return None
        if col in PLUS:
            masks[axis_of_pos(p)] |= 1 << CRANK[p]
    kl = sorted(KPOS)
    bit = perm_parity([kl.index(k[p]) for p in kl]) ^ perm_parity([D[i] for i in range(12)])
    ud, fb, rl = masks[1], masks[2], masks[0]
    a, b = not (ud & 1), not (fb & 1)
    if a:
        ud ^= 0xFF
    if b:
        fb ^= 0xFF
    if a ^ b:
        rl ^= 0xFF
    return (tuple(pi), ud, fb, rl, bit)


def target_ok(e, target):
    """End state in H x K4 (or H x O): every rotation-relabel of the end state, checked against the solved key."""
    solved = e3_key(C.identity)
    rots = ["", "x2", "y2", "z2"] if target == "K4" else [
        " ".join(t) for t in [[], ["x"], ["x2"], ["x'"], ["y"], ["y'"], ["z"], ["z'"], ["x2"], ["y2"], ["z2"],
                               ["x", "y"], ["x", "y'"], ["x", "y2"], ["x'", "y"], ["x'", "y'"], ["x'", "y2"],
                               ["x2", "y"], ["x2", "y'"], ["z", "y"], ["z", "y'"], ["z'", "y"], ["z'", "y'"], ["z", "y2"]]]
    for r in rots:
        rr = C.word(r) if r else C.identity
        if e3_key(C.mul(rr, e)) == solved:  # left multiplication = relabelling (same coset as e w.r.t. H)
            return True
    return False


def _place(home, target, moves):
    """Sticker map of a piece moved from its home position to `target` along legal moves (BFS over the piece's
    sticker slots), so the orientation is physically valid.  Returns {dst_slot: src_slot}."""
    start = tuple(C.piece_slots[home])
    els = [C.parse(m)[0] for m in moves]
    inv_els = [C.inv(m) for m in els]  # inv[m][i] = destination slot of the sticker in slot i
    seen = {start}
    fr = [start]
    while fr:
        nx = []
        for st in fr:
            if C.slots[st[0]][0] == target:
                return {st[i]: start[i] for i in range(len(st))}
            for iv in inv_els:
                t = tuple(iv[x] for x in st)
                if t not in seen:
                    seen.add(t)
                    nx.append(t)
        fr = nx
    raise AssertionError("unreachable placement")


def state_from_coord(pi, ud, fb, rl, bit):
    """Physical representative: low piece of dedge e at its home low slot, its partner high wing at the high slot of
    edge pi[e] (placed along H3 moves); centre colours from the masks; corners solved, or URF and URB exchanged
    along U turns when bit = 1."""
    lab = list(C.identity)
    for ei, ed in enumerate(EDGES):
        for dst, src in _place(HIGHBYEDGE[ed], HIGHBYEDGE[EDGES[pi[ei]]], H3).items():
            lab[dst] = src
    pool = {f: [s for s in range(C.size) if C.colour(s) == f and C.slots[s][0] in CPOS] for f in FO}
    for p in CPOS:
        a = axis_of_pos(p)
        m = [rl, ud, fb][a]
        face = {0: "RL", 1: "UD", 2: "FB"}[a][0 if (m >> CRANK[p]) & 1 else 1]
        lab[C.piece_slots[p][0]] = pool[face].pop()
    if bit:
        p1, p2 = (3, 3, 3), (3, 3, -3)
        for dst, src in list(_place(p1, p2, ["U"]).items()) + list(_place(p2, p1, ["U"]).items()):
            lab[dst] = src
    assert sorted(lab) == list(range(C.size))
    return tuple(lab)


def main():
    cmd = sys.argv[1]
    if cmd == "moves":
        bad = 0
        n = 0
        for line in open(sys.argv[2]):
            t = line.split()
            mine = tuple(int(x) for x in t[1:])
            ref = C.parse(t[0])[0]
            bad += mine != ref
            n += 1
        print(json.dumps({"geom_move_compare": n, "mismatch": bad, "status": "PASS" if bad == 0 and n == 42 else "FAIL"}))
        sys.exit(1 if bad else 0)
    if cmd == "ball":
        d = int(sys.argv[2])
        seen = {e3_key(C.identity)}
        fr = [C.identity]
        counts = [1]
        els = [C.parse(m)[0] for m in H3]
        for _ in range(d):
            nx = []
            for e in fr:
                for m in els:
                    y = C.mul(e, m)
                    k = e3_key(y)
                    assert k is not None
                    if k not in seen:
                        seen.add(k)
                        nx.append(y)
            counts.append(len(nx))
            fr = nx
        ok = counts == [1, 3, 34, 356, 3568][: d + 1]
        print(json.dumps({"python_ball_counts": counts, "pinned": [1, 3, 34, 356, 3568][: d + 1], "status": "PASS" if ok else "FAIL"}))
        sys.exit(0 if ok else 1)
    if cmd == "witness":
        out = open(sys.argv[3], "w")
        nbad = 0
        for line in open(sys.argv[2]):
            x = json.loads(line)
            if "start_word" in x:
                s = C.word(x["start_word"]) if x["start_word"] else C.identity
            else:
                st = x["start"]
                s = state_from_coord(st["pi"], st["ud"], st["fb"], st["rl"], st["bit"])
            k0 = e3_key(s)
            ok_start = k0 is not None
            if "start" in x and ok_start:
                st = x["start"]
                want = e3_key(state_from_coord(st["pi"], st["ud"], st["fb"], st["rl"], st["bit"]))
                ok_start = k0 == want and list(k0[0]) == list(st["pi"])
            toks = x["word"].split()
            alpha = {"H3": H3, "A24": A24, "A36": NAMES}[x.get("alphabet", "A36")]
            ok_alpha = all(t in alpha for t in toks)
            e = C.apply_geometric(s, x["word"]) if toks else s
            ok_end = target_ok(e, x.get("target", "K4"))
            ok_len = len(toks) <= x["claim_len"]
            v = ok_start and ok_alpha and ok_end and ok_len
            nbad += not v
            out.write(json.dumps({"id": x["id"], "start_in_E3": ok_start, "alphabet_ok": ok_alpha, "end_in_target": ok_end,
                                  "length": len(toks), "claim_len": x["claim_len"], "verdict": "VERIFIED" if v else "REJECTED"}) + "\n")
        out.close()
        print(json.dumps({"witness_checked": True, "rejected": nbad}))
        sys.exit(0)


if __name__ == "__main__":
    main()
