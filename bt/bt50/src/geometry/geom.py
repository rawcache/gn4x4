"""Reference N x N x N sticker-geometry engine (standard library only).

Model
-----
* Cubie centroids live on the integer lattice {-(N-1), ..., N-3, N-1} (step 2) per axis;
  for N=4 the layer coordinates are -3,-1,+1,+3.
* A sticker slot is (pos, normal) with pos[axis(normal)] == sign(normal)*(N-1).
* Axes: x = R (+) / L (-), y = U (+) / D (-), z = F (+) / B (-)   (right-handed).
* A clockwise turn of a face, viewed from outside, is a -90 degree rotation about its
  outward normal (right-hand rule).  This matches WCA Regulation 12a: e.g. R sends the
  F-face column to the U face.
* Labelled state / group element convention (RIGHT action):
      e[j] = label (home slot index) of the sticker currently in slot j.
  Solved = identity.  Applying move m (element M with M[j] = source slot of j) to state s
  gives (s*m)[j] = s[M[j]].  Hence products are (a*b)[j] = a[b[j]], and a word
  w = m1 m2 ... mk denotes the element m1*m2*...*mk; "state g followed by word p" is g*p.
* Centres are *labelled* in this representation (every sticker has a unique label);
  the visible state is obtained with `visible()` which maps labels to face colours.
"""
from __future__ import annotations

import re
from itertools import product

FACE_ORDER = "URFDLB"
FACES = {"U": (1, +1), "D": (1, -1), "R": (0, +1), "L": (0, -1), "F": (2, +1), "B": (2, -1)}
ROT_AXIS = {"x": "R", "y": "U", "z": "F"}  # whole-cube rotations follow these faces


def unit(axis: int, sign: int):
    v = [0, 0, 0]
    v[axis] = sign
    return tuple(v)


def rot90(axis: int, v):
    """+90 degrees about +axis (right-hand rule), exact integer arithmetic."""
    x, y, z = v
    if axis == 0:
        return (x, -z, y)
    if axis == 1:
        return (z, y, -x)
    return (-y, x, z)


def rotq(axis: int, q: int, v):
    for _ in range(q % 4):
        v = rot90(axis, v)
    return v


class Cube:
    def __init__(self, n: int):
        if n < 2:
            raise ValueError("n >= 2")
        self.n = n
        self.coords = list(range(-(n - 1), n, 2))
        slots = []
        for f in FACE_ORDER:
            axis, sign = FACES[f]
            for pos in product(self.coords, repeat=3):
                if pos[axis] == sign * (n - 1):
                    slots.append((pos, unit(axis, sign)))
        self.slots = slots
        self.index = {s: i for i, s in enumerate(slots)}
        self.size = len(slots)
        assert self.size == 6 * n * n
        self.identity = tuple(range(self.size))
        # pieces: group slots by cubie position
        by_pos = {}
        for i, (p, _) in enumerate(slots):
            by_pos.setdefault(p, []).append(i)
        self.piece_slots = by_pos
        self._cache = {}

    # ----- elementary turns -------------------------------------------------
    def layer_turn(self, axis: int, layers, q_plus: int):
        """Element turning all cubies with pos[axis] in `layers` by q_plus*(+90deg) about +axis."""
        key = (axis, frozenset(layers), q_plus % 4)
        if key in self._cache:
            return self._cache[key]
        m = list(range(self.size))
        for i, (p, nrm) in enumerate(self.slots):
            if p[axis] in layers:
                j = self.index[(rotq(axis, q_plus, p), rotq(axis, q_plus, nrm))]
                m[j] = i  # sticker from slot i goes to slot j
        m = tuple(m)
        self._cache[key] = m
        return m

    def face_layers(self, face: str, depth: int):
        axis, sign = FACES[face]
        if not 1 <= depth <= self.n:
            raise ValueError("bad depth")
        return axis, sign, {sign * (self.n - 1 - 2 * k) for k in range(depth)}

    _TOKEN = re.compile(r"^(\d*)([URFDLBxyz])(w?)(2|'|2'|)$")

    def parse(self, token: str):
        """Parse one WCA token -> (element, cost_class) where cost_class in
        {'rotation','outer','wide','slice'}.  Supported: R, R2, R', Rw, 3Rw, x, y', z2."""
        mt = self._TOKEN.match(token)
        if not mt:
            raise ValueError(f"bad move token {token!r}")
        num, f, w, suf = mt.groups()
        amount = {"": 1, "2": 2, "'": 3, "2'": 2}[suf]
        if f in ROT_AXIS:
            if num or w:
                raise ValueError(f"bad rotation {token!r}")
            axis, sign = FACES[ROT_AXIS[f]]
            return self.layer_turn(axis, set(self.coords), -sign * amount), "rotation"
        if num and not w:
            raise ValueError(f"{token!r}: WCA block moves need 'w' (e.g. 3Rw)")
        depth = int(num) if num else (2 if w else 1)
        axis, sign, layers = self.face_layers(f, depth)
        if depth >= self.n:
            cls = "rotation"
        elif depth == 1:
            cls = "outer"
        else:
            cls = "wide"
        return self.layer_turn(axis, layers, -sign * amount), cls

    # ----- group operations ---------------------------------------------------
    @staticmethod
    def mul(a, b):
        return tuple(a[j] for j in b)

    @staticmethod
    def inv(a):
        r = [0] * len(a)
        for j, x in enumerate(a):
            r[x] = j
        return tuple(r)

    def word(self, text: str):
        """Element of a whitespace-separated WCA word."""
        e = self.identity
        for t in text.split():
            e = self.mul(e, self.parse(t)[0])
        return e

    def obtm_cost(self, text: str) -> int:
        """OBTM cost: outer face and outer-block turns of any amount cost 1, rotations 0."""
        return sum(0 if self.parse(t)[1] == "rotation" else 1 for t in text.split())

    def apply_geometric(self, state, text: str):
        """Independent application path: move stickers by rotating coordinates directly,
        without composing precomputed permutations."""
        cur = {self.slots[j]: state[j] for j in range(self.size)}
        for t in text.split():
            mt = self._TOKEN.match(t)
            num, f, w, suf = mt.groups()
            amount = {"": 1, "2": 2, "'": 3, "2'": 2}[suf]
            if f in ROT_AXIS:
                axis, sign = FACES[ROT_AXIS[f]]
                layers = set(self.coords)
            else:
                depth = int(num) if num else (2 if w else 1)
                axis, sign, layers = self.face_layers(f, depth)
            q = -sign * amount
            nxt = {}
            for (p, nrm), lab in cur.items():
                if p[axis] in layers:
                    nxt[(rotq(axis, q, p), rotq(axis, q, nrm))] = lab
                else:
                    nxt[(p, nrm)] = lab
            cur = nxt
        return tuple(cur[s] for s in self.slots)

    # ----- projections ----------------------------------------------------------
    def colour(self, label: int) -> str:
        nrm = self.slots[label][1]
        for f, (axis, sign) in FACES.items():
            if nrm[axis] == sign:
                return f
        raise AssertionError

    def visible(self, e) -> str:
        return "".join(self.colour(x) for x in e)

    def piece_kind(self, pos) -> str:
        k = sum(1 for c in pos if abs(c) == self.n - 1)
        return {3: "corner", 2: "edge", 1: "centre"}[k]

    def piece_permutation(self, e):
        """Map position -> home position of the piece occupying it; raises if stickers of
        one slot-group come from different pieces (illegal reassembly)."""
        res = {}
        for pos, sl in self.piece_slots.items():
            homes = {self.slots[e[i]][0] for i in sl}
            if len(homes) != 1:
                raise AssertionError(f"piece at {pos} is torn: {homes}")
            res[pos] = homes.pop()
        return res

    @staticmethod
    def perm_parity(mapping) -> int:
        seen, par = set(), 0
        for s in mapping:
            if s in seen:
                continue
            ln, x = 0, s
            while x not in seen:
                seen.add(x)
                x = mapping[x]
                ln += 1
            par ^= (ln - 1) & 1
        return par

    def corner_ordered_normals(self, pos):
        """Normals of a corner position, y-normal first, then cyclic order with det=+1."""
        ny = unit(1, 1 if pos[1] > 0 else -1)
        nx = unit(0, 1 if pos[0] > 0 else -1)
        nz = unit(2, 1 if pos[2] > 0 else -1)
        det = lambda a, b, c: (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                               + a[2] * (b[0] * c[1] - b[1] * c[0]))
        return [ny, nx, nz] if det(ny, nx, nz) == 1 else [ny, nz, nx]

    def invariants(self, e):
        """Corner/edge/centre permutation parities (by kind) and corner twist sum mod 3.
        For N=4 'edge' means the 24 wings."""
        pp = self.piece_permutation(e)
        out = {}
        for kind in ("corner", "edge", "centre"):
            m = {p: h for p, h in pp.items() if self.piece_kind(p) == kind}
            if m:
                out[kind + "_parity"] = self.perm_parity(m)
        tw = 0
        for pos, sl in self.piece_slots.items():
            if self.piece_kind(pos) != "corner":
                continue
            ny = unit(1, 1 if pos[1] > 0 else -1)
            j = self.index[(pos, ny)]
            home_pos, home_n = self.slots[e[j]]
            tw += self.corner_ordered_normals(home_pos).index(home_n)
        out["twist_mod3"] = tw % 3
        return out


def order(c: Cube, e, key=lambda x: x, limit=100000):
    x, k = e, 1
    target = key(c.identity)
    while key(x) != target:
        x = c.mul(x, e)
        k += 1
        if k > limit:
            raise RuntimeError("order limit")
    return k


# ----- the 27-generator OBTM gauge alphabet (Section 5.1) -----------------------
GAUGE_AXES = [("R", "L", "Rw"), ("U", "D", "Uw"), ("F", "B", "Fw")]


def gauge_syllables():
    """All 189 syllables: (axis, (e_plus, e_minus, e_wide)) with exponents in Z4, not all 0.
    Cost = number of nonzero exponents.  Ordered deterministically."""
    out = []
    for a in range(3):
        for ex in product(range(4), repeat=3):
            if any(ex):
                out.append((a, ex))
    out.sort(key=lambda s: (sum(1 for x in s[1] if x), s[0], s[1]))
    return out


def syllable_text(s) -> str:
    a, ex = s
    toks = []
    for name, k in zip(GAUGE_AXES[a], ex):
        if k:
            toks.append(name + {1: "", 2: "2", 3: "'"}[k])
    return " ".join(toks)
