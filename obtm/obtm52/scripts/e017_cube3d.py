#!/usr/bin/env python3
"""E017 cube3d: a first-principles 4x4x4 (and 3x3x3) sticker model built only from 3D integer geometry.

No imports from src/geometry/geom.py, Byun's sigtab.bin or the r54 sources.

* Cubie centroids p in {-3,-1,1,3}^3 on the surface; a sticker is (p, n) with n a unit outward normal and
  p[axis(n)] = 3*sign(n).  This gives 96 stickers: 24 centre, 48 wing (24 wing cubies), 24 corner (8 corner cubies).
* Rotations and reflections are 3x3 integer matrices.  O_h = the 48 signed permutation matrices (24 with det = +1).
* A turn of the layers L (coordinates along an axis) by a matrix Q moves every sticker (p, n) with p[axis] in L to
  (Qp, Qn).  A symmetry S moves every sticker.
* Permutation convention (right action, as in the project): an element is a tuple E with E[j] = source slot of the
  sticker that ends in slot j; (a*b)[j] = a[b[j]]; state g followed by element m is g*m.
* Faces: x = R(+)/L(-), y = U(+)/D(-), z = F(+)/B(-).  A clockwise turn seen from the face with outward normal s*e_a is
  a rotation by -90 degrees about s*e_a (right-hand rule).
* BT fixed-frame moves: axis face A in {U, R, F}; block of layers numbered 1..4 from A (layer k at coordinate
  s*(5 - 2k)); power e in {1,2,3} clockwise quarter turns seen from A.  Name "A[layers]e", e.g. "U[23]2".
* 3x3x3 collapse (3x3x3 lattice {-2,0,2}): f(+-3) = +-2, f(+-1) = 0; a 4x4x4 sticker (p, n) maps to (f(p), n).
Usage: e017_cube3d.py <outdir>   (writes the cube3d tables, see export())"""
import itertools
import json
import os
import sys

AX = {"x": 0, "y": 1, "z": 2}
FACE = {"R": (0, 1), "L": (0, -1), "U": (1, 1), "D": (1, -1), "F": (2, 1), "B": (2, -1)}


def matmul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def apply(M, v):
    return tuple(sum(M[i][k] * v[k] for k in range(3)) for i in range(3))


def det(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def rot90(axis, sign):
    """+90 degrees (right-hand rule) about sign*e_axis."""
    M = [[0] * 3 for _ in range(3)]
    i, j = [k for k in range(3) if k != axis]          # cyclic pair (i, j) with e_i x e_j = e_axis
    if axis == 1:
        i, j = 2, 0
    M[axis][axis] = 1
    M[j][i], M[i][j] = sign, -sign                      # e_i -> sign*e_j, e_j -> -sign*e_i
    return tuple(map(tuple, M))


def power(M, e):
    R = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for _ in range(e):
        R = matmul(M, R)
    return R


class Cube:
    def __init__(self, n):
        h = n - 1
        self.n, self.coords = n, tuple(range(-h, n, 2))
        st = []
        for p in itertools.product(self.coords, repeat=3):
            for a in range(3):
                if abs(p[a]) == h:
                    nn = [0, 0, 0]
                    nn[a] = 1 if p[a] > 0 else -1
                    st.append((p, tuple(nn)))
        self.stickers = sorted(st)
        self.index = {s: i for i, s in enumerate(self.stickers)}
        self.size = len(self.stickers)
        self.identity = tuple(range(self.size))

    def element(self, M, select=lambda p: True):
        E = [0] * self.size
        for i, (p, nn) in enumerate(self.stickers):
            j = self.index[(apply(M, p), apply(M, nn))] if select(p) else i
            E[j] = i
        return tuple(E)

    def turn(self, axis, layers, Q):
        return self.element(Q, lambda p: p[axis] in layers)

    @staticmethod
    def mul(a, b):
        return tuple(a[x] for x in b)

    @staticmethod
    def inv(a):
        r = [0] * len(a)
        for i, x in enumerate(a):
            r[x] = i
        return tuple(r)

    def kind(self, i):
        return ["centre", "wing", "corner"][sum(abs(c) == self.n - 1 for c in self.stickers[i][0]) - 1]


C4, C3 = Cube(4), Cube(3)
BLOCKS = [(1,), (2,), (3,), (4,), (1, 2), (2, 3), (3, 4), (1, 2, 3), (2, 3, 4)]
REDUCED = [(1,), (2,), (3,), (4,), (1, 2), (2, 3)]


def bt_move(cube, face, layers, e):
    a, s = FACE[face]
    h = cube.n - 1
    coords = {s * (h - 2 * (k - 1)) for k in layers}
    return cube.turn(a, coords, power(rot90(a, -s), e))     # clockwise seen from the face = -90 about s*e_a


def bt_name(face, layers, e):
    return f"{face}[{''.join(map(str, layers))}]{e}"


BT81 = {bt_name(f, L, e): bt_move(C4, f, L, e) for f in "URF" for L in BLOCKS for e in (1, 2, 3)}
BT54 = [bt_name(f, L, e) for f in "URF" for L in REDUCED for e in (1, 2, 3)]
# H3_BT in the project's index order (E016), with their block names
H3 = [("U", "U[1]1"), ("U2", "U[1]2"), ("U'", "U[1]3"), ("F", "F[1]1"), ("F2", "F[1]2"), ("F'", "F[1]3"),
      ("D", "U[4]3"), ("D2", "U[4]2"), ("D'", "U[4]1"), ("B", "F[4]3"), ("B2", "F[4]2"), ("B'", "F[4]1"),
      ("R2", "R[1]2"), ("L2", "R[4]2"), ("Uw2", "U[12]2"), ("Rw2", "R[12]2"), ("Fw2", "F[12]2"), ("Dw2", "U[34]2"),
      ("Lw2", "R[34]2"), ("Bw2", "F[34]2"), ("u2", "U[2]2"), ("d2", "U[3]2"), ("f2", "F[2]2"), ("b2", "F[3]2"),
      ("r2", "R[2]2"), ("l2", "R[3]2"), ("M_U2", "U[23]2"), ("M_F2", "F[23]2"), ("M_R2", "R[23]2")]
OUTER18 = [(f + ["", "2", "'"][e - 1], f, e) for f in "URFDLB" for e in (1, 2, 3)]


def outer(cube, face, e):
    return bt_move(cube, face, (1,), e)


def symmetries():
    """The 48 signed permutation matrices, proper first, each group sorted by matrix."""
    out = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            out.append(tuple(tuple(signs[i] if perm[i] == j else 0 for j in range(3)) for i in range(3)))
    return sorted(out, key=lambda M: (det(M) < 0, M))


SYM48 = symmetries()
SYMEL = [C4.element(M) for M in SYM48]
D4H16 = [k for k, M in enumerate(SYM48) if abs(apply(M, (1, 0, 0))[0]) == 1]   # fix the R/L axis as a line


def rl_preserving(name):
    """MOVE2_BT: reduced moves that keep the R/L-face centre sticker set (the stage-2 alphabet)."""
    E = BT81[name]
    rl = {i for i, (p, nn) in enumerate(C4.stickers) if C4.kind(i) == "centre" and nn[0] != 0}
    return {E[j] for j in rl} == rl


MOVE2 = [m for m in BT54 if rl_preserving(m)]
COLLAPSE = [C3.index[(tuple(2 * ((c > 0) - (c < 0)) if abs(c) == 3 else 0 for c in p), nn)] for p, nn in C4.stickers]


def export(outdir):
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "stickers.tsv"), "w") as f:
        f.write("# idx kind px py pz nx ny nz collapse3\n")
        for i, (p, nn) in enumerate(C4.stickers):
            f.write(f"{i} {C4.kind(i)} {' '.join(map(str, p))} {' '.join(map(str, nn))} {COLLAPSE[i]}\n")
    h3n = {b: a for a, b in H3}
    with open(os.path.join(outdir, "moves81.tsv"), "w") as f:
        f.write("# name reduced54 move2 h3name source-array[96]  (E[j] = source slot of slot j)\n")
        for name, E in BT81.items():
            f.write(f"{name} {int(name in BT54)} {int(name in MOVE2)} {h3n.get(name, '-')} {' '.join(map(str, E))}\n")
    with open(os.path.join(outdir, "sym48.tsv"), "w") as f:
        f.write("# k det d4h matrix[9] source-array[96]\n")
        for k, (M, E) in enumerate(zip(SYM48, SYMEL)):
            f.write(f"{k} {det(M)} {int(k in D4H16)} {' '.join(str(x) for r in M for x in r)} {' '.join(map(str, E))}\n")
    with open(os.path.join(outdir, "h3_29.tsv"), "w") as f:
        f.write("# idx h3name btname source-array[96]   (E016 index order)\n")
        for k, (a, b) in enumerate(H3):
            f.write(f"{k} {a} {b} {' '.join(map(str, BT81[b]))}\n")
    with open(os.path.join(outdir, "cube3_outer18.tsv"), "w") as f:
        f.write("# name 3x3x3 source-array[54]; 3x3x3 stickers: idx px py pz nx ny nz\n")
        for nm, fc, e in OUTER18:
            f.write(f"M {nm} {' '.join(map(str, outer(C3, fc, e)))}\n")
        for i, (p, nn) in enumerate(C3.stickers):
            f.write(f"S {i} {' '.join(map(str, p))} {' '.join(map(str, nn))}\n")
    summary = {"stickers": C4.size, "centre": sum(C4.kind(i) == "centre" for i in range(96)),
               "wing": sum(C4.kind(i) == "wing" for i in range(96)), "corner": sum(C4.kind(i) == "corner" for i in range(96)),
               "bt81": len(BT81), "bt54": len(BT54), "move2": len(MOVE2), "h3": len(H3), "sym48": len(SYM48),
               "proper": sum(det(M) == 1 for M in SYM48), "d4h16": len(D4H16), "cube3_stickers": C3.size}
    json.dump(summary, open(os.path.join(outdir, "summary.json"), "w"), indent=1)
    return summary


if __name__ == "__main__":
    print(json.dumps(export(sys.argv[1])))
