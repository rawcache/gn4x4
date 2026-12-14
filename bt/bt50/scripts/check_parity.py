"""Two reduced positions that must be excluded from the solved stage-3 key."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import e017_cube3d as cube
import e017_cube3d_key as key


def check(word, flips, edges):
    state = cube.C4.identity
    for move in word.split():
        face = move[0]
        layers = (2,) if face.islower() else (1, 2) if 'w' in move else (1,)
        power = 3 if move.endswith("'") else 2 if move.endswith("2") else 1
        state = cube.C4.mul(state, cube.bt_move(cube.C4, face.upper(), layers, power))
    reduced = key.collapse(state)
    if reduced is None or not key.centres_literal(state):
        raise ValueError("Expected paired edges and solved centres")
    legal, details = key.legal3(reduced)
    if legal or details != dict(twist=0, flip=flips, cpar=0, epar=edges):
        raise ValueError((word, details))
    expected = None if flips else key.SOLVED[:-1] + (1,)
    if key.key(state) != expected or key.reduced_legal(state):
        raise ValueError("Parity case accepted or misclassified: " + word)


if __name__ == "__main__":
    if not key.reduced_legal(cube.C4.identity) or key.SOLVED[-1] != 0:
        raise ValueError("Solved control failed")
    check("r2 U2 r2 Uw2 r2 Uw2", 0, 1)
    check("r2 B2 U2 l U2 r' U2 r U2 F2 r F2 l' B2 r2", 1, 0)
    print("PASS: solved control, permutation parity, orientation parity")
