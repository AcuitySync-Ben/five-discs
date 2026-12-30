#!/usr/bin/env python3
"""Second check of the same shots, written in a different way.

Ball arithmetic from FLINT/Arb through python-flint.  Discs have radius 1 here
(all lengths doubled), times are absolute, each disc is stored as a straight
line p + v t, and a collision swaps the parts of the two velocities along the
measured line of centres.  Every pair is examined at every step, including the
pair that has just collided.

    pip install python-flint
    python3 verify_arb.py shots.json [BITS]
"""
import json
import sys
from fractions import Fraction
from itertools import combinations

from flint import arb, ctx, fmpq


def ball(q):
    return arb(fmpq(q.numerator, q.denominator))


def sure(x, what):
    """True if x > 0 for certain, False if x < 0 for certain, else stop."""
    if x > 0:
        return True
    if x < 0:
        return False
    raise ArithmeticError("cannot decide: " + what)


def one_way(lines):
    lines = [list(l) for l in lines]
    now, word, just = arb(0), [], None
    while True:
        best = []
        for i, j in combinations(range(len(lines)), 2):
            (px, py, vx, vy), (qx, qy, wx, wy) = lines[i], lines[j]
            X, Y, U, V = qx - px, qy - py, wx - vx, wy - vy
            # |(X + U t, Y + V t)|^2 = 4  :  A t^2 + 2 B t + C = 0
            A, B, C = U * U + V * V, X * U + Y * V, X * X + Y * Y - 4
            rate = A * now + B                 # half the rate of |centres|^2
            if (i, j) == just:
                if not sure(rate, "parting of %d%d" % (i, j)):
                    raise ArithmeticError("a pair stays stuck")
                continue
            if sure(rate, "rate of %d%d" % (i, j)):
                continue
            Q = B * B - A * C
            if not sure(Q, "touch of %d%d" % (i, j)):
                continue
            t = (-B - Q.sqrt()) / A
            if not sure(t - now, "time of %d%d" % (i, j)):
                raise ArithmeticError("overlap of %d%d" % (i, j))
            best.append((t, i, j))
        if not best:
            return word
        t, i, j = min(best, key=lambda z: z[0].mid())
        for s, a, b in best:
            if (a, b) != (i, j) and not sure(s - t, "order"):
                raise ArithmeticError("order")
        spots = [(l[0] + l[2] * t, l[1] + l[3] * t) for l in lines]
        nx, ny = spots[j][0] - spots[i][0], spots[j][1] - spots[i][1]
        size = (nx * nx + ny * ny).sqrt()
        nx, ny = nx / size, ny / size
        a = lines[i][2] * nx + lines[i][3] * ny
        b = lines[j][2] * nx + lines[j][3] * ny
        if not sure(a - b, "closing speed"):
            raise ArithmeticError("no closing speed")
        for k, change in ((i, b - a), (j, a - b)):
            vx, vy = lines[k][2] + change * nx, lines[k][3] + change * ny
            lines[k] = [spots[k][0] - vx * t, spots[k][1] - vy * t, vx, vy]
        now, just = t, (i, j)
        word.append("ABCDEFGHIJ"[i] + "ABCDEFGHIJ"[j])


def both_ways(texts):
    """Orders of the collisions before and after time 0."""
    rows = [[2 * Fraction(c) for c in r] for r in texts]
    for r, s in combinations(rows, 2):
        if not (r[0] - s[0]) ** 2 + (r[1] - s[1]) ** 2 > 4:
            raise ArithmeticError("discs touch or overlap at the start")
    ahead = one_way([[ball(c) for c in r] for r in rows])
    back = one_way([[ball(r[0]), ball(r[1]), ball(-r[2]), ball(-r[3])] for r in rows])
    return back[::-1], ahead


def count(texts, bits=400):
    ctx.prec = bits
    back, ahead = both_ways(texts)
    return len(back) + len(ahead)


def main():
    ctx.prec = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    with open(sys.argv[1]) as f:
        shots = json.load(f)
    for name, shot in shots.items():
        back, ahead = both_ways(shot["discs"])
        word = " ".join(back + ahead)
        if "word" in shot and shot["word"] != word:
            raise SystemExit(name + ": order of collisions differs from the file")
        print("%s: %d collisions proved (%d before time 0, %d after)\n   %s"
              % (name, len(back) + len(ahead), len(back), len(ahead), word))


if __name__ == "__main__":
    main()
