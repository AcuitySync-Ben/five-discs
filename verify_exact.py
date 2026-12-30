#!/usr/bin/env python3
"""Interval replay of equal hard discs of diameter 1 in the plane.

Standard library only.  Every number is an interval [lo, hi] / 10**DIGITS with
integer end points.  Sums are exact; products, quotients and square roots are
rounded outwards.  Starting data are decimal strings and are therefore exact.

A run counts as a proof only if every comparison is decided by the intervals.
If one cannot be decided the program stops with an error.

    python3 verify_exact.py shots.json              the counts and the orders
    python3 verify_exact.py shots.json --times      also times and speeds
    python3 verify_exact.py shots.json --only twenty-one --box 26
        prove the same collisions in the same order for every start whose
        numbers all lie within 10**-26 of the printed ones
    python3 verify_exact.py shots.json --digits 90  work with more digits
"""
import argparse
import json
import re
import sys
from fractions import Fraction
from itertools import combinations
from math import isqrt

DIGITS = 60
ONE = 10 ** DIGITS


class Undecided(Exception):
    pass


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, o):
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __mul__(self, o):
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(p) // ONE, -(-max(p) // ONE))

    def square(self):
        a, b = abs(self.lo), abs(self.hi)
        top = max(a, b) ** 2
        low = 0 if self.lo <= 0 <= self.hi else min(a, b) ** 2
        return Iv(low // ONE, -(-top // ONE))

    def over(self, o):
        """Quotient of two positive intervals."""
        if self.lo <= 0 or o.lo <= 0:
            raise Undecided("quotient needs positive intervals")
        return Iv(self.lo * ONE // o.hi, -(-self.hi * ONE // o.lo))

    def root(self):
        if self.lo < 0:
            raise Undecided("root of an interval that reaches below zero")
        r = isqrt(self.hi * ONE)
        return Iv(isqrt(self.lo * ONE), r if r * r == self.hi * ONE else r + 1)

    def middle(self):
        return float(Fraction(self.lo + self.hi, 2 * ONE))


def exact(text, wide=0):
    """Decimal string to an interval of half width wide (in the last unit)."""
    m = re.fullmatch(r"([+-]?)(\d+)(?:\.(\d*))?", text)
    if not m or len(m[3] or "") > DIGITS:
        raise ValueError("bad number " + text)
    frac = m[3] or ""
    v = int(m[2] + frac) * 10 ** (DIGITS - len(frac))
    if m[1] == "-":
        v = -v
    return Iv(v - wide, v + wide)


def gap(p, q):
    """Squared distance of two centres minus one."""
    return (q[0] - p[0]).square() + (q[1] - p[1]).square() - Iv(ONE, ONE)


def replay(discs):
    """All collisions for time > 0 as (pair, time, closing speed)."""
    discs = [row[:] for row in discs]
    events, last, now = [], None, Iv(0, 0)
    while True:
        hits = []
        for i, j in combinations(range(len(discs)), 2):
            if (i, j) == last:
                # These two have just bounced off each other and nothing has
                # touched them since, so they are moving apart.
                continue
            dx, dy, du, dv = (discs[j][k] - discs[i][k] for k in range(4))
            b = dx * du + dy * dv
            if b.lo > 0:                        # moving apart
                continue
            if b.hi >= 0:
                raise Undecided("approach of %s after %d" % ((i, j), len(events)))
            a, g = du.square() + dv.square(), gap(discs[i], discs[j])
            q = b.square() - a * g
            if q.hi < 0:                        # they pass without touching
                continue
            if q.lo <= 0:
                raise Undecided("graze of %s after %d" % ((i, j), len(events)))
            # First root of a t^2 + 2 b t + g = 0, in the form that does not
            # subtract nearly equal numbers.
            hits.append((g.over(-b + q.root()), (i, j)))
        if not hits:
            return events
        hits.sort(key=lambda h: h[0].lo)
        t, (i, j) = hits[0]
        for s, other in hits[1:]:
            if not t.hi < s.lo:
                raise Undecided("order of %s and %s" % ((i, j), other))
        for row in discs:
            row[0] = row[0] + row[2] * t
            row[1] = row[1] + row[3] * t
        now = now + t
        # At the hit the line of centres has length exactly 1.
        nx, ny = (discs[j][k] - discs[i][k] for k in (0, 1))
        p = (discs[j][2] - discs[i][2]) * nx + (discs[j][3] - discs[i][3]) * ny
        if not p.hi < 0:
            raise Undecided("speed at hit %d" % (len(events) + 1))
        px, py = p * nx, p * ny
        discs[i][2], discs[i][3] = discs[i][2] + px, discs[i][3] + py
        discs[j][2], discs[j][3] = discs[j][2] - px, discs[j][3] - py
        last = (i, j)
        events.append(((i, j), now, -p))


def certify(rows, wide=0):
    """All collisions in order of time, and how many come before time 0."""
    discs = [[exact(c, wide) for c in row] for row in rows]
    for p, q in combinations(discs, 2):
        if not gap(p, q).lo > 0:
            raise Undecided("discs touch or overlap at the start")
    after = replay(discs)
    before = replay([[x, y, -u, -v] for x, y, u, v in discs])
    return [(e, -t, p) for e, t, p in reversed(before)] + after, len(before)


def name(pair):
    return "ABCDEFGHIJ"[pair[0]] + "ABCDEFGHIJ"[pair[1]]


def main():
    global DIGITS, ONE
    ap = argparse.ArgumentParser(description="Interval replay of hard discs")
    ap.add_argument("file")
    ap.add_argument("--digits", type=int, default=DIGITS)
    ap.add_argument("--box", type=int)
    ap.add_argument("--only", help="name of one start in the file")
    ap.add_argument("--times", action="store_true")
    o = ap.parse_args()
    DIGITS, ONE = o.digits, 10 ** o.digits
    if o.box is not None and not 0 < o.box <= DIGITS:
        ap.error("--box needs a number between 1 and the number of digits")
    if o.times and o.box is not None:
        ap.error("--times is for exact starts only")
    wide = 0 if o.box is None else 10 ** (DIGITS - o.box)
    with open(o.file) as f:
        shots = json.load(f)
    failed = False
    for key, shot in shots.items():
        if o.only and key != o.only:
            continue
        try:
            events, before = certify(shot["discs"], wide)
        except Undecided as why:
            print("%s: NOT PROVED at this setting (%s)" % (key, why))
            failed = True
            continue
        text = " ".join(name(e[0]) for e in events)
        if "word" in shot and shot["word"] != text:
            raise SystemExit(key + ": order of collisions differs from the file")
        print("%s: %d collisions proved (%d before time 0, %d after)%s"
              % (key, len(events), before, len(events) - before,
                 " for the whole box" if wide else ""))
        print("   " + text)
        if o.times:
            for k, (e, t, p) in enumerate(events, 1):
                print("   %2d %s  time %12.5g  speed %10.3g"
                      % (k, name(e), t.middle(), p.middle()))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
