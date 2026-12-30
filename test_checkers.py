#!/usr/bin/env python3
"""Tests for verify_exact.py and verify_arb.py.

    python3 test_checkers.py

A right answer on the three starts in shots.json does not show that the
rounding and the checks are right, so they are tested here on their own:
  1. every interval operation against exact fractions,
  2. motions whose number of collisions is known,
  3. starts that must be refused: grazing, two collisions at the same moment,
     discs that touch or overlap at the start.
verify_arb.py is tested only if python-flint is installed.
"""
import random
from fractions import Fraction as F
from math import isqrt

import verify_exact as V

try:
    import verify_arb as A
except ImportError:
    A = None


def operations(rounds=20000):
    """Low precision makes any rounding in the wrong direction show up."""
    rnd = random.Random(1)
    keep = V.DIGITS, V.ONE
    for digits in (1, 2, 3):
        V.DIGITS, V.ONE = digits, 10 ** digits
        u = V.ONE
        for _ in range(rounds):
            a, b = sorted(rnd.randint(-300, 300) for _ in range(2))
            c, d = sorted(rnd.randint(-300, 300) for _ in range(2))
            x, y = V.Iv(a, b), V.Iv(c, d)
            # points inside the two intervals, the ends included
            for s, t in ((a, c), (a, d), (b, c), (b, d),
                         (rnd.randint(a, b), rnd.randint(c, d))):
                p, q = F(s, u), F(t, u)
                pairs = [(x + y, p + q), (x - y, p - q), (-x, -p),
                         (x * y, p * q), (x.square(), p * p)]
                if a > 0 and c > 0:
                    pairs.append((x.over(y), p / q))
                for iv, true in pairs:
                    assert F(iv.lo, u) <= true <= F(iv.hi, u)
                if a >= 0:
                    r = x.root()
                    assert F(r.lo, u) ** 2 <= p <= F(r.hi, u) ** 2
            if a < 0 < b:
                assert x.square().lo == 0
    V.DIGITS, V.ONE = keep


def count(rows):
    """Number of collisions by verify_exact.py, checked by verify_arb.py."""
    n = len(V.certify(rows)[0])
    if A:
        assert n == A.count(rows)
    return n


def refused(rows):
    try:
        V.certify(rows)
    except V.Undecided:
        pass
    else:
        raise AssertionError("verify_exact.py accepted a start it should refuse")
    if A:
        try:
            A.count(rows)
        except ArithmeticError:
            pass
        else:
            raise AssertionError("verify_arb.py accepted a start it should refuse")


def known():
    # two discs: a head-on hit, an offset hit, a clear miss, moving apart
    # (before time 0 they met once), and a miss by a hair
    assert count([["0", "0", "1", "0"], ["3", "0", "0", "0"]]) == 1
    assert count([["0", "0", "1", "0"], ["3", "0.9", "0", "0"]]) == 1
    assert count([["0", "0", "1", "0"], ["3", "1.1", "0", "0"]]) == 0
    assert count([["0", "0", "-1", "0"], ["3", "0", "0", "0"]]) == 1
    assert count([["0", "0", "1", "0"], ["3", "1.00000000000001", "0", "0"]]) == 0
    assert count([["0", "0", "1", "0"], ["3", "0.99999999999999", "0", "0"]]) == 1
    # n discs on a line with all speeds different: every pair meets once
    rnd = random.Random(2)
    for n in range(2, 7):
        for _ in range(20):
            x, rows = 0, []
            for v in rnd.sample(range(-900, 900), n):
                x += 1000 + rnd.randint(1, 3000)
                rows.append(["%d.%03d" % divmod(x, 1000), "0",
                             "%s0.%03d" % ("-" if v < 0 else "", abs(v)), "0"])
            try:
                assert count(rows) == n * (n - 1) // 2
            except V.Undecided:
                pass        # three on one spot of the line at the same moment
    # three discs with four collisions, the largest number possible
    assert count(THREE) == 4


def bad():
    refused([["0", "0", "1", "0"], ["3", "1", "0", "0"]])               # graze
    refused([["0", "0", "0", "0"], ["1", "0", "1", "0"]])               # touch
    refused([["0", "0", "0", "0"], ["0.9", "0", "1", "0"]])             # overlap
    refused([["0", "0", "0", "0"], ["3", "0", "-1", "0"],
             ["-3", "0", "1", "0"]])                                    # tie
    refused([["0", "0", "1", "0"], ["3", "0", "-1", "0"],
             ["0", "9", "2", "3"], ["3", "9", "0", "3"]])     # tie of two pairs
    refused([["0", "0", "1", "0"], ["3", "0", "0", "0"],
             ["0", "9", "1", "0"], ["3", "9", "0", "0"]])     # equal velocities
    for text in ("--5", "+-5", "1e3", ".5", "nan", ""):
        try:
            V.exact(text)
        except ValueError:
            continue
        raise AssertionError("read a bad number: " + text)


THREE = [["-5.61", "-0.45", "8.15", "2.47"],
         ["-5.90", "-2.81", "4.35", "-7.55"],
         ["-4.78", "-1.39", "5.26", "3.19"]]

if __name__ == "__main__":
    operations()
    known()
    bad()
    print("all tests passed" + ("" if A else " (verify_arb.py not tested, "
                                "python-flint is missing)"))
