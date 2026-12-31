# Five equal discs can collide twenty-one times

Five equal discs slide on a frictionless plane with no walls and bounce off each other. How many collisions can there be in all of time? This repository holds a start with exactly **21**, one with exactly 20 that needs only three decimals, and the programs that prove both counts.

Before this, the published counts for five were 18 in the plane and 19 in space (D. Duncan, [doi:10.5281/zenodo.24597215](https://doi.org/10.5281/zenodo.24597215)). Nothing here says that 21 is the maximum.

The note is [five-discs.pdf](five-discs.pdf).

A second note ([hexagon:2612.13542v1](https://hexagonmath.org/2612.13542v1)), with its programs and data, is in the folder [how-rare](how-rare): how likely is a long chain of collisions if the balls are thrown at random?

## Check the counts yourself

```
python3 verify_exact.py shots.json
```

It needs only Python 3 and should print 21, 20 and 33 "collisions proved" (the 33 is for six discs). On Windows, write `py` in place of `python3`. Add `--times` to see the time of every collision.

A second program does the same check in a different way:

```
pip install python-flint
python3 verify_arb.py shots.json
python3 test_checkers.py
```

The last line tests both programs and should print "all tests passed".

## Files

| File | What it is |
|---|---|
| `shots.json` | the starts: 21 and 20 collisions with five discs, 33 with six |
| `verify_exact.py` | the proof program |
| `verify_arb.py` | the second check |
| `test_checkers.py` | tests of both programs |
| `search/` | the search programs in C++, which the proof does not need |
| `five-discs.tex`, `five-discs.pdf` | the note |

To compile the search: `g++ -O3 -march=native -o hunt search/hunt.cpp`, then `./hunt 5 2700 1102`.

## How this was made

Claude, an AI model made by Anthropic, wrote the programs, found the starts and wrote the note. Ben Marsh asked for it, has read the note and is responsible for it. Daniel Duncan has run the start with 21 collisions through another checking program, with the same result.

Questions and corrections are welcome as an [issue](https://github.com/AcuitySync-Ben/five-discs/issues).

The programs and `shots.json` are under the MIT licence (see `LICENSE`). The note is not covered by it.
