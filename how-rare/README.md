# How rare is a long chain of collisions?

A few equal hard balls fly through empty space with no walls and bounce off each other. Place them at random, give them random velocities, and count all their collisions, before and after that moment. Long chains of collisions are possible, but how likely are they? This folder holds the note [how-rare.pdf](how-rare.pdf), published as [hexagon:2612.13542v1](https://hexagonmath.org/2612.13542v1), the programs that measured it, and the output of every run.

All of this is measured, not proved. The only thing proved in the note is a small theorem about rows of balls.

## Folders

| Path | What it is |
|---|---|
| `how-rare.pdf`, `how-rare.tex` | the note |
| `programs/climb.cpp` | the main program, with `dyn.h` for the motion |
| `programs/smcs.cpp` | the earlier version of it, which made most of the older runs |
| `programs/brute.cpp` | plain counting of random throws |
| `programs/replay.cpp` | replays saved throws with twice as many digits |
| `programs/shape.cpp` | who meets whom, and how close a throw is to a row |
| `programs/rare4.cpp` | the second program, written separately |
| `programs/lad.cpp` | the third program, stopped before its values had settled |
| `run/` | the output of all runs, and the scripts that put them together |
| `run/all-runs.csv` | the values of all runs of the climbing program in one table |
| `run/old`, `run/new`, `run/set` | the main runs |
| `run/off`, `run/off2` | runs without moves along relatives |
| `run/second`, `run/third` | output of the second and the third program |
| `run/brute`, `run/quad` | plain counting, and the replay with more digits |
| `run/new/cut` | one run that a time limit cut off, made again with the same random numbers |
| `run/throws.tar.xz` | the saved throws |
| `tex/` | the text, and the script that puts the measured numbers into it |
| `forecasts-1.txt`, `forecasts-2.txt` | forecasts written before the runs, with outcomes |

A file such as `d2_n5_s0.1_M150000_m10_r41.txt` holds a run with 5 discs in 2 dimensions, filled share 0.1, 150,000 throws per level, 10 moves per copy and random seed 41. A line gives the count `k`, the logarithm of the probability of at least `k` collisions, and in `roots` the number of different first throws behind it.

## Do it yourself

You need g++ with quadmath, Python 3 with numpy, and pdflatex for the note.

```
bash programs/make.sh                      # builds all programs into run/
cd run
./climb2 5 0.1 150000 18 41 0.3 10 my.smp  # one run: 5 discs, about ten minutes
python3 ana.py                             # all values with errors
tar xf throws.tar.xz                       # the saved throws
bash quad.sh                               # replay them with more digits
bash ../tex/build.sh                       # all tables, figures and the note
```

The programs were built with `-march=native`. On another kind of processor the last digits of a run can come out differently, although the random numbers are the same.

## How this was made

Claude, an AI model made by Anthropic, wrote and ran the programs, made the forecasts, found the proof and wrote the note. Ben Marsh asked for it, has read the note and is responsible for it. No mathematician has checked it.

Questions and corrections are welcome as an [issue](https://github.com/AcuitySync-Ben/five-discs/issues).

The programs and data are under the MIT licence of this repository. The note is not covered by it.
