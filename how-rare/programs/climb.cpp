// climb.cpp - how likely are long collision chains among n equal hard balls thrown together at random?
//
// A throw: n balls of diameter 1 in DIM dimensions, no walls. The centres are uniform in a ball of radius R - 1/2,
// without overlap, with R such that the n balls fill the given share of a ball of radius R. All velocity
// components are independent standard normal numbers. N(throw) = all collisions, after the throw and before it.
//
// The program estimates P(N >= k) for k = 1, 2, 3, ... by climbing (sequential Monte Carlo, "subset simulation"):
// keep the best throws, copy them, move the copies about inside the set of throws that are at least as good, repeat.
// P(N >= k) is the product of the shares that were kept on the way.
//
// build: g++ -O3 -march=native -DDIM=2 -o climb2 climb.cpp      (DIM = 2, 3 or 4)
// run:   ./climb2 n share throws K seed [relatives] [sweeps] [samples.txt]
//        stops after reaching K collisions; relatives = share of moves along differences of relatives (0 turns them off)
//        for the same seed the output does not depend on the speed of the computer
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <random>
#include <vector>
#include <algorithm>
#include <map>
#include "dyn.h"   // run(): counts the collisions of a throw in one direction of time; apart(); flow()
using namespace std;

static mt19937_64 rng;
static uniform_real_distribution<double> uniform01(0, 1);
static normal_distribution<double> normal01;
static double U() { return uniform01(rng); }
static double G() { return normal01(rng); }

const int AGES = 24;             // how many stages back the ancestors of a throw are remembered
struct Throw {
  double a[NC];                  // ball i: place a[i*2*DIM + 0..DIM-1], velocity a[i*2*DIM + DIM..2*DIM-1]
  double score;                  // N + (a number between 0 and 1 that grows when one more collision is nearly hit)
  int count;                     // N
  int root;                      // number of the first throw this one descends from
  int anc[AGES];                 // anc[j] = place, right after the copying j stages ago, of the ancestor
};

static double Rc;                // radius of the ball that holds the centres at time 0
static double &place(double *a, int i, int k) { return a[i * 2 * DIM + k]; }
static double &veloc(double *a, int i, int k) { return a[i * 2 * DIM + DIM + k]; }

static bool inside(double *a) {
  for (int i = 0; i < N; i++) { double r = 0; for (int k = 0; k < DIM; k++) r += place(a, i, k) * place(a, i, k); if (r > Rc * Rc) return false; }
  return true;
}
static double energy(double *a) {
  double e = 0; for (int i = 0; i < N; i++) for (int k = 0; k < DIM; k++) e += veloc(a, i, k) * veloc(a, i, k);
  return e / 2;
}
static void setScore(Throw &p) {
  double gapF, gapB;             // smallest gap by which a further collision is missed, forwards and backwards
  p.count = run(p.a, 1, &gapF, 0) + run(p.a, -1, &gapB, 0);
  p.score = p.count + min(1 / (1 + min(gapF, gapB)), 1 - 1e-12);
}
static void randomThrow(Throw &p) {
  bool ok;
  do {                           // the whole set of places is drawn again if two balls overlap
    ok = true;
    for (int i = 0; i < N && ok; i++) {
      double r;
      do { r = 0; for (int k = 0; k < DIM; k++) { double z = Rc * (2 * U() - 1); place(p.a, i, k) = z; r += z * z; } } while (r > Rc * Rc);
      for (int j = 0; j < i; j++) {
        r = 0; for (int k = 0; k < DIM; k++) { double d = place(p.a, i, k) - place(p.a, j, k); r += d * d; }
        if (r < 1) { ok = false; break; }
      }
    }
  } while (!ok);
  for (int i = 0; i < N; i++) for (int k = 0; k < DIM; k++) veloc(p.a, i, k) = G();
  setScore(p);
}

int main(int argc, char **argv) {
  if (argc < 6) { fprintf(stderr, "climb n share throws K seed [relatives 0.3] [sweeps 10] [samples.txt]\n"); return 1; }
  N = atoi(argv[1]); double share = atof(argv[2]); int M = atoi(argv[3]), K = atoi(argv[4]); rng.seed(atoi(argv[5]));
  double pRel = argc > 6 ? atof(argv[6]) : 0.3; int sweeps = argc > 7 ? atoi(argv[7]) : 10; FILE *smp = argc > 8 ? fopen(argv[8], "w") : 0;
  const int NEAR = 4, FAR = 12; const double KEEP = 0.4; const int nc = N * 2 * DIM;
  Rc = 0.5 * pow(N / share, 1.0 / DIM) - 0.5;

  vector<Throw> a(M), b;
  for (int m = 0; m < M; m++) { randomThrow(a[m]); a[m].root = m; for (int j = 0; j < AGES; j++) a[m].anc[j] = m; }

  double level = -1, logP = 0;                 // log10 of the estimate of P(score >= level)
  double typical[3] = {0, 0, 0};               // log10 of the typical step of the last stage, for the three kinds of random line
  for (int stage = 1, lastNew = 0;; stage++) {
    // 1. the next level: 40 percent of the throws are above it, but never jump over a whole number
    vector<double> s(M); for (int m = 0; m < M; m++) s[m] = a[m].score;
    vector<double> q = s; int rank = (int)((1 - KEEP) * M); nth_element(q.begin(), q.begin() + rank, q.end());
    double next = q[rank], whole = floor(level < 0 ? 0 : level) + 1;
    if (next >= whole) next = whole;
    if (next <= level) { double mn = 1e9; for (double z : s) if (z > level && z < mn) mn = z; next = mn; if (mn > 1e8) break; }
    vector<int> keep; for (int m = 0; m < M; m++) if (a[m].score >= next) keep.push_back(m);
    if (keep.size() < 2) break;
    logP += log10((double)keep.size() / M); level = next;
    if (level == floor(level)) {               // a whole number k: this is the estimate of P(N >= k)
      map<int, int> fam; for (int m : keep) fam[a[m].root]++;
      double h = 0; for (auto &f : fam) h += pow((double)f.second / keep.size(), 2);
      printf("n=%d d=%d share=%g k=%d log10P=%.4f stage=%d roots=%d kept=%d spread=%.4f\n", N, DIM, share, (int)level, logP, stage, (int)fam.size(), (int)keep.size(), sqrt(h)); fflush(stdout);
      lastNew = stage;
      if (smp) { for (int j = 0; j < 60; j++) { Throw &p = a[keep[rng() % keep.size()]]; fprintf(smp, "%d", p.count); for (int k = 0; k < nc; k++) fprintf(smp, " %.17g", p.a[k]); fprintf(smp, "\n"); } fflush(smp); }
      if (level >= K) break;
    }
    if (stage - lastNew > 45) break;           // no new collision for 45 stages

    // 2. copy the kept throws until there are M again
    b.clear(); shuffle(keep.begin(), keep.end(), rng); for (int m = 0; m < M; m++) b.push_back(a[keep[m % keep.size()]]); a.swap(b);
    for (int m = 0; m < M; m++) { for (int j = AGES - 1; j > 0; j--) a[m].anc[j] = a[m].anc[j - 1]; a[m].anc[0] = m; }
    vector<vector<int>> family(M); for (int m = 0; m < M; m++) family[a[m].anc[FAR]].push_back(m);

    // 3. move every throw about inside {score >= level}. The law to keep is "random throw, given score >= level".
    double sum[3] = {0, 0, 0}, num[3] = {0, 0, 0};
    for (int sw = 0; sw < sweeps; sw++) for (int m = 0; m < M; m++) {
      Throw &p = a[m]; double u = U();
      if (u < 0.93) {                          // slice move along a line
        int kind; double e[NC]; memset(e, 0, sizeof e);
        if (u < pRel) {                        // direction: difference of two relatives (common ancestor 12 stages ago, not 4)
          kind = 3; auto &f = family[p.anc[FAR]]; if (f.size() < 4) continue;
          int x = f[rng() % f.size()], y = f[rng() % f.size()];
          if (a[x].anc[NEAR] == p.anc[NEAR] || a[y].anc[NEAR] == p.anc[NEAR] || x == y) continue;
          for (int k = 0; k < nc; k++) e[k] = a[x].a[k] - a[y].a[k];
        } else {                               // direction: random, in one ball's place, one ball's velocity, or everything
          kind = rng() % 3; int i = rng() % N;
          if (kind == 0) for (int k = 0; k < DIM; k++) place(e, i, k) = G();
          else if (kind == 1) for (int k = 0; k < DIM; k++) veloc(e, i, k) = G();
          else for (int k = 0; k < nc; k++) e[k] = G();
        }
        double width = kind == 3 ? pow(10, 1.2 - 1.6 * U()) : pow(10, min(1.0, typical[kind] + 3.5 + G()));
        double lo = -width * U(), hi = lo + width, Emax = energy(p.a) - log(1 - U());
        for (int it = 0; it < 70; it++) {      // shrink the window until a point inside the set is found
          double x = lo + (hi - lo) * U(); Throw z = p; for (int k = 0; k < nc; k++) z.a[k] += x * e[k];
          bool ok = inside(z.a) && apart(z.a) && energy(z.a) <= Emax;
          if (ok) { setScore(z); ok = z.score >= level; }
          if (ok) { p = z; if (kind < 3) { sum[kind] += log10(fabs(x) + 1e-300); num[kind]++; } break; }
          if (x < 0) lo = x; else hi = x;
          if (hi - lo < 1e-15) break;
        }
      } else if (u < 0.985) {                  // shift of time along the true motion
        double t = pow(10, 1 - 6 * U()) * (U() < .5 ? -1 : 1); Throw z = p; flow(z.a, t);
        if (!inside(z.a) || !apart(z.a)) continue;
        setScore(z); if (z.score >= level) p = z;
      } else {                                 // new overall speed
        Throw z = p; double v2 = 2 * energy(z.a), n2 = 0; for (int k = 0; k < N * DIM; k++) { double g = G(); n2 += g * g; }
        double f = sqrt(n2 / v2); for (int i = 0; i < N; i++) for (int k = 0; k < DIM; k++) veloc(z.a, i, k) *= f;
        setScore(z); if (z.score >= level) p = z;
      }
    }
    for (int t = 0; t < 3; t++) if (num[t] > 0) typical[t] = sum[t] / num[t];
  }
  printf("end\n");
}
