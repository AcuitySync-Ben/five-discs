// shape.cpp - what do throws with exactly k collisions look like? args: n < samples (lines "k a[0] a[1] ...", as written by climb)
// prints for every throw: k, number of different pairs that collide, 1 if the graph of colliding pairs is a set of paths, off-line share
// off-line share: at the most compact moment, the root of the part of the squared spread that lies off the best line (0 = in a row)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <algorithm>
#include "dyn.h"
using namespace std;
int main(int, char **v) {
  N = atoi(v[1]); int nc = 2 * DIM * N, k;
  while (scanf("%d", &k) == 1) {
    double a[NC]; for (int i = 0; i < nc; i++) if (scanf("%lf", a + i) != 1) return 1;
    int hit[MX][MX] = {}, K = 0; double tmin = 0, tmax = 0;
    for (int dir = -1; dir <= 1; dir += 2) {
      int c = run(a, dir, 0, 1); K += c;
      for (int i = 0; i < c; i++) { hit[ev[i][0]][ev[i][1]] = hit[ev[i][1]][ev[i][0]] = 1; tmin = min(tmin, dir * evt[i]); tmax = max(tmax, dir * evt[i]); }
    }
    int pairs = 0, deg = 0, comp[MX], loop = 0; for (int i = 0; i < N; i++) comp[i] = i;
    for (int i = 0; i < N; i++) { int d = 0; for (int j = 0; j < N; j++) d += hit[i][j]; deg = max(deg, d); }
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) if (hit[i][j]) { pairs++; int x = comp[i], y = comp[j]; if (x == y) loop = 1; for (int q = 0; q < N; q++) if (comp[q] == x) comp[q] = y; }
    double m[NC];
    auto shape = [&](double T, double &I, double &off) {
      memcpy(m, a, sizeof m); if (T != 0) flow(m, T);
      double ce[DIM] = {}, S[DIM][DIM] = {};
      for (int i = 0; i < N; i++) for (int q = 0; q < DIM; q++) ce[q] += m[i * 2 * DIM + q] / N;
      for (int i = 0; i < N; i++) for (int q = 0; q < DIM; q++) for (int r = 0; r < DIM; r++) S[q][r] += (m[i * 2 * DIM + q] - ce[q]) * (m[i * 2 * DIM + r] - ce[r]) / N;
      I = 0; for (int q = 0; q < DIM; q++) I += S[q][q];
      double w[DIM], l = 0; for (int q = 0; q < DIM; q++) w[q] = 1 + 0.1 * q;
      for (int it = 0; it < 200; it++) { double z[DIM] = {}, n2 = 0; for (int q = 0; q < DIM; q++) { for (int r = 0; r < DIM; r++) z[q] += S[q][r] * w[r]; n2 += z[q] * z[q]; } l = sqrt(n2); for (int q = 0; q < DIM; q++) w[q] = z[q] / l; }
      off = sqrt(max(0.0, (I - l) / I));
    };
    double lo = tmin - 1, hi = tmax + 1, I1, I2, off;   // the squared spread has one minimum in time
    for (int it = 0; it < 60; it++) { double x = lo + (hi - lo) / 3, y = hi - (hi - lo) / 3; shape(x, I1, off); shape(y, I2, off); if (I1 < I2) hi = y; else lo = x; }
    shape((lo + hi) / 2, I1, off);
    printf("%d %d %d %.4f\n", K, pairs, deg <= 2 && !loop, off);
  }
}
