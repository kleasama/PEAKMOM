/* Driver of cost_curved.py: one curved case through the C entry.
   TABLES mode p ops rot a b [n]: mode self | edge (a: 1 straight common edge) | vertex | far (a: shift) | near (a: gap, b: c) |
   point (a: distance, 100 points) | pw (a: k, 100 directions).  rot: 0 plain, 1 source, 2 both rotated.
   n > 0: least time of n calls [ms]. */
#define _POSIX_C_SOURCE 199309L
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "peakmom.h"
static const double H = 0.8660254037844386;
static void mids(double *x, const double *n, double h) {
  for (int l = 0; l < 3; l++) for (int j = 0; j < 3; j++)
    x[9 + 3*l + j] = (x[3*((l + 1) % 3) + j] + x[3*((l + 2) % 3) + j])/2 + h*n[j];
}
static void sheet(double *x, double sx, double sy, double z0, double c) {
  const double v[3][2] = {{0, 0}, {1, 0}, {0.5, 0.866}};
  for (int l = 0; l < 3; l++) for (int m = 0; m < 2; m++) {
    const double *a = v[m ? (l + 1) % 3 : l], *b = v[m ? (l + 2) % 3 : l];
    double u = (a[0] + b[0])/2 + sx, w = (a[1] + b[1])/2 + sy, *y = x + 9*m + 3*l;
    y[0] = u; y[1] = w; y[2] = c*(u*u + w*w) + z0;
  }
}
int main(int argc, char **argv) {
  const char *mode = argv[2];
  int p = atoi(argv[3]), ops = atoi(argv[4]), rot = atoi(argv[5]), nb = p*(p + 2), M = (p + 1)*(p + 2)/2, st = 0;
  double a = atof(argv[6]), b = atof(argv[7]), k = 2, xt[18] = {0, 0, 0, 1, 0, 0, 0.5, H, 0}, xs[18];
  int n = argc > 8 ? atoi(argv[8]) : 0;
  static double tab[2000], x[300], d[300], r[2][400];
  static peakmom_complex z[4][30000];
  double ez[3] = {0, 0, 1}, best = 1e9;
  FILE *f = fopen(argv[1], "r");
  if (!f) return 9;
  for (int i = 0; i < 3*nb*M; i++) if (fscanf(f, "%lf", tab + i) != 1) return 9;
  mids(xt, ez, 0.08*H);
  memcpy(xs, xt, sizeof xt);
  if (!strcmp(mode, "edge")) { double e[9] = {1, 0, 0, 0, 0, 0, 0.5, 0, H}, m[3] = {0, 1, 0};
    if (a > 0) xt[17] = 0;
    memcpy(xs, e, sizeof e); mids(xs, m, 0.08*H); memcpy(xs + 15, xt + 15, 24); }
  if (!strcmp(mode, "vertex")) { double e[9] = {0, 0, 0, -1, 0, 0, -0.5, -H, 0};
    memcpy(xs, e, sizeof e); mids(xs, ez, 0.08*H); }
  if (!strcmp(mode, "far")) for (int i = 0; i < 18; i++) xs[i] += a*(i % 3 == 0 ? 1 : i % 3 == 1 ? 0.12 : 0.16);
  if (!strcmp(mode, "near")) { sheet(xt, 0, 0, 0, b); sheet(xs, 0.3, 0.2, a, b); }
  if (!strcmp(mode, "pw")) k = a;
  for (int i = 0; i < 100; i++) {
    double t = 0.0628*(i + 1), u[3] = {cos(t), sin(t), 0.3*sin(3*t)}, c[3] = {0.5, 0.3, 0};
    double w[3] = {cos(t)*sin(1 + t), sin(t)*sin(1 + t), cos(1 + t)};
    for (int j = 0; j < 3; j++) { x[3*i + j] = c[j] + a*u[j]; d[3*i + j] = w[j]; }
  }
  int F[2] = {p == 1 ? PEAKMOM_RWG : PEAKMOM_TABLES, p == 1 ? PEAKMOM_NXRWG : PEAKMOM_NXTABLES};
  const double *fh = p == 1 ? NULL : tab, *dh = p == 1 ? NULL : tab + 2*nb*M;
  for (int i = 0; i < (n ? n : 1); i++) {
    struct timespec s, e;
    clock_gettime(CLOCK_MONOTONIC, &s);
    if (!strcmp(mode, "point"))
      st = peakmom_eval_point_curved(xt, k, 0, F[rot > 0], p, nb, fh, dh, 100, x, 0, z[0], z[1], z[2], z[3]);
    else if (!strcmp(mode, "pw"))
      st = peakmom_eval_pw_curved(xt, k, 0, F[0], p, nb, fh, dh, rot > 0, 100, d, 0, z[0]);
    else
      st = peakmom_eval_tested_pair_curved(xt, xs, k, 0, F[rot > 1], F[rot > 0], p, nb, nb, fh, dh, fh, dh, ops, 0, z[0],
                                           ops & 2 ? z[1] : NULL, ops & 4 ? z[2] : NULL, ops & 8 ? z[3] : NULL,
                                           r[0], r[1]);
    clock_gettime(CLOCK_MONOTONIC, &e);
    double t = (e.tv_sec - s.tv_sec)*1e3 + (e.tv_nsec - s.tv_nsec)*1e-6;
    if (t < best) best = t;
  }
  if (n) printf("%.4f\n", best); else printf("status %d %.6e\n", st, creal(z[0][0]));
  return st;
}
