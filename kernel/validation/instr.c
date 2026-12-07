/* Driver of instr.py: one pair class n times (L|nK, RWG), the potentials at n points, the plane-wave moment
   for n directions, or a fill of a triangle list (every pair, one call each). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "peakmom.h"

static const double d = 1.2;

static void pair(const char *cls, double *T, double *S) {
  const double t[9] = {0, 0, 0, d, 0, 0, 0.3 * d, 0.8 * d, 0};
  int j;
  memcpy(T, t, sizeof t);
  if (!strcmp(cls, "self")) memcpy(S, t, sizeof t);
  else if (!strcmp(cls, "edge")) { double s[9] = {d, 0, 0, 0, 0, 0, 0.5 * d, -0.7 * d, 0.4 * d}; memcpy(S, s, sizeof s); }
  else if (!strcmp(cls, "vertex")) { double s[9] = {0, 0, 0, -0.9 * d, -0.2 * d, 0.3 * d, -0.4 * d, -0.9 * d, -0.2 * d}; memcpy(S, s, sizeof s); }
  else if (!strcmp(cls, "contact")) { double s[9] = {0.5 * d, 0, 0, 0.6 * d, -0.7 * d, 0.3 * d, 0.2 * d, -0.6 * d, -0.4 * d}; memcpy(S, s, sizeof s); }
  else if (!strcmp(cls, "piercing")) { double s[9] = {0.4 * d, 0.3 * d, -0.5 * d, 0.2 * d, 0.2 * d, 0.6 * d, 0.9 * d, -0.4 * d, 0.3 * d}; memcpy(S, s, sizeof s); }
  else if (!strcmp(cls, "overlap")) for (j = 0; j < 9; j++) S[j] = t[j] + d * (j % 3 == 0 ? 0.3 : j % 3 == 1 ? 0.1 : 0);
  else if (!strcmp(cls, "near")) for (j = 0; j < 9; j++) S[j] = t[j] + d * (j % 3 == 1 ? 0.05 : 0.1);
  else for (j = 0; j < 9; j++) S[j] = t[j] + d * (j % 3 == 0 ? 3 : j % 3 == 1 ? 0.4 : 0.7);
}

static int tested(const double *T, const double *S, double k, int order) {
  peakmom_complex zl[9], znk[9];
  double i4[9];
  return peakmom_eval_tested_pair(T, S, k, 0.0, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL, NULL, NULL, NULL,
                                  NULL, PEAKMOM_OP_L | PEAKMOM_OP_NK, order, zl, NULL, NULL, znk, NULL, i4);
}

int main(int argc, char **argv) {
  const char *cls = argc > 1 ? argv[1] : "self";
  int n = argc > 2 ? atoi(argv[2]) : 20, i, j, rc = 0;
  double kd = argc > 3 ? atof(argv[3]) : 2.4;
  int order = argc > 4 ? atoi(argv[4]) : 0;
  double T[9], S[9];
  if (!strcmp(cls, "fill")) {
    FILE *f = fopen(argv[2], "r");
    double *v;
    int nt;
    if (!f || fscanf(f, "%d", &nt) != 1) return 2;
    v = malloc(9 * nt * sizeof *v);
    for (i = 0; i < 9 * nt; i++) if (fscanf(f, "%lf", v + i) != 1) return 2;
    fclose(f);
    for (i = 0; i < nt && !rc; i++)
      for (j = 0; j < nt && !rc; j++) rc = tested(v + 9 * i, v + 9 * j, kd, order);
    printf("fill %d triangles: rc %d\n", nt, rc);
    return rc != PEAKMOM_OK;
  }
  pair(strcmp(cls, "point") && strcmp(cls, "pw") ? cls : "self", T, S);
  if (!strcmp(cls, "point")) {
    double *x = malloc(3 * n * sizeof *x);
    peakmom_complex *s = malloc(15 * n * sizeof *s);
    for (i = 0; i < 3 * n; i++) x[i] = (T[i % 3] + T[i % 3 + 3] + T[i % 3 + 6]) / 3 + (i % 3 == 2 ? 0.1 * d : 0);
    rc = peakmom_eval_point_moments(T, kd / d, 0.0, 1, n, x, order, s, s + 3 * n, s + 6 * n);
  } else if (!strcmp(cls, "pw")) {
    const double u[3] = {0.36, 0.48, 0.8};
    peakmom_complex m[3];
    for (i = 0; i < n && !rc; i++) rc = peakmom_eval_pw_moment(T, kd / d, 0.0, 1, u, order, m);
  } else
    for (i = 0; i < n && !rc; i++) rc = tested(T, S, kd / d, order);
  printf("%s x %d: rc %d\n", cls, n, rc);
  return rc != PEAKMOM_OK;
}
