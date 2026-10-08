/* Driver of instr.py: one pair class n times (L|nK, RWG), the potentials at n points or the plane-wave moments
   for n directions of a triangle, or a fill of a triangle list, one thread. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "peakmom.h"

static const double d = 1.2;

/* Exit code of a run: 0 when every result came back, status 5 included. */
static int code(int rc) { return rc != PEAKMOM_OK && rc != PEAKMOM_NOT_MET; }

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

int main(int argc, char **argv) {
  const char *cls = argc > 1 ? argv[1] : "self";
  int n = argc > 2 ? atoi(argv[2]) : 20, i, rc;
  double kd = argc > 3 ? atof(argv[3]) : 2.4, tol = argc > 4 ? atof(argv[4]) : 1e-6;
  peakmom_opts o;
  peakmom_opts_default(&o);
  o.tol = tol;
  o.threads = 1;
  if (!strcmp(cls, "fill")) {
    FILE *f = fopen(argv[2], "r");
    double *v;
    int nt, *st;
    peakmom_complex *zl, *znk;
    if (!f || fscanf(f, "%d", &nt) != 1) return 2;
    v = malloc(9 * nt * sizeof *v);
    for (i = 0; i < 9 * nt; i++) if (fscanf(f, "%lf", v + i) != 1) return 2;
    fclose(f);
    zl = malloc(9 * (size_t)nt * nt * sizeof *zl);
    znk = malloc(9 * (size_t)nt * nt * sizeof *znk);
    st = malloc((size_t)nt * nt * sizeof *st);
    rc = peakmom_eval_tested_blocks(nt, v, nt, v, kd, 0.0, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL, NULL,
                                    NULL, NULL, NULL, PEAKMOM_OP_L | PEAKMOM_OP_NK, 0, &o, zl, NULL, NULL, znk,
                                    NULL, malloc(9 * (size_t)nt * nt * sizeof(double)),
                                    malloc((size_t)nt * nt * sizeof(double)), st);
    for (i = 0, n = 0; i < nt * nt; i++) n += st[i] == PEAKMOM_NOT_MET;
    printf("fill %d triangles: rc %d, %d not met\n", nt, rc, n);
    return code(rc);
  }
  if (!strcmp(cls, "point") || !strcmp(cls, "pw")) {
    const int pt = !strcmp(cls, "point");
    const double u[3] = {0.36, 0.48, 0.8};
    double T[9], S[9], y[3], est, *x = malloc(3 * n * sizeof *x);
    peakmom_complex *s = malloc(15 * n * sizeof *s);
    pair("self", T, S);
    for (i = 0; i < 3; i++) y[i] = (T[i] + T[i + 3] + T[i + 6]) / 3 + (i == 2 ? 0.1 * d : 0);
    for (i = 0; i < n; i++) memcpy(x + 3 * i, pt ? y : u, sizeof y);
    rc = pt ? peakmom_eval_point_moments(T, kd / d, 0.0, 1, n, x, &o, s, s + 3 * n, s + 6 * n, &est)
            : peakmom_eval_pw_moments(T, kd / d, 0.0, 1, n, x, &o, s, &est);
    printf("%s x %d: rc %d, est %.2e\n", cls, n, rc, est);
    return code(rc);
  }
  {
    double T[9], S[9], *vt = malloc(9 * n * sizeof *vt), *vs = malloc(9 * n * sizeof *vs), *est = malloc(n * sizeof *est);
    peakmom_complex *zl = malloc(9 * n * sizeof *zl), *znk = malloc(9 * n * sizeof *znk);
    double *i4 = malloc(9 * n * sizeof *i4);
    int *st = malloc(n * sizeof *st);
    pair(cls, T, S);
    for (i = 0; i < n; i++) { memcpy(vt + 9 * i, T, sizeof T); memcpy(vs + 9 * i, S, sizeof S); }
    rc = peakmom_eval_tested_pairs(n, vt, vs, kd / d, 0.0, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL, NULL, NULL,
                                   NULL, NULL, PEAKMOM_OP_L | PEAKMOM_OP_NK, &o, zl, NULL, NULL, znk, NULL, i4, est, st);
    printf("%s x %d: rc %d, est %.2e, status %d\n", cls, n, rc, est[0], st[0]);
    return code(rc);
  }
}
