/* Driver of instr.py: one pair class n times (L|nK, RWG) or a fill of a triangle list, one thread. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "peakmom.h"

static void pair(const char *cls, double *T, double *S) {
  const double d = 1.2, t[9] = {0, 0, 0, d, 0, 0, 0.3 * d, 0.8 * d, 0};
  int j;
  memcpy(T, t, sizeof t);
  if (!strcmp(cls, "self")) memcpy(S, t, sizeof t);
  else if (!strcmp(cls, "edge")) { double s[9] = {d, 0, 0, 0, 0, 0, 0.5 * d, -0.7 * d, 0.4 * d}; memcpy(S, s, sizeof s); }
  else if (!strcmp(cls, "vertex")) { double s[9] = {0, 0, 0, -0.9 * d, -0.2 * d, 0.3 * d, -0.4 * d, -0.9 * d, -0.2 * d}; memcpy(S, s, sizeof s); }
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
    return rc;
  }
  {
    double T[9], S[9], *vt = malloc(9 * n * sizeof *vt), *vs = malloc(9 * n * sizeof *vs), *est = malloc(n * sizeof *est);
    peakmom_complex *zl = malloc(9 * n * sizeof *zl), *znk = malloc(9 * n * sizeof *znk);
    double *i4 = malloc(9 * n * sizeof *i4);
    int *st = malloc(n * sizeof *st);
    pair(cls, T, S);
    for (i = 0; i < n; i++) { memcpy(vt + 9 * i, T, sizeof T); memcpy(vs + 9 * i, S, sizeof S); }
    rc = peakmom_eval_tested_pairs(n, vt, vs, kd / 1.2, 0.0, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL, NULL, NULL,
                                   NULL, NULL, PEAKMOM_OP_L | PEAKMOM_OP_NK, &o, zl, NULL, NULL, znk, NULL, i4, est, st);
    printf("%s x %d: rc %d, est %.2e, status %d\n", cls, n, rc, est[0], st[0]);
    return rc;
  }
}
