/* PEAKMOM tutorial: bistatic RCS of a 1 x 1 wavelength PEC plate, RWG Galerkin EFIE (e^{-iwt}).
   Build: cc plate.c $(pkg-config --cflags --libs peakmom) -lm -Wl,-rpath,<prefix>/lib
   [-fopenmp] (or CMakeLists.txt).
   Prints 3 lines; the first: sigma( 0 deg) =  10.2295 dB. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "peakmom.h"

#define N 8
#define NT (2 * N * N)
static const double PI = 3.14159265358979323846, ETA = 376.730313668;
static double verts[NT][9];           /* triangles: 3 vertices x 3 coordinates */
static int tri[NT][3], dof[NT][3], n; /* signed unknown +-(1..n) per half function, 0: rim */

/* Exit unless st is PEAKMOM_OK. */
static void check(int st) {
  static const char *name[] = {"OK", "NULL_ARGUMENT", "INVALID_ARGUMENT", "NONFINITE", "DEGENERATE"};
  if (st == PEAKMOM_OK) return;
  fprintf(stderr, "PEAKMOM_%s\n", name[st]);
  exit(1);
}

/* RWG half function f_a = l_a/(2A) (r - p_a) at vertex j: fk[c + 3*(j + 3*a)]. */
static void rwg(const double *v, double *fk) {
  double e1[3], e2[3], n[3], a2, l;
  int a, j, c;
  for (c = 0; c < 3; c++) {
    e1[c] = v[3 + c] - v[c];
    e2[c] = v[6 + c] - v[c];
  }
  n[0] = e1[1] * e2[2] - e1[2] * e2[1];
  n[1] = e1[2] * e2[0] - e1[0] * e2[2];
  n[2] = e1[0] * e2[1] - e1[1] * e2[0];
  a2 = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
  for (a = 0; a < 3; a++) {
    const double *p = v + 3 * ((a + 1) % 3), *q = v + 3 * ((a + 2) % 3);
    l = sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2]));
    for (j = 0; j < 3; j++)
      for (c = 0; c < 3; c++) fk[c + 3 * (j + 3 * a)] = l / a2 * (v[3 * j + c] - v[3 * a + c]);
  }
}

/* 5. Excitation: out = <f, u exp(ik d.r)> per unknown, from the plane-wave moments. */
static void tested_wave(const double *u, const double *d, double k, peakmom_complex *out) {
  double fk[27];
  peakmom_complex P[3];
  int t, a, j, c;
  for (a = 0; a < n; a++) out[a] = 0;
  for (t = 0; t < NT; t++) {
    rwg(verts[t], fk);
    check(peakmom_eval_pw_moments(verts[t], k, 0, 1, 1, d, 0, P));
    for (a = 0; a < 3; a++)
      for (j = 0; dof[t][a] && j < 3; j++)
        for (c = 0; c < 3; c++)
          out[abs(dof[t][a]) - 1] += (dof[t][a] > 0 ? 1 : -1) * u[c] * fk[c + 3 * (j + 3 * a)] * P[j];
  }
}

/* Solution of Z x = b in place of b by Gaussian elimination with partial pivoting. */
static void solve(peakmom_complex *Z, peakmom_complex *b) {
  peakmom_complex s;
  int i, j, r, piv;
  for (i = 0; i < n; i++) {
    for (piv = i, r = i + 1; r < n; r++)
      if (cabs(Z[r * n + i]) > cabs(Z[piv * n + i])) piv = r;
    for (j = 0; j < n; j++) {
      s = Z[i * n + j];
      Z[i * n + j] = Z[piv * n + j];
      Z[piv * n + j] = s;
    }
    s = b[i];
    b[i] = b[piv];
    b[piv] = s;
    for (r = i + 1; r < n; r++) {
      s = Z[r * n + i] / Z[i * n + i];
      for (j = i; j < n; j++) Z[r * n + j] -= s * Z[i * n + j];
      b[r] -= s * b[i];
    }
  }
  for (i = n - 1; i >= 0; i--) {
    for (j = i + 1; j < n; j++) b[i] -= Z[i * n + j] * b[j];
    b[i] /= Z[i * n + i];
  }
}

int main(void) {
  const double k = 2 * PI, xhat[3] = {1, 0, 0}, down[3] = {0, 0, -1};
  peakmom_complex(*zt)[9], *Z, *cur, *w;
  int t, s, a, b, c, i, deg;

  /* 1. Mesh: the caller's; the library sees each triangle as 3 x 3 vertex coordinates. */
  for (c = 0; c < N * N; c++) {
    int i0 = c / N * (N + 1) + c % N, lo[3] = {i0, i0 + 1, i0 + N + 2};
    int up[3] = {i0, i0 + N + 2, i0 + N + 1};
    for (a = 0; a < 3; a++) {
      tri[c][a] = lo[a];
      tri[N * N + c][a] = up[a];
    }
  }
  for (t = 0; t < NT; t++)
    for (a = 0; a < 3; a++) {
      verts[t][3 * a] = (double)(tri[t][a] % (N + 1)) / N;
      verts[t][3 * a + 1] = (double)(tri[t][a] / (N + 1)) / N;
    }

  /* 2. RWG unknowns: the two half functions of an interior edge, signed + and -. */
  for (t = 0; t < NT; t++)
    for (a = 0; a < 3; a++)
      for (s = 0; s < t; s++)
        for (b = 0; b < 3; b++)
          if (tri[s][(b + 1) % 3] == tri[t][(a + 2) % 3] &&
              tri[s][(b + 2) % 3] == tri[t][(a + 1) % 3]) {
            dof[s][b] = ++n;
            dof[t][a] = -n;
          }

  /* 3-4. Row t of pair blocks zt[s][a + 3*b] of the half functions (OpenMP over s), added into
     Z = eta T L T^T (serial); solve Z I = V.  Memory: Z and one row of blocks. */
  zt = malloc(sizeof *zt * NT);
  Z = calloc((size_t)n * n, sizeof *Z);
  cur = malloc(sizeof *cur * n);
  w = malloc(sizeof *w * n);
  for (t = 0; t < NT; t++) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (s = 0; s < NT; s++)
      check(peakmom_rwg_pair(verts[t], verts[s], k, 0,        /* test, source, k = k + 0i */
                             PEAKMOM_OP_L, 0,                 /* operator L, default order */
                             zt[s], NULL, NULL, NULL,         /* L; no nL, K, nK */
                             NULL, NULL));                    /* no identity terms */
    for (s = 0; s < NT; s++)
      for (b = 0; b < 3; b++)
        for (a = 0; a < 3; a++)
          if (dof[t][a] && dof[s][b])
            Z[(abs(dof[t][a]) - 1) * n + abs(dof[s][b]) - 1] +=
                ((dof[t][a] > 0) == (dof[s][b] > 0) ? ETA : -ETA) * zt[s][a + 3 * b];
  }
  free(zt);
  tested_wave(xhat, down, k, cur);
  solve(Z, cur);

  /* 6. RCS: far field from the step-5 moments at d = -r; sigma/lambda^2 of E_theta, phi = 0. */
  for (deg = 0; deg <= 60; deg += 30) {
    double th = deg * PI / 180, that[3] = {cos(th), 0, -sin(th)}, mr[3] = {-sin(th), 0, -cos(th)};
    peakmom_complex far = 0;
    tested_wave(that, mr, k, w);
    for (i = 0; i < n; i++) far += cur[i] * w[i];
    printf("sigma(%2d deg) = %8.4f dB\n", deg,
           10 * log10(4 * PI * pow(cabs(far) * k * ETA / (4 * PI), 2)));
  }
  return 0;
}
