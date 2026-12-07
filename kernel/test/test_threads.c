/* Fill over all pairs, OpenMP over rows: blocks bitwise equal to the serial fill for 1-4
   threads.  Mesh: flat plate, a plate folded 90 deg on its edge y = 0, a plate 0.05 above. */
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../peakmom.h"

#define N 3
#define NP (2 * N * N)
#define NT (3 * NP)
#define NB 90 /* doubles: zl, znl, zk, znk (4 x 9 complex), i4k, i4nk (2 x 9 real) */

static double v[NT][9];

static int pair(int i, int j, double *z) {
  peakmom_complex b[36];
  int st = peakmom_eval_tested_pair(v[i], v[j], 2.0, 0.1, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL,
                                    NULL, NULL, NULL, NULL,
                                    PEAKMOM_OP_L | PEAKMOM_OP_NL | PEAKMOM_OP_K | PEAKMOM_OP_NK, 0, b,
                                    b + 9, b + 18, b + 27, z + 72, z + 81);
  memcpy(z, b, sizeof b);
  return st != PEAKMOM_OK;
}

/* All pairs into z; threads 0: no parallel region. */
static int fill(int threads, double *z) {
  int i, bad = 0;
  if (threads) omp_set_num_threads(threads);
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : bad) if (threads)
  for (i = 0; i < NT; i++)
    for (int j = 0; j < NT; j++) bad += pair(i, j, z + (size_t)NB * (i * NT + j));
  return bad;
}

int main(void) {
  double *z0 = malloc(sizeof *z0 * NB * NT * NT), *z1 = malloc(sizeof *z1 * NB * NT * NT);
  int t, a, c, ok;
  for (t = 0; t < NP; t++) {
    const int dx[2][3] = {{0, 1, 1}, {0, 1, 0}}, dy[2][3] = {{0, 0, 1}, {0, 1, 1}};
    int q = t % (N * N), up = t >= N * N;
    for (a = 0; a < 3; a++) {
      double p[3] = {(double)(q / N + dx[up][a]) / N, (double)(q % N + dy[up][a]) / N, 0};
      for (c = 0; c < 3; c++) v[t][3 * a + c] = p[c];
      v[NP + t][3 * a] = p[0], v[NP + t][3 * a + 1] = 0, v[NP + t][3 * a + 2] = -p[1];
      v[2 * NP + t][3 * a] = p[0] + 0.03, v[2 * NP + t][3 * a + 1] = p[1], v[2 * NP + t][3 * a + 2] = 0.05;
    }
  }
  ok = z0 && z1 && fill(0, z0) == 0;
  for (t = 1; ok && t <= 4; t++) {
    memset(z1, 0xff, sizeof *z1 * NB * NT * NT);
    ok = fill(t, z1) == 0 && memcmp(z0, z1, sizeof *z0 * NB * NT * NT) == 0;
    printf("threads %d: %s\n", t, ok ? "bitwise equal" : "FAIL");
  }
  free(z0);
  free(z1);
  printf("test_threads: %s\n", ok ? "all checks passed" : "FAIL");
  return ok ? 0 : 1;
}
