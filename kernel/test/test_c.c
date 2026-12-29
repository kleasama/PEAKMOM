/* A C caller of peakmom.h: version, a far RWG pair, a plane-wave moment, a null argument;
   peakmom_rwg_pair against the 23-argument entry. */
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "../peakmom.h"

/* Stops at the first failed check and prints it. */
#define CHECK(c) do { if (!(c)) { printf("test_c: line %d: FAIL %s\n", __LINE__, #c); return 1; } } while (0)

typedef struct { peakmom_complex z[4][9]; double i4[2][9]; } blocks_t;

/* peakmom_rwg_pair gives the status and the bits of the entry: each ops, all six outputs distinct. */
static int same_pair(const double *vt, const double *vs) {
  static const int order[] = {0, PEAKMOM_FAST, 7};
  int o, ops, ok = 1;
  for (o = 0; o < 3; o++)
    for (ops = 0; ops < 16; ops++) {  /* 0: refused by both */
      blocks_t a, b;
      int sa, sb;
      memset(&a, 0, sizeof a);
      memset(&b, 0, sizeof b);
      sa = peakmom_rwg_pair(vt, vs, 3.0, 0.4, ops, order[o], a.z[0], a.z[1], a.z[2], a.z[3], a.i4[0],
                            a.i4[1]);
      sb = peakmom_eval_tested_pair(vt, vs, 3.0, 0.4, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL,
                                    NULL, NULL, NULL, NULL, ops, order[o], b.z[0], b.z[1], b.z[2],
                                    b.z[3], b.i4[0], b.i4[1]);
      ok = ok && sa == sb && sa == (ops ? PEAKMOM_OK : PEAKMOM_INVALID_ARGUMENT) &&
           !memcmp(&a, &b, sizeof a);
    }
  return ok;
}

int main(void) {
  const double vt[9] = {0.1, -0.2, 0.3, 1.2, 0.1, 0.25, 0.35, 0.9, 0.6};
  const double vs[9] = {2.6, 1.1, -0.9, 3.4, 1.9, -1.0, 2.9, 1.2, -0.1};
  const double d[3] = {0.0, 0.6, 0.8};
  peakmom_complex zl[9], zk[9], q[3];
  double i4[9];
  int v[3], i;

  CHECK(peakmom_version(&v[0], &v[1], &v[2]) == PEAKMOM_OK && v[0] == 1 && v[1] == 1 && v[2] == 0);
  CHECK(peakmom_rwg_pair(vt, vs, 3.0, 0.0, PEAKMOM_OP_L | PEAKMOM_OP_K, 0, zl, NULL, zk, NULL, i4, NULL) ==
        PEAKMOM_OK);
  for (i = 0; i < 9; i++) CHECK(isfinite(creal(zl[i])) && isfinite(cimag(zk[i])) && i4[i] == 0.0);
  CHECK(peakmom_eval_pw_moments(vt, 3.0, 0.0, 1, 1, d, 0, q) == PEAKMOM_OK && isfinite(creal(q[0])));
  CHECK(peakmom_rwg_pair(vt, vs, 3.0, 0.0, PEAKMOM_OP_L, 0, NULL, NULL, NULL, NULL, NULL, NULL) ==
        PEAKMOM_NULL_ARGUMENT);
  CHECK(same_pair(vt, vs));  /* far */
  CHECK(same_pair(vt, vt));  /* self: identity terms not zero */
  printf("test_c: all checks passed\n");
  return 0;
}
