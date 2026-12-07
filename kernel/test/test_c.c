/* A C caller of peakmom.h: version, a far RWG pair, a plane-wave moment, a null argument. */
#include <math.h>
#include <stdio.h>
#include "../peakmom.h"

int main(void) {
  const double vt[9] = {0.1, -0.2, 0.3, 1.2, 0.1, 0.25, 0.35, 0.9, 0.6};
  const double vs[9] = {2.6, 1.1, -0.9, 3.4, 1.9, -1.0, 2.9, 1.2, -0.1};
  const double d[3] = {0.0, 0.6, 0.8};
  peakmom_complex zl[9], zk[9], q[3];
  double i4[9];
  int v[3], i, ok;

  ok = peakmom_version(&v[0], &v[1], &v[2]) == PEAKMOM_OK && v[0] == 2;
  ok = ok && peakmom_cpu_v3() == 0;                   /* baseline objects: never AVX2 */
  ok = ok && peakmom_eval_tested_pair(vt, vs, 3.0, 0.0, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL,
                                      NULL, NULL, NULL, NULL, PEAKMOM_OP_L | PEAKMOM_OP_K, 0, zl, NULL,
                                      zk, NULL, i4, NULL) == PEAKMOM_OK;
  for (i = 0; i < 9; i++) ok = ok && isfinite(creal(zl[i])) && isfinite(cimag(zk[i])) && i4[i] == 0.0;
  ok = ok && peakmom_eval_pw_moment(vt, 3.0, 0.0, 1, d, 0, q) == PEAKMOM_OK && isfinite(creal(q[0]));
  ok = ok && peakmom_eval_tested_pair(vt, vs, 3.0, 0.0, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL,
                                      NULL, NULL, NULL, NULL, PEAKMOM_OP_L, 0, NULL, NULL, NULL, NULL,
                                      NULL, NULL) == PEAKMOM_NULL_ARGUMENT;
  printf("test_c: %s\n", ok ? "all checks passed" : "FAIL");
  return ok ? 0 : 1;
}
