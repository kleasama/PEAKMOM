/* A C caller of peakmom.h: version, defaults, a far RWG pair and the null-argument contract. */
#include <math.h>
#include <stdio.h>
#include "../peakmom.h"

int main(void) {
  const double vt[9] = {0.1, -0.2, 0.3, 1.2, 0.1, 0.25, 0.35, 0.9, 0.6};
  const double vs[9] = {2.6, 1.1, -0.9, 3.4, 1.9, -1.0, 2.9, 1.2, -0.1};
  peakmom_complex zl[9], zk[9];
  double i4[9], est;
  peakmom_opts o;
  int v[3], i, ok;

  ok = peakmom_version(&v[0], &v[1], &v[2]) == PEAKMOM_OK && v[0] == 1;
  ok = ok && peakmom_cpu_v3() == 0;                   /* baseline objects: never AVX2 */
  ok = ok && peakmom_opts_default(&o) == PEAKMOM_OK && o.tol > 0 && o.threads == 0;
  o.tol = 1e-10;
  ok = ok && peakmom_eval_tested_pair(vt, vs, 3.0, 0.0, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL,
                                      NULL, NULL, NULL, NULL, PEAKMOM_OP_L | PEAKMOM_OP_K, &o, zl, NULL,
                                      zk, NULL, i4, NULL, &est) == PEAKMOM_OK && est <= o.tol;
  for (i = 0; i < 9; i++) ok = ok && isfinite(creal(zl[i])) && isfinite(cimag(zk[i])) && i4[i] == 0.0;
  ok = ok && peakmom_eval_tested_pair(vt, vs, 3.0, 0.0, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL,
                                      NULL, NULL, NULL, NULL, PEAKMOM_OP_L, &o, NULL, NULL, NULL, NULL,
                                      NULL, NULL, &est) == PEAKMOM_NULL_ARGUMENT &&
       peakmom_get_last_error(NULL, 0) > 0;
  printf("test_c: %s\n", ok ? "all checks passed" : "FAIL");
  return ok ? 0 : 1;
}
