#include <float.h>

/* 1 when the x87 sum 1 + 2^-60 rounds to 1 (53-bit precision, round to nearest), 0 when it
   does not, -1 where long double is not the x87 type. */
int x87_rounds(void) {
#if (defined(__i386__) || defined(__x86_64__)) && LDBL_MANT_DIG == 64
  volatile long double u = 1;
  u += 0x1p-60L;
  return u == 1;
#else
  return -1;
#endif
}
