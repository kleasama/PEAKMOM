/* peakmom C ABI; conventions, layouts, status codes: ../docs/peakmom.tex. */
#ifndef PEAKMOM_H
#define PEAKMOM_H
#ifdef __cplusplus
#include <complex>
typedef std::complex<double> peakmom_complex;
extern "C" {
#else
#include <complex.h>
typedef double _Complex peakmom_complex;
#endif

/* Status: 0 ok, else invalid input; no result written. */
enum { PEAKMOM_OK = 0, PEAKMOM_NULL_ARGUMENT = 1, PEAKMOM_INVALID_ARGUMENT = 2,
       PEAKMOM_NONFINITE = 3, PEAKMOM_DEGENERATE = 4, PEAKMOM_OVERLAPPING = 6 };
enum { PEAKMOM_TABLES = 0, PEAKMOM_RWG = 1, PEAKMOM_NXRWG = 2 };
enum { PEAKMOM_OP_L = 1, PEAKMOM_OP_NL = 2, PEAKMOM_OP_K = 4, PEAKMOM_OP_NK = 8 };

/* order: 0 default orders; 1..64 that order on every route (capped per route). */
int peakmom_version(int *major, int *minor, int *patch);
int peakmom_cpu_v3(void);   /* 1: library ISA <= AVX2/FMA and CPU has it */
int peakmom_cpu_v4(void);   /* 1: library ISA AVX-512 (x86-64-v4) and CPU has it */

/* One tested pair: blocks (nbf_t, nbf_s); tables fk (3, m, nbf), df, dnxf (m, nbf),
   m = (p + 1)(p + 2)/2, NULL for RWG, NXRWG. */
int peakmom_eval_tested_pair(const double *vt, const double *vs, double kre, double kim,
                             int fam_t, int fam_s, int p, int nbf_t, int nbf_s,
                             const double *fkt, const double *dft, const double *dnxft,
                             const double *fks, const double *dfs, const double *dnxfs,
                             int ops, int order, peakmom_complex *zl, peakmom_complex *znl,
                             peakmom_complex *zk, peakmom_complex *znk, double *i4k,
                             double *i4nk);
/* Field points of one source triangle: s, sp (m, npts), gs (3, m, npts). */
int peakmom_eval_point_moments(const double *vs, double kre, double kim, int p, int npts,
                               const double *pts /*3,npts*/, int order, peakmom_complex *s,
                               peakmom_complex *sp, peakmom_complex *gs);
/* Plane-wave moment of one test triangle, unit direction dir: pmom (m). */
int peakmom_eval_pw_moment(const double *vs, double kre, double kim, int p,
                           const double *dir /*3*/, int order, peakmom_complex *pmom);

#ifdef __cplusplus
}
#endif
#endif
