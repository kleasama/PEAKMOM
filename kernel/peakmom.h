/* C ABI of the peakmom library: conventions, layouts and status codes in ../docs/peakmom.tex. */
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

enum { PEAKMOM_OK = 0, PEAKMOM_NULL_ARGUMENT = 1, PEAKMOM_INVALID_ARGUMENT = 2,
       PEAKMOM_NONFINITE = 3, PEAKMOM_DEGENERATE = 4, PEAKMOM_NOT_MET = 5,
       PEAKMOM_OVERLAPPING = 6 };
enum { PEAKMOM_TABLES = 0, PEAKMOM_RWG = 1, PEAKMOM_NXRWG = 2 };
enum { PEAKMOM_PART_A = 1, PEAKMOM_PART_B = 2, PEAKMOM_PART_C = 4, PEAKMOM_PART_D = 8 };
enum { PEAKMOM_OP_L = 1, PEAKMOM_OP_NL = 2, PEAKMOM_OP_K = 4, PEAKMOM_OP_NK = 8 };

/* fixed_order: 0 adaptive; > 0 that order once, capped at the top rule of the path (far degree
   40, touching and near order 32), est = -1; -1 the a-priori order once, est = tol (a rounding
   floor or a near remainder above tol is still reported, with status 5), as 0 outside the
   calibrated routes and angles (no shared vertex below r_s 0.25, touching below 5 degrees, in
   contact beyond the shared vertices). */
typedef struct { double tol, far_ratio, snap; int fixed_order, threads; } peakmom_opts;

int peakmom_version(int *major, int *minor, int *patch);
int peakmom_cpu_v3(void);   /* 1: this library needs at most AVX2/FMA and the CPU has them */
int peakmom_cpu_v4(void);   /* 1: this library needs AVX-512 (x86-64-v4) and the CPU has it */
int peakmom_get_last_error(char *buf, int buflen);
int peakmom_opts_default(peakmom_opts *o);
int peakmom_basis_builtin(int family, const double *v9, int *p, int *nbf, double *fk /*3,3,3*/,
                          double *df /*3,3*/, double *dnxf /*3,3*/);
int peakmom_eval_moments_pair(const double *vt, const double *vs, double kre, double kim, int p,
                              int parts, const peakmom_opts *o, peakmom_complex *a /*M,M*/,
                              peakmom_complex *b /*M,M,3*/, peakmom_complex *c, peakmom_complex *d,
                              double *est);
int peakmom_eval_point_moments(const double *vs, double kre, double kim, int p, int npts,
                               const double *pts /*3,n*/, const peakmom_opts *o,
                               peakmom_complex *s /*M,n*/, peakmom_complex *sp /*M,n*/,
                               peakmom_complex *gs /*3,M,n*/, double *est);
int peakmom_eval_pw_moments(const double *vs, double kre, double kim, int p, int ndir,
                            const double *dirs /*3,n*/, const peakmom_opts *o,
                            peakmom_complex *pmom /*M,n*/, double *est);
int peakmom_eval_tested_pair(const double *vt, const double *vs, double kre, double kim, int fam_t,
                             int fam_s, int p, int nbf_t, int nbf_s, const double *fkt,
                             const double *dft, const double *dnxft, const double *fks,
                             const double *dfs, const double *dnxfs, int ops, const peakmom_opts *o,
                             peakmom_complex *zl, peakmom_complex *znl, peakmom_complex *zk,
                             peakmom_complex *znk, double *i4k, double *i4nk, double *est);
int peakmom_eval_tested_pairs(int npairs, const double *vt /*9,n*/, const double *vs /*9,n*/,
                              double kre, double kim, int fam_t, int fam_s, int p, int nbf_t,
                              int nbf_s, const double *fkt, const double *dft, const double *dnxft,
                              const double *fks, const double *dfs, const double *dnxfs, int ops,
                              const peakmom_opts *o, peakmom_complex *zl, peakmom_complex *znl,
                              peakmom_complex *zk, peakmom_complex *znk, double *i4k, double *i4nk,
                              double *est /*n*/, int *status /*n*/);
int peakmom_eval_tested_blocks(int nt, const double *vt /*9,nt*/, int ns, const double *vs /*9,ns*/,
                               double kre, double kim, int fam_t, int fam_s, int p, int nbf_t,
                               int nbf_s, const double *fkt /*..,nt*/, const double *dft,
                               const double *dnxft, const double *fks /*..,ns*/, const double *dfs,
                               const double *dnxfs, int ops, int sym, const peakmom_opts *o,
                               peakmom_complex *zl /*nbf_t,nbf_s,nt,ns*/, peakmom_complex *znl,
                               peakmom_complex *zk, peakmom_complex *znk, double *i4k, double *i4nk,
                               double *est /*nt,ns*/, int *status /*nt,ns*/);

#ifdef __cplusplus
}
#endif
#endif
