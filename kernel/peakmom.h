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
       PEAKMOM_NONFINITE = 3, PEAKMOM_DEGENERATE = 4 };
enum { PEAKMOM_TABLES = 0, PEAKMOM_RWG = 1, PEAKMOM_NXRWG = 2, PEAKMOM_NXTABLES = 3 };
enum { PEAKMOM_OP_L = 1, PEAKMOM_OP_NL = 2, PEAKMOM_OP_K = 4, PEAKMOM_OP_NK = 8 };

/* order: 0 default orders; > 0 that order on every route but the flat near remainder
   (pair 1..32; point, plane wave 1..64; curved 1..64, near outer and remainder capped
   at 32);
   PEAKMOM_FAST fast preset (tested pair; point, plane wave: default). */
enum { PEAKMOM_FAST = -1 };
int peakmom_version(int *major, int *minor, int *patch);

/* One tested pair: blocks (nbf_t, nbf_s); tables fk (3, m, nbf), df, dnxf (m, nbf),
   m = (p + 1)(p + 2)/2, NULL for RWG, NXRWG.  PEAKMOM_NXTABLES: the tables of f, the
   side is n x f.  Any family on either side. */
int peakmom_eval_tested_pair(const double *vt, const double *vs, double kre, double kim,
                             int fam_t, int fam_s, int p, int nbf_t, int nbf_s,
                             const double *fkt, const double *dft, const double *dnxft,
                             const double *fks, const double *dfs, const double *dnxfs,
                             int ops, int order, peakmom_complex *zl, peakmom_complex *znl,
                             peakmom_complex *zk, peakmom_complex *znk, double *i4k,
                             double *i4nk);
/* Curved pair: nodes xt, xs (3, 6) = vertices, then the mid node of the edge opposite
   vertex l; reference tables fh (2, m, nbf), dh (m, nbf), NULL for RWG.  n x f on either
   side: PEAKMOM_NXRWG, or PEAKMOM_NXTABLES (tables fh of f; dh not used).
   PEAKMOM_INVALID_ARGUMENT also for a near pair too far for the curvature
   of the source triangle, for a near pair in contact (gap <= 1e-6 diameter), and for
   order 0 or -1 with |k| d > 16 (d: larger chord diameter; all curved entries). */
int peakmom_eval_tested_pair_curved(const double *xt, const double *xs, double kre,
                                    double kim, int fam_t, int fam_s, int p, int nbf_t,
                                    int nbf_s, const double *fht, const double *dht,
                                    const double *fhs, const double *dhs, int ops, int order,
                                    peakmom_complex *zl, peakmom_complex *znl,
                                    peakmom_complex *zk, peakmom_complex *znk, double *i4k,
                                    double *i4nk);
/* Curved source at field points off the surface: a = int g f dS, gphi = grad phi,
   c = curl a (3, nbf, npts); phi = int g div f dS (nbf, npts).  Family as the source of
   the curved pair (NXRWG, NXTABLES: n x f in place of f). */
int peakmom_eval_point_curved(const double *xs, double kre, double kim, int fam, int p,
                              int nbf, const double *fh, const double *dh, int npts,
                              const double *pts /*3,npts*/, int order, peakmom_complex *a,
                              peakmom_complex *phi, peakmom_complex *gphi,
                              peakmom_complex *c);
/* Curved plane-wave moments pmom (3, nbf, ndir) = int f exp(ik d.y) dS; rot 1: n x f.
   Curved entries, order 0 or -1: |k| d <= 16 (d: chord diameter), else
   PEAKMOM_INVALID_ARGUMENT; handbook tab:cv-range. */
int peakmom_eval_pw_curved(const double *x, double kre, double kim, int fam, int p, int nbf,
                           const double *fh, const double *dh, int rot, int ndir,
                           const double *dirs /*3,ndir*/, int order, peakmom_complex *pmom);
/* Field points of one source triangle: s, sp (m, npts), gs (3, m, npts). */
int peakmom_eval_point_moments(const double *vs, double kre, double kim, int p, int npts,
                               const double *pts /*3,npts*/, int order, peakmom_complex *s,
                               peakmom_complex *sp, peakmom_complex *gs);
/* Plane-wave moments of one test triangle, unit directions dirs: pmom (m, ndir). */
int peakmom_eval_pw_moments(const double *vs, double kre, double kim, int p, int ndir,
                            const double *dirs /*3,ndir*/, int order, peakmom_complex *pmom);

#ifdef __cplusplus
}
#endif
#endif
