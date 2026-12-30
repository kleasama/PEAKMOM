/* peakmom C ABI; handbook peakmom.pdf, chapters Overview (conventions), API, Use.
   Triangle: 9 doubles, v[3*i + c] = coordinate c of vertex i.  Arrays: column-major, x(i, j) = x[i + n*j].
   Time e^{-i w t}, g = e^{ikR}/(4 pi R); Im k > 0: loss.
   Entries keep no state: call them from any thread, one writer per output.  Stack of a thread:
   1 MB or more, else the process can end with no status.  Curved entries use the heap in a call.
   C needs C99 complex; MSVC: compile as C++. */
#ifndef PEAKMOM_H
#define PEAKMOM_H
#include <stddef.h>
#ifdef __cplusplus
#include <complex>
typedef std::complex<double> peakmom_complex;
extern "C" {
#else
#include <complex.h>
typedef double _Complex peakmom_complex;
#endif

/* Status: 0 ok, else no valid result.  Pair entries then write nothing; point and
   plane-wave entries can leave part of the outputs written (overflow, status 3).
   Input pointers (triangles, points, directions) are not checked for NULL. */
enum { PEAKMOM_OK = 0, PEAKMOM_NULL_ARGUMENT = 1, PEAKMOM_INVALID_ARGUMENT = 2,
       PEAKMOM_NONFINITE = 3, PEAKMOM_DEGENERATE = 4 };
enum { PEAKMOM_TABLES = 0, PEAKMOM_RWG = 1, PEAKMOM_NXRWG = 2, PEAKMOM_NXTABLES = 3 };
enum { PEAKMOM_OP_L = 1, PEAKMOM_OP_NL = 2, PEAKMOM_OP_K = 4, PEAKMOM_OP_NK = 8 };

/* order          pair                      point, plane wave
   0              default orders            default orders
   PEAKMOM_FAST   fast preset, |k| d < 4    as 0
   n              n = 1..32                 n = 1..64
   d: the larger triangle diameter; fast above |k| d = 4: as 0.  n holds on every route but the
   flat near remainder.  FAST and a small n are not within 1e-6: handbook sec:fast. */
enum { PEAKMOM_FAST = -1 };
int peakmom_version(int *major, int *minor, int *patch);

/* One tested pair, vt tested against vs; k = kre + i kim in 1/(unit of the coordinates).
   Block Z(a, b) of the half functions f_a of vt, f_b of vs: zl[a + nbf_t*b], size (nbf_t, nbf_s).
   L has no line term: <f, L f> is the sum over the halves of each RWG.  An output is NULL only if its bit
   is not in ops: L zl, NL znl, K zk and i4k, NK znk and i4nk.
   RWG, NXRWG: p = 1, nbf = 3, tables NULL.  TABLES: fk (3, m, nbf), df, dnxf (m, nbf),
   m = (p + 1)(p + 2)/2; NXTABLES: the same tables of f, the side is n x f.  Any family on either side.
   Not detected, result wrong: triangles that overlap or cross, T-junctions.  |k| d > 24: not tested
   to 1e-6 (handbook, table Limits). */
int peakmom_eval_tested_pair(const double *vt, const double *vs, double kre, double kim,
                             int fam_t, int fam_s, int p, int nbf_t, int nbf_s,
                             const double *fkt, const double *dft, const double *dnxft,
                             const double *fks, const double *dfs, const double *dnxfs,
                             int ops, int order, peakmom_complex *zl, peakmom_complex *znl,
                             peakmom_complex *zk, peakmom_complex *znk, double *i4k,
                             double *i4nk);
/* The same with RWG on both sides: blocks (3, 3).  In the header only, no library symbol. */
static inline int peakmom_rwg_pair(const double *vt, const double *vs, double kre, double kim,
                                   int ops, int order, peakmom_complex *zl, peakmom_complex *znl,
                                   peakmom_complex *zk, peakmom_complex *znk, double *i4k,
                                   double *i4nk) {
  return peakmom_eval_tested_pair(vt, vs, kre, kim, PEAKMOM_RWG, PEAKMOM_RWG, 1, 3, 3, NULL, NULL,
                                  NULL, NULL, NULL, NULL, ops, order, zl, znl, zk, znk, i4k, i4nk);
}
/* Curved pair: nodes xt, xs (3, 6) = vertices 1, 2, 3, then the mid nodes of the edges
   (2,3), (3,1), (1,2).  Gmsh, VTK order: pass their nodes 1 2 3 5 6 4; a wrong order is
   not detected.  Reference tables fh (2, m, nbf), dh (m, nbf), NULL for RWG.  n x f on either
   side: PEAKMOM_NXRWG, or PEAKMOM_NXTABLES (tables fh of f; dh not used).
   PEAKMOM_INVALID_ARGUMENT also for a near pair in contact (gap <= 1e-6 diameter) and for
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
   the curved pair (NXRWG, NXTABLES: n x f in place of f).  Point on the surface: NaN. */
int peakmom_eval_point_curved(const double *xs, double kre, double kim, int fam, int p,
                              int nbf, const double *fh, const double *dh, int npts,
                              const double *pts /*3,npts*/, int order, peakmom_complex *a,
                              peakmom_complex *phi, peakmom_complex *gphi,
                              peakmom_complex *c);
/* Curved plane-wave moments pmom (3, nbf, ndir) = int f exp(ik d.y) dS; rot 1: n x f
   (NXRWG, NXTABLES with rot 1: -f).  Unit directions, else PEAKMOM_INVALID_ARGUMENT.
   Curved entries, order 0 or -1: |k| d <= 16 (d: chord diameter), else
   PEAKMOM_INVALID_ARGUMENT; handbook tab:cv-range. */
int peakmom_eval_pw_curved(const double *x, double kre, double kim, int fam, int p, int nbf,
                           const double *fh, const double *dh, int rot, int ndir,
                           const double *dirs /*3,ndir*/, int order, peakmom_complex *pmom);
/* Field points of one source triangle: s, sp (m, npts), gs (3, m, npts), all required. */
int peakmom_eval_point_moments(const double *vs, double kre, double kim, int p, int npts,
                               const double *pts /*3,npts*/, int order, peakmom_complex *s,
                               peakmom_complex *sp, peakmom_complex *gs);
/* Plane-wave moments of one triangle vs (test or source), unit directions dirs: pmom (m, ndir). */
int peakmom_eval_pw_moments(const double *vs, double kre, double kim, int p, int ndir,
                            const double *dirs /*3,ndir*/, int order, peakmom_complex *pmom);

#ifdef __cplusplus
}
#endif
#endif
