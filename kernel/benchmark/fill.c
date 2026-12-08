/* Icosphere benchmark fill: Z = cl Z^L + ck (Z^nK + i4nK/2) over the unknowns, column-major.

   The caller passes the pair entry of the library under test, so one fill serves any build.
   Rows of test triangles go in chunks.  Threads (OpenMP) write one pair block each; one thread then
   adds the chunk into Z in a fixed order, so Z is bitwise the same for any thread count. */
#include <stdlib.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef _WIN32
#define BENCH __declspec(dllexport)
#else
#define BENCH
#endif

typedef double _Complex cplx; /* no complex.h: MSVC's lacks C99 complex */
typedef int (*pair_fn)(const double *, const double *, double, double, int, int, int, int, int,
                       const double *, const double *, const double *, const double *,
                       const double *, const double *, int, int, cplx *, cplx *, cplx *, cplx *,
                       double *, double *);

static double now(void) { /* C11; clock_gettime is POSIX only */
  struct timespec t;
  timespec_get(&t, TIME_UTC);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* nt triangles verts (nt, 9).  fam 1: RWG (tab NULL); 0: caller tables, per triangle fk (3m nbf),
   df (m nbf), dnxf (m nbf) in a row of tab.  dof (nt, nbf): signed unknown +-(1..n), 0 none.
   ops: 1 L, 8 nK, 9 both.  z (n, n) column-major, zeroed by the caller.  sec: pair and assembly
   seconds.  Returns the first nonzero status. */
BENCH int bench_fill(pair_fn pair, int nt, const double *verts, double kre, double kim, int fam,
                     int p, int nbf, const double *tab, const int *dof, int ops, int order,
                     double clre, double clim, double ckre, double ckim, int threads, int n,
                     cplx *z, double *sec) {
  const int m = (p + 1) * (p + 2) / 2, ntab = 5 * m * nbf, nb = nbf * nbf;
  cplx cl = clre, ck = ckre;
  ((double *)&cl)[1] = clim; /* C11 6.2.5: complex = double[2] */
  ((double *)&ck)[1] = ckim;
  const size_t row = (size_t)nt * nb;
  int rows = (int)(((size_t)64 << 20) / (row * 40)), status = 0;
  if (rows < 1) rows = 1;
  if (rows > nt) rows = nt;
  cplx *zl = calloc(rows * row, sizeof *zl), *zk = calloc(rows * row, sizeof *zk);
  double *ik = calloc(rows * row, sizeof *ik);
  if (!zl || !zk || !ik) status = -1;
#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
#else
  (void)threads;
#endif
  sec[0] = sec[1] = 0;
  for (int t0 = 0; t0 < nt && !status; t0 += rows) {
    const int nr = t0 + rows > nt ? nt - t0 : rows;
    double c0 = now();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(| : status)
#endif
    for (long q = 0; q < (long)nr * nt; q++) {
      const int t = t0 + (int)(q / nt), s = (int)(q % nt);
      const double *a = tab ? tab + (size_t)t * ntab : NULL, *b = tab ? tab + (size_t)s * ntab : NULL;
      size_t o = (size_t)q * nb;
      status |= pair(verts + 9 * t, verts + 9 * s, kre, kim, fam, fam, p, nbf, nbf, a,
                     a ? a + 3 * m * nbf : NULL, a ? a + 4 * m * nbf : NULL, b,
                     b ? b + 3 * m * nbf : NULL, b ? b + 4 * m * nbf : NULL, ops, order,
                     ops & 1 ? zl + o : NULL, NULL, NULL, ops & 8 ? zk + o : NULL, NULL,
                     ops & 8 ? ik + o : NULL);
    }
    double c1 = now();
    for (int r = 0; r < nr; r++)
      for (int s = 0; s < nt; s++) {
        const size_t o = ((size_t)r * nt + s) * nb;
        const int *dt = dof + (size_t)(t0 + r) * nbf, *ds = dof + (size_t)s * nbf;
        for (int bb = 0; bb < nbf; bb++)
          for (int aa = 0; aa < nbf; aa++) {
            const int i = dt[aa], j = ds[bb];
            if (!i || !j) continue;
            const size_t e = o + aa + (size_t)nbf * bb;
            cplx v = 0;
            if (ops & 1) v += cl * zl[e];
            if (ops & 8) v += ck * (zk[e] + 0.5 * ik[e]);
            z[(size_t)(abs(i) - 1) + (size_t)n * (abs(j) - 1)] += (i > 0) == (j > 0) ? v : -v;
          }
      }
    sec[0] += c1 - c0;
    sec[1] += now() - c1;
  }
  free(zl);
  free(zk);
  free(ik);
  return status;
}

/* Threads that a parallel region gets: 1 without OpenMP. */
BENCH int bench_threads(int threads) {
#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
  int n = 1;
#pragma omp parallel
#pragma omp single
  n = omp_get_num_threads();
  return n;
#else
  (void)threads;
  return 1;
#endif
}
