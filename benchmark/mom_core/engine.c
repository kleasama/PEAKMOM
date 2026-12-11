/* Benchmark engine: threaded fill, plane-wave moments, far and near fields through the library
   entries.  The caller passes the entries as function pointers, so one engine serves any build.
   Deterministic: threads write private buffers; one thread adds them in a fixed order, so every
   result is bitwise the same for any thread count.  Layouts are column-major (Fortran). */
#include <math.h>
#include <stdlib.h>
#include <string.h>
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
typedef int (*cpair_fn)(const double *, const double *, double, double, int, int, int, int, int,
                        const double *, const double *, const double *, const double *, int, int,
                        cplx *, cplx *, cplx *, cplx *, double *, double *);
typedef int (*point_fn)(const double *, double, double, int, int, const double *, int, cplx *,
                        cplx *, cplx *);
typedef int (*cpoint_fn)(const double *, double, double, int, int, int, const double *,
                         const double *, int, const double *, int, cplx *, cplx *, cplx *, cplx *);
typedef int (*pw_fn)(const double *, double, double, int, int, const double *, int, cplx *);
typedef int (*cpw_fn)(const double *, double, double, int, int, int, const double *, const double *,
                      int, int, const double *, int, cplx *);

/* Library entries (any may be NULL if not used). */
typedef struct {
  pair_fn pair;
  cpair_fn cpair;
  point_fn point;
  cpoint_fn cpoint;
  pw_fn pw;
  cpw_fn cpw;
} pmb_lib;

/* Surface.  x: flat (nt, 9) vertices, curved (nt, 18) nodes (vertices, then mid nodes).
   fam: 1 RWG, 0 tables (pair entries).  tab: flat, per triangle fk (3, m, nbf), df, dnxf (m, nbf);
   curved, one reference set fh (2, m, nbf), dh (m, nbf); NULL for curved RWG.  Flat far and near
   fields need tab.  dof (nt, nbf): signed unknown +-(1..n), 0 none. */
typedef struct {
  int nt, curved, fam, p, nbf;
  const double *x, *tab;
  const int *dof;
} pmb_surf;

/* Slots of one region: n entries (triangle, class, dof (nbf) signed unknowns), sorted by triangle. */
typedef struct {
  int n;
  const int *tri, *cls, *dof;
} pmb_slots;

static double now(void) { /* C11; clock_gettime is POSIX only */
  struct timespec t;
  timespec_get(&t, TIME_UTC);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

static cplx cx(double re, double im) {
  cplx z = re;
  ((double *)&z)[1] = im; /* C11 6.2.5: complex = double[2] */
  return z;
}

static void set_threads(int threads) {
#ifdef _OPENMP
  if (threads > 0) omp_set_num_threads(threads);
#else
  (void)threads;
#endif
}

static int nmono(int p) { return (p + 1) * (p + 2) / 2; }
static int ncoord(const pmb_surf *s) { return s->curved ? 18 : 9; }
static size_t tstride(const pmb_surf *s) { return s->curved ? 0 : (size_t)5 * nmono(s->p) * s->nbf; }

/* Tables of triangle t: fk (fh), df (dh), dnxf (flat only). */
static const double *tab_f(const pmb_surf *s, int t) {
  return s->tab ? s->tab + (size_t)t * tstride(s) : NULL;
}
static const double *tab_d(const pmb_surf *s, int t) {
  const int m = nmono(s->p);
  return s->tab ? tab_f(s, t) + (size_t)(s->curved ? 2 : 3) * m * s->nbf : NULL;
}
static const double *tab_nx(const pmb_surf *s, int t) {
  return s->tab && !s->curved ? tab_f(s, t) + (size_t)4 * nmono(s->p) * s->nbf : NULL;
}

/* Z(r0 + i, c0 + j) += sum_op coef_op B_op for the test rows of T against the source columns of S.
   ops: 1 L, 2 nL, 4 K, 8 nK.  coef (12 doubles): L, nL, K, nK, then the identity terms i4K, i4nK,
   each re, im.  z (ld, *) column-major.  sec: pair and assembly seconds.  Returns the first
   nonzero status of the entries, 2 for mixed flat/curved or p, -1 for no memory. */
BENCH int pmb_block(const pmb_lib *lib, const pmb_surf *T, const pmb_surf *S, double kre,
                    double kim, int ops, int order, const double *coef, cplx *z, long ld, long r0,
                    long c0, int threads, double *sec) {
  if (T->curved != S->curved || T->p != S->p) return 2;
  const int nbt = T->nbf, nbs = S->nbf, nb = nbt * nbs, nt = T->nt, ns = S->nt;
  const int bit[4] = {1, 2, 4, 8};
  cplx c[6];
  for (int i = 0; i < 6; i++) c[i] = cx(coef[2 * i], coef[2 * i + 1]);
  int nop = 0;
  for (int i = 0; i < 4; i++) nop += (ops & bit[i]) != 0;
  const size_t row = (size_t)ns * nb, per = row * (16 * nop + 16);
  int rows = (int)(((size_t)64 << 20) / per), status = 0;
  if (rows < 1) rows = 1;
  if (rows > nt) rows = nt;
  cplx *blk[4] = {NULL, NULL, NULL, NULL};
  double *id[2] = {NULL, NULL};
  for (int i = 0; i < 4; i++)
    if (ops & bit[i] && !(blk[i] = malloc(rows * row * sizeof(cplx)))) status = -1;
  if (ops & 4 && !(id[0] = malloc(rows * row * sizeof(double)))) status = -1;
  if (ops & 8 && !(id[1] = malloc(rows * row * sizeof(double)))) status = -1;
  set_threads(threads);
  sec[0] = sec[1] = 0;
  for (int t0 = 0; t0 < nt && !status; t0 += rows) {
    const int nr = t0 + rows > nt ? nt - t0 : rows;
    double w0 = now();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(| : status)
#endif
    for (long q = 0; q < (long)nr * ns; q++) {
      const int t = t0 + (int)(q / ns), s = (int)(q % ns);
      const size_t o = (size_t)q * nb;
      cplx *b[4];
      for (int i = 0; i < 4; i++) b[i] = blk[i] ? blk[i] + o : NULL;
      double *i4k = id[0] ? id[0] + o : NULL, *i4nk = id[1] ? id[1] + o : NULL;
      const double *xt = T->x + (size_t)ncoord(T) * t, *xs = S->x + (size_t)ncoord(S) * s;
      if (T->curved)
        status |= lib->cpair(xt, xs, kre, kim, T->fam, S->fam, T->p, nbt, nbs, tab_f(T, t),
                             tab_d(T, t), tab_f(S, s), tab_d(S, s), ops, order, b[0], b[1], b[2],
                             b[3], i4k, i4nk);
      else
        status |= lib->pair(xt, xs, kre, kim, T->fam, S->fam, T->p, nbt, nbs,
                            T->fam ? NULL : tab_f(T, t), T->fam ? NULL : tab_d(T, t),
                            T->fam ? NULL : tab_nx(T, t), S->fam ? NULL : tab_f(S, s),
                            S->fam ? NULL : tab_d(S, s), S->fam ? NULL : tab_nx(S, s), ops, order,
                            b[0], b[1], b[2], b[3], i4k, i4nk);
    }
    double w1 = now();
    for (int r = 0; r < nr; r++)
      for (int s = 0; s < ns; s++) {
        const size_t o = ((size_t)r * ns + s) * nb;
        const int *dt = T->dof + (size_t)(t0 + r) * nbt, *ds = S->dof + (size_t)s * nbs;
        for (int bb = 0; bb < nbs; bb++)
          for (int aa = 0; aa < nbt; aa++) {
            const int i = dt[aa], j = ds[bb];
            if (!i || !j) continue;
            const size_t e = o + aa + (size_t)nbt * bb;
            cplx v = 0;
            for (int k = 0; k < 4; k++)
              if (blk[k]) v += c[k] * blk[k][e];
            if (id[0]) v += c[4] * id[0][e];
            if (id[1]) v += c[5] * id[1][e];
            z[(size_t)(r0 + abs(i) - 1) + (size_t)ld * (size_t)(c0 + abs(j) - 1)] +=
                (i > 0) == (j > 0) ? v : -v;
          }
      }
    sec[0] += w1 - w0;
    sec[1] += now() - w1;
  }
  for (int i = 0; i < 4; i++) free(blk[i]);
  free(id[0]);
  free(id[1]);
  return status;
}

/* Unit normal of flat triangle x (9). */
static void flat_normal(const double *x, double *nrm) {
  const double a[3] = {x[3] - x[0], x[4] - x[1], x[5] - x[2]};
  const double b[3] = {x[6] - x[0], x[7] - x[1], x[8] - x[2]};
  nrm[0] = a[1] * b[2] - a[2] * b[1];
  nrm[1] = a[2] * b[0] - a[0] * b[2];
  nrm[2] = a[0] * b[1] - a[1] * b[0];
  const double l = 1 / sqrt(nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]);
  for (int i = 0; i < 3; i++) nrm[i] *= l;
}

/* One pair through the library: blocks b (4 nbf^2: L, nL, K, nK), id (2 nbf^2: i4K, i4nK); only
   the blocks of ops are written. */
static int pair_call(const pmb_lib *lib, const pmb_surf *S, int t, int s, double kre, double kim,
                     int ops, int order, cplx *b, double *id) {
  const int nbf = S->nbf, nb = nbf * nbf;
  const double *xt = S->x + (size_t)ncoord(S) * t, *xs = S->x + (size_t)ncoord(S) * s;
  cplx *bl[4];
  for (int i = 0; i < 4; i++) bl[i] = ops & (1 << i) ? b + (size_t)i * nb : NULL;
  double *ik = ops & 4 ? id : NULL, *ink = ops & 8 ? id + nb : NULL;
  if (S->curved)
    return lib->cpair(xt, xs, kre, kim, S->fam, S->fam, S->p, nbf, nbf, tab_f(S, t), tab_d(S, t),
                      tab_f(S, s), tab_d(S, s), ops, order, bl[0], bl[1], bl[2], bl[3], ik, ink);
  const int tb = !S->fam;
  return lib->pair(xt, xs, kre, kim, S->fam, S->fam, S->p, nbf, nbf, tb ? tab_f(S, t) : NULL,
                   tb ? tab_d(S, t) : NULL, tb ? tab_nx(S, t) : NULL, tb ? tab_f(S, s) : NULL,
                   tb ? tab_d(S, s) : NULL, tb ? tab_nx(S, s) : NULL, ops, order, bl[0], bl[1],
                   bl[2], bl[3], ik, ink);
}

/* Operators that a coefficient set (6 complex: L, nL, K, nK, i4K, i4nK) needs. */
static int coef_ops(const double *c) {
  int ops = 0;
  if (c[0] != 0 || c[1] != 0) ops |= 1;
  if (c[2] != 0 || c[3] != 0) ops |= 2;
  if (c[4] != 0 || c[5] != 0 || c[8] != 0 || c[9] != 0) ops |= 4;
  if (c[6] != 0 || c[7] != 0 || c[10] != 0 || c[11] != 0) ops |= 8;
  return ops;
}

/* Region fill.  Each region r holds slots sl[r]: (triangle, class, dof) sorted by triangle; dof
   (nbf, n) signed unknown +-(1..N), 0 none.  A slot is one current set (J or M of a face side) on
   one triangle.  For every pair of triangles in the region: one library call at k[r] with the
   operators the class pairs need, then Z(i, j) += sum_op coef[r][ca][cb][op] B_op for the slots of
   both triangles.  coef (nreg, ncls, ncls, 6 complex).  z (ld, *) column-major.  Returns as
   pmb_block. */
BENCH int pmb_fill(const pmb_lib *lib, const pmb_surf *S, int nreg, const double *k,
                   const pmb_slots *sl, int ncls, const double *coef, int order, cplx *z, long ld,
                   int threads, double *sec) {
  const int nbf = S->nbf, nb = nbf * nbf;
  const size_t cstride = (size_t)ncls * ncls * 12, per = (size_t)nb * (4 * sizeof(cplx) + 2 * sizeof(double));
  int status = 0;
  set_threads(threads);
  sec[0] = sec[1] = 0;
  for (int r = 0; r < nreg && !status; r++) {
    const pmb_slots *R = sl + r;
    const double *cr = coef + r * cstride;
    if (R->n == 0) continue;
    int *g = malloc((size_t)(R->n + 1) * sizeof(int)), ng = 0;
    if (!g) return -1;
    for (int i = 0; i < R->n; i++)
      if (i == 0 || R->tri[i] != R->tri[i - 1]) g[ng++] = i;
    g[ng] = R->n;
    int rows = (int)(((size_t)64 << 20) / ((size_t)ng * (per + sizeof(int))));
    if (rows < 1) rows = 1;
    if (rows > ng) rows = ng;
    cplx *blk = malloc((size_t)rows * ng * 4 * nb * sizeof(cplx));
    double *id = malloc((size_t)rows * ng * 2 * nb * sizeof(double));
    int *ops = malloc((size_t)rows * ng * sizeof(int));
    if (!blk || !id || !ops) status = -1;
    for (int g0 = 0; g0 < ng && !status; g0 += rows) {
      const int nr = g0 + rows > ng ? ng - g0 : rows;
      double w0 = now();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(| : status)
#endif
      for (long q = 0; q < (long)nr * ng; q++) {
        const int a = g0 + (int)(q / ng), b = (int)(q % ng);
        int o = 0;
        for (int i = g[a]; i < g[a + 1]; i++)
          for (int j = g[b]; j < g[b + 1]; j++)
            o |= coef_ops(cr + 12 * ((size_t)R->cls[i] * ncls + R->cls[j]));
        ops[q] = o;
        if (o)
          status |= pair_call(lib, S, R->tri[g[a]], R->tri[g[b]], k[2 * r], k[2 * r + 1], o, order,
                              blk + (size_t)q * 4 * nb, id + (size_t)q * 2 * nb);
      }
      double w1 = now();
      for (long q = 0; q < (long)nr * ng && !status; q++) {
        if (!ops[q]) continue;
        const int a = g0 + (int)(q / ng), b = (int)(q % ng);
        const cplx *bq = blk + (size_t)q * 4 * nb;
        const double *iq = id + (size_t)q * 2 * nb;
        for (int i = g[a]; i < g[a + 1]; i++)
          for (int j = g[b]; j < g[b + 1]; j++) {
            const double *c = cr + 12 * ((size_t)R->cls[i] * ncls + R->cls[j]);
            const int oc = coef_ops(c);
            if (!oc) continue;
            cplx cf[6];
            for (int x = 0; x < 6; x++) cf[x] = cx(c[2 * x], c[2 * x + 1]);
            const int *di = R->dof + (size_t)i * nbf, *dj = R->dof + (size_t)j * nbf;
            for (int bb = 0; bb < nbf; bb++)
              for (int aa = 0; aa < nbf; aa++) {
                const int u = di[aa], v = dj[bb];
                if (!u || !v) continue;
                const size_t e = aa + (size_t)nbf * bb;
                cplx s = 0;
                for (int x = 0; x < 4; x++)
                  if (oc & (1 << x)) s += cf[x] * bq[(size_t)x * nb + e];
                if (oc & 4) s += cf[4] * iq[e];
                if (oc & 8) s += cf[5] * iq[nb + e];
                z[(size_t)(abs(u) - 1) + (size_t)ld * (size_t)(abs(v) - 1)] += (u > 0) == (v > 0) ? s : -s;
              }
          }
      }
      sec[0] += w1 - w0;
      sec[1] += now() - w1;
    }
    free(g);
    free(blk);
    free(id);
    free(ops);
  }
  return status;
}

/* Moments mom (3, nbf, nd) = int f exp(ik d.y) dS of triangle t (rot: n x f) into mom; work: flat
   scratch of m nd complex.  Flat needs tab. */
static int tri_pw(const pmb_lib *lib, const pmb_surf *S, int t, double kre, double kim, int rot,
                  int nd, const double *dirs, int order, cplx *mom, cplx *work) {
  const double *x = S->x + (size_t)ncoord(S) * t;
  const int nbf = S->nbf, m = nmono(S->p);
  if (S->curved)
    return lib->cpw(x, kre, kim, S->fam, S->p, nbf, tab_f(S, t), tab_d(S, t), rot, nd, dirs, order,
                    mom);
  int st = lib->pw(x, kre, kim, S->p, nd, dirs, order, work);
  if (st) return st;
  const double *fk = tab_f(S, t);
  double nrm[3] = {0, 0, 0};
  if (rot) flat_normal(x, nrm);
  for (int d = 0; d < nd; d++)
    for (int a = 0; a < nbf; a++) {
      cplx v[3] = {0, 0, 0};
      for (int j = 0; j < m; j++)
        for (int c = 0; c < 3; c++) v[c] += fk[c + 3 * (j + (size_t)m * a)] * work[j + (size_t)m * d];
      cplx *o = mom + 3 * (a + (size_t)nbf * d);
      if (rot) {
        o[0] = nrm[1] * v[2] - nrm[2] * v[1];
        o[1] = nrm[2] * v[0] - nrm[0] * v[2];
        o[2] = nrm[0] * v[1] - nrm[1] * v[0];
      } else
        for (int c = 0; c < 3; c++) o[c] = v[c];
    }
  return 0;
}

/* Potentials of the functions of triangle t (rot: n x f) at np points: a, gphi, c (3, nbf, np),
   phi (nbf, np); work: flat scratch of 5 m np complex.  Flat needs tab. */
static int tri_point(const pmb_lib *lib, const pmb_surf *S, int t, double kre, double kim, int rot,
                     int np, const double *pts, int order, cplx *a, cplx *phi, cplx *gphi, cplx *c,
                     cplx *work) {
  const double *x = S->x + (size_t)ncoord(S) * t;
  const int nbf = S->nbf, m = nmono(S->p);
  if (S->curved)
    return lib->cpoint(x, kre, kim, rot ? (S->fam ? 2 : 3) : S->fam, S->p, nbf, tab_f(S, t),
                       tab_d(S, t), np, pts, order, a, phi, gphi, c);
  cplx *s = work, *sp = work + (size_t)m * np, *gs = work + (size_t)2 * m * np;
  int st = lib->point(x, kre, kim, S->p, np, pts, order, s, sp, gs);
  if (st) return st;
  const double *fk = tab_f(S, t), *df = rot ? tab_nx(S, t) : tab_d(S, t);
  double nrm[3] = {0, 0, 0};
  if (rot) flat_normal(x, nrm);
  for (int n = 0; n < np; n++)
    for (int b = 0; b < nbf; b++) {
      cplx A[3] = {0, 0, 0}, G[3] = {0, 0, 0}, C[3] = {0, 0, 0}, P = 0;
      for (int j = 0; j < m; j++) {
        const double *f0 = fk + 3 * (j + (size_t)m * b), d = df[j + (size_t)m * b];
        double f[3] = {f0[0], f0[1], f0[2]};
        if (rot) {
          f[0] = nrm[1] * f0[2] - nrm[2] * f0[1];
          f[1] = nrm[2] * f0[0] - nrm[0] * f0[2];
          f[2] = nrm[0] * f0[1] - nrm[1] * f0[0];
        }
        const cplx sj = s[j + (size_t)m * n], *g = gs + 3 * (j + (size_t)m * n);
        for (int q = 0; q < 3; q++) {
          A[q] += f[q] * sj;
          G[q] += d * g[q];
        }
        P += d * sj;
        C[0] += g[1] * f[2] - g[2] * f[1]; /* curl (g f) = grad g x f */
        C[1] += g[2] * f[0] - g[0] * f[2];
        C[2] += g[0] * f[1] - g[1] * f[0];
      }
      const size_t o = 3 * (b + (size_t)nbf * n);
      for (int q = 0; q < 3; q++) {
        a[o + q] = A[q];
        gphi[o + q] = G[q];
        c[o + q] = C[q];
      }
      phi[b + (size_t)nbf * n] = P;
    }
  return 0;
}

/* Plane-wave moments of the unknowns: out (n, 3, nd), out[i + n (c + 3 d)] = int f_i exp(ik d.y) dS
   (rot: n x f_i).  Zeroed here. */
BENCH int pmb_pw(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int rot, int nd,
                 const double *dirs, int order, long n, cplx *out, int threads) {
  const int nbf = S->nbf, m = nmono(S->p);
  const size_t per = (size_t)3 * nbf * nd;
  cplx *mom = malloc((size_t)S->nt * per * sizeof(cplx));
  if (!mom) return -1;
  int status = 0;
  set_threads(threads);
#ifdef _OPENMP
#pragma omp parallel reduction(| : status)
#endif
  {
    cplx *work = malloc((size_t)m * nd * sizeof(cplx));
    if (!work) status |= -1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
    for (int t = 0; t < S->nt; t++)
      if (work) status |= tri_pw(lib, S, t, kre, kim, rot, nd, dirs, order, mom + t * per, work);
    free(work);
  }
  memset(out, 0, (size_t)n * 3 * nd * sizeof(cplx));
  for (int t = 0; t < S->nt && !status; t++)
    for (int a = 0; a < nbf; a++) {
      const int i = S->dof[(size_t)t * nbf + a];
      if (!i) continue;
      for (int d = 0; d < nd; d++)
        for (int c = 0; c < 3; c++) {
          const cplx v = mom[t * per + c + 3 * (a + (size_t)nbf * d)];
          out[(size_t)(abs(i) - 1) + n * (c + 3 * (size_t)d)] += i > 0 ? v : -v;
        }
    }
  free(mom);
  return status;
}

/* Radiation vectors of ncur coefficient sets cur (n, ncur): out (3, ncur, nd),
   out[c + 3 (j + ncur d)] = sum_i cur(i, j) int f_i exp(ik d.y) dS.  Far field: d = -rhat.
   Threads take blocks of directions; each sums the triangles in order. */
BENCH int pmb_far(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int ncur,
                  const cplx *cur, long n, int nd, const double *dirs, int order, cplx *out,
                  int threads) {
  const int nbf = S->nbf, m = nmono(S->p), blk = 32, nblk = (nd + blk - 1) / blk;
  int status = 0;
  set_threads(threads);
  memset(out, 0, (size_t)3 * ncur * nd * sizeof(cplx));
#ifdef _OPENMP
#pragma omp parallel reduction(| : status)
#endif
  {
    cplx *mom = malloc((size_t)3 * nbf * blk * sizeof(cplx)), *work = malloc((size_t)m * blk * sizeof(cplx));
    if (!mom || !work) status |= -1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int b = 0; b < nblk; b++) {
      const int d0 = b * blk, nb = d0 + blk > nd ? nd - d0 : blk;
      for (int t = 0; t < S->nt && mom && work; t++) {
        int st = tri_pw(lib, S, t, kre, kim, 0, nb, dirs + 3 * (size_t)d0, order, mom, work);
        if (st) {
          status |= st;
          break;
        }
        for (int a = 0; a < nbf; a++) {
          const int i = S->dof[(size_t)t * nbf + a];
          if (!i) continue;
          for (int j = 0; j < ncur; j++) {
            const cplx w = i > 0 ? cur[(size_t)(abs(i) - 1) + n * j] : -cur[(size_t)(abs(i) - 1) + n * j];
            for (int d = 0; d < nb; d++)
              for (int c = 0; c < 3; c++)
                out[c + 3 * (j + (size_t)ncur * (d0 + d))] += w * mom[c + 3 * (a + (size_t)nbf * d)];
          }
        }
      }
    }
    free(mom);
    free(work);
  }
  return status;
}

/* Potentials of ncur coefficient sets cur (n, ncur) at np points off the surface: a, gphi, c
   (3, ncur, np), phi (ncur, np); A = int g J, Phi = int g div J, gphi = grad Phi, c = curl A,
   g = exp(ikR)/(4 pi R).  Threads take blocks of points; each sums the triangles in order. */
BENCH int pmb_near(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int ncur,
                   const cplx *cur, long n, int np, const double *pts, int order, cplx *a,
                   cplx *phi, cplx *gphi, cplx *c, int threads) {
  const int nbf = S->nbf, m = nmono(S->p), blk = 16, nblk = (np + blk - 1) / blk;
  int status = 0;
  set_threads(threads);
  memset(a, 0, (size_t)3 * ncur * np * sizeof(cplx));
  memset(gphi, 0, (size_t)3 * ncur * np * sizeof(cplx));
  memset(c, 0, (size_t)3 * ncur * np * sizeof(cplx));
  memset(phi, 0, (size_t)ncur * np * sizeof(cplx));
#ifdef _OPENMP
#pragma omp parallel reduction(| : status)
#endif
  {
    const size_t v3 = (size_t)3 * nbf * blk;
    cplx *buf = malloc((3 * v3 + (size_t)nbf * blk + (size_t)5 * m * blk) * sizeof(cplx));
    if (!buf) status |= -1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int b = 0; b < nblk; b++) {
      const int p0 = b * blk, nb = p0 + blk > np ? np - p0 : blk;
      cplx *ta = buf, *tg = buf + v3, *tc = buf + 2 * v3, *tp = buf + 3 * v3, *work = tp + (size_t)nbf * blk;
      for (int t = 0; t < S->nt && buf; t++) {
        int st = tri_point(lib, S, t, kre, kim, 0, nb, pts + 3 * (size_t)p0, order, ta, tp, tg, tc, work);
        if (st) {
          status |= st;
          break;
        }
        for (int q = 0; q < nbf; q++) {
          const int i = S->dof[(size_t)t * nbf + q];
          if (!i) continue;
          for (int j = 0; j < ncur; j++) {
            const cplx w = i > 0 ? cur[(size_t)(abs(i) - 1) + n * j] : -cur[(size_t)(abs(i) - 1) + n * j];
            for (int d = 0; d < nb; d++) {
              const size_t o = 3 * (j + (size_t)ncur * (p0 + d)), e = 3 * (q + (size_t)nbf * d);
              for (int x = 0; x < 3; x++) {
                a[o + x] += w * ta[e + x];
                gphi[o + x] += w * tg[e + x];
                c[o + x] += w * tc[e + x];
              }
              phi[j + (size_t)ncur * (p0 + d)] += w * tp[q + (size_t)nbf * d];
            }
          }
        }
      }
    }
    free(buf);
  }
  return status;
}

/* Potentials of each unknown (rot: n x f) at np points (dipole excitation by reciprocity): a, gphi,
   c (n, 3, np), phi (n, np), a[i + n (x + 3 d)].  Zeroed here. */
BENCH int pmb_point(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int rot, int np,
                    const double *pts, int order, long n, cplx *a, cplx *phi, cplx *gphi, cplx *c,
                    int threads) {
  const int nbf = S->nbf, m = nmono(S->p);
  const size_t v3 = (size_t)3 * nbf * np, per = 3 * v3 + (size_t)nbf * np;
  cplx *buf = malloc((size_t)S->nt * per * sizeof(cplx));
  if (!buf) return -1;
  int status = 0;
  set_threads(threads);
#ifdef _OPENMP
#pragma omp parallel reduction(| : status)
#endif
  {
    cplx *work = malloc((size_t)5 * m * np * sizeof(cplx));
    if (!work) status |= -1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
    for (int t = 0; t < S->nt; t++) {
      cplx *o = buf + t * per;
      if (work)
        status |= tri_point(lib, S, t, kre, kim, rot, np, pts, order, o, o + 3 * v3, o + v3, o + 2 * v3,
                             work);
    }
    free(work);
  }
  memset(a, 0, (size_t)n * 3 * np * sizeof(cplx));
  memset(gphi, 0, (size_t)n * 3 * np * sizeof(cplx));
  memset(c, 0, (size_t)n * 3 * np * sizeof(cplx));
  memset(phi, 0, (size_t)n * np * sizeof(cplx));
  for (int t = 0; t < S->nt && !status; t++) {
    const cplx *o = buf + t * per;
    for (int q = 0; q < nbf; q++) {
      const int i = S->dof[(size_t)t * nbf + q];
      if (!i) continue;
      const size_t r = (size_t)(abs(i) - 1);
      for (int d = 0; d < np; d++) {
        const double sg = i > 0 ? 1 : -1;
        for (int x = 0; x < 3; x++) {
          const size_t e = x + 3 * (q + (size_t)nbf * d), g = r + n * (x + 3 * (size_t)d);
          a[g] += sg * o[e];
          gphi[g] += sg * o[v3 + e];
          c[g] += sg * o[2 * v3 + e];
        }
        phi[r + n * d] += sg * o[3 * v3 + q + (size_t)nbf * d];
      }
    }
  }
  free(buf);
  return status;
}

/* Threads that a parallel region gets: 1 without OpenMP. */
BENCH int pmb_threads(int threads) {
#ifdef _OPENMP
  set_threads(threads);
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
