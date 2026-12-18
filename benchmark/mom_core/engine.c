/* Benchmark engine: threaded fill, plane-wave moments, far and near fields through the library
   entries.  The caller passes the entries as function pointers, so one engine serves any build.
   Deterministic: threads write private buffers; in the fill each thread owns whole columns of Z and
   adds them in the serial order, so every result is bitwise the same for any thread count.  Layouts
   are column-major (Fortran). */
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

/* Column index of n items with nbf signed unknowns each (dof (nbf, n)): the entries x = item nbf + slot of
   column c = |dof| - 1 are ent[ptr[c] .. ptr[c + 1]), in item order.  ncol = max |dof|.  0 or -1. */
static int col_index(int n, int nbf, const int *dof, int *ncol, int **ptr, int **ent) {
  int nc = 0;
  for (size_t x = 0; x < (size_t)n * nbf; x++)
    if (abs(dof[x]) > nc) nc = abs(dof[x]);
  int *p = calloc((size_t)nc + 1, sizeof(int)), *e = malloc(((size_t)n * nbf + 1) * sizeof(int));
  if (!p || !e) {
    free(p);
    free(e);
    return -1;
  }
  for (size_t x = 0; x < (size_t)n * nbf; x++)
    if (dof[x]) p[abs(dof[x])]++;
  for (int c = 0; c < nc; c++) p[c + 1] += p[c];
  for (size_t x = 0; x < (size_t)n * nbf; x++)
    if (dof[x]) e[p[abs(dof[x]) - 1]++] = (int)x;
  for (int c = nc; c > 0; c--) p[c] = p[c - 1];
  p[0] = 0;
  *ncol = nc;
  *ptr = p;
  *ent = e;
  return 0;
}

/* One pair through the library: test functions of T on t, source functions of S on s (S may be the
   n x f twin of T); blocks b (4 nbt nbs: L, nL, K, nK), id (2 nbt nbs: i4K, i4nK); only the blocks
   of ops are written. */
static int pair_call(const pmb_lib *lib, const pmb_surf *T, const pmb_surf *S, int t, int s,
                     double kre, double kim, int ops, int order, cplx *b, double *id) {
  const int nbt = T->nbf, nbs = S->nbf, nb = nbt * nbs;
  const double *xt = T->x + (size_t)ncoord(T) * t, *xs = S->x + (size_t)ncoord(S) * s;
  cplx *bl[4];
  for (int i = 0; i < 4; i++) bl[i] = ops & (1 << i) ? b + (size_t)i * nb : NULL;
  double *ik = ops & 4 ? id : NULL, *ink = ops & 8 ? id + nb : NULL;
  if (T->curved)
    return lib->cpair(xt, xs, kre, kim, T->fam, S->fam, T->p, nbt, nbs, tab_f(T, t), tab_d(T, t),
                      tab_f(S, s), tab_d(S, s), ops, order, bl[0], bl[1], bl[2], bl[3], ik, ink);
  const int tb = !T->fam, sb = !S->fam;
  return lib->pair(xt, xs, kre, kim, T->fam, S->fam, T->p, nbt, nbs, tb ? tab_f(T, t) : NULL,
                   tb ? tab_d(T, t) : NULL, tb ? tab_nx(T, t) : NULL, sb ? tab_f(S, s) : NULL,
                   sb ? tab_d(S, s) : NULL, sb ? tab_nx(S, s) : NULL, ops, order, bl[0], bl[1],
                   bl[2], bl[3], ik, ink);
}

BENCH int pmb_fill(const pmb_lib *lib, const pmb_surf *S, const pmb_surf *Rs, int nreg, const double *k,
                   const pmb_slots *sl, int ncls, const double *coef, int order, cplx *z,
                   cplx *const *z2, int n2, long ld, int threads, double *sec, const int *rows,
                   const int *rmap, long ld2);

/* Z(r0 + i, c0 + j) += sum_op coef_op B_op for the test rows of T against the source columns of S.
   ops: 1 L, 2 nL, 4 K, 8 nK.  coef (12 doubles): L, nL, K, nK, then the identity terms i4K, i4nK,
   each re, im.  z (ld, *) column-major.  sec: pair and assembly seconds.  T == S: by pmb_fill.
   Returns the first nonzero status of the entries, 2 for mixed flat/curved or p, -1 for no memory. */
BENCH int pmb_block(const pmb_lib *lib, const pmb_surf *T, const pmb_surf *S, double kre,
                    double kim, int ops, int order, const double *coef, cplx *z, long ld, long r0,
                    long c0, int threads, double *sec) {
  if (T->curved != S->curved || T->p != S->p) return 2;
  if (T == S) { /* one surface: the region fill, which takes L and K once per triangle pair */
    double cf[24] = {0};
    int *tri = malloc((size_t)S->nt * sizeof(int)), *cls = calloc((size_t)S->nt, sizeof(int)), st = -1;
    for (int y = 0; y < 6; y++)
      if (ops & (1 << (y < 4 ? y : y - 2))) cf[2 * y] = coef[2 * y], cf[2 * y + 1] = coef[2 * y + 1];
    if (tri && cls) {
      for (int t = 0; t < S->nt; t++) tri[t] = t;
      const pmb_slots one = {S->nt, tri, cls, S->dof};
      const double kk[2] = {kre, kim};
      st = pmb_fill(lib, S, NULL, 1, kk, &one, 1, cf, order, z + r0 + (size_t)ld * c0, NULL, 0, ld,
                    threads, sec, NULL, NULL, ld);
    }
    free(tri);
    free(cls);
    return st;
  }
  const int nbt = T->nbf, nbs = S->nbf, nb = nbt * nbs, nt = T->nt, ns = S->nt;
  cplx c[6];
  for (int i = 0; i < 6; i++) c[i] = cx(coef[2 * i], coef[2 * i + 1]);
  /* w: sum_op c_op B_op of a row chunk, column-contiguous: w[((s nbs + b) nr + r) nbt + a]. */
  const size_t row = (size_t)ns * nb;
  int rows = (int)(((size_t)64 << 20) / (row * sizeof(cplx))), status = 0;
  if (rows < 1) rows = 1;
  if (rows > nt) rows = nt;
  cplx *w = malloc(rows * row * sizeof(cplx));
  int ncol = 0, *cp = NULL, *ce = NULL;
  if (!w || col_index(ns, nbs, S->dof, &ncol, &cp, &ce)) status = -1;
  set_threads(threads);
  sec[0] = sec[1] = 0;
  for (int t0 = 0; t0 < nt && !status; t0 += rows) {
    const int nr = t0 + rows > nt ? nt - t0 : rows;
    double w0 = now();
#ifdef _OPENMP
#pragma omp parallel reduction(| : status)
#endif
    {
      cplx *blk = malloc((size_t)4 * nb * sizeof(cplx)); /* one pair: L, nL, K, nK, then i4K, i4nK */
      double *id = malloc((size_t)2 * nb * sizeof(double));
      if (!blk || !id) status |= -1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
      for (long q = 0; q < (long)nr * ns; q++) {
        if (!blk || !id) continue;
        const int r = (int)(q % nr), t = t0 + r, s = (int)(q / nr);
        status |= pair_call(lib, T, S, t, s, kre, kim, ops, order, blk, id);
        for (int bb = 0; bb < nbs; bb++) {
          cplx *o = w + (((size_t)s * nbs + bb) * nr + r) * nbt;
          for (int aa = 0; aa < nbt; aa++) {
            const size_t e = aa + (size_t)nbt * bb;
            cplx v = 0;
            for (int k = 0; k < 4; k++)
              if (ops & (1 << k)) v += c[k] * blk[(size_t)k * nb + e];
            if (ops & 4) v += c[4] * id[e];
            if (ops & 8) v += c[5] * id[nb + e];
            o[aa] = v;
          }
        }
      }
      free(blk);
      free(id);
    }
    double w1 = now();
    /* Each thread owns whole columns of Z and adds rows t, then sources s, in serial order. */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
    for (int col = 0; col < ncol; col++) {
      cplx *zc = z + (size_t)r0 + (size_t)ld * (size_t)(c0 + col);
      for (int r = 0; r < nr; r++) {
        const int *dt = T->dof + (size_t)(t0 + r) * nbt;
        for (int x = cp[col]; x < cp[col + 1]; x++) {
          const cplx *o = w + ((size_t)ce[x] * nr + r) * nbt;
          const int j = S->dof[ce[x]];
          for (int aa = 0; aa < nbt; aa++) {
            const int i = dt[aa];
            if (i) zc[abs(i) - 1] += (i > 0) == (j > 0) ? o[aa] : -o[aa];
          }
        }
      }
    }
    sec[0] += w1 - w0;
    sec[1] += now() - w1;
  }
  free(w);
  free(cp);
  free(ce);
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

enum { SYM = 1 | 4 }; /* L, K: B(t, s) = B(s, t)^T for t != s (Galerkin, same functions) */

/* Operators that a coefficient set (6 complex: L, nL, K, nK, i4K, i4nK) needs. */
static int coef_ops(const double *c) {
  int ops = 0;
  if (c[0] != 0 || c[1] != 0) ops |= 1;
  if (c[2] != 0 || c[3] != 0) ops |= 2;
  if (c[4] != 0 || c[5] != 0 || c[8] != 0 || c[9] != 0) ops |= 4;
  if (c[6] != 0 || c[7] != 0 || c[10] != 0 || c[11] != 0) ops |= 8;
  return ops;
}

/* Order of triangles t, u by their nodes (lexicographic): < 0, 0, > 0.  Ties only for t = u. */
static int node_cmp(const pmb_surf *S, int t, int u) {
  const int nx = ncoord(S);
  const double *a = S->x + (size_t)nx * t, *b = S->x + (size_t)nx * u;
  for (int i = 0; i < nx; i++)
    if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
  return (t > u) - (t < u);
}

/* rank[a] of the n triangle groups (first slots g, triangles tri) in node order: the pair orientation of
   the symmetric operators does not depend on the triangle numbering.  Merge sort; 0 or -1. */
static int node_rank(const pmb_surf *S, int n, const int *g, const int *tri, int *rank) {
  int *o = malloc((size_t)n * sizeof(int)), *t = malloc((size_t)n * sizeof(int));
  if (!o || !t) {
    free(o);
    free(t);
    return -1;
  }
  for (int i = 0; i < n; i++) o[i] = i;
  for (int w = 1; w < n; w *= 2) {
    for (int lo = 0; lo < n; lo += 2 * w) {
      const int mid = lo + w < n ? lo + w : n, hi = lo + 2 * w < n ? lo + 2 * w : n;
      int i = lo, j = mid, x = lo;
      while (i < mid || j < hi)
        t[x++] = j >= hi || (i < mid && node_cmp(S, tri[g[o[i]]], tri[g[o[j]]]) <= 0) ? o[i++] : o[j++];
    }
    int *e = o;
    o = t;
    t = e;
  }
  for (int i = 0; i < n; i++) rank[o[i]] = i;
  free(o);
  free(t);
  return 0;
}

/* Region fill.  Each region r holds slots sl[r]: (triangle, class, dof) sorted by triangle; dof
   (nbf, n) signed unknown +-(1..N), 0 none.  A slot is one current set (J or M of a face side) on
   one triangle.  For every pair of triangles in the region: one library call at k[r] with the
   operators the class pairs need, then Z(i, j) += sum_op coef[r][ca][cb][op] B_op for the slots of
   both triangles.  coef (nreg, ncls, ncls, 12 + 6 n2 complex): 6 with source f into z, 6 with source
   n x f (Rs, the n x f twin of S, one more call; NULL: none) into z, then 6 with source f into each
   z2[s], s < n2 (same call).  z (ld, *), z2[s] (ld2, *) column-major.  rows (nreg, 2; NULL: all): row
   triangle groups [g0, g1) of each region.  rmap (NULL: identity): row of z2 of each unknown, < 0:
   none; so z2 can be row stripes.  L and K are symmetric (SYM): of two triangle groups a != b in the
   rows, the pair with rank b < rank a (node order) gives Z(a, b) and Z(b, a); the other calls the other
   operators only.
   Returns as pmb_block. */
BENCH int pmb_fill(const pmb_lib *lib, const pmb_surf *S, const pmb_surf *Rs, int nreg, const double *k,
                   const pmb_slots *sl, int ncls, const double *coef, int order, cplx *z,
                   cplx *const *z2, int n2, long ld, int threads, double *sec, const int *rows,
                   const int *rmap, long ld2) {
  const int nbf = S->nbf, nb = nbf * nbf, nc = 12 + 6 * n2, no = 2 + n2;
  const size_t cstride = (size_t)ncls * ncls * 2 * nc;
  int status = 0;
  set_threads(threads);
  sec[0] = sec[1] = 0;
  for (int r = 0; r < nreg && !status; r++) {
    const pmb_slots *R = sl + r;
    const double *cr = coef + r * cstride;
    if (R->n == 0) continue;
    /* g: first slot of each triangle group; grp: group of each slot; cf, oc: coefficients and
       operators of each class pair; w: sum_op cf_op B_op of the slot pairs of a chunk of row
       groups, column-contiguous: w[((j nbf + b) nrs + i - g[g0]) nbf + a]; v: the transposed
       L, K terms of the pairs rank b < rank a (rows of group b, columns of chunk group a):
       v[((i - g[g0]) nbf + a) nrr + j - g[gb]) nbf + b]. */
    int *g = malloc((size_t)(R->n + 1) * sizeof(int)), *grp = malloc((size_t)R->n * sizeof(int)), ng = 0;
    int *rk = malloc((size_t)R->n * sizeof(int));
    int *oc = malloc((size_t)ncls * ncls * no * sizeof(int)), ncol = 0, *cp = NULL, *ce = NULL;
    cplx *cf = malloc((size_t)ncls * ncls * nc * sizeof(cplx));
    int wn = (int)(((size_t)32 << 20) / ((size_t)R->n * nb * sizeof(cplx))); /* row slots per chunk */
    if (!g || !grp || !rk || !oc || !cf || col_index(R->n, nbf, R->dof, &ncol, &cp, &ce)) status = -1;
    for (int i = 0; i < R->n && !status; i++) {
      if (i == 0 || R->tri[i] != R->tri[i - 1]) g[ng++] = i;
      grp[i] = ng - 1;
    }
    if (!status) g[ng] = R->n;
    if (!status && node_rank(S, ng, g, R->tri, rk)) status = -1;
    for (int a = 0; a < ng; a++)
      if (g[a + 1] - g[a] > wn) wn = g[a + 1] - g[a];
    if (wn > R->n) wn = R->n;
    const int gb = rows ? rows[2 * r] : 0, ge = rows && rows[2 * r + 1] < ng ? rows[2 * r + 1] : ng;
    if (!status && ge > gb && g[ge] - g[gb] < wn) wn = g[ge] - g[gb]; /* w: no more than the rows */
    if (ge <= gb) wn = 1;
    const int jb = ge > gb ? g[gb] : 0, nrr = ge > gb ? g[ge] - jb : 0; /* row slots of v */
    const size_t wsz = (size_t)wn * R->n * nb, vsz = (size_t)wn * nrr * nb;
    cplx *w = status ? NULL : malloc((1 + (size_t)n2) * (wsz + vsz) * sizeof(cplx));
    cplx *v = w ? w + (1 + (size_t)n2) * wsz : NULL; /* z2[s]: w + (s + 1) wsz, v + (s + 1) vsz */
    if (!w) status = -1;
    for (int x = 0; x < no * ncls * ncls && !status; x++) { /* oc[no p]: f; + 1: n x f; + 2 + s: z2[s] */
      oc[x] = x % no != 1 || Rs ? coef_ops(cr + 12 * (size_t)x) : 0;
      for (int y = 0; y < 6; y++) cf[6 * x + y] = cx(cr[12 * x + 2 * y], cr[12 * x + 2 * y + 1]);
    }
    for (int g0 = gb, g1; g0 < ge && !status; g0 = g1) {
      g1 = g0 + 1; /* row groups of the chunk: g0 .. g1 - 1, at most wn slots */
      while (g1 < ge && g[g1 + 1] - g[g0] <= wn) g1++;
      const int nr = g1 - g0, gs = g[g0], nrs = g[g1] - gs;
      double w0 = now();
#ifdef _OPENMP
#pragma omp parallel reduction(| : status)
#endif
      {
        cplx *bq = malloc((size_t)8 * nb * sizeof(cplx)); /* one pair: L, nL, K, nK; n x f source */
        double *iq = malloc((size_t)4 * nb * sizeof(double)); /* i4K, i4nK; n x f source */
        if (!bq || !iq) status |= -1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (long q = 0; q < (long)nr * ng; q++) {
          if (!bq || !iq) continue;
          const int a = g0 + (int)(q % nr), b = (int)(q / nr);
          /* L, K are symmetric: of two row groups, rank b < rank a gives Z(a, b) and Z(b, a); the
             other skips them. */
          const int sym = b != a && b >= gb && b < ge, lo = sym && rk[b] < rk[a];
          const int keep = sym && rk[b] > rk[a] ? ~SYM : ~0;
          int o = 0, orr = 0;
          for (int i = g[a]; i < g[a + 1]; i++)
            for (int j = g[b]; j < g[b + 1]; j++) {
              const int *q3 = oc + no * (R->cls[i] * ncls + R->cls[j]);
              const int *qt = oc + no * (R->cls[j] * ncls + R->cls[i]);
              o |= q3[0];
              orr |= q3[1];
              for (int s = 0; s < n2; s++) o |= q3[2 + s];
              if (lo) {
                o |= qt[0] & SYM;
                for (int s = 0; s < n2; s++) o |= qt[2 + s] & SYM;
              }
            }
          o &= keep;
          if (o)
            status |= pair_call(lib, S, S, R->tri[g[a]], R->tri[g[b]], k[2 * r], k[2 * r + 1], o, order,
                                bq, iq);
          if (orr)
            status |= pair_call(lib, S, Rs, R->tri[g[a]], R->tri[g[b]], k[2 * r], k[2 * r + 1], orr, order,
                                bq + (size_t)4 * nb, iq + (size_t)2 * nb);
          for (int i = g[a]; i < g[a + 1]; i++)
            for (int j = g[b]; j < g[b + 1]; j++) {
              const int pc = R->cls[i] * ncls + R->cls[j], oo = oc[no * pc] & keep, orot = oc[no * pc + 1];
              int o2 = 0;
              for (int s = 0; s < n2; s++) o2 |= oc[no * pc + 2 + s];
              const cplx *f = cf + (size_t)nc * pc;
              for (int bb = 0; bb < nbf && (oo | orot | (o2 & keep)); bb++) {
                cplx *d = w + (((size_t)j * nbf + bb) * nrs + i - gs) * nbf;
                for (int aa = 0; aa < nbf; aa++) {
                  const size_t e = aa + (size_t)nbf * bb;
                  cplx sum = 0;
                  for (int y = 0; y < 4; y++)
                    if (oo & (1 << y)) sum += f[y] * bq[(size_t)y * nb + e];
                  if (oo & 4) sum += f[4] * iq[e];
                  if (oo & 8) sum += f[5] * iq[nb + e];
                  for (int y = 0; y < 4; y++)
                    if (orot & (1 << y)) sum += f[6 + y] * bq[(size_t)(4 + y) * nb + e];
                  if (orot & 4) sum += f[10] * iq[2 * nb + e];
                  if (orot & 8) sum += f[11] * iq[3 * nb + e];
                  d[aa] = sum;
                  for (int s = 0; s < n2; s++) {
                    const int os = oc[no * pc + 2 + s] & keep;
                    const cplx *fs = f + 12 + 6 * s;
                    cplx s2 = 0;
                    for (int y = 0; y < 4; y++)
                      if (os & (1 << y)) s2 += fs[y] * bq[(size_t)y * nb + e];
                    if (os & 4) s2 += fs[4] * iq[e];
                    if (os & 8) s2 += fs[5] * iq[nb + e];
                    d[aa + (s + 1) * wsz] = s2;
                  }
                }
              }
              if (!lo) continue;
              /* Z(b, a) of slots j, i: class pair (j, i), B(a, b) transposed; no identity terms */
              const int pt = R->cls[j] * ncls + R->cls[i], ot = oc[no * pt] & SYM;
              const cplx *ft = cf + (size_t)nc * pt;
              for (int aa = 0; aa < nbf; aa++) {
                cplx *d = v + (((size_t)(i - gs) * nbf + aa) * nrr + j - jb) * nbf;
                for (int bb = 0; bb < nbf; bb++) {
                  const size_t e = aa + (size_t)nbf * bb;
                  cplx sum = 0;
                  if (ot & 1) sum += ft[0] * bq[e];
                  if (ot & 4) sum += ft[2] * bq[(size_t)2 * nb + e];
                  d[bb] = sum;
                  for (int s = 0; s < n2; s++) {
                    const int os = oc[no * pt + 2 + s] & SYM;
                    const cplx *fs = ft + 12 + 6 * s;
                    cplx s2 = 0;
                    if (os & 1) s2 += fs[0] * bq[e];
                    if (os & 4) s2 += fs[2] * bq[(size_t)2 * nb + e];
                    d[bb + (s + 1) * vsz] = s2;
                  }
                }
              }
            }
        }
        free(bq);
        free(iq);
      }
      double w1 = now();
      /* Each thread owns whole columns of Z: it adds groups a, b, then slots i, j, in serial order,
         then the transposed terms of the chunk slots i of the column, rows j. */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
      for (int col = 0; col < ncol; col++) {
        cplx *zc = z + (size_t)ld * (size_t)col;
        for (int a = g0; a < g1; a++)
          for (int x0 = cp[col], x1; x0 < cp[col + 1]; x0 = x1) {
            const int b = grp[ce[x0] / nbf];
            x1 = x0 + 1;
            while (x1 < cp[col + 1] && grp[ce[x1] / nbf] == b) x1++;
            const int keep = b != a && b >= gb && b < ge && rk[b] > rk[a] ? ~SYM : ~0;
            for (int i = g[a]; i < g[a + 1]; i++) {
              const int *di = R->dof + (size_t)i * nbf;
              for (int x = x0; x < x1; x++) {
                const int j = ce[x] / nbf, vv = R->dof[ce[x]];
                const int pc = R->cls[i] * ncls + R->cls[j];
                const int *q = oc + no * pc;
                const cplx *d = w + ((size_t)ce[x] * nrs + i - gs) * nbf;
                int o2 = 0;
                for (int s = 0; s < n2; s++) o2 |= q[2 + s] & keep;
                if (!((q[0] & keep) | q[1] | o2)) continue; /* not written: L, K come transposed */
                if (q[0] || q[1])
                  for (int aa = 0; aa < nbf; aa++) {
                    const int u = di[aa];
                    if (u) zc[abs(u) - 1] += (u > 0) == (vv > 0) ? d[aa] : -d[aa];
                  }
                for (int s = 0; s < n2; s++) {
                  if (!q[2 + s]) continue;
                  cplx *zc2 = z2[s] + (size_t)ld2 * (size_t)col;
                  const cplx *d2 = d + (s + 1) * wsz;
                  for (int aa = 0; aa < nbf; aa++) {
                    const int u = di[aa], m = !u ? -1 : rmap ? rmap[abs(u) - 1] : abs(u) - 1;
                    if (m >= 0) zc2[m] += (u > 0) == (vv > 0) ? d2[aa] : -d2[aa];
                  }
                }
              }
            }
          }
        for (int x = cp[col]; x < cp[col + 1]; x++) {
          const int i = ce[x] / nbf, aa = ce[x] % nbf, vv = R->dof[ce[x]], a = grp[i];
          if (i < gs || i >= gs + nrs) continue;
          for (int j = jb; j < jb + nrr; j++) { /* groups b of rank below a */
            if (rk[grp[j]] >= rk[a]) continue;
            const int *dj = R->dof + (size_t)j * nbf;
            const int pt = R->cls[j] * ncls + R->cls[i];
            const int *q = oc + no * pt;
            const cplx *d = v + (((size_t)(i - gs) * nbf + aa) * nrr + j - jb) * nbf;
            if (q[0] & SYM)
              for (int bb = 0; bb < nbf; bb++) {
                const int u = dj[bb];
                if (u) zc[abs(u) - 1] += (u > 0) == (vv > 0) ? d[bb] : -d[bb];
              }
            for (int s = 0; s < n2; s++) {
              if (!(q[2 + s] & SYM)) continue;
              cplx *zc2 = z2[s] + (size_t)ld2 * (size_t)col;
              const cplx *d2 = d + (s + 1) * vsz;
              for (int bb = 0; bb < nbf; bb++) {
                const int u = dj[bb], m = !u ? -1 : rmap ? rmap[abs(u) - 1] : abs(u) - 1;
                if (m >= 0) zc2[m] += (u > 0) == (vv > 0) ? d2[bb] : -d2[bb];
              }
            }
          }
        }
      }
      sec[0] += w1 - w0;
      sec[1] += now() - w1;
    }
    free(g);
    free(grp);
    free(rk);
    free(oc);
    free(cf);
    free(w);
    free(cp);
    free(ce);
  }
  return status;
}

/* Moments mom (3, nbf, nd) = int f exp(ik d.y) dS of triangle t (rot: n x f) into mom; work: flat
   scratch of m nd complex.  Flat needs tab. */
static int tri_pw(const pmb_lib *lib, const pmb_surf *S, int t, double kre, double kim, int rot,
                  int nd, const double *dirs, int order, cplx *mom, cplx *work) {
  const double *x = S->x + (size_t)ncoord(S) * t;
  const int nbf = S->nbf, m = nmono(S->p);
  if (S->curved) /* n x f twin (fam NXRWG 2, NXTABLES 3): base family 3 - fam, rot */
    return S->fam >= 2 ? lib->cpw(x, kre, kim, 3 - S->fam, S->p, nbf, tab_f(S, t), tab_d(S, t), 1, nd,
                                  dirs, order, mom)
                       : lib->cpw(x, kre, kim, S->fam, S->p, nbf, tab_f(S, t), tab_d(S, t), rot, nd, dirs,
                                  order, mom);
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

/* Points per task: n / 16 within 1 .. cap, so few points still give 16 tasks.  It depends on n
   only, not on the thread count. */
static int task_size(int n, int cap) {
  const int b = (n + 15) / 16;
  return b < 1 ? 1 : b > cap ? cap : b;
}

/* Triangles per chunk: per complex per triangle within 64 MB, 1 .. nt. */
static int tri_chunk(const pmb_surf *S, size_t per) {
  size_t tc = ((size_t)64 << 20) / (per * sizeof(cplx));
  if (tc < 1) tc = 1;
  return tc > (size_t)S->nt ? S->nt : (int)tc;
}

/* Plane-wave moments of the unknowns: out (n, 3, nd), out[i + n (c + 3 d)] = int f_i exp(ik d.y) dS
   (rot: n x f_i).  Zeroed here.  Per triangle chunk: threads take triangles, then each thread owns
   whole unknowns and adds their triangles in order. */
BENCH int pmb_pw(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int rot, int nd,
                 const double *dirs, int order, long n, cplx *out, int threads) {
  const int nbf = S->nbf, m = nmono(S->p);
  const size_t per = (size_t)3 * nbf * nd;
  const int tc = tri_chunk(S, per);
  int status = 0, ncol = 0, *cp = NULL, *ce = NULL;
  cplx *mom = malloc((size_t)tc * per * sizeof(cplx));
  if (!mom || col_index(S->nt, nbf, S->dof, &ncol, &cp, &ce)) status = -1;
  set_threads(threads);
  memset(out, 0, (size_t)n * 3 * nd * sizeof(cplx));
  for (int t0 = 0; t0 < S->nt && !status; t0 += tc) {
    const int nc = t0 + tc > S->nt ? S->nt - t0 : tc;
#ifdef _OPENMP
#pragma omp parallel reduction(| : status)
#endif
    {
      cplx *work = malloc((size_t)m * nd * sizeof(cplx));
      if (!work) status |= -1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
      for (int t = t0; t < t0 + nc; t++)
        if (work) status |= tri_pw(lib, S, t, kre, kim, rot, nd, dirs, order, mom + (t - t0) * per, work);
      free(work);
    }
    if (status) break;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
    for (int col = 0; col < ncol; col++)
      for (int x = cp[col]; x < cp[col + 1]; x++) {
        const int t = ce[x] / nbf, a = ce[x] % nbf, i = S->dof[ce[x]];
        if (t < t0 || t >= t0 + nc) continue;
        const cplx *mt = mom + (size_t)(t - t0) * per;
        for (int d = 0; d < nd; d++)
          for (int c = 0; c < 3; c++) {
            const cplx v = mt[c + 3 * (a + (size_t)nbf * d)];
            out[(size_t)col + n * (c + 3 * (size_t)d)] += i > 0 ? v : -v;
          }
      }
  }
  free(mom);
  free(cp);
  free(ce);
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
   g = exp(ikR)/(4 pi R).  Threads take blocks of task_size points; each sums the triangles in order. */
BENCH int pmb_near(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int ncur,
                   const cplx *cur, long n, int np, const double *pts, int order, cplx *a,
                   cplx *phi, cplx *gphi, cplx *c, int threads) {
  const int nbf = S->nbf, m = nmono(S->p), blk = task_size(np, 16), nblk = (np + blk - 1) / blk;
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
   c (n, 3, np), phi (n, np), a[i + n (x + 3 d)].  Zeroed here.  Per triangle chunk: threads take
   triangles, then each thread owns whole unknowns and adds their triangles in order. */
BENCH int pmb_point(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int rot, int np,
                    const double *pts, int order, long n, cplx *a, cplx *phi, cplx *gphi, cplx *c,
                    int threads) {
  const int nbf = S->nbf, m = nmono(S->p);
  const size_t v3 = (size_t)3 * nbf * np, per = 3 * v3 + (size_t)nbf * np;
  const int tc = tri_chunk(S, per);
  int status = 0, ncol = 0, *cp = NULL, *ce = NULL;
  cplx *buf = malloc((size_t)tc * per * sizeof(cplx));
  if (!buf || col_index(S->nt, nbf, S->dof, &ncol, &cp, &ce)) status = -1;
  set_threads(threads);
  memset(a, 0, (size_t)n * 3 * np * sizeof(cplx));
  memset(gphi, 0, (size_t)n * 3 * np * sizeof(cplx));
  memset(c, 0, (size_t)n * 3 * np * sizeof(cplx));
  memset(phi, 0, (size_t)n * np * sizeof(cplx));
  for (int t0 = 0; t0 < S->nt && !status; t0 += tc) {
    const int nc = t0 + tc > S->nt ? S->nt - t0 : tc;
#ifdef _OPENMP
#pragma omp parallel reduction(| : status)
#endif
    {
      cplx *work = malloc((size_t)5 * m * np * sizeof(cplx));
      if (!work) status |= -1;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
      for (int t = t0; t < t0 + nc; t++) {
        cplx *o = buf + (size_t)(t - t0) * per;
        if (work)
          status |= tri_point(lib, S, t, kre, kim, rot, np, pts, order, o, o + 3 * v3, o + v3, o + 2 * v3,
                               work);
      }
      free(work);
    }
    if (status) break;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
    for (int col = 0; col < ncol; col++)
      for (int x = cp[col]; x < cp[col + 1]; x++) {
        const int t = ce[x] / nbf, q = ce[x] % nbf;
        if (t < t0 || t >= t0 + nc) continue;
        const cplx *o = buf + (size_t)(t - t0) * per;
        const double sg = S->dof[ce[x]] > 0 ? 1 : -1;
        for (int d = 0; d < np; d++) {
          for (int y = 0; y < 3; y++) {
            const size_t e = y + 3 * (q + (size_t)nbf * d), g = (size_t)col + n * (y + 3 * (size_t)d);
            a[g] += sg * o[e];
            gphi[g] += sg * o[v3 + e];
            c[g] += sg * o[2 * v3 + e];
          }
          phi[(size_t)col + n * d] += sg * o[3 * v3 + q + (size_t)nbf * d];
        }
      }
  }
  free(buf);
  free(cp);
  free(ce);
  return status;
}

/* Sets the threads of the next parallel regions (threads <= 0: all cores); returns them, 1 without
   OpenMP. */
BENCH int pmb_threads(int threads) {
#ifdef _OPENMP
  set_threads(threads > 0 ? threads : omp_get_num_procs());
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
