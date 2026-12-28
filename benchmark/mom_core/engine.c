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
enum { OP_L = 1, OP_NL = 2, OP_K = 4, OP_NK = 8 }; /* operator bits of the pair entries */
enum { NOMEM = 99 }; /* status: no memory; above each status of the library, so max keeps it */
#define CHUNK ((size_t)64 << 20) /* bytes of a work buffer */

/* Library entries, arguments as in peakmom.h. */
typedef int (*pair_fn)(const double *vt, const double *vs, double kre, double kim, int fam_t, int fam_s,
                       int p, int nbt, int nbs, const double *fkt, const double *dft,
                       const double *dnxft, const double *fks, const double *dfs,
                       const double *dnxfs, int ops, int order, cplx *zl, cplx *znl, cplx *zk,
                       cplx *znk, double *zi4k, double *zi4nk);
typedef int (*cpair_fn)(const double *xt, const double *xs, double kre, double kim, int fam_t, int fam_s,
                        int p, int nbt, int nbs, const double *fht, const double *dht,
                        const double *fhs, const double *dhs, int ops, int order, cplx *zl, cplx *znl,
                        cplx *zk, cplx *znk, double *zi4k, double *zi4nk);
typedef int (*point_fn)(const double *v, double kre, double kim, int p, int npts, const double *pts,
                        int order, cplx *s, cplx *sp, cplx *gs);
typedef int (*cpoint_fn)(const double *x, double kre, double kim, int fam, int p, int nbf,
                         const double *fh, const double *dh, int npts, const double *pts, int order,
                         cplx *a, cplx *phi, cplx *gphi, cplx *c);
typedef int (*pw_fn)(const double *v, double kre, double kim, int p, int ndir, const double *dir,
                     int order, cplx *mom);
typedef int (*cpw_fn)(const double *x, double kre, double kim, int fam, int p, int nbf,
                      const double *fh, const double *dh, int rot, int ndir, const double *dir, int order,
                      cplx *mom);

/* Any entry may be NULL if not used. */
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

/* Slots of one region: n entries (triangle, current set, dof (nbf) signed
   unknowns), sorted by triangle. */
typedef struct {
  int n;
  const int *tri, *cset, *dof;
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

/* Threads of one call: threads, or the count of pmb_threads if threads <= 0. */
static int team(int threads) {
#ifdef _OPENMP
  return threads > 0 ? threads : omp_get_max_threads();
#else
  (void)threads;
  return 1;
#endif
}

static int worst(int a, int b) { return a > b ? a : b; }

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

/* One pair through the library: test functions of T on t, source functions of S on s; blocks b
   (4 nbt nbs: L, nL, K, nK), id (2 nbt nbs: i4K, i4nK); only the blocks of ops are written. */
static int pair_call(const pmb_lib *lib, const pmb_surf *T, const pmb_surf *S, int t, int s,
                     double kre, double kim, int ops, int order, cplx *b, double *id) {
  const int nbt = T->nbf, nbs = S->nbf, nb = nbt * nbs;
  const double *xt = T->x + (size_t)ncoord(T) * t, *xs = S->x + (size_t)ncoord(S) * s;
  cplx *bl[4];
  for (int i = 0; i < 4; i++) bl[i] = ops & (1 << i) ? b + (size_t)i * nb : NULL;
  double *ik = ops & OP_K ? id : NULL, *ink = ops & OP_NK ? id + nb : NULL;
  if (T->curved)
    return lib->cpair(xt, xs, kre, kim, T->fam, S->fam, T->p, nbt, nbs, tab_f(T, t), tab_d(T, t),
                      tab_f(S, s), tab_d(S, s), ops, order, bl[0], bl[1], bl[2], bl[3], ik, ink);
  const int tb = !T->fam, sb = !S->fam;
  return lib->pair(xt, xs, kre, kim, T->fam, S->fam, T->p, nbt, nbs, tb ? tab_f(T, t) : NULL,
                   tb ? tab_d(T, t) : NULL, tb ? tab_nx(T, t) : NULL, sb ? tab_f(S, s) : NULL,
                   sb ? tab_d(S, s) : NULL, sb ? tab_nx(S, s) : NULL, ops, order, bl[0], bl[1],
                   bl[2], bl[3], ik, ink);
}

/* d(a, b) = sum_op c_op B_op of one pair: blocks b, id of pair_call, c (6): L, nL, K, nK, i4K, i4nK; ld: column
   stride of d. */
static void combine(int nbt, int nbs, int ops, const cplx *c, const cplx *b, const double *id, cplx *d, size_t ld) {
  const size_t nb = (size_t)nbt * nbs;
  for (int j = 0; j < nbs; j++)
    for (int i = 0; i < nbt; i++) {
      const size_t e = i + (size_t)nbt * j;
      cplx v = 0;
      for (int k = 0; k < 4; k++)
        if (ops & (1 << k)) v += c[k] * b[k * nb + e];
      if (ops & OP_K) v += c[4] * id[e];
      if (ops & OP_NK) v += c[5] * id[nb + e];
      d[i + ld * j] = v;
    }
}

/* Column zc of Z: rows |u| - 1 (or map[|u| - 1], < 0: none) of the signed test unknowns u (nbf) += d, with the
   sign of u times that of the source unknown v. */
static void add_rows(int nbf, const int *u, int v, const int *map, const cplx *d, cplx *zc) {
  for (int a = 0; a < nbf; a++) {
    const int m = !u[a] ? -1 : map ? map[abs(u[a]) - 1] : abs(u[a]) - 1;
    if (m >= 0) zc[m] += (u[a] > 0) == (v > 0) ? d[a] : -d[a];
  }
}

/* Z(r0 + i, c0 + j) += sum_op coef_op B_op for the test rows of T against the source columns of S.
   ops: 1 L, 2 nL, 4 K, 8 nK.  coef (12 doubles): L, nL, K, nK, then the identity terms i4K, i4nK,
   each re, im.  z (ld, *) column-major.  sec: pair and assembly seconds.  Returns the largest
   status of the entries, 2 for mixed flat/curved or p, NOMEM. */
BENCH int pmb_block(const pmb_lib *lib, const pmb_surf *T, const pmb_surf *S, double kre,
                    double kim, int ops, int order, const double *coef, cplx *z, long ld, long r0,
                    long c0, int threads, double *sec) {
  if (T->curved != S->curved || T->p != S->p) return 2;
  const int nbt = T->nbf, nbs = S->nbf, nb = nbt * nbs, nt = T->nt, ns = S->nt;
  cplx c[6];
  for (int i = 0; i < 6; i++) c[i] = cx(coef[2 * i], coef[2 * i + 1]);
  /* w: sum_op c_op B_op of a row chunk, column-contiguous: w[((s nbs + b) nr + r) nbt + a]. */
  sec[0] = sec[1] = 0;
  if (!nt || !ns) return 0;
  const size_t row = (size_t)ns * nb;
  int rows = (int)(CHUNK / (row * sizeof(cplx))), status = 0;
  if (rows < 1) rows = 1;
  if (rows > nt) rows = nt;
  cplx *w = malloc(rows * row * sizeof(cplx));
  int ncol = 0, *cp = NULL, *ce = NULL;
  if (!w || col_index(ns, nbs, S->dof, &ncol, &cp, &ce)) status = NOMEM;
  threads = team(threads);
  for (int t0 = 0; t0 < nt && !status; t0 += rows) {
    const int nr = t0 + rows > nt ? nt - t0 : rows;
    double w0 = now();
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(max : status)
#endif
    {
      cplx *blk = malloc((size_t)4 * nb * sizeof(cplx)); /* one pair: L, nL, K, nK, then i4K, i4nK */
      double *id = malloc((size_t)2 * nb * sizeof(double));
      if (!blk || !id) status = NOMEM;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
      for (long q = 0; q < (long)nr * ns; q++) {
        if (!blk || !id) continue;
        const int r = (int)(q % nr), t = t0 + r, s = (int)(q / nr);
        status = worst(status, pair_call(lib, T, S, t, s, kre, kim, ops, order, blk, id));
        combine(nbt, nbs, ops, c, blk, id, w + ((size_t)s * nbs * nr + r) * nbt, (size_t)nr * nbt);
      }
      free(blk);
      free(id);
    }
    double w1 = now();
    /* Each thread owns whole columns of Z and adds rows t, then sources s, in serial order. */
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic, 8)
#endif
    for (int col = 0; col < ncol; col++) {
      cplx *zc = z + (size_t)r0 + (size_t)ld * (size_t)(c0 + col);
      for (int r = 0; r < nr; r++) {
        const int *dt = T->dof + (size_t)(t0 + r) * nbt;
        for (int x = cp[col]; x < cp[col + 1]; x++)
          add_rows(nbt, dt, S->dof[ce[x]], NULL, w + ((size_t)ce[x] * nr + r) * nbt, zc);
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

/* Operators that a coefficient set (6 complex: L, nL, K, nK, i4K, i4nK) needs; id: count the identity
   terms (they are zero unless test and source triangle are the same). */
static int coef_ops(const double *c, int id) {
  int ops = 0;
  if (c[0] != 0 || c[1] != 0) ops |= OP_L;
  if (c[2] != 0 || c[3] != 0) ops |= OP_NL;
  if (c[4] != 0 || c[5] != 0 || (id && (c[8] != 0 || c[9] != 0))) ops |= OP_K;
  if (c[6] != 0 || c[7] != 0 || (id && (c[10] != 0 || c[11] != 0))) ops |= OP_NK;
  return ops;
}

/* Set-up of one region of pmb_fill.  A group: the slots of one triangle. */
typedef struct {
  int ng, *g, *grp;   /* groups; first slot of each group (ng + 1); group of each slot */
  int ncol, *cp, *ce; /* column index of the slots (col_index) */
  int *oc, *ok;       /* operators of each set pair and output; ok: without the identity terms */
  cplx *cf;           /* 6 coefficients of each set pair and output */
} region;

/* W of the slots R and the npc coefficient sets coef (12 npc).  0 or NOMEM; region_free in both cases. */
static int region_setup(const pmb_slots *R, int nbf, size_t npc, const double *coef, region *W) {
  memset(W, 0, sizeof *W);
  W->g = malloc((size_t)(R->n + 1) * sizeof(int));
  W->grp = malloc((size_t)R->n * sizeof(int));
  W->oc = malloc(2 * npc * sizeof(int));
  W->cf = malloc(6 * npc * sizeof(cplx));
  if (!W->g || !W->grp || !W->oc || !W->cf || col_index(R->n, nbf, R->dof, &W->ncol, &W->cp, &W->ce))
    return NOMEM;
  for (int i = 0; i < R->n; i++) {
    if (i == 0 || R->tri[i] != R->tri[i - 1]) W->g[W->ng++] = i;
    W->grp[i] = W->ng - 1;
  }
  W->g[W->ng] = R->n;
  W->ok = W->oc + npc;
  for (size_t x = 0; x < npc; x++) {
    const double *c = coef + 12 * x;
    W->oc[x] = coef_ops(c, 1);
    W->ok[x] = coef_ops(c, 0);
    for (int y = 0; y < 6; y++) W->cf[6 * x + y] = cx(c[2 * y], c[2 * y + 1]);
  }
  return 0;
}

static void region_free(region *W) {
  free(W->g);
  free(W->grp);
  free(W->cp);
  free(W->ce);
  free(W->oc);
  free(W->cf);
}

/* Row slots per chunk of the groups gb .. ge - 1 (first slots g): bytes per slot within CHUNK, one group at
   least. */
static int chunk_slots(const int *g, int gb, int ge, size_t bytes) {
  int n = (int)(CHUNK / bytes);
  for (int a = gb; a < ge; a++)
    if (g[a + 1] - g[a] > n) n = g[a + 1] - g[a];
  return g[ge] - g[gb] < n ? g[ge] - g[gb] : n;
}

/* Region fill.  Each region r holds slots sl[r]: (triangle, current set, dof) sorted by triangle; dof
   (nbf, n) signed unknown +-(1..N), 0 none.  A slot is one current set (J or M of a face side) on
   one triangle.  For every pair of triangles in the region: one library call at k[r] with the
   operators the set pairs need, then Z(i, j) += sum_op coef[r][ca][cb][op] B_op for the slots of
   both triangles.  coef (nreg, ncset, ncset, 1 + n2, 6 complex): one group of 6 into z, one into each z2[s],
   s < n2 (same call).  z (ld, *), z2[s] (ld2, *) column-major.  rows, cols (nreg, 2; NULL: all):
   row and source triangle groups [g0, g1) of each region.  rmap, cmap (NULL: identity): row and column
   of z2 of each unknown, < 0: none; so z2 can be row or column stripes.  A kernel operator that only an
   identity term needs is taken for same-triangle pairs only.  Returns as pmb_block.

   Indices: a, b row and source group; i, j row and source slot; s output (0: z, 1 + s: z2[s]); x entry of the
   column index; pc first output of a set pair. */
BENCH int pmb_fill(const pmb_lib *lib, const pmb_surf *S, int nreg, const double *k, const pmb_slots *sl,
                   int ncset, const double *coef, int order, cplx *z, cplx *const *z2, int n2, long ld,
                   int threads, double *sec, const int *rows, const int *rmap, long ld2, const int *cols,
                   const int *cmap) {
  const int nbf = S->nbf, nb = nbf * nbf, no = 1 + n2; /* no: outputs z, z2 */
  const size_t npc = (size_t)ncset * ncset * no;       /* coefficient sets of a region */
  int status = 0;
  threads = team(threads);
  sec[0] = sec[1] = 0;
  for (int r = 0; r < nreg && !status; r++) {
    const pmb_slots *R = sl + r;
    if (R->n == 0) continue;
    region W;
    status = region_setup(R, nbf, npc, coef + r * 12 * npc, &W);
    /* The loops read these local copies, not the struct: the struct costs the add loop 3 to 11 % instructions. */
    const int ng = W.ng, *const g = W.g, *const grp = W.grp, *const oc = W.oc, *const ok = W.ok;
    const int ncol = W.ncol, *const cp = W.cp, *const ce = W.ce;
    const cplx *const cf = W.cf;
    const int gb = rows ? rows[2 * r] : 0, ge = rows && rows[2 * r + 1] < ng ? rows[2 * r + 1] : ng;
    const int hb = cols ? cols[2 * r] : 0, he = cols && cols[2 * r + 1] < ng ? cols[2 * r + 1] : ng;
    if (status || ge <= gb || he <= hb) {
      region_free(&W);
      continue;
    }
    /* w: sum_op cf_op B_op of the slot pairs of a chunk of row groups from g0, column-contiguous:
       w[s wsz + (((j - js) nbf + b) nrs + i - g[g0]) nbf + a], functions a, b. */
    const int js = g[hb], ncs = g[he] - js;
    const int wn = chunk_slots(g, gb, ge, (size_t)ncs * nb * sizeof(cplx));
    const size_t wsz = (size_t)wn * ncs * nb;
    cplx *w = malloc(no * wsz * sizeof(cplx));
    if (!w) status = NOMEM;
    for (int g0 = gb, g1; g0 < ge && !status; g0 = g1) {
      g1 = g0 + 1; /* row groups of the chunk: g0 .. g1 - 1, at most wn slots */
      while (g1 < ge && g[g1 + 1] - g[g0] <= wn) g1++;
      const int nr = g1 - g0, gs = g[g0], nrs = g[g1] - gs;
      double w0 = now();
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(max : status)
#endif
      {
        cplx *blk = malloc((size_t)4 * nb * sizeof(cplx)); /* one pair: L, nL, K, nK, then i4K, i4nK */
        double *id = malloc((size_t)2 * nb * sizeof(double));
        if (!blk || !id) status = NOMEM;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (long q = 0; q < (long)nr * (he - hb); q++) {
          if (!blk || !id) continue;
          const int a = g0 + (int)(q % nr), b = hb + (int)(q / nr), t = R->tri[g[a]], u = R->tri[g[b]];
          const int *om = t == u ? oc : ok;
          int ops = 0;
          for (int i = g[a]; i < g[a + 1]; i++)
            for (int j = g[b]; j < g[b + 1]; j++)
              for (int s = 0; s < no; s++) ops |= om[no * (R->cset[i] * ncset + R->cset[j]) + s];
          if (ops) status = worst(status, pair_call(lib, S, S, t, u, k[2 * r], k[2 * r + 1], ops, order, blk, id));
          for (int i = g[a]; i < g[a + 1]; i++)
            for (int j = g[b]; j < g[b + 1]; j++) {
              const int pc = no * (R->cset[i] * ncset + R->cset[j]); /* no call: d = 0 */
              cplx *d = w + ((size_t)(j - js) * nbf * nrs + i - gs) * nbf;
              for (int s = 0; s < no; s++)
                if (oc[pc + s])
                  combine(nbf, nbf, om[pc + s], cf + (size_t)6 * (pc + s), blk, id, d + s * wsz, (size_t)nrs * nbf);
            }
        }
        free(blk);
        free(id);
      }
      double w1 = now();
      /* Each thread owns whole columns of Z and adds groups a, b, then slots i, j, in serial order. */
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic, 8)
#endif
      for (int col = 0; col < ncol; col++) {
        cplx *zc = z + (size_t)ld * (size_t)col;
        const int zcol = cmap ? cmap[col] : col; /* column of z2 */
        for (int a = g0; a < g1; a++)
          for (int x0 = cp[col], x1; x0 < cp[col + 1]; x0 = x1) {
            const int b = grp[ce[x0] / nbf];
            x1 = x0 + 1; /* entries x0 .. x1 - 1 of the column: source group b */
            while (x1 < cp[col + 1] && grp[ce[x1] / nbf] == b) x1++;
            if (b < hb || b >= he) continue;
            for (int i = g[a]; i < g[a + 1]; i++) {
              const int *di = R->dof + (size_t)i * nbf;
              for (int x = x0; x < x1; x++) {
                const int v = R->dof[ce[x]], *op = oc + no * (R->cset[i] * ncset + R->cset[ce[x] / nbf]);
                const cplx *d = w + (((size_t)ce[x] - (size_t)js * nbf) * nrs + i - gs) * nbf;
                if (op[0]) add_rows(nbf, di, v, NULL, d, zc);
                for (int s = 0; s < n2 && zcol >= 0; s++)
                  if (op[1 + s]) add_rows(nbf, di, v, rmap, d + (s + 1) * wsz, z2[s] + (size_t)ld2 * zcol);
              }
            }
          }
      }
      sec[0] += w1 - w0;
      sec[1] += now() - w1;
    }
    free(w);
    region_free(&W);
  }
  return status;
}

/* Sparse LU of a real matrix G (n, n), Pr G Pc = L U: L, U column-compressed (L unit diagonal, stored or
   not), ud: diagonal of U; (Pr y)[pr[i]] = y[i], (Pc w)[i] = w[pc[i]]. */
typedef struct {
  int n;
  const int *lp, *li;
  const double *lx;
  const int *up, *ui;
  const double *ux, *ud;
  const int *pr, *pc;
} pmb_lu;

/* x = G^-1 y; y, x (n) with strides sy, sx (x may be y); w: scratch (n). */
static void lu_solve(const pmb_lu *f, const cplx *y, size_t sy, cplx *x, size_t sx, cplx *w) {
  const int n = f->n;
  for (int i = 0; i < n; i++) w[f->pr[i]] = y[i * sy];
  for (int j = 0; j < n; j++) {
    const cplx v = w[j];
    for (int p = f->lp[j]; p < f->lp[j + 1]; p++)
      if (f->li[p] != j) w[f->li[p]] -= f->lx[p] * v;
  }
  for (int j = n - 1; j >= 0; j--) {
    const cplx v = w[j] / f->ud[j];
    w[j] = v;
    for (int p = f->up[j]; p < f->up[j + 1]; p++)
      if (f->ui[p] != j) w[f->ui[p]] -= f->ux[p] * v;
  }
  for (int i = 0; i < n; i++) x[i * sx] = w[f->pc[i]];
}

/* b (ld, nrhs) = G^-1 b in place; threads take columns.  0 or NOMEM. */
BENCH int pmb_gsolve(const pmb_lu *f, int nrhs, cplx *b, long ld, int threads) {
  int status = 0;
  threads = team(threads);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(max : status)
#endif
  {
    cplx *w = malloc((size_t)f->n * sizeof(cplx));
    if (!w) status = NOMEM;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
    for (int c = 0; c < nrhs; c++)
      if (w) lu_solve(f, b + (size_t)ld * c, 1, b + (size_t)ld * c, 1, w);
    free(w);
  }
  return status;
}

/* z[row r, off[t] + j] += c[t] (zm[r, moff .. moff + n) G^-1 X)_j for the nr rows of zm (ldm, *), t < nt;
   G symmetric (f), X (n, n) row-compressed real; rows (NULL: r): row of z (ld, *) of each row of zm; c
   (nt complex as re, im).  Threads take blocks of rows; each row is its own sum.  0 or NOMEM. */
BENCH int pmb_project(const pmb_lu *f, const int *xp, const int *xi, const double *xx, int nr,
                      const cplx *zm, long ldm, long moff, const int *rows, cplx *z, long ld, int nt,
                      const int *off, const double *c, int threads) {
  const int n = f->n, blk = 16;
  int status = 0;
  threads = team(threads);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(max : status)
#endif
  {
    cplx *w = malloc((size_t)n * (blk + 2) * sizeof(cplx));
    if (!w) status = NOMEM;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int r0 = 0; r0 < nr; r0 += blk) {
      if (!w) continue;
      const int nb = r0 + blk > nr ? nr - r0 : blk;
      cplx *t = w + (size_t)n * blk, *o = w; /* o[j blk + q]: row r0 + q */
      memset(o, 0, (size_t)n * blk * sizeof(cplx));
      for (int q = 0; q < nb; q++) {
        lu_solve(f, zm + (r0 + q) + (size_t)ldm * moff, (size_t)ldm, t, 1, t + n);
        for (int i = 0; i < n; i++)
          for (int p = xp[i]; p < xp[i + 1]; p++) o[(size_t)xi[p] * blk + q] += xx[p] * t[i];
      }
      for (int k = 0; k < nt; k++) {
        const cplx ck = cx(c[2 * k], c[2 * k + 1]);
        for (int j = 0; j < n; j++) {
          cplx *zc = z + (size_t)ld * (size_t)(off[k] + j);
          for (int q = 0; q < nb; q++) zc[rows ? rows[r0 + q] : r0 + q] += ck * o[(size_t)j * blk + q];
        }
      }
    }
    free(w);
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
    return lib->cpw(x, kre, kim, S->fam, S->p, nbf, tab_f(S, t), tab_d(S, t), rot, nd, dirs, order, mom);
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

/* Triangles per chunk: per complex per triangle within CHUNK, 1 .. nt. */
static int tri_chunk(const pmb_surf *S, size_t per) {
  size_t tc = CHUNK / (per * sizeof(cplx));
  if (tc < 1) tc = 1;
  return tc > (size_t)S->nt ? S->nt : (int)tc;
}

/* Fields of the functions of triangle t at nq directions (nf 1: plane-wave moments) or points (nf 4: a, gphi,
   c, phi).  Field f at b + f v3, layout (ncomp(f), nbf, nq); work: ntmp(nf) nmono nq complex. */
static int ncomp(int f) { return f < 3 ? 3 : 1; }
static int ntmp(int nf) { return nf == 1 ? 1 : 5; }
static size_t nval(int nf) { return nf == 1 ? 3 : 10; } /* values per function and direction or point */
static int tri_fields(const pmb_lib *lib, const pmb_surf *S, int t, double kre, double kim, int rot, int nf,
                      int nq, const double *q, int order, size_t v3, cplx *b, cplx *work) {
  return nf == 1 ? tri_pw(lib, S, t, kre, kim, rot, nq, q, order, b, work)
                 : tri_point(lib, S, t, kre, kim, rot, nq, q, order, b, b + 3 * v3, b + v3, b + 2 * v3, work);
}

/* Fields (tri_fields) of each unknown (rot: n x f): out[f] (n, ncomp(f), nq), zeroed here.  Per triangle
   chunk: threads take triangles, then each thread owns whole unknowns and adds their triangles in order. */
static int by_unknown(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int rot, int nf, int nq,
                      const double *q, int order, long n, cplx *const *out, int threads) {
  const int nbf = S->nbf, m = nmono(S->p);
  const size_t v3 = (size_t)3 * nbf * nq, per = nval(nf) * nbf * nq;
  if (!nq) return 0;
  const int tc = tri_chunk(S, per);
  int status = 0, ncol = 0, *cp = NULL, *ce = NULL;
  cplx *buf = malloc((size_t)tc * per * sizeof(cplx));
  if (!buf || col_index(S->nt, nbf, S->dof, &ncol, &cp, &ce)) status = NOMEM;
  threads = team(threads);
  for (int f = 0; f < nf; f++) memset(out[f], 0, (size_t)n * ncomp(f) * nq * sizeof(cplx));
  for (int t0 = 0; t0 < S->nt && !status; t0 += tc) {
    const int nc = t0 + tc > S->nt ? S->nt - t0 : tc;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(max : status)
#endif
    {
      cplx *work = malloc((size_t)ntmp(nf) * m * nq * sizeof(cplx));
      if (!work) status = NOMEM;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
      for (int t = t0; t < t0 + nc; t++)
        if (work)
          status = worst(status, tri_fields(lib, S, t, kre, kim, rot, nf, nq, q, order, v3, buf + (t - t0) * per, work));
      free(work);
    }
    if (status) break;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
#endif
    for (int col = 0; col < ncol; col++)
      for (int x = cp[col]; x < cp[col + 1]; x++) {
        const int t = ce[x] / nbf, a = ce[x] % nbf;
        if (t < t0 || t >= t0 + nc) continue;
        const double sg = S->dof[ce[x]] > 0 ? 1 : -1;
        for (int f = 0; f < nf; f++) {
          const int nv = ncomp(f);
          for (int c = 0; c < nv; c++) {
            const cplx *b = buf + (size_t)(t - t0) * per + f * v3 + c + (size_t)nv * a;
            cplx *o = out[f] + col + (size_t)n * c;
            for (int d = 0; d < nq; d++) o[(size_t)n * nv * d] += sg * b[(size_t)nv * nbf * d];
          }
        }
      }
  }
  free(buf);
  free(cp);
  free(ce);
  return status;
}

/* Fields (tri_fields) of ncur coefficient sets cur (n, ncur): out[f] (ncomp(f), ncur, nq), zeroed here.
   Threads take blocks of blk directions or points; each sums the triangles in order. */
static int by_current(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int ncur, const cplx *cur,
                      long n, int nf, int nq, const double *q, int blk, int order, cplx *const *out,
                      int threads) {
  const int nbf = S->nbf, m = nmono(S->p), nblk = (nq + blk - 1) / blk;
  const size_t v3 = (size_t)3 * nbf * blk, per = nval(nf) * nbf * blk;
  int status = 0;
  threads = team(threads);
  for (int f = 0; f < nf; f++) memset(out[f], 0, (size_t)ncomp(f) * ncur * nq * sizeof(cplx));
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) reduction(max : status)
#endif
  {
    cplx *buf = malloc((per + (size_t)ntmp(nf) * m * blk) * sizeof(cplx));
    if (!buf) status = NOMEM;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int k = 0; k < nblk; k++) {
      const int q0 = k * blk, nb = q0 + blk > nq ? nq - q0 : blk;
      for (int t = 0; t < S->nt && buf; t++) {
        int st = tri_fields(lib, S, t, kre, kim, 0, nf, nb, q + 3 * (size_t)q0, order, v3, buf, buf + per);
        if (st) {
          status = worst(status, st);
          break;
        }
        for (int a = 0; a < nbf; a++) {
          const int i = S->dof[(size_t)t * nbf + a];
          if (!i) continue;
          for (int j = 0; j < ncur; j++) {
            const cplx cj = cur[(size_t)(abs(i) - 1) + (size_t)n * j], w = i > 0 ? cj : -cj;
            for (int f = 0; f < nf; f++) {
              const int nv = ncomp(f);
              for (int c = 0; c < nv; c++) {
                const cplx *b = buf + f * v3 + c + (size_t)nv * a;
                cplx *o = out[f] + c + nv * (j + (size_t)ncur * q0);
                for (int d = 0; d < nb; d++) o[(size_t)nv * ncur * d] += w * b[(size_t)nv * nbf * d];
              }
            }
          }
        }
      }
    }
    free(buf);
  }
  return status;
}

/* Plane-wave moments of the unknowns: out (n, 3, nd), out[i + n (c + 3 d)] = int f_i exp(ik d.y) dS
   (rot: n x f_i). */
BENCH int pmb_pw(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int rot, int nd,
                 const double *dirs, int order, long n, cplx *out, int threads) {
  return by_unknown(lib, S, kre, kim, rot, 1, nd, dirs, order, n, &out, threads);
}

/* Radiation vectors of ncur coefficient sets cur (n, ncur): out (3, ncur, nd),
   out[c + 3 (j + ncur d)] = sum_i cur(i, j) int f_i exp(ik d.y) dS.  Far field: d = -rhat. */
BENCH int pmb_far(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int ncur,
                  const cplx *cur, long n, int nd, const double *dirs, int order, cplx *out,
                  int threads) {
  return by_current(lib, S, kre, kim, ncur, cur, n, 1, nd, dirs, 32, order, &out, threads);
}

/* Potentials of ncur coefficient sets cur (n, ncur) at np points off the surface: a, gphi, c
   (3, ncur, np), phi (ncur, np); A = int g J, Phi = int g div J, gphi = grad Phi, c = curl A,
   g = exp(ikR)/(4 pi R). */
BENCH int pmb_near(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int ncur,
                   const cplx *cur, long n, int np, const double *pts, int order, cplx *a,
                   cplx *phi, cplx *gphi, cplx *c, int threads) {
  cplx *const out[4] = {a, gphi, c, phi};
  return by_current(lib, S, kre, kim, ncur, cur, n, 4, np, pts, task_size(np, 16), order, out, threads);
}

/* Potentials of each unknown (rot: n x f) at np points (dipole excitation by reciprocity): a, gphi,
   c (n, 3, np), phi (n, np), a[i + n (x + 3 d)]. */
BENCH int pmb_point(const pmb_lib *lib, const pmb_surf *S, double kre, double kim, int rot, int np,
                    const double *pts, int order, long n, cplx *a, cplx *phi, cplx *gphi, cplx *c,
                    int threads) {
  cplx *const out[4] = {a, gphi, c, phi};
  return by_unknown(lib, S, kre, kim, rot, 4, np, pts, order, n, out, threads);
}

/* Sets the threads of the next calls (0: the count at the start, OMP_NUM_THREADS or all cores; < 0: no
   change); returns them, 1 without OpenMP. */
BENCH int pmb_threads(int threads) {
#ifdef _OPENMP
  static int start = 0;
  if (!start) start = omp_get_max_threads();
  if (threads < 0) return omp_get_max_threads();
  omp_set_num_threads(threads ? threads : start);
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
