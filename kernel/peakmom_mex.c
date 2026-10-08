/* MATLAB/Octave gateway of PEAKMOM, r = peakmom(cmd, ...): commands and layouts in
   ../docs/peakmom.tex.  Build with build_mex.m, or mex -R2018a -output peakmom peakmom_mex.c
   (MATLAB R2018a or later), mkoctfile --mex -R2018a -o peakmom peakmom_mex.c (Octave 8.4 or
   later); interleaved complex API only, no separate-complex path.  The library next to
   the gateway (PEAKMOM_DLL overrides) is loaded at the first call: the widest of peakmom_v4
   and peakmom_v3 the CPU runs, else peakmom.  Arrays are column-major as in the C API; the
   library writes the interleaved complex outputs in place. */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE /* dladdr and Dl_info on glibc */
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mex.h"
#if !MX_HAS_INTERLEAVED_COMPLEX
#error "the interleaved complex API is needed: mex -R2018a, mkoctfile --mex -R2018a"
#endif
#ifdef _WIN32
#include <windows.h>
#define LIB_OPEN(path) ((void *)LoadLibraryA(path))
#define LIB_SYM(lib, name) ((void *)GetProcAddress((HMODULE)(lib), name))
#define LIB_EXT ".dll"
#else
#include <dlfcn.h>
#define LIB_OPEN(path) dlopen(path, RTLD_NOW)
#define LIB_SYM(lib, name) dlsym(lib, name)
#ifdef __APPLE__
#define LIB_EXT ".dylib"
#else
#define LIB_EXT ".so"
#endif
#endif

typedef struct { double tol, far_ratio, snap; int fixed_order, threads; } opts_t;
typedef const opts_t *o_t;
typedef const double *in_t;
typedef double *out_t;
static int (*f_version)(int *, int *, int *);
static int (*f_error)(char *, int);
static int (*f_defaults)(opts_t *);
static int (*f_basis)(int, in_t, int *, int *, out_t, out_t, out_t);
static int (*f_moments)(in_t, in_t, double, double, int, int, o_t, out_t, out_t, out_t, out_t,
                        out_t);
static int (*f_points)(in_t, double, double, int, int, in_t, o_t, out_t, out_t, out_t, out_t);
static int (*f_pw)(in_t, double, double, int, int, in_t, o_t, out_t, out_t);
static int (*f_pairs)(int, in_t, in_t, double, double, int, int, int, int, int, in_t, in_t, in_t,
                      in_t, in_t, in_t, int, o_t, out_t, out_t, out_t, out_t, out_t, out_t, out_t,
                      int *);
static int (*f_blocks)(int, in_t, int, in_t, double, double, int, int, int, int, int, in_t, in_t,
                       in_t, in_t, in_t, in_t, int, int, o_t, out_t, out_t, out_t, out_t, out_t,
                       out_t, out_t, int *);

/* Loads the library once: PEAKMOM_DLL, else next to the gateway peakmom_v4, then peakmom_v3,
   when it runs on this CPU, else peakmom. */
static void load(void) {
  static const char *names[] = {"peakmom_version", "peakmom_get_last_error",
                                "peakmom_opts_default", "peakmom_basis_builtin",
                                "peakmom_eval_moments_pair", "peakmom_eval_point_moments",
                                "peakmom_eval_pw_moments", "peakmom_eval_tested_pairs",
                                "peakmom_eval_tested_blocks"};
  void **slots[] = {(void **)&f_version, (void **)&f_error,  (void **)&f_defaults,
                    (void **)&f_basis,   (void **)&f_moments, (void **)&f_points,
                    (void **)&f_pw,      (void **)&f_pairs,   (void **)&f_blocks};
  static const char *libs[] = {"peakmom_v4", "peakmom_v3", "peakmom"};
  char dir[4096] = "", path[4200] = "";
  void *lib = NULL;
  int (*wide)(void);
  size_t i, w;
#ifdef _WIN32
  HMODULE self;
  if (f_blocks) return;
  if (GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS, (LPCSTR)&f_blocks, &self) &&
      GetModuleFileNameA(self, dir, sizeof dir) == sizeof dir)
    mexErrMsgIdAndTxt("peakmom:load", "the gateway's path is too long");
#else
  Dl_info info;
  if (f_blocks) return;
  if (dladdr((void *)&f_blocks, &info) && info.dli_fname &&
      snprintf(dir, sizeof dir, "%s", info.dli_fname) >= (int)sizeof dir)
    mexErrMsgIdAndTxt("peakmom:load", "the gateway's path is too long");
#endif
  for (i = strlen(dir); i > 0 && dir[i - 1] != '/' && dir[i - 1] != '\\'; i--) dir[i - 1] = '\0';
  if (getenv("PEAKMOM_DLL")) lib = LIB_OPEN(getenv("PEAKMOM_DLL"));
  for (w = 0; !lib && w < 3; w++) {  /* the widest instruction set of the CPU, else baseline */
    snprintf(path, sizeof path, "%s%s" LIB_EXT, dir, libs[w]);
    lib = LIB_OPEN(path);
    wide = lib && w < 2 ? (int (*)(void))LIB_SYM(lib, w ? "peakmom_cpu_v3" : "peakmom_cpu_v4")
                        : NULL;
    if (w < 2 && (!wide || !wide())) lib = NULL;
  }
  if (!lib) mexErrMsgIdAndTxt("peakmom:load", "cannot load the PEAKMOM library %s", path);
  for (i = 0; i < sizeof names / sizeof *names; i++)
    if (!(*slots[i] = LIB_SYM(lib, names[i])))
      mexErrMsgIdAndTxt("peakmom:load", "%s is missing", names[i]);
}

/* Status 0 or 5 (tolerance not met, values returned) as a scalar; any other is an error. */
static mxArray *checked(int status) {
  char msg[256];
  if (status != 0 && status != 5) {
    f_error(msg, sizeof msg);
    mexErrMsgIdAndTxt("peakmom:status", "%s", msg);
  }
  return mxCreateDoubleScalar(status);
}

/* Options from a struct with any of tol, far_ratio, snap, fixed_order, threads; absent or []:
   the defaults. */
static opts_t options(int nrhs, const mxArray **prhs, int at) {
  opts_t o;
  const mxArray *s = at < nrhs ? prhs[at] : NULL, *f;
  f_defaults(&o);
  if (s && mxIsStruct(s)) {
    if ((f = mxGetField(s, 0, "tol"))) o.tol = mxGetScalar(f);
    if ((f = mxGetField(s, 0, "far_ratio"))) o.far_ratio = mxGetScalar(f);
    if ((f = mxGetField(s, 0, "snap"))) o.snap = mxGetScalar(f);
    if ((f = mxGetField(s, 0, "fixed_order"))) o.fixed_order = (int)mxGetScalar(f);
    if ((f = mxGetField(s, 0, "threads"))) o.threads = (int)mxGetScalar(f);
  }
  return o;
}

/* Real array of at least n elements at argument at. */
static in_t reals(int nrhs, const mxArray **prhs, int at, size_t n) {
  if (at >= nrhs || !mxIsDouble(prhs[at]) || mxIsComplex(prhs[at]) ||
      mxGetNumberOfElements(prhs[at]) < n)
    mexErrMsgIdAndTxt("peakmom:argument", "argument %d: %d reals expected", at + 1, (int)n);
  return mxGetDoubles(prhs[at]);
}

/* Scalar at argument at (the real part), else the default. */
static double scalar(int nrhs, const mxArray **prhs, int at, double value) {
  return at < nrhs && !mxIsEmpty(prhs[at]) ? mxGetScalar(prhs[at]) : value;
}

/* Real part of the wavenumber at argument at, the imaginary part in kim. */
static double wavenumber(int nrhs, const mxArray **prhs, int at, double *kim) {
  if (at < nrhs && mxIsComplex(prhs[at]) && !mxIsDouble(prhs[at]))
    mexErrMsgIdAndTxt("peakmom:argument", "argument %d: complex wavenumber must be double", at + 1);
  *kim = at < nrhs && mxIsDouble(prhs[at]) && mxIsComplex(prhs[at]) && !mxIsEmpty(prhs[at])
             ? mxGetComplexDoubles(prhs[at])->imag : 0;
  return scalar(nrhs, prhs, at, 0);
}

/* Zeroed output array of the dimensions, complex or real, and in *x its data, which the
   library writes in place; not wanted: [] and *x = NULL. */
static mxArray *output(int wanted, mxComplexity c, int ndim, const mwSize *dims, out_t *x) {
  static double none[2];
  mxArray *a;
  *x = NULL;
  if (!wanted) return mxCreateDoubleMatrix(0, 0, mxREAL);
  a = mxCreateNumericArray(ndim, dims, mxDOUBLE_CLASS, c);
  *x = c == mxCOMPLEX ? (out_t)mxGetComplexDoubles(a) : mxGetDoubles(a);
  if (!*x) *x = none;  /* no elements: a valid address the library never writes */
  return a;
}

void mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) {
  char cmd[32] = "";
  double kre, kim, est;
  int p, m, i, st;
  opts_t o;
  (void)nlhs;
  if (nrhs < 1 || mxGetString(prhs[0], cmd, sizeof cmd))
    mexErrMsgIdAndTxt("peakmom:argument", "command expected");
  load();
  if (!strcmp(cmd, "version")) {
    int v[3];
    f_version(&v[0], &v[1], &v[2]);
    plhs[0] = mxCreateDoubleMatrix(1, 3, mxREAL);
    for (i = 0; i < 3; i++) mxGetDoubles(plhs[0])[i] = v[i];
  } else if (!strcmp(cmd, "basis")) {
    /* ('basis', family, v): fk (3, 3, 3), df and dnxf (3, 3) of family 1 RWG or 2 n x RWG */
    const char *fields[] = {"fk", "df", "dnxf"};
    const mwSize d3[] = {3, 3, 3};
    out_t x[3];
    int nbf;
    plhs[0] = mxCreateStructMatrix(1, 1, 3, fields);
    for (i = 0; i < 3; i++)
      mxSetFieldByNumber(plhs[0], 0, i, output(1, mxREAL, 3 - !!i, d3, &x[i]));
    st = f_basis((int)scalar(nrhs, prhs, 1, 1), reals(nrhs, prhs, 2, 9), &p, &nbf, x[0], x[1],
                 x[2]);
    mxDestroyArray(checked(st));
  } else if (!strcmp(cmd, "moments")) {
    /* ('moments', vt, vs, k, p, parts, opts): A, C (M, M) and B, D (M, M, 3) */
    const char *fields[] = {"A", "B", "C", "D", "est", "status"};
    int parts = (int)scalar(nrhs, prhs, 5, 15);
    out_t z[4];
    p = (int)scalar(nrhs, prhs, 4, 1);
    m = (p + 1) * (p + 2) / 2;
    o = options(nrhs, prhs, 6);
    kre = wavenumber(nrhs, prhs, 3, &kim);
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    for (i = 0; i < 4; i++) {
      const mwSize dims[] = {(mwSize)m, (mwSize)m, 3};
      mxSetField(plhs[0], 0, fields[i],
                 output(parts >> i & 1, mxCOMPLEX, i & 1 ? 3 : 2, dims, &z[i]));
    }
    st = f_moments(reals(nrhs, prhs, 1, 9), reals(nrhs, prhs, 2, 9), kre, kim, p, parts, &o, z[0],
                   z[1], z[2], z[3], &est);
    mxSetField(plhs[0], 0, "status", checked(st));
    mxSetField(plhs[0], 0, "est", mxCreateDoubleScalar(est));
  } else if (!strcmp(cmd, "points") || !strcmp(cmd, "pw")) {
    /* ('points', vs, k, x, p, opts): S, Sp (M, n) and gradS (3, M, n) at the points x (3, n);
       ('pw', vs, k, d, p, opts): P (M, n) for the unit directions d (3, n) */
    const char *fields[] = {"S", "Sp", "gradS", "P", "est", "status"};
    int n = nrhs > 3 ? (int)(mxGetNumberOfElements(prhs[3]) / 3) : 0, pw = cmd[1] == 'w';
    out_t s, sp, gs;
    p = (int)scalar(nrhs, prhs, 4, 1);
    m = (p + 1) * (p + 2) / 2;
    o = options(nrhs, prhs, 5);
    kre = wavenumber(nrhs, prhs, 2, &kim);
    const mwSize d2[] = {(mwSize)m, (mwSize)n}, d3[] = {3, (mwSize)m, (mwSize)n};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, pw ? "P" : "S", output(1, mxCOMPLEX, 2, d2, &s));
    mxSetField(plhs[0], 0, "Sp", output(!pw, mxCOMPLEX, 2, d2, &sp));
    mxSetField(plhs[0], 0, "gradS", output(!pw, mxCOMPLEX, 3, d3, &gs));
    st = pw ? f_pw(reals(nrhs, prhs, 1, 9), kre, kim, p, n, reals(nrhs, prhs, 3, 3), &o, s, &est)
            : f_points(reals(nrhs, prhs, 1, 9), kre, kim, p, n, reals(nrhs, prhs, 3, 3), &o, s,
                       sp, gs, &est);
    mxSetField(plhs[0], 0, "status", checked(st));
    mxSetField(plhs[0], 0, "est", mxCreateDoubleScalar(est));
  } else if (!strcmp(cmd, "blocks") || !strcmp(cmd, "pairs")) {
    /* ('blocks', vt, vs, k, ops, sym, opts, fam, p, nbf, tabt, tabs): every pair of the two
       lists, blocks (nbf_t, nbf_s, nt, ns); ('pairs', ...): the same arguments for the stacked
       pairs (i, i), blocks (nbf_t, nbf_s, n).  fam [fam_t fam_s] (default RWG), nbf [nbf_t
       nbf_s], tabt and tabs {fk, df, dnxf}: the caller tables of family 0. */
    const char *fields[] = {"L", "nL", "K", "nK", "i4K", "i4nK", "est", "status"};
    int grid = cmd[0] == 'b', nt = nrhs > 1 ? (int)(mxGetNumberOfElements(prhs[1]) / 9) : 0;
    int ns = nrhs > 2 ? (int)(mxGetNumberOfElements(prhs[2]) / 9) : 0;
    int ops = (int)scalar(nrhs, prhs, 4, 1), sym = (int)scalar(nrhs, prhs, 5, 0);
    int fam[2] = {1, 1}, nbf[2] = {3, 3}, np = grid ? nt * ns : nt, *status;
    in_t tab[6] = {NULL, NULL, NULL, NULL, NULL, NULL}, vt, vs;
    out_t z[4], i4[2], e, x;
    mxArray *a;
    p = (int)scalar(nrhs, prhs, 8, 1);
    m = (p + 1) * (p + 2) / 2;
    o = options(nrhs, prhs, 6);
    kre = wavenumber(nrhs, prhs, 3, &kim);
    vt = reals(nrhs, prhs, 1, 9);
    vs = reals(nrhs, prhs, 2, 9);
    if (!grid && ns != nt) mexErrMsgIdAndTxt("peakmom:argument", "pairs: unequal lists");
    for (i = 0; i < 2; i++) {
      if (nrhs > 7 && !mxIsEmpty(prhs[7])) fam[i] = (int)reals(nrhs, prhs, 7, 2)[i];
      if (nrhs > 9 && !mxIsEmpty(prhs[9])) nbf[i] = (int)reals(nrhs, prhs, 9, 2)[i];
    }
    for (i = 0; i < 6; i++)
      if (fam[i / 3] == 0) {
        int at = 10 + i / 3;
        size_t need = (size_t)(i % 3 ? 1 : 3) * m * nbf[i / 3] * (i < 3 ? nt : ns);
        a = nrhs > at && mxIsCell(prhs[at]) && mxGetNumberOfElements(prhs[at]) == 3
                ? mxGetCell(prhs[at], i % 3) : NULL;
        if (!a || !mxIsDouble(a) || mxIsComplex(a) || mxGetNumberOfElements(a) != need)
          mexErrMsgIdAndTxt("peakmom:argument", "argument %d: {fk, df, dnxf}, table %d of %d reals",
                            at + 1, i % 3 + 1, (int)need);
        tab[i] = mxGetDoubles(a);
      }
    {
      const mwSize dims[] = {(mwSize)nbf[0], (mwSize)nbf[1], (mwSize)nt, (mwSize)ns};
      const mwSize each[] = {(mwSize)nt, (mwSize)(grid ? ns : 1)};
      plhs[0] = mxCreateStructMatrix(1, 1, 8, fields);
      for (i = 0; i < 4; i++)
        mxSetField(plhs[0], 0, fields[i], output(ops >> i & 1, mxCOMPLEX, 3 + grid, dims, &z[i]));
      for (i = 0; i < 2; i++)
        mxSetField(plhs[0], 0, fields[4 + i],
                   output(ops >> (i + 2) & 1, mxREAL, 3 + grid, dims, &i4[i]));
      mxSetField(plhs[0], 0, "est", output(1, mxREAL, 2, each, &e));
      mxSetField(plhs[0], 0, "status", output(1, mxREAL, 2, each, &x));
    }
    status = (int *)mxCalloc((size_t)np + 1, sizeof(int));
    st = grid ? f_blocks(nt, vt, ns, vs, kre, kim, fam[0], fam[1], p, nbf[0], nbf[1], tab[0],
                         tab[1], tab[2], tab[3], tab[4], tab[5], ops, sym, &o, z[0], z[1], z[2],
                         z[3], i4[0], i4[1], e, status)
              : f_pairs(nt, vt, vs, kre, kim, fam[0], fam[1], p, nbf[0], nbf[1], tab[0], tab[1],
                        tab[2], tab[3], tab[4], tab[5], ops, &o, z[0], z[1], z[2], z[3], i4[0],
                        i4[1], e, status);
    mxDestroyArray(checked(st));
    for (i = 0; i < np; i++) x[i] = status[i];
    mxFree(status);
  } else {
    mexErrMsgIdAndTxt("peakmom:argument", "unknown command %s", cmd);
  }
}
