/* MATLAB/Octave gateway, r = peakmom(cmd, ...): version, pair, points, pw; commands, layouts: ../docs/peakmom.tex.
   Build: build_mex.m, or mex -R2018a -output peakmom peakmom_mex.c (MATLAB >= R2018a),
   mkoctfile --mex -R2018a -o peakmom peakmom_mex.c (Octave >= 8.4); interleaved complex
   only.  First call loads the library next to the gateway (PEAKMOM_DLL overrides): widest
   of peakmom_v4, peakmom_v3 the CPU runs, else peakmom.  Column-major; library writes
   complex outputs in place. */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE /* glibc dladdr, Dl_info */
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

typedef const double *in_t;
typedef double *out_t;
static int (*f_version)(int *, int *, int *);
static int (*f_pair)(in_t, in_t, double, double, int, int, int, int, int, in_t, in_t, in_t, in_t,
                     in_t, in_t, int, int, out_t, out_t, out_t, out_t, out_t, out_t);
static int (*f_points)(in_t, double, double, int, int, in_t, int, out_t, out_t, out_t);
static int (*f_pw)(in_t, double, double, int, in_t, int, out_t);

/* Loads library once: PEAKMOM_DLL, else peakmom_v4, peakmom_v3 (if CPU runs it), peakmom
   next to the gateway. */
static void load(void) {
  static const char *names[] = {"peakmom_version", "peakmom_eval_tested_pair",
                                "peakmom_eval_point_moments", "peakmom_eval_pw_moment"};
  void **slots[] = {(void **)&f_version, (void **)&f_pair, (void **)&f_points, (void **)&f_pw};
  static const char *libs[] = {"peakmom_v4", "peakmom_v3", "peakmom"};
  char dir[4096] = "", path[4200] = "";
  void *lib = NULL;
  int (*wide)(void);
  size_t i, w;
#ifdef _WIN32
  HMODULE self;
  if (f_pair) return;
  if (GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS, (LPCSTR)&f_pair, &self) &&
      GetModuleFileNameA(self, dir, sizeof dir) == sizeof dir)
    mexErrMsgIdAndTxt("peakmom:load", "the gateway's path is too long");
#else
  Dl_info info;
  if (f_pair) return;
  if (dladdr((void *)&f_pair, &info) && info.dli_fname &&
      snprintf(dir, sizeof dir, "%s", info.dli_fname) >= (int)sizeof dir)
    mexErrMsgIdAndTxt("peakmom:load", "the gateway's path is too long");
#endif
  for (i = strlen(dir); i > 0 && dir[i - 1] != '/' && dir[i - 1] != '\\'; i--) dir[i - 1] = '\0';
  if (getenv("PEAKMOM_DLL")) lib = LIB_OPEN(getenv("PEAKMOM_DLL"));
  for (w = 0; !lib && w < 3; w++) {  /* widest CPU ISA, else baseline */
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

/* Status 0 as scalar; others raise an error. */
static mxArray *checked(int status) {
  if (status != 0) mexErrMsgIdAndTxt("peakmom:status", "status %d", status);
  return mxCreateDoubleScalar(status);
}

/* Real array, >= n elements, at argument at. */
static in_t reals(int nrhs, const mxArray **prhs, int at, size_t n) {
  if (at >= nrhs || !mxIsDouble(prhs[at]) || mxIsComplex(prhs[at]) ||
      mxGetNumberOfElements(prhs[at]) < n)
    mexErrMsgIdAndTxt("peakmom:argument", "argument %d: %d reals expected", at + 1, (int)n);
  return mxGetDoubles(prhs[at]);
}

/* Scalar (real part) at argument at, else default. */
static double scalar(int nrhs, const mxArray **prhs, int at, double value) {
  return at < nrhs && !mxIsEmpty(prhs[at]) ? mxGetScalar(prhs[at]) : value;
}

/* Wavenumber at argument at: real part returned, imaginary in kim. */
static double wavenumber(int nrhs, const mxArray **prhs, int at, double *kim) {
  if (at < nrhs && mxIsComplex(prhs[at]) && !mxIsDouble(prhs[at]))
    mexErrMsgIdAndTxt("peakmom:argument", "argument %d: complex wavenumber must be double", at + 1);
  *kim = at < nrhs && mxIsDouble(prhs[at]) && mxIsComplex(prhs[at]) && !mxIsEmpty(prhs[at])
             ? mxGetComplexDoubles(prhs[at])->imag : 0;
  return scalar(nrhs, prhs, at, 0);
}

/* Zeroed output array (complex or real), data in *x for the library; unwanted: [],
   *x = NULL. */
static mxArray *output(int wanted, mxComplexity c, int ndim, const mwSize *dims, out_t *x) {
  static double none[2];
  mxArray *a;
  *x = NULL;
  if (!wanted) return mxCreateDoubleMatrix(0, 0, mxREAL);
  a = mxCreateNumericArray(ndim, dims, mxDOUBLE_CLASS, c);
  *x = c == mxCOMPLEX ? (out_t)mxGetComplexDoubles(a) : mxGetDoubles(a);
  if (!*x) *x = none;  /* empty: valid address, never written */
  return a;
}

void mexFunction(int nlhs, mxArray **plhs, int nrhs, const mxArray **prhs) {
  char cmd[32] = "";
  double kre, kim;
  int p, m, i, st;
  (void)nlhs;
  if (nrhs < 1 || mxGetString(prhs[0], cmd, sizeof cmd))
    mexErrMsgIdAndTxt("peakmom:argument", "command expected");
  load();
  if (!strcmp(cmd, "version")) {
    int v[3];
    f_version(&v[0], &v[1], &v[2]);
    plhs[0] = mxCreateDoubleMatrix(1, 3, mxREAL);
    for (i = 0; i < 3; i++) mxGetDoubles(plhs[0])[i] = v[i];
  } else if (!strcmp(cmd, "points") || !strcmp(cmd, "pw")) {
    /* ('points', vs, k, x, p, order): S, Sp (M, n), gradS (3, M, n) at x (3, n);
       ('pw', vs, k, d, p, order): P (M), unit direction d (3) */
    const char *fields[] = {"S", "Sp", "gradS", "P"};
    int n = nrhs > 3 ? (int)(mxGetNumberOfElements(prhs[3]) / 3) : 0, pw = cmd[1] == 'w';
    int order = (int)scalar(nrhs, prhs, 5, 0);
    out_t s, sp, gs;
    p = (int)scalar(nrhs, prhs, 4, 1);
    m = (p + 1) * (p + 2) / 2;
    kre = wavenumber(nrhs, prhs, 2, &kim);
    if (pw) n = 1;
    const mwSize d2[] = {(mwSize)m, (mwSize)n}, d3[] = {3, (mwSize)m, (mwSize)n};
    plhs[0] = mxCreateStructMatrix(1, 1, 4, fields);
    mxSetField(plhs[0], 0, pw ? "P" : "S", output(1, mxCOMPLEX, 2, d2, &s));
    mxSetField(plhs[0], 0, "Sp", output(!pw, mxCOMPLEX, 2, d2, &sp));
    mxSetField(plhs[0], 0, "gradS", output(!pw, mxCOMPLEX, 3, d3, &gs));
    st = pw ? f_pw(reals(nrhs, prhs, 1, 9), kre, kim, p, reals(nrhs, prhs, 3, 3), order, s)
            : f_points(reals(nrhs, prhs, 1, 9), kre, kim, p, n, reals(nrhs, prhs, 3, 3), order, s,
                       sp, gs);
    mxDestroyArray(checked(st));
  } else if (!strcmp(cmd, "pair")) {
    /* ('pair', vt, vs, k, ops, order, fam, p, nbf, tabt, tabs): blocks (nbf_t, nbf_s).
       fam [fam_t fam_s] (default RWG), nbf [nbf_t nbf_s], tabt, tabs {fk, df, dnxf}: family 0
       caller tables. */
    const char *fields[] = {"L", "nL", "K", "nK", "i4K", "i4nK"};
    int ops = (int)scalar(nrhs, prhs, 4, 1), order = (int)scalar(nrhs, prhs, 5, 0);
    int fam[2] = {1, 1}, nbf[2] = {3, 3};
    in_t tab[6] = {NULL, NULL, NULL, NULL, NULL, NULL};
    out_t z[4], i4[2];
    mxArray *a;
    p = (int)scalar(nrhs, prhs, 7, 1);
    m = (p + 1) * (p + 2) / 2;
    kre = wavenumber(nrhs, prhs, 3, &kim);
    for (i = 0; i < 2; i++) {
      if (nrhs > 6 && !mxIsEmpty(prhs[6])) fam[i] = (int)reals(nrhs, prhs, 6, 2)[i];
      if (nrhs > 8 && !mxIsEmpty(prhs[8])) nbf[i] = (int)reals(nrhs, prhs, 8, 2)[i];
    }
    for (i = 0; i < 6; i++)
      if (fam[i / 3] == 0) {
        int at = 9 + i / 3;
        size_t need = (size_t)(i % 3 ? 1 : 3) * m * nbf[i / 3];
        a = nrhs > at && mxIsCell(prhs[at]) && mxGetNumberOfElements(prhs[at]) == 3
                ? mxGetCell(prhs[at], i % 3) : NULL;
        if (!a || !mxIsDouble(a) || mxIsComplex(a) || mxGetNumberOfElements(a) != need)
          mexErrMsgIdAndTxt("peakmom:argument", "argument %d: {fk, df, dnxf}, table %d of %d reals",
                            at + 1, i % 3 + 1, (int)need);
        tab[i] = mxGetDoubles(a);
      }
    {
      const mwSize dims[] = {(mwSize)nbf[0], (mwSize)nbf[1]};
      plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
      for (i = 0; i < 4; i++)
        mxSetField(plhs[0], 0, fields[i], output(ops >> i & 1, mxCOMPLEX, 2, dims, &z[i]));
      for (i = 0; i < 2; i++)
        mxSetField(plhs[0], 0, fields[4 + i], output(ops >> (i + 2) & 1, mxREAL, 2, dims, &i4[i]));
    }
    st = f_pair(reals(nrhs, prhs, 1, 9), reals(nrhs, prhs, 2, 9), kre, kim, fam[0], fam[1], p, nbf[0],
                nbf[1], tab[0], tab[1], tab[2], tab[3], tab[4], tab[5], ops, order, z[0], z[1], z[2],
                z[3], i4[0], i4[1]);
    mxDestroyArray(checked(st));
  } else {
    mexErrMsgIdAndTxt("peakmom:argument", "unknown command %s", cmd);
  }
}
