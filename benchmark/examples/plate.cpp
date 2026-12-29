// PEAKMOM tutorial in C++: bistatic RCS of a 1 x 1 wavelength PEC plate, RWG Galerkin EFIE.
// Build: c++ -std=c++11 plate.cpp $(pkg-config --cflags --libs peakmom) -Wl,-rpath,<prefix>/lib.
// Prints 3 lines; the first: sigma( 0 deg) =  10.2295 dB.  e^{-iwt}; complex data cross peakmom.h as std::complex<double>.
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "peakmom.h"

using cplx = std::complex<double>;
constexpr int N = 8, NT = 2 * N * N;
constexpr double PI = 3.14159265358979323846, ETA = 376.730313668;
static double verts[NT][9];  // triangles: 3 vertices x 3 coordinates
static int tri[NT][3], dof[NT][3], n;  // signed unknown +-(1..n) per half function, 0: rim

// An exception unless st is PEAKMOM_OK.
static void check(int st) {
  static const char *name[] = {"OK", "NULL_ARGUMENT", "INVALID_ARGUMENT", "NONFINITE", "DEGENERATE"};
  if (st != PEAKMOM_OK) throw std::runtime_error(std::string("PEAKMOM_") + name[st]);
}

// RWG half function f_a = l_a/(2A) (r - p_a) at vertex j: fk[c + 3*(j + 3*a)].
static void rwg(const double *v, double *fk) {
  double e1[3], e2[3];
  for (int c = 0; c < 3; c++) e1[c] = v[3 + c] - v[c], e2[c] = v[6 + c] - v[c];
  double n[3] = {e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
                 e1[0] * e2[1] - e1[1] * e2[0]};
  double a2 = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
  for (int a = 0; a < 3; a++) {
    const double *p = v + 3 * ((a + 1) % 3), *q = v + 3 * ((a + 2) % 3);
    double l = std::sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) +
                         (p[2] - q[2]) * (p[2] - q[2]));
    for (int j = 0; j < 3; j++)
      for (int c = 0; c < 3; c++) fk[c + 3 * (j + 3 * a)] = l / a2 * (v[3 * j + c] - v[3 * a + c]);
  }
}

// 5. Excitation: <f, u exp(ik d.r)> per unknown, from the plane-wave moments.
static std::vector<cplx> tested_wave(const double *u, const double *d, double k) {
  std::vector<cplx> out(n);
  double fk[27];
  cplx P[3];
  for (int t = 0; t < NT; t++) {
    rwg(verts[t], fk);
    check(peakmom_eval_pw_moments(verts[t], k, 0, 1, 1, d, 0, P));
    for (int a = 0; a < 3; a++)
      for (int j = 0; dof[t][a] && j < 3; j++)
        for (int c = 0; c < 3; c++)
          out[std::abs(dof[t][a]) - 1] +=
              (dof[t][a] > 0 ? 1. : -1.) * u[c] * fk[c + 3 * (j + 3 * a)] * P[j];
  }
  return out;
}

// Solution of Z x = b by Gaussian elimination with partial pivoting (Z row-major, n x n).
static std::vector<cplx> solve(std::vector<cplx> Z, std::vector<cplx> b) {
  for (int i = 0; i < n; i++) {
    int piv = i;
    for (int r = i + 1; r < n; r++)
      if (std::abs(Z[r * n + i]) > std::abs(Z[piv * n + i])) piv = r;
    for (int j = 0; j < n; j++) std::swap(Z[i * n + j], Z[piv * n + j]);
    std::swap(b[i], b[piv]);
    for (int r = i + 1; r < n; r++) {
      cplx s = Z[r * n + i] / Z[i * n + i];
      for (int j = i; j < n; j++) Z[r * n + j] -= s * Z[i * n + j];
      b[r] -= s * b[i];
    }
  }
  for (int i = n - 1; i >= 0; i--) {
    for (int j = i + 1; j < n; j++) b[i] -= Z[i * n + j] * b[j];
    b[i] /= Z[i * n + i];
  }
  return b;
}

int main() try {
  const double k = 2 * PI, xhat[3] = {1, 0, 0}, down[3] = {0, 0, -1};

  // 1. Mesh: the caller's; the library sees each triangle as 3 x 3 vertex coordinates.
  for (int c = 0; c < N * N; c++) {
    int i0 = c / N * (N + 1) + c % N, lo[3] = {i0, i0 + 1, i0 + N + 2},
        up[3] = {i0, i0 + N + 2, i0 + N + 1};
    for (int a = 0; a < 3; a++) tri[c][a] = lo[a], tri[N * N + c][a] = up[a];
  }
  for (int t = 0; t < NT; t++)
    for (int a = 0; a < 3; a++) {
      verts[t][3 * a] = double(tri[t][a] % (N + 1)) / N;
      verts[t][3 * a + 1] = double(tri[t][a] / (N + 1)) / N;
    }

  // 2. RWG unknowns: the two half functions of an interior edge, signed + and -.
  for (int t = 0; t < NT; t++)
    for (int a = 0; a < 3; a++)
      for (int s = 0; s < t; s++)
        for (int b = 0; b < 3; b++)
          if (tri[s][(b + 1) % 3] == tri[t][(a + 2) % 3] &&
              tri[s][(b + 2) % 3] == tri[t][(a + 1) % 3])
            dof[s][b] = ++n, dof[t][a] = -n;

  // 3-4. Pair blocks zl[a + 3*b] of the half functions, added into Z = eta T L T^T; solve Z I = V.
  std::vector<cplx> Z(n * n);
  cplx zl[9];
  for (int s = 0; s < NT; s++)
    for (int t = 0; t < NT; t++) {
      check(peakmom_rwg_pair(verts[t], verts[s], k, 0,       // test, source, k = k + 0i
                             PEAKMOM_OP_L, 0,                // operator L, default order
                             zl, nullptr, nullptr, nullptr,  // L; no nL, K, nK
                             nullptr, nullptr));             // no identity terms
      for (int b = 0; b < 3; b++)
        for (int a = 0; a < 3; a++)
          if (dof[t][a] && dof[s][b])
            Z[(std::abs(dof[t][a]) - 1) * n + std::abs(dof[s][b]) - 1] +=
                ((dof[t][a] > 0) == (dof[s][b] > 0) ? ETA : -ETA) * zl[a + 3 * b];
    }
  std::vector<cplx> cur = solve(std::move(Z), tested_wave(xhat, down, k));

  // 6. RCS: far field from the step-5 moments at d = -r; sigma/lambda^2 of E_theta, phi = 0.
  for (int deg = 0; deg <= 60; deg += 30) {
    double th = deg * PI / 180, that[3] = {std::cos(th), 0, -std::sin(th)},
           mr[3] = {-std::sin(th), 0, -std::cos(th)};
    std::vector<cplx> w = tested_wave(that, mr, k);
    cplx far = 0;
    for (int i = 0; i < n; i++) far += cur[i] * w[i];
    std::printf("sigma(%2d deg) = %8.4f dB\n", deg,
                10 * std::log10(4 * PI * std::norm(far * k * ETA / (4 * PI))));
  }
  return 0;
} catch (const std::exception &e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
