! C ABI contract, determinism of batched and threaded calls, and the tested operator
! blocks against direct integration.

program test_api
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int, c_int64_t, &
       c_loc, c_null_ptr
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_quadrature, only: pm_gauss_1d
  use pm_geom, only: cross3
  use pm_shapes, only: pm_shape_nodes
  use pm_api, only: peakmom_opts, peakmom_version, peakmom_opts_default, &
       peakmom_basis_builtin, peakmom_eval_moments_pair, peakmom_eval_point_moments, &
       peakmom_eval_pw_moments, peakmom_eval_tested_pair, peakmom_eval_tested_pairs, &
       peakmom_eval_tested_blocks

  implicit none

! Local variables
  real(c_double) :: vt(9), vs(9), vbt(9, 64), vbs(9, 64), fk(3, 3, 3), df(3, 3), dn(3, 3)
  real(c_double) :: est, eb(64), dirs(3, 1), unit(9), nan, x(3)
  complex(c_double_complex) :: s1(10, 1), sp1(10, 1), gs1(3, 10, 1)
  complex(c_double_complex) :: s2(10, 1), sp2(10, 1), gs2(3, 10, 1)
  real(c_double), target :: fkt(3, 3, 3, 1), dft(3, 3, 1), dnt(3, 3, 1)
  real(c_double), target :: r4(3, 3), r4b(3, 3)
  complex(c_double_complex) :: pm(3, 1)
  complex(c_double_complex), target :: zl(3, 3), znl(3, 3), zk(3, 3), znk(3, 3), a(3, 3)
  complex(c_double_complex), target :: zb(3, 3, 64), zb2(3, 3, 64), zd(3, 3, 4)
  complex(c_double_complex), target :: zg(3, 3, 4, 4), zg2(3, 3, 4, 4), zh(3, 3, 16)
  complex(c_double_complex) :: pw1(3, 130), pw2(3, 130), s3(3, 16), sp3(3, 16)
  complex(c_double_complex) :: gs3(3, 3, 16)
  complex(c_double_complex) :: s4(3, 16), sp4(3, 16), gs4(3, 3, 16)
  real(c_double) :: pts(3, 16), dirs2(3, 130), eg(16), vsnap(9)
  real(c_double), target :: r4g(3, 3, 4, 4), r4h(3, 3, 4, 4)
  real(c_double) :: vj(9), vj1(9), vc(9), m1(3, 3), m2(3, 3), tsave
  integer(c_int) :: v(3), p, nbf, stb(64), stg(16)
  type(peakmom_opts) :: o
  real(dp) :: k
  integer :: st, st2, i, nfail

  nfail = 0
  st = peakmom_version(v(1), v(2), v(3))
  call check(st.eq.0 .and. all(v.eq.[1, 2, 0]), 'version 1.2.0')
  st = peakmom_opts_default(o)
  call check(st.eq.0 .and. o%tol.eq.1.0e-8_dp .and. o%far_ratio.eq.0.25_dp .and. &
       o%snap.eq.1.0e-10_dp .and. o%fixed_order.eq.0 .and. o%threads.eq.0, 'opts default')
  o%tol = 1.0e-12_dp
  vt = [0.1_dp, -0.2_dp, 0.3_dp, 1.2_dp, 0.1_dp, 0.25_dp, 0.35_dp, 0.9_dp, 0.6_dp]
  vs = [2.6_dp, 1.1_dp, -0.9_dp, 3.4_dp, 1.9_dp, -1.0_dp, 2.9_dp, 1.2_dp, -0.1_dp]
  k = 3.0_dp

  ! Argument checks of the moment entry.
  st = peakmom_eval_moments_pair(vt, vt, 0.0_dp, 0.0_dp, 2, 1, o, c_loc(zd), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  call check(st.eq.0, 'static moments accepted')
  st = peakmom_eval_moments_pair(vt, vt, 1.0_dp, 0.0_dp, 4, 1, o, c_loc(zd), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  call check(st.eq.2, 'p = 4 rejected')
  st = peakmom_eval_moments_pair(vt, vt, 1.0_dp, 0.0_dp, 1, 2, o, c_loc(zd), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  call check(st.eq.1, 'null B rejected')
  st = peakmom_eval_moments_pair([vt(1:8), transfer(-1_c_int64_t, 1.0_dp)], vs, 1.0_dp, &
       0.0_dp, 1, 1, o, c_loc(zd), c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(st.eq.3, 'NaN vertex rejected')
  st = peakmom_eval_moments_pair([vt(1:3), vt(1:3), vt(4:6)], vs, 1.0_dp, 0.0_dp, 1, 1, &
       o, c_loc(zd), c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(st.eq.4, 'degenerate triangle rejected')

  ! All four blocks of a far RWG pair.
  st = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, o, c_loc(zl), &
       c_loc(znl), c_loc(zk), c_loc(znk), c_loc(r4), c_loc(r4b), est)
  call check(st.eq.0, 'far tested pair ok')
  call direct(vt, vs, k)

  ! The RWG functions of vs passed as caller tables.
  st = peakmom_basis_builtin(1, vs, p, nbf, fk, df, dn)
  fkt(:, :, :, 1) = fk
  dft(:, :, 1) = df
  dnt(:, :, 1) = dn
  st = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 0, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_loc(fkt), c_loc(dft), c_loc(dnt), 1, o, c_loc(a), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(maxval(abs(a - zl)).le.1.0e-15_dp*maxval(abs(zl)), &
       'tables path equals built-in RWG')

  ! 64 shifted copies of vt, every ninth replaced by vt with rotated vertices.
  do i = 1, 64
    vbt(:, i) = vt
    vbs(:, i) = vt + reshape(spread([1.2_dp + 0.05_dp*i, 0.3_dp, -0.2_dp], 2, 3), [9])
    if (modulo(i, 9).eq.0) vbs(:, i) = [vt(4:9), vt(1:3)]
  end do
  o%tol = 1.0e-8_dp
  o%threads = 1
  st = peakmom_eval_tested_pairs(64, vbt, vbs, k, -0.2_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(zb), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb, stb)
  o%threads = 4
  st = peakmom_eval_tested_pairs(64, vbt, vbs, k, -0.2_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(zb2), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb, stb)
  call check(all(abs(zb - zb2).le.0), 'bitwise identical at 1 and 4 threads')
  st = peakmom_eval_tested_pair(vbt(:, 5), vbs(:, 5), k, -0.2_dp, 1, 1, 1, 3, 3, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, &
       c_loc(a), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(all(abs(a - zb(:, :, 5)).le.0), 'batched equals single call')

  ! far_ratio carries the same pair down the far and the near path.
  o%tol = 1.0e-11_dp
  o%far_ratio = 1.0e-3_dp
  st = peakmom_eval_tested_pair(vt, vbs(:, 16), k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(a), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
  o%far_ratio = 100.0_dp
  st2 = peakmom_eval_tested_pair(vt, vbs(:, 16), k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(znl), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. eb(1).le.o%tol .and. &
       maxval(abs(a - znl)).le.1.0e-10_dp*maxval(abs(znl)), &
       'far_ratio switches the path and both agree')
  o%far_ratio = 0.25_dp
  o%tol = 1.0e-8_dp

  ! Blocks of two lists against the stacked pairs, and the symmetric fill.
  st = peakmom_eval_tested_blocks(4, vbs(:, 1:4), 4, vbs(:, 9:12), k, -0.2_dp, 1, 1, 1, &
       3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, &
       0, o, c_loc(zg), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eg, &
       stg)
  do i = 1, 16
    vbt(:, i) = vbs(:, mod(i - 1, 4) + 1)
    vbt(:, 16 + i) = vbs(:, 9 + (i - 1)/4)
  end do
  st2 = peakmom_eval_tested_pairs(16, vbt(:, 1:16), vbt(:, 17:32), k, -0.2_dp, 1, 1, 1, &
       3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, &
       o, c_loc(zh), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb, stb)
  call check(st.eq.0 .and. st2.eq.0 .and. all(abs(reshape(zg, [3, 3, 16]) - zh).le.0), &
       'blocks of two lists equal the stacked pairs')
  st = peakmom_eval_tested_blocks(4, vbs(:, 1:4), 4, vbs(:, 1:4), k, -0.2_dp, 1, 1, 1, &
       3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 5, &
       0, o, c_loc(zg), c_null_ptr, c_loc(zg2), c_null_ptr, c_loc(r4g), c_null_ptr, eg, &
       stg)
  st2 = peakmom_eval_tested_blocks(4, vbs(:, 1:4), 4, vbs(:, 1:4), k, -0.2_dp, 1, 1, 1, &
       3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 5, &
       1, o, c_loc(zh), c_null_ptr, c_loc(zb), c_null_ptr, c_loc(r4h), c_null_ptr, eg, &
       stg)
  call check(st.eq.0 .and. st2.eq.0 .and. &
       maxval(abs(reshape(zh, [3, 3, 4, 4]) - zg)).le.10*o%tol*maxval(abs(zg)) .and. &
       maxval(abs(reshape(zb(:, :, 1:16), [3, 3, 4, 4]) - zg2)).le. &
       10*o%tol*maxval(abs(zg2)), 'symmetric fill equals the full fill')
  st = peakmom_eval_tested_blocks(4, vbs(:, 1:4), 4, vbs(:, 1:4), k, -0.2_dp, 1, 1, 1, &
       3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 2, &
       1, o, c_null_ptr, c_loc(zg), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eg, &
       stg)
  call check(st.eq.2, 'symmetric fill rejected for nL')

  ! Threaded point potentials and plane-wave moments equal the serial ones.
  do i = 1, 16
    pts(:, i) = [0.3_dp + 0.1_dp*i, 0.2_dp - 0.05_dp*i, 0.02_dp*i]
  end do
  do i = 1, 130
    dirs2(:, i) = [cos(0.05_dp*i), sin(0.05_dp*i)*cos(0.3_dp*i), &
         sin(0.05_dp*i)*sin(0.3_dp*i)]
  end do
  o%threads = 1
  st = peakmom_eval_point_moments(vt, k, 0.0_dp, 1, 16, pts, o, s3, sp3, gs3, est)
  st2 = peakmom_eval_pw_moments(vt, k, 0.0_dp, 1, 130, dirs2, o, pw1, est)
  o%threads = 4
  st = peakmom_eval_point_moments(vt, k, 0.0_dp, 1, 16, pts, o, s4, sp4, gs4, est)
  st2 = peakmom_eval_pw_moments(vt, k, 0.0_dp, 1, 130, dirs2, o, pw2, est)
  call check(st.eq.0 .and. st2.eq.0 .and. all(abs(s3 - s4).le.0) .and. &
       all(abs(sp3 - sp4).le.0) .and. all(abs(gs3 - gs4).le.0) .and. &
       all(abs(pw1 - pw2).le.0), 'threaded points and directions equal the serial ones')

  ! A vertex shared to 1e-7 diam is the same vertex with snap 1e-6.
  vsnap = [vt(4:9), vt(1:3)]
  vsnap(1) = vsnap(1) + 1.0e-7_dp
  st = peakmom_eval_tested_pair(vt, vsnap, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(a), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
  o%snap = 1.0e-6_dp
  st2 = peakmom_eval_tested_pair(vt, vsnap, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
  o%snap = 0
  call check((st.eq.0 .or. st.eq.5) .and. st2.eq.0 .and. &
       maxval(abs(a - zl)).le.1.0e-5_dp*maxval(abs(zl)), &
       'snapped pair agrees with the near evaluation')

  ! Contact without shared vertices: a vertex of T' at the midpoint of an edge of T gives
  ! the two pieces of T mapped by their barycentrics; a vertex on the face; coplanar
  ! overlaps (all moments met, C = 0, symmetric under the swap; a nearly coincident pair
  ! has the identity term of the self pair).
  tsave = o%tol
  o%tol = 1.0e-8_dp
  vj = [0.0_dp, 0.0_dp, 0.0_dp, 1.2_dp, 0.0_dp, 0.0_dp, 0.3_dp, 1.0_dp, 0.0_dp]
  vc = [0.6_dp, 0.0_dp, 0.0_dp, 0.8_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.9_dp]
  st = peakmom_eval_moments_pair(vj, vc, 2.0_dp, -0.4_dp, 1, 1, o, c_loc(a), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  vj1 = [vj(1:3), vc(1:3), vj(7:9)]
  st2 = peakmom_eval_moments_pair(vj1, vc, 2.0_dp, -0.4_dp, 1, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  vj1 = [vc(1:3), vj(4:6), vj(7:9)]
  st2 = max(st2, peakmom_eval_moments_pair(vj1, vc, 2.0_dp, -0.4_dp, 1, 1, o, c_loc(zk), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(2)))
  m1 = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], &
       [3, 3])
  m2 = reshape([0.5_dp, 0.5_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], &
       [3, 3])
  call check(st.eq.0 .and. st2.eq.0 .and. &
       maxval(abs(a - matmul(m1, zl) - matmul(m2, zk))).le.10*o%tol*maxval(abs(a)), &
       'vertex on an edge: the pieces of T mapped by the shapes')
  vc = [0.5_dp, 1.0_dp/3, 0.0_dp, 0.8_dp, 0.4_dp, 0.8_dp, 0.1_dp, 0.5_dp, 0.7_dp]
  st = peakmom_eval_moments_pair(vj, vc, 2.0_dp, -0.4_dp, 1, 15, o, c_loc(a), c_loc(zb), &
       c_loc(zl), c_loc(zb2), est)
  call check(st.eq.0 .and. est.le.o%tol, 'vertex on the face: all four moments met')
  vj1 = vj + [0.5_dp, 0.2_dp, 0.0_dp, 0.5_dp, 0.2_dp, 0.0_dp, 0.5_dp, 0.2_dp, 0.0_dp]
  zh = 0
  st = peakmom_eval_moments_pair(vj, vj1, 2.0_dp, 0.0_dp, 3, 15, o, c_loc(zg), &
       c_loc(zb), c_loc(zh), c_loc(zb2), est)
  st2 = peakmom_eval_moments_pair(vj1, vj, 2.0_dp, 0.0_dp, 3, 1, o, c_loc(zg2), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. maxval(abs(zh)).le.0 .and. &
       maxval(abs(reshape(zg, [10, 10]) - transpose(reshape(zg2, [10, 10])))).le. &
       10*o%tol*maxval(abs(zg)), 'coplanar overlap: moments met, C = 0, A symmetric')
  vj1 = vj + 1.0e-7_dp*[1.0_dp, 0.5_dp, 0.0_dp, 1.0_dp, 0.5_dp, 0.0_dp, 1.0_dp, 0.5_dp, &
       0.0_dp]
  st = peakmom_eval_tested_pair(vj, vj1, 2.0_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 8, o, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4), est)
  st2 = peakmom_eval_tested_pair(vj, vj, 2.0_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 8, o, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4b), est)
  call check((st.eq.0 .or. st.eq.5) .and. st2.eq.0 .and. &
       maxval(abs(r4 - r4b)).le.1.0e-5_dp*maxval(abs(r4b)) .and. &
       maxval(abs(znk)).le.1.0e-5_dp*maxval(abs(r4b)), &
       'nearly coincident overlap: the identity term of the self pair')
  vc = [0.0_dp, 0.0_dp, 0.0_dp, 0.9_dp, 0.6_dp, -0.5_dp, 0.9_dp, 0.6_dp, 0.5_dp]
  vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
  st = peakmom_eval_moments_pair(vj1, vc, 2.0_dp, -0.4_dp, 1, 15, o, c_loc(a), &
       c_loc(zb), c_loc(zl), c_loc(zb2), est)
  o%fixed_order = 40
  st2 = peakmom_eval_moments_pair(vj1, vc, 2.0_dp, -0.4_dp, 1, 15, o, c_loc(zk), &
       c_loc(zd), c_loc(znl), c_loc(zh), eb(1))
  o%fixed_order = 0
  call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. &
       maxval(abs(a - zk)).le.10*o%tol*maxval(abs(zk)) .and. &
       maxval(abs(zb(:, :, 1:3) - zd(:, :, 1:3))).le. &
       10*o%tol*maxval(abs(zd(:, :, 1:3))), &
       'shared vertex with crossing faces: split pieces agree with a fixed high order')
  ! An edge piercing the face (split into pieces), A alone: the estimate must not depend on
  ! what an earlier call left on the stack (here the moments of a 1e4 times larger pair,
  ! then of a pair of unit size), and it must be an estimate.
  vc = [0.3_dp, 0.3_dp, -0.5_dp, 0.4_dp, 0.2_dp, 0.5_dp, 0.2_dp, 0.4_dp, 0.6_dp]
  st2 = peakmom_eval_moments_pair(1.0e4_dp*vj, 1.0e4_dp*vc, 2.0e-4_dp, 0.0_dp, 1, 15, o, &
       c_loc(zk), c_loc(zb), c_loc(znl), c_loc(zd), eb(2))
  st = peakmom_eval_moments_pair(vj, vc, 2.0_dp, 0.0_dp, 1, 1, o, c_loc(a), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  st2 = max(st2, peakmom_eval_moments_pair(vj, vc, 2.0_dp, 0.0_dp, 1, 15, o, c_loc(zk), &
       c_loc(zb), c_loc(znl), c_loc(zd), eb(2)))
  st2 = max(st2, peakmom_eval_moments_pair(vj, vc, 2.0_dp, 0.0_dp, 1, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1)))
  call check(st.eq.0 .and. st2.eq.0 .and. est.eq.eb(1) .and. est.ge.0 .and. est.le.o%tol &
       .and. est.le.eb(2) .and. all(abs(a - zl).le.0), &
       'piercing contact, A alone: estimate independent of the stack and within tol')
  ! A needle whose tip edge is below the snapping distance, touching a triangle at the
  ! tip: no vertex may be snapped onto another vertex of its own triangle.
  vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0e-11_dp, 0.0_dp]
  vc = [1.0_dp, 1.0e-11_dp, 0.0_dp, 1.3_dp, 0.5_dp, 0.4_dp, 0.9_dp, 0.6_dp, -0.3_dp]
  st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 15, o, c_loc(a), c_loc(zb), &
       c_loc(zl), c_loc(zb2), est)
  st2 = peakmom_eval_moments_pair(vc, vj1, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(zk), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  call check((st.eq.0 .or. st.eq.5) .and. (st2.eq.0 .or. st2.eq.5) .and. &
       all(abs(a).lt.huge(1.0_dp)) .and. &
       maxval(abs(a - transpose(zk))).le.1.0e-6_dp*maxval(abs(a)), &
       'needle with a sub-snap tip edge touching at the tip: evaluated, swap-symmetric')
  ! The base edge of a sliver (height 1e-4) pierces the face of a triangle that shares its
  ! apex: the contact point must be found on the sliver too, in either role.
  vc = [0.48700258936898466_dp, 0.39606913349082196_dp, 2.3655598481633211_dp, &
       -0.12085327682170521_dp, -0.39792269889464116_dp, 2.3561675085857221_dp, &
       0.30466388010130124_dp, 0.15785661485333333_dp, 2.3628393579539324_dp]
  vj1 = [0.30466388010130124_dp, 0.15785661485333333_dp, 2.3628393579539324_dp, &
       0.35019904441515237_dp, 0.53785739276371525_dp, 1.4388824413843802_dp, &
       0.3632704015869479_dp, 0.51526528731118848_dp, 1.9826857895497769_dp]
  st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  st2 = peakmom_eval_moments_pair(vc, vj1, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  call check(st.eq.0 .and. st2.eq.0 .and. &
       maxval(abs(a - transpose(zl))).le.10*o%tol*maxval(abs(a)), &
       'sliver base piercing a face at the shared apex: both roles agree')
  ! A sliver of height 1e-9 sharing a vertex: two kinks of a middle rule coincide and
  ! leave an empty piece, which must not divide by its length; its area is known to
  ! 4e-7 (eps d^2/2A), which the estimate reports.
  vj1 = [1.1855918323995009_dp, -0.9405229420960558_dp, 2.2955642584208813_dp, &
       1.5273149701414526_dp, -0.86545229680022218_dp, 1.3587666840502692_dp, &
       1.2881087727866103_dp, -0.91800174838461868_dp, 2.0145249857782881_dp]
  vc = [vj1(7:9), 1.196845530906139_dp, -1.2944675656368523_dp, 2.6045551657501727_dp, &
       0.6110376690058914_dp, -0.70657749807312709_dp, 2.04668921644355_dp]
  st = peakmom_eval_moments_pair(vj1, vc, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(a), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  st2 = peakmom_eval_moments_pair(vc, vj1, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  call check(st.eq.5 .and. st2.eq.5 .and. est.ge.1.0e-7_dp .and. est.le.1.0e-6_dp .and. &
       maxval(abs(a - transpose(zl))).le.1.0e-12_dp*maxval(abs(a)), &
       'sliver of height 1e-9 sharing a vertex: evaluated in both roles, at its floor')
  ! A near pair whose source is a sliver (height 1e-5): the collapsed source route against
  ! the closed forms of the swapped roles.
  vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
  vc = [0.1_dp, 0.2_dp, 0.05_dp, 0.9_dp, 0.3_dp, 0.05_dp, 0.5_dp, 0.25001_dp, 0.05_dp]
  st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  st2 = peakmom_eval_moments_pair(vc, vj1, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  call check(st.eq.0 .and. st2.eq.0 .and. &
       maxval(abs(a - transpose(zl))).le.10*o%tol*maxval(abs(a)), &
       'near pair with a sliver source: both routes agree')
  vj1 = [0.16100639750493273_dp, 0.9048389750750361_dp, 0.39413623171137374_dp, &
       0.11975548783487416_dp, 0.8793445108320882_dp, 0.4608816056243803_dp, &
       0.19822722205588694_dp, 0.8685344953217569_dp, 0.4542618175371855_dp]
  vc = [0.08232358003196016_dp, 0.912982492932299_dp, 0.3996070517018512_dp, vj1(4:6), &
       vj1(1:3)]
  st = peakmom_eval_moments_pair(vj1, vc, 4.493_dp, 0.0_dp, 1, 15, o, c_loc(a), &
       c_loc(zb), c_loc(zl), c_loc(zb2), est)
  call check(st.eq.0 .and. est.le.o%tol, 'adjacent sphere facets: no spurious contact')
  o%tol = tsave

  ! Scale invariance of the touching pairs at |k| = 2.4e6 (triangles of 1e-6 at k diam
  ! 2.4): L scales as diam^2 and the moments as diam^3, with the same estimate.
  vsnap = [vt(4:9), vt(1:3)]
  st = peakmom_eval_tested_pair(vt, vsnap, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(a), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
  st2 = peakmom_eval_tested_pair(1.0e-6_dp*vt, 1.0e-6_dp*vsnap, 2.4e6_dp, 0.0_dp, 1, 1, &
       1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
       1, o, c_loc(zl), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  call check(st.eq.0 .and. st2.eq.0 .and. abs(est - eb(1)).le.1.0e-3_dp*est .and. &
       maxval(abs(a - 1.0e12_dp*zl)).le.1.0e-12_dp*maxval(abs(a)), &
       'common edge at |k| = 2.4e6: the block of the unit-size pair scaled by diam^2')
  st2 = peakmom_eval_moments_pair(1.0e-6_dp*vt, 1.0e-6_dp*vt, 2.4e6_dp, 0.0_dp, 1, 1, o, &
       c_loc(zk), c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  st = peakmom_eval_moments_pair(vt, vt, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(znl), &
       c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(st.eq.0 .and. st2.eq.0 .and. &
       maxval(abs(znl - 1.0e18_dp*zk)).le.1.0e-12_dp*maxval(abs(znl)), &
       'self pair at |k| = 2.4e6: the moments of the pair of unit size scaled by diam^3')
  ! With Im k = -4e5 the padding lanes of the strips must not overflow into the estimate.
  st = peakmom_eval_moments_pair(vt, vsnap, 2.0_dp, -0.4_dp, 1, 5, o, c_loc(znl), &
       c_null_ptr, c_loc(zk), c_null_ptr, est)
  st2 = peakmom_eval_moments_pair(1.0e-6_dp*vt, 1.0e-6_dp*vsnap, 2.0e6_dp, -4.0e5_dp, 1, &
       5, o, c_loc(a), c_null_ptr, c_loc(zl), c_null_ptr, eb(1))
  call check(st.eq.0 .and. st2.eq.0 .and. abs(est - eb(1)).le.1.0e-3_dp*est .and. &
       maxval(abs(znl - 1.0e18_dp*a)).le.1.0e-12_dp*maxval(abs(znl)) .and. &
       maxval(abs(zk - 1.0e12_dp*zl)).le.1.0e-12_dp*maxval(abs(znl)), &
       'common edge at k = (2 - 0.4i) 1e6: A, C and the estimate of the unit-size pair')
  ! A near pair at 1e-3 of its size (k diam fixed): C grows as 1/diam against A, and an
  ! estimate judging A at the scale of C left the ladder at another rung.
  o%tol = 1.0e-6_dp
  vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.3_dp, 0.8_dp, 0.0_dp]
  vc = vj1 + [0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, 0.0_dp, 0.1_dp]
  st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 5, o, c_loc(znl), &
       c_null_ptr, c_loc(zk), c_null_ptr, est)
  st2 = peakmom_eval_moments_pair(1.0e-3_dp*vj1, 1.0e-3_dp*vc, 2.4e3_dp, 0.0_dp, 1, 5, &
       o, c_loc(a), c_null_ptr, c_loc(zl), c_null_ptr, eb(1))
  o%tol = 1.0e-8_dp
  call check(st.eq.0 .and. st2.eq.0 .and. abs(est - eb(1)).le.1.0e-3_dp*est .and. &
       maxval(abs(znl - 1.0e9_dp*a)).le.1.0e-12_dp*maxval(abs(znl)) .and. &
       maxval(abs(zk - 1.0e6_dp*zl)).le.1.0e-12_dp*maxval(abs(zk)), &
       'near pair at 1e-3 of its size: A, C and the estimate of the unit-size pair')
  ! At k diam = 97 the strips take the forward recurrence: the ladder against order 32.
  st = peakmom_eval_moments_pair(vt, vsnap, 80.0_dp, 0.0_dp, 1, 1, o, c_loc(znl), &
       c_null_ptr, c_null_ptr, c_null_ptr, est)
  o%fixed_order = 32
  st2 = peakmom_eval_moments_pair(vt, vsnap, 80.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  o%fixed_order = 0
  call check(st.eq.0 .and. st2.eq.0 .and. &
       maxval(abs(znl - a)).le.1.0e-10_dp*maxval(abs(a)), &
       'common edge at k diam = 97: the ladder agrees with order 32')
  ! nL and nK of a common-edge pair and of a near pair, composed from the edge moments
  ! of their ladders, against order 32.
  vc = [vt(4:6), vt(1:3), 0.9_dp, -0.6_dp, -0.4_dp]
  vj1 = vt + [([0.1_dp, 0.05_dp, 0.12_dp], i = 1, 3)]
  do i = 1, 2
    if (i.eq.2) vc = vj1
    st = peakmom_eval_tested_pair(vt, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 10, o, c_null_ptr, &
         c_loc(znl), c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4b), est)
    o%fixed_order = 32
    st2 = peakmom_eval_tested_pair(vt, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 10, o, c_null_ptr, &
         c_loc(zl), c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4), eb(1))
    o%fixed_order = 0
    call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. &
         maxval(abs(znl - zl)).le.10*o%tol*maxval(abs(zl)) .and. &
         maxval(abs(znk - zk)).le.10*o%tol*maxval(abs(zk)) .and. all(r4b.eq.0) .and. &
         all(r4.eq.0), merge('common edge', 'near pair  ', i.eq.1)// &
         ': nL and nK of the ladder agree with order 32')
  end do
  ! The self pair of a cap of height 1e-6: its area is known to 4e-10 (eps d^2/2A), so
  ! tol 1e-13 cannot be met and tol 1e-9 can.
  vj1 = [0.1_dp, 0.2_dp, 0.3_dp, 1.1_dp, 0.2_dp, 0.3_dp, 0.6_dp, 0.2_dp, 0.3000011_dp]
  o%tol = 1.0e-13_dp
  st = peakmom_eval_moments_pair(vj1, vj1, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
       c_null_ptr, c_null_ptr, c_null_ptr, est)
  o%tol = 1.0e-9_dp
  st2 = peakmom_eval_moments_pair(vj1, vj1, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  o%tol = 1.0e-8_dp
  call check(st.eq.5 .and. est.ge.1.0e-10_dp .and. est.le.1.0e-9_dp .and. st2.eq.0, &
       'self pair of a cap of height 1e-6: estimate at the rounding floor of its area')
  ! K tested on a well-shaped triangle with a cap of height 3e-5 as the source: the edge
  ! terms of the composed block cancel by the aspect ratio, so the block must be judged
  ! and refined as a whole (against the evaluation at tol 1e-10, at the scale of L).
  vj1 = [-0.11605569908313484_dp, -0.16060956986004546_dp, 0.06723305025837302_dp, &
       -0.73990639514798984_dp, 0.54637138824012887_dp, 0.40038201679309804_dp, &
       -0.41230051260906381_dp, 0.17515981870050432_dp, 0.22543367220350644_dp]
  vc = [-0.55864608880044186_dp, -0.15974053446548975_dp, -0.42519592065180378_dp, &
       -0.85266460954874346_dp, 0.22632861705636426_dp, -0.52906002915663908_dp, &
       -0.20595924310860561_dp, 0.43378889876909971_dp, 0.20492389473352335_dp]
  st = peakmom_eval_tested_pair(vc, vj1, 6.0_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 5, o, c_loc(zl), &
       c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4), c_null_ptr, est)
  o%tol = 1.0e-10_dp
  st2 = peakmom_eval_tested_pair(vc, vj1, 6.0_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, o, c_null_ptr, &
       c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4b), c_null_ptr, eb(1))
  o%tol = 1.0e-8_dp
  call check(st.eq.0 .and. st2.eq.0 .and. &
       maxval(abs(zk - znk)).le.10*o%tol*maxval(abs(zl)), &
       'K of a near pair with a cap source: the composed block within 10 tol of L')
  ! K tested on a thin triangle with a needle (aspect 4e5) whose vertex lies on its edge:
  ! the blocks of the pieces cancel by the aspect ratio, so the composed block must be
  ! judged and refined as a whole also for a pair in contact (against order 32 at tol
  ! 1e-15, at the scale of L as a K that nearly vanishes is judged; 1.1.0 returned it
  ! 120 % off with status 0).
  vj1 = [-0.07017906946001223_dp, 0.18649629898579917_dp, 0.3918926648310342_dp, &
       -0.5723183439905075_dp, 0.6763859503279284_dp, -0.3207533051160883_dp, &
       -0.27229238130573596_dp, 0.383815178013271_dp, 0.1048598447488868_dp]
  vc = [-0.2690782655107621_dp, 0.3805433746634339_dp, 0.10961099980130301_dp, &
       0.48189684596364163_dp, -0.2665853986841725_dp, 0.24099110732001827_dp, &
       0.058104000111837195_dp, 0.09860703528621131_dp, 0.16684863350275164_dp]
  o%tol = 1.0e-6_dp
  st = peakmom_eval_tested_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 5, o, c_loc(zl), &
       c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4), c_null_ptr, est)
  o%tol = 1.0e-15_dp
  o%fixed_order = 32
  st2 = peakmom_eval_tested_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, o, c_null_ptr, &
       c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4b), c_null_ptr, eb(1))
  o%tol = 1.0e-8_dp
  o%fixed_order = 0
  call check(st.eq.0 .and. st2.eq.0 .and. &
       maxval(abs(zk - znk)).le.1.0e-6_dp*maxval(abs(zl)), &
       'K of a T-junction with a needle source: the composed block within tol of L')
  ! Identity terms of the self pair with the source vertices rotated.
  st = peakmom_eval_tested_pair(vt, vt, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 8, o, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4), est)
  st = peakmom_eval_tested_pair(vt, [vt(4:9), vt(1:3)], k, 0.0_dp, 1, 1, 1, 3, 3, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 8, o, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4b), est)
  call check(st.eq.0 .and. &
       maxval(abs(r4b - r4(:, [2, 3, 1]))).le.1.0e-14_dp*maxval(abs(r4)), &
       'permuted self pair: identity term consistent')

  dirs(:, 1) = [0.0_dp, 0.6_dp, 0.8_dp]
  st = peakmom_eval_pw_moments(vs - 3000.0_dp, 2.0_dp, 0.5_dp, 1, 1, dirs, o, pm, est)
  call check(st.eq.3, 'overflowing plane-wave moments reported as non-finite')

  ! Status contract on inputs and results.
  nan = transfer(-1_c_int64_t, 1.0_dp)
  unit = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
  st = peakmom_eval_tested_pair([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.3_dp, &
       0.4_dp, 0.5_dp], [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0e-11_dp, 0.0_dp, 1.0_dp, &
       0.0_dp, 0.0_dp], k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, 4, o, c_null_ptr, c_null_ptr, c_loc(zk), &
       c_null_ptr, c_loc(r4), c_null_ptr, est)
  call check((st.eq.0 .or. st.eq.5) .and. maxval(abs(zk)).gt.0 .and. &
       maxval(abs(r4)).le.0, 'sliver sharing one edge is not a coincident pair')
  st = peakmom_eval_tested_pair([vt(1:6), 2*vt(4:6) - vt(1:3)], vs, k, 0.0_dp, 0, 1, 1, &
       3, 3, c_loc(fkt), c_loc(dft), c_loc(dnt), c_null_ptr, c_null_ptr, c_null_ptr, 1, &
       o, c_loc(a), c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(st.eq.4, 'degenerate triangle with caller tables rejected')
  st = peakmom_eval_tested_pair(vt, vt, nan, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, o, c_null_ptr, &
       c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4), c_null_ptr, est)
  call check(st.eq.3, 'NaN k of a K-only self pair rejected')
  dirs(:, 1) = [nan, 0.6_dp, 0.8_dp]
  st = peakmom_eval_pw_moments(vs, 2.0_dp, 0.0_dp, 1, 1, dirs, o, pm, est)
  call check(st.eq.3, 'NaN direction rejected as non-finite')
  st = peakmom_eval_moments_pair(vt, vs, 2.0e8_dp, 0.0_dp, 1, 1, o, c_loc(zd), &
       c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(st.eq.2, '|k| diam above 1e8 rejected')
  x = [1.0_dp/3, 1.0_dp/3, 720.0_dp]
  st = peakmom_eval_point_moments(unit, 1.0_dp, 1.0_dp, 1, 1, x, o, s1, sp1, gs1, est)
  call check(st.eq.0 .and. maxval(abs(s1(1:3, 1))).le.1.0e-300_dp, &
       'lossy potentials far away vanish instead of overflowing')

  ! The centroid of a tilted triangle of 1e-6 at a 3 m offset is on it to the rounding of
  ! its own coordinates: the principal value (S' = 0), not a one-sided limit of random sign.
  x = (vt(1:3) + vt(4:6) + vt(7:9))/3*1.0e-6_dp + 3.0_dp
  st = peakmom_eval_point_moments(1.0e-6_dp*vt + 3.0_dp, 1.0e6_dp, 0.0_dp, 1, 1, x, o, &
       s1, sp1, gs1, est)
  call check((st.eq.0 .or. st.eq.5) .and. maxval(abs(sp1(1:3, 1))).le.0 .and. &
       all(abs(gs1(:, 1:3, 1)).lt.huge(1.0_dp)), &
       'centroid of a 1e-6 triangle at a 3 m offset: principal value')
  ! A far point where successive orders pick the same direct rule.
  x = [2.3559_dp, -6.4087_dp, 0.6742_dp]
  o%tol = 1.0e-8_dp
  st = peakmom_eval_point_moments(unit, 1.0_dp, 0.0_dp, 3, 1, x, o, s1, sp1, gs1, est)
  o%tol = 1.0e-13_dp
  st2 = peakmom_eval_point_moments(unit, 1.0_dp, 0.0_dp, 3, 1, x, o, s2, sp2, gs2, est)
  call check(st2.eq.0 .and. (st.eq.5 .or. sum(abs(s1 - s2)) + sum(abs(sp1 - sp2)) + &
       sum(abs(gs1 - gs2)).le.1.0e-7_dp*(sum(abs(s2)) + sum(abs(sp2)) + sum(abs(gs2)))), &
       'status ok point potentials within 10 tol')

  ! At a fixed order a near pair reports no estimate either.
  o%tol = 1.0e-10_dp
  o%fixed_order = 8
  st = peakmom_eval_moments_pair(unit, unit + [0.0_dp, 0.0_dp, 0.3_dp, 0.0_dp, 0.0_dp, &
       0.3_dp, 0.0_dp, 0.0_dp, 0.3_dp], 12.0_dp, 0.0_dp, 1, 1, o, c_loc(zd), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  call check(st.eq.0 .and. est.lt.0, 'fixed order near pair reports no estimate')

  ! A near pair at k d = 99, beyond the largest remainder rule, says so.
  o%tol = 1.0e-4_dp
  o%fixed_order = 0
  st = peakmom_eval_moments_pair(unit, unit + [0.0_dp, 0.0_dp, 0.02_dp, 0.0_dp, 0.0_dp, &
       0.02_dp, 0.0_dp, 0.0_dp, 0.02_dp], 70.0_dp, 0.0_dp, 1, 1, o, c_loc(zd), &
       c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(st.eq.5 .and. est.ge.1.0e-2_dp, 'under-resolved near pair not met')

  ! The a-priori orders on trust: est is the tolerance they were chosen for, and a far
  ! pair is still near the ladder; a self pair of a cap reports its rounding floor.
  o%tol = 1.0e-8_dp
  o%fixed_order = 0
  st = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
  o%fixed_order = -1
  st2 = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(a), &
       c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  call check(st.eq.0 .and. st2.eq.0 .and. eb(1).eq.o%tol .and. &
       maxval(abs(a - zl)).le.1.0e-5_dp*maxval(abs(zl)), &
       'trusted orders: est is the tolerance, and within 1e-5 of the ladder')
  o%tol = 1.0e-13_dp
  st = peakmom_eval_moments_pair(vj1, vj1, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(zl), &
       c_null_ptr, c_null_ptr, c_null_ptr, est)
  call check(st.eq.5 .and. est.gt.1.0e-13_dp, 'trusted orders: the rounding floor stays')
  o%tol = 1.0e-8_dp
  o%fixed_order = 0
  ! Two slivers of a tip fan sharing a vertex, long edges 7 degrees apart (the fine EMCC
  ! almond): the near ridge crosses the far end of the inner rays, which the middle level
  ! must map; 1.1 reached order 32 with est 3e-6 and status 5 for an error of 5e-10.
  vj1 = [0.13837496696427407_dp, 0.00579085096912687_dp, 0.0_dp, 0.14341349567015643_dp, &
       0.0024151555279357012_dp, 0.00026157720016403084_dp, 0.14341349567015643_dp, &
       0.002539444803284619_dp, 0.0_dp]
  vc = [0.13837496696427407_dp, 0.005507426549082215_dp, -0.0005964904537842794_dp, &
       0.14341349567015643_dp, 0.002539444803284619_dp, 0.0_dp, 0.14341349567015643_dp, &
       0.0024151555279357012_dp, -0.00026157720016403105_dp]
  st = peakmom_eval_moments_pair(vj1, vc, 24.94_dp, 0.0_dp, 1, 15, o, c_loc(zl), &
       c_loc(zb), c_loc(znl), c_loc(zd), est)
  o%fixed_order = 32
  st2 = peakmom_eval_moments_pair(vj1, vc, 24.94_dp, 0.0_dp, 1, 1, o, c_loc(a), &
       c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
  o%fixed_order = 0
  call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. &
       maxval(abs(zl - a)).le.o%tol*maxval(abs(a)), &
       'slivers of a tip fan side by side: met at tol 1e-8, A within tol of order 32')
  ! A cap folded onto itself about half of its base (common edge, aspect 860): the edge
  ! from the apex runs beside the other triangle's edge, the near ridge of the outer level
  ! enters a piece at one end and leaves at the other; 1.1 stalled at 3e-6 with status 5.
  ! B(3, 3) of edge 2 against the independent integrator (quad over point potentials
  ! agrees to 1e-13).
  vj1 = [0.36494046268266944_dp, -0.8643975977554427_dp, -0.2748580356612034_dp, &
       -0.51623805308211_dp, -0.41139126811790666_dp, -0.410171333835878_dp, &
       -0.07512281542642939_dp, -0.6368559213686844_dp, -0.34246317290273787_dp]
  vc = [-0.07512281542642939_dp, -0.6368559213686844_dp, -0.34246317290273787_dp, &
       -0.51623805308211_dp, -0.41139126811790666_dp, -0.410171333835878_dp, &
       0.3657189649345318_dp, -0.8621503950570155_dp, -0.272446870314377_dp]
  st = peakmom_eval_moments_pair(vj1, vc, 10.0_dp, 0.0_dp, 1, 2, o, c_null_ptr, &
       c_loc(zb), c_null_ptr, c_null_ptr, est)
  call check(st.eq.0 .and. est.le.o%tol .and. abs(zb(3, 3, 2) - &
       (6.161432142297085e-05_dp, 2.0973926490111275e-05_dp)).le.1.0e-7_dp*1.02e-4_dp, &
       'folded cap sharing half its base: edge block met at tol 1e-8 and within 1e-7')
  ! The same pair swapped: the outer level runs the other way, the halved piece has its
  ! nearest feature at the far end, and D of the swap is B transposed edge by edge.
  st2 = peakmom_eval_moments_pair(vc, vj1, 10.0_dp, 0.0_dp, 1, 8, o, c_null_ptr, &
       c_null_ptr, c_null_ptr, c_loc(zd), eb(1))
  do i = 1, 3
    zd(:, :, i) = zd(:, :, i) - transpose(zb(:, :, i))
  end do
  call check(st2.eq.0 .and. eb(1).le.o%tol .and. maxval(abs(zd(:, :, 1:3))).le. &
       o%tol*maxval(abs(zb(:, :, 1:3))), &
       'folded cap swapped: D of the swap is B transposed, met at tol 1e-8')
  ! The RWG functions carried as order 2 and 3 tables give the blocks of order 1: the
  ! m = 6 and 10 compose kernels of every operator on a touching, a near and a far pair.
  do p = 2, 3
    call prefine(vt, [vt(4:6), vt(1:3), 2*vt(7:9) - vt(1:3)], 2.4_dp, p, 'common edge')
    call prefine(vt, vt + 0.1_dp, 2.4_dp, p, 'near')
    call prefine(vt, vt + 3.0_dp, 2.4_dp, p, 'far')
  end do
  o%fixed_order = -2
  st = peakmom_eval_moments_pair(vt, vs, 1.0_dp, 0.0_dp, 1, 1, o, c_loc(zd), c_null_ptr, &
       c_null_ptr, c_null_ptr, est)
  call check(st.eq.2, 'fixed_order below -1 rejected')
  o%fixed_order = 0

! Finished
  if (nfail.gt.0) error stop 1
  write (*, '(a)') 'test_api: all checks passed'

contains

!=========================================================================================
! Prints the outcome of a check and counts a failure.

  subroutine check(ok, what)
    implicit none

! Parameters
    logical, value :: ok
    character(len=*), intent(in) :: what

    if (.not.ok) nfail = nfail + 1
    write (*, '(a,a)') merge('ok    ', 'FAIL  ', ok), what

! Finished
    return
  end subroutine check


!=========================================================================================
! The four blocks of the RWG pair (vt, vs) at order 1 against the same functions carried
! as caller tables of order p (their values at the order-p nodes, constant divergences).

  subroutine prefine(vt, vs, k, p, what)
    implicit none

! Parameters
    real(dp), intent(in) :: vt(9), vs(9)
    real(dp), value :: k
    integer, value :: p
    character(*), intent(in) :: what

! Local variables
    real(dp), allocatable, target :: ft(:, :, :), dt(:, :), nt(:, :), fs(:, :, :)
    real(dp), allocatable, target :: ds(:, :), ns(:, :)
    real(dp), target :: i4a(3, 3), i4b(3, 3), i4c(3, 3), i4d(3, 3)
    complex(dp), target :: z1(3, 3, 4), z2(3, 3, 4)
    real(dp) :: fk(3, 3, 3), df(3, 3), dn(3, 3), e1, e2
    integer :: abc(3, 10), m, j, i, st, st1, st2, p1, nb

    m = (p + 1)*(p + 2)/2
    allocate (ft(3, m, 3), dt(m, 3), nt(m, 3), fs(3, m, 3), ds(m, 3), ns(m, 3))
    call pm_shape_nodes(p, abc, st)
    st = peakmom_basis_builtin(1, vt, p1, nb, fk, df, dn)
    do i = 1, 3
      do j = 1, m
        ft(:, j, i) = matmul(fk(:, :, i), abc(:, j))/p
      end do
      dt(:, i) = df(1, i)
      nt(:, i) = dn(1, i)
    end do
    st = peakmom_basis_builtin(1, vs, p1, nb, fk, df, dn)
    do i = 1, 3
      do j = 1, m
        fs(:, j, i) = matmul(fk(:, :, i), abc(:, j))/p
      end do
      ds(:, i) = df(1, i)
      ns(:, i) = dn(1, i)
    end do
    st1 = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, o, &
         c_loc(z1(:, :, 1)), c_loc(z1(:, :, 2)), c_loc(z1(:, :, 3)), c_loc(z1(:, :, 4)), &
         c_loc(i4a), c_loc(i4b), e1)
    st2 = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 0, 0, p, 3, 3, c_loc(ft), &
         c_loc(dt), c_loc(nt), c_loc(fs), c_loc(ds), c_loc(ns), 15, o, &
         c_loc(z2(:, :, 1)), c_loc(z2(:, :, 2)), c_loc(z2(:, :, 3)), c_loc(z2(:, :, 4)), &
         c_loc(i4c), c_loc(i4d), e2)
    call check(st1.eq.0 .and. st2.eq.0 .and. &
         maxval(abs(z2 - z1)).le.10*o%tol*maxval(abs(z1(:, :, 1))) .and. &
         maxval(abs(i4c - i4a)) + maxval(abs(i4d - i4b)).le.1.0e-14_dp*maxval(abs(z1)), &
         'order-'//achar(48 + p)//' tables of the RWG functions reproduce the '//what// &
         ' blocks')

! Finished
    return
  end subroutine prefine


!=========================================================================================
! Checks zl, znl, zk, znk of the RWG pair (vt, vs) against the operator definitions,
! integrated by a 24 x 24 collapsed Gauss rule on each triangle of the smooth far pair.

  subroutine direct(vt, vs, k)
    implicit none

! Parameters
    real(dp), intent(in) :: vt(9), vs(9)
    real(dp), value :: k

! Local variables
    integer, parameter :: ng = 24
    real(dp) :: xg(ng), wg(ng), pt(3, 3), ps(3, 3), x(3), y(3), wx, wy, r(3), rr, nt(3)
    real(dp) :: fa(3), fb(3), ga(3), la(3), lb(3), lt(3), ls(3), at, as
    complex(dp) :: g, f, dl(3, 3), dnl(3, 3), dk(3, 3), dnk(3, 3)
    integer :: st, i1, i2, j1, j2, a, b

    call pm_gauss_1d(ng, xg, wg, st)
    pt = reshape(vt, [3, 3])
    ps = reshape(vs, [3, 3])
    nt = cross3(pt(:, 2) - pt(:, 1), pt(:, 3) - pt(:, 1))
    at = norm2(nt)/2
    nt = nt/(2*at)
    as = norm2(cross3(ps(:, 2) - ps(:, 1), ps(:, 3) - ps(:, 1)))/2
    lt = [norm2(pt(:, 3) - pt(:, 2)), norm2(pt(:, 1) - pt(:, 3)), &
         norm2(pt(:, 2) - pt(:, 1))]
    ls = [norm2(ps(:, 3) - ps(:, 2)), norm2(ps(:, 1) - ps(:, 3)), &
         norm2(ps(:, 2) - ps(:, 1))]
    dl = 0
    dnl = 0
    dk = 0
    dnk = 0
    do i1 = 1, ng
      do i2 = 1, ng
        la = [1 - xg(i1), xg(i1)*(1 - xg(i2)), xg(i1)*xg(i2)]
        x = matmul(pt, la)
        wx = 2*at*wg(i1)*wg(i2)*xg(i1)
        do j1 = 1, ng
          do j2 = 1, ng
            lb = [1 - xg(j1), xg(j1)*(1 - xg(j2)), xg(j1)*xg(j2)]
            y = matmul(ps, lb)
            wy = 2*as*wg(j1)*wg(j2)*xg(j1)
            r = x - y
            rr = norm2(r)
            g = exp((0.0_dp, 1.0_dp)*k*rr)/(pi4*rr)
            f = ((0.0_dp, 1.0_dp)*k*rr - 1)*g/rr**2
            do a = 1, 3
              fa = lt(a)/(2*at)*(x - pt(:, a))
              ga = cross3(nt, fa)
              do b = 1, 3
                fb = ls(b)/(2*as)*(y - ps(:, b))
                dl(a, b) = dl(a, b) - (0.0_dp, 1.0_dp)*k*wx*wy* &
                     (dot_product(fa, fb)*g - lt(a)/at*ls(b)/as*g/k**2)
                dnl(a, b) = dnl(a, b) - (0.0_dp, 1.0_dp)*k*wx*wy* &
                     (dot_product(ga, fb)*g + dot_product(ga, r)*f*ls(b)/as/k**2)
                dk(a, b) = dk(a, b) + wx*wy*f*dot_product(fa, cross3(r, fb))
                dnk(a, b) = dnk(a, b) + wx*wy*f*dot_product(ga, cross3(r, fb))
              end do
            end do
          end do
        end do
      end do
    end do
    call check(maxval(abs(zl - dl)).le.1.0e-11_dp*maxval(abs(dl)), &
         'L  vs direct integration')
    call check(maxval(abs(znl - dnl)).le.1.0e-11_dp*maxval(abs(dnl)), &
         'nL vs direct integration')
    call check(maxval(abs(zk - dk)).le.1.0e-11_dp*maxval(abs(dk)), &
         'K  vs direct integration')
    call check(maxval(abs(znk - dnk)).le.1.0e-11_dp*maxval(abs(dnk)), &
         'nK vs direct integration')

! Finished
    return
  end subroutine direct

end program test_api
