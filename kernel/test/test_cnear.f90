! Curved near class (handbook section 12.11): closest points of quadratic maps against
! closed forms; thin gaps (stacked paraboloid sheets, sphere shells) at frozen and fixed
! orders; near points and pairs at the frozen orders against literals of remainder 44
! (curved/ prototype key, validation/near/ scripts).
! Runs the checks named on the command line.

program test_cnear
! Constants
  use, intrinsic :: iso_c_binding, only: c_loc, c_null_ptr, c_double, c_double_complex
  use pm_kinds, only: dp
! Interfaces
  use pm_cnear, only: pm_cnear_closest, pm_cnear_line, pm_cnear_tri_dist
  use pm_api, only: peakmom_eval_tested_pair_curved, peakmom_eval_point_curved
  use pm_curved, only: pm_cfamily, pm_cfamily_set
  use test_common, only: check, run_checks

  implicit none

! Constant definitions
! Families of the entry.
  integer, parameter :: rwg = 1
! Test triangle (chord diameter 1) of the paraboloid sheets.
  real(dp), parameter :: vp(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, &
       0.866_dp], [2, 3])
! Sphere shells: unit directions (before scaling) of the test triangle.
  real(dp), parameter :: vh(3, 3) = reshape([0.3_dp, -0.2_dp, 1.0_dp, -0.25_dp, 0.35_dp, &
       1.0_dp, 0.35_dp, 0.3_dp, 1.0_dp], [3, 3])
! Near points: source 23 of the point corpus (sagitta / chord 0.14), points at true
! distance 0.002 to 0.03 diameter and one at sampled r 0.46; k |diameter| 12.
  real(dp), parameter :: px(3, 6) = reshape([ &
       5.6621263678843792e-01_dp, -2.1589021747008086e-01_dp, &
       2.0930704155317076e-01_dp, 2.9603530159050306e-01_dp, &
       -6.5724287646607382e-01_dp, 2.9617490611831188e-01_dp, &
       -4.1878487868329584e-01_dp, -3.8845873868560155e-01_dp, &
       1.8598015077674501e-01_dp, -6.1374788546396386e-02_dp, &
       -5.2285080757583768e-01_dp, 1.5796970404153768e-01_dp, &
       7.3713879052571041e-02_dp, -3.0217447807784120e-01_dp, &
       5.5143596164957891e-02_dp, 4.3112396918947049e-01_dp, &
       -4.3656654696807734e-01_dp, 2.1458118924254896e-01_dp], [3, 6])
  real(dp), parameter :: pp(3, 5) = reshape([ &
       2.1139827565051031e-01_dp, -2.7478904582930191e-01_dp, &
       7.2076330113463843e-02_dp, 1.0636939711124538e-01_dp, &
       -2.9629902048083034e-01_dp, 5.6612499136094063e-02_dp, &
       1.6122996081950056e-01_dp, -3.3660318279689982e-01_dp, &
       8.2581462465896496e-02_dp, -1.6827958363249615e-01_dp, &
       -3.4503920415512063e-01_dp, 7.8910628773710204e-02_dp, &
       7.3805400223572765e-02_dp, -5.0229865705306076e-01_dp, &
       -2.4526172514355121e-01_dp], [3, 5])
  complex(dp), parameter :: pk = (11.731101615709608_dp, 2.510565829456438_dp)
! Checksums sum w A, sum w Phi, sum w grad Phi, sum w C per point (w as mild_path of
! test_crot): near remainder 44 (r < 0.2) or collapsed far rule 40 x 40.
  complex(dp), parameter :: pref(4, 5) = reshape([ &
       (4.917197360103e-03_dp, 1.970684352042e-01_dp), &
       (-4.878208566868e-02_dp, 9.538465316178e-01_dp), &
       (-2.081474332487e+01_dp, -4.719658123928e+00_dp), &
       (3.055121942770e+00_dp, 1.051359273155e+00_dp), &
       (-1.138564552015e-03_dp, 8.094608166027e-02_dp), &
       (2.631874204542e-02_dp, 9.619317059855e-01_dp), &
       (-3.148768534512e+01_dp, -3.124297881723e+00_dp), &
       (2.308030326252e+00_dp, 3.226837319639e-01_dp), &
       (6.705267604237e-02_dp, 2.002223644303e-01_dp), &
       (5.487583397310e-01_dp, 1.506229709850e+00_dp), &
       (-3.460133580801e+01_dp, -2.100579771766e+00_dp), &
       (1.551661004852e+00_dp, 5.372175790050e-01_dp), &
       (4.075195404872e-03_dp, -2.421660385466e-02_dp), &
       (4.120098755598e-01_dp, 8.484853162136e-01_dp), &
       (7.863419513123e+00_dp, 4.604865729588e-01_dp), &
       (-5.395533672957e+00_dp, -8.380763475430e-01_dp), &
       (2.532025789090e-02_dp, -2.168860566368e-02_dp), &
       (9.467732725801e-02_dp, -3.525615063580e-01_dp), &
       (-6.278068671127e+00_dp, -4.732002837295e+00_dp), &
       (1.591291577440e-01_dp, -6.185268759498e-02_dp)], [4, 5])

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

    select case (name)
    case ('closest')
      call closest()
    case ('thin_sheets')
      call thin_sheets()
    case ('near_points')
      call near_points()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! Nodes (3, 6) of the flat triangle v (2, 3) moved by s, lifted to z = c (x^2 + y^2) + z0.

  pure function pnodes(v, s, c, z0) result(x)
    implicit none

! Parameters
    real(dp), intent(in) :: v(2, 3), s(2)
    real(dp), value :: c, z0
    real(dp) :: x(3, 6)

! Local variables
    integer :: l

    do l = 1, 3
      x(1:2, l) = v(:, l) + s
      x(1:2, 3 + l) = (v(:, mod(l, 3) + 1) + v(:, mod(l + 1, 3) + 1))/2 + s
    end do
    x(3, :) = c*(x(1, :)**2 + x(2, :)**2) + z0

! Finished
    return
  end function pnodes


!=========================================================================================
! Nodes (3, 6) on the sphere of radius r of the triangle vh turned by t about z.

  pure function snodes(r, t) result(x)
    implicit none

! Parameters
    real(dp), value :: r, t
    real(dp) :: x(3, 6)

! Local variables
    real(dp) :: y(3, 6), rz(3, 3)
    integer :: l

    do l = 1, 3
      y(:, l) = vh(:, l)
      y(:, 3 + l) = (vh(:, mod(l, 3) + 1) + vh(:, mod(l + 1, 3) + 1))/2
    end do
    rz = reshape([cos(t), -sin(t), 0.0_dp, sin(t), cos(t), 0.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp], [3, 3])
    do l = 1, 6
      x(:, l) = r*matmul(transpose(rz), y(:, l))/norm2(y(:, l))
    end do

! Finished
    return
  end function snodes


!=========================================================================================
! RWG blocks L, nL, K, nK of the curved pair (xt, xs) at k, order.

  integer function cblocks(xt, xs, kk, order, z)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    complex(dp), value :: kk
    integer, value :: order
    complex(c_double_complex), intent(inout), target :: z(3, 3, 4)

! Local variables
    real(c_double), target :: r(3, 3, 2)

    cblocks = peakmom_eval_tested_pair_curved(xt, xs, kk%re, kk%im, rwg, rwg, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, order, c_loc(z(1, 1, 1)), &
         c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
         c_loc(r(1, 1, 2)))

! Finished
    return
  end function cblocks


!=========================================================================================
! Closest points against closed forms within 1e-12: point on the axis of a paraboloid
! patch (foot at the apex); point beside a flat triangle (foot on edge 1); two skew
! segments.  Sphere patch: edge curve; points inside and beside it against samples.

  subroutine closest()
    implicit none

! Local variables
    integer, parameter :: ns = 400
    type(pm_cfamily) :: fam
    real(dp) :: x(3, 6), p(3, 6), q(3, 6), d, r(2), s(2), t(2), e3(1, 1, 1), e2(1, 1)
    real(dp) :: y(3), ds, u, v
    integer :: st, i, iu, iv

    ! Apex (0, 0) at barycentric (0.25, 0.5, 0.25) of the moved triangle.
    x = pnodes(vp, [-0.5_dp, -0.433_dp], 0.4_dp, 0.0_dp)
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
    call pm_cnear_tri_dist(fam%c, [0.0_dp, 0.0_dp, 0.3_dp], d, r)
    call check(abs(d - 0.3_dp).lt.1.0e-12_dp .and. &
         all(abs(r - [0.25_dp, 0.5_dp]).lt.1.0e-12_dp), 'closest: paraboloid apex')
    x = pnodes(vp, [0.0_dp, 0.0_dp], 0.0_dp, 0.0_dp)
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
    call pm_cnear_tri_dist(fam%c, [0.5_dp, -0.2_dp, 0.1_dp], d, r)
    call check(abs(d - sqrt(0.05_dp)).lt.1.0e-12_dp .and. &
         all(abs(r - [0.5_dp, 0.0_dp]).lt.1.0e-12_dp), 'closest: beside an edge')
    p = 0
    p(:, 2) = [1.0_dp, 0.0_dp, 0.0_dp]
    q = 0
    q(:, 1) = [0.3_dp, -0.5_dp, 0.2_dp]
    q(:, 2) = [0.0_dp, 1.0_dp, 0.0_dp]
    call pm_cnear_closest(p, 1, q, 1, s, t, d)
    call check(abs(d - 0.2_dp).lt.1.0e-12_dp .and. abs(s(1) - 0.3_dp).lt.1.0e-12_dp &
         .and. abs(t(1) - 0.5_dp).lt.1.0e-12_dp, 'closest: skew segments')
    ! Shell patch: edge 3 (u = 0) as a curve; points inside and outside the patch
    ! against samples of step 1 / ns (bound: step^2).
    x = snodes(1.0_dp, 0.0_dp)
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
    call pm_cnear_line(fam%c, [0.0_dp, 0.0_dp], [0.0_dp, 1.0_dp], q)
    call check(norm2(q(:, 1) + 0.4_dp*(q(:, 2) + 0.4_dp*q(:, 4)) - (fam%c(:, 1) + &
         0.4_dp*(fam%c(:, 3) + 0.4_dp*fam%c(:, 6)))).lt.1.0e-14_dp, 'closest: edge curve')
    do i = 1, 2
      y = [0.02_dp, 0.05_dp, 0.95_dp]
      if (i.eq.2) y = [0.6_dp, 0.0_dp, 1.1_dp]
      call pm_cnear_tri_dist(fam%c, y, d, r)
      ds = huge(ds)
      do iu = 0, ns
        do iv = 0, ns - iu
          u = real(iu, dp)/ns
          v = real(iv, dp)/ns
          ds = min(ds, norm2(fam%c(:, 1) + u*(fam%c(:, 2) + u*fam%c(:, 4) + &
               v*fam%c(:, 5)) + v*(fam%c(:, 3) + v*fam%c(:, 6)) - y))
        end do
      end do
      call check(d.le.ds + 1.0e-14_dp .and. d.gt.ds - 1.0_dp/ns**2, &
           'closest: shell patch, point '//achar(48 + i))
    end do

! Finished
    return
  end subroutine closest


!=========================================================================================
! Thin gaps at |k| diameter 2: stacked paraboloid sheets (gap 0.0019 diameter; the chord
! triangles cross), sphere shells of radius ratio 1.01 and 1.002, the source turned by
! 0.15 about z.  Frozen within 1e-6 and order 12 within 1e-9 of order 24 (chord centres:
! 3e-5).

  subroutine thin_sheets()
    implicit none

! Local variables
    character(len=*), parameter :: what(5) = [character(len=12) :: 'paraboloid', &
         'shell 1.01', 'shell 1.002', 'turned 1.01', 'turned 1.002']
    complex(dp) :: z0(3, 3, 4), z12(3, 3, 4), zr(3, 3, 4), kk
    real(dp) :: xt(3, 6), xs(3, 6), sc, dm
    integer :: ig, st, s12, sr, op, i, j

    do ig = 1, 5
      xt = snodes(1.0_dp, 0.0_dp)
      xs = snodes(merge(1.01_dp, 1.002_dp, mod(ig, 2).eq.0), &
           merge(0.0_dp, 0.15_dp, ig.le.3))
      if (ig.eq.1) then
        xt = pnodes(vp, [0.0_dp, 0.0_dp], 0.15_dp, 0.0_dp)
        xs = pnodes(vp, [0.3_dp, 0.2_dp], 0.15_dp, 0.002_dp)
      end if
      dm = 0
      do i = 1, 3
        do j = 1, 3
          dm = max(dm, norm2(xt(:, i) - xt(:, j)), norm2(xs(:, i) - xs(:, j)))
        end do
      end do
      kk = cmplx(2/dm, 0.0_dp, dp)
      st = cblocks(xt, xs, kk, 0, z0)
      s12 = cblocks(xt, xs, kk, 12, z12)
      sr = cblocks(xt, xs, kk, 24, zr)
      call check(st.eq.0 .and. s12.eq.0 .and. sr.eq.0, 'thin gap: status')
      do op = 1, 4
        sc = max(maxval(abs(zr(:, :, op))), 1.0e-3_dp*maxval(abs(zr(:, :, 1))))
        call check(maxval(abs(z0(:, :, op) - zr(:, :, op))).lt.1.0e-6_dp*sc, &
             'thin gap, frozen: '//trim(what(ig))//' '//'L nLK nK'(2*op - 1:2*op))
        call check(maxval(abs(z12(:, :, op) - zr(:, :, op))).lt.1.0e-9_dp*sc, &
             'thin gap, order 12: '//trim(what(ig))//' '//'L nLK nK'(2*op - 1:2*op))
      end do
    end do

! Finished
    return
  end subroutine thin_sheets


!=========================================================================================
! Frozen point potentials of RWG on a strongly curved source at |k| diameter 12: checksums
! within 3e-7 of the literals per point and pair of groups (A, Phi), (grad Phi, C).
! Before the distance bands and far degrees: 1e-6 to 3e-6.

  subroutine near_points()
    implicit none

! Local variables
    complex(c_double_complex), target :: a(3, 3, 5), phi(3, 5), g(3, 3, 5), c(3, 3, 5)
    complex(dp) :: s(4)
    real(dp) :: wv(3, 3), sc
    integer :: st, i, j, q

    do j = 1, 3
      do i = 1, 3
        wv(i, j) = i + 3*j - 3
      end do
    end do
    st = peakmom_eval_point_curved(px, pk%re, pk%im, rwg, 1, 3, c_null_ptr, c_null_ptr, &
         5, pp, 0, a, phi, g, c)
    call check(st.eq.0, 'near points: status')
    do q = 1, 5
      s = [sum(wv*a(:, :, q)), sum(wv(1, :)*phi(:, q)), sum(wv*g(:, :, q)), &
           sum(wv*c(:, :, q))]
      do j = 1, 3, 2
        sc = max(abs(pref(j, q)), abs(pref(j + 1, q)))
        call check(max(abs(s(j) - pref(j, q)), abs(s(j + 1) - pref(j + 1, q))).lt. &
             3.0e-7_dp*sc, 'near points: point '//achar(48 + q)//', '// &
             merge('A, Phi      ', 'grad Phi, C ', j.eq.1))
      end do
    end do

! Finished
    return
  end subroutine near_points

end program test_cnear
