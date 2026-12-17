! Curved near class (handbook sec:cv-near): closest points of quadratic maps against
! closed forms; thin gaps (stacked paraboloid sheets, sphere shells) at frozen and fixed
! orders; near points and pairs at the frozen orders against literals of remainder 44
! (benchmark/curved/ prototype key); nearest point from a poor Newton start.
! Runs the checks named on the command line.

program test_cnear
! Constants
  use, intrinsic :: iso_c_binding, only: c_loc, c_null_ptr, c_double, c_double_complex
  use pm_kinds, only: dp
! Interfaces
  use pm_cnear, only: pm_cnear_closest, pm_cnear_line, pm_cnear_tri_dist
  use pm_api, only: peakmom_eval_point_curved
  use pm_curved, only: pm_cfamily, pm_cfamily_set
  use test_common, only: check, run_checks, cblocks, blocks_close, diameter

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
! Parts of pk as named constants: ifx 2026 passes pk%re, pk%im of a named constant as 0.
  real(dp), parameter :: pkr = 11.731101615709608_dp, pki = 2.510565829456438_dp
  complex(dp), parameter :: pk = (pkr, pki)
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

! Newton start: random near pairs (sagitta / chord 0.11, 0.14; gap 0.1 diameter) where
! the nearest-point search meets a metric not positive definite: T, T' of the halving
! pair (k 8), then of the restart pair (k 0.5).
  real(dp), parameter :: nx(3, 6, 2, 2) = reshape([ &
       -1.9552497378905542e-01_dp, -3.4025509191060244e-01_dp, &
       -4.6876482472447806e-01_dp, 2.9606657688116852e-03_dp, &
       1.5989552525918782e-01_dp, -4.9211418462821975e-02_dp, &
       -5.8192941555971189e-01_dp, 3.1593757582653648e-01_dp, &
       1.7938854461639334e-01_dp, -2.9112092416382784e-01_dp, &
       2.3437206940928307e-01_dp, 6.3320787942637374e-02_dp, &
       -3.9052998636055353e-01_dp, 2.3180524863466487e-02_dp, &
       -1.8154050582217968e-01_dp, -1.0381284303979799e-01_dp, &
       -4.6620843275906675e-02_dp, -3.0735216015933448e-01_dp, &
       -5.2166092685215570e-01_dp, -4.2351306669401179e-01_dp, &
       -2.2353383763903384e-01_dp, -2.5346573553815482e-01_dp, &
       5.1285653475802065e-02_dp, -4.6473650444780301e-01_dp, &
       -8.5853278830196533e-01_dp, 3.8605783081220890e-01_dp, &
       -7.0427525552843573e-01_dp, -5.5605334606227486e-01_dp, &
       2.2827748534809045e-01_dp, -5.7094456648355152e-01_dp, &
       -6.8656412206007134e-01_dp, -7.1718394082400258e-02_dp, &
       -5.5561678054021413e-01_dp, -3.8433962611315936e-01_dp, &
       -2.1086840168400633e-01_dp, -3.8927942870282634e-01_dp, &
       3.2392818986915523e-01_dp, -4.3524255621306135e-01_dp, &
       1.8600499481920961e-02_dp, 5.6382239671347234e-01_dp, 2.6350567797183461e-01_dp, &
       5.0541277085500702e-01_dp, -1.0762594880932524e-01_dp, &
       -4.7466858045029986e-01_dp, 4.4017563804224796e-01_dp, &
       2.1509564019089317e-01_dp, -9.2666239843509884e-02_dp, &
       4.6048352790890823e-01_dp, 1.0454497490580918e-01_dp, &
       -4.4911857887469747e-01_dp, 2.2624244260992257e-01_dp, &
       4.3523677297265195e-01_dp, -7.5830950384488768e-02_dp, &
       2.5185622023351067e-01_dp, 2.3006670383593032e-02_dp, &
       -2.2124695150282331e-02_dp, 1.2397940583157010e+00_dp, &
       -2.6308132479057854e-02_dp, -4.3303654576661027e-01_dp, &
       5.2987058352474592e-01_dp, -8.7427714261394340e-01_dp, &
       -2.3599697294798706e-02_dp, 7.9834238111730604e-01_dp, &
       -4.7117073214165978e-01_dp, -2.9691529856097609e-01_dp, &
       7.0277808530903940e-01_dp, -4.4606875131971252e-01_dp, &
       -1.0188804974188702e-01_dp, 1.0608649252045912e+00_dp, &
       -2.3030859805594890e-02_dp, -3.2472489411766403e-01_dp, &
       9.4254571054017500e-01_dp], [3, 6, 2, 2])
  real(dp), parameter :: nk(2) = [8.0_dp, 0.5_dp]
! Checksums sum_ab z(a, b) (a + 0.37 b) of L, nL, K, nK at order 32 (halving) and 24
! (restart); a product rule of order 56 agrees within 2e-14.
  complex(dp), parameter :: nref(4, 2) = reshape([ &
       (9.613858499456e-02_dp, -6.771861890880e-02_dp), &
       (-4.482278438470e-02_dp, -1.104968840143e-02_dp), &
       (4.455517489045e-03_dp, -3.196187077725e-02_dp), &
       (-1.468189886934e-02_dp, -2.316041614363e-02_dp), &
       (-1.433661819431e+00_dp, 3.335591348713e+00_dp), &
       (3.895289646790e-03_dp, -5.640830275268e-02_dp), &
       (-2.596117533117e-04_dp, -3.622232908890e-05_dp), &
       (-1.897300068529e-03_dp, -9.509877244103e-05_dp)], [4, 2])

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
    case ('newton_start')
      call newton_start()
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
    real(dp) :: xt(3, 6), xs(3, 6), r(3, 3, 2)
    integer :: ig, st, s12, sr

    do ig = 1, 5
      xt = snodes(1.0_dp, 0.0_dp)
      xs = snodes(merge(1.01_dp, 1.002_dp, mod(ig, 2).eq.0), &
           merge(0.0_dp, 0.15_dp, ig.le.3))
      if (ig.eq.1) then
        xt = pnodes(vp, [0.0_dp, 0.0_dp], 0.15_dp, 0.0_dp)
        xs = pnodes(vp, [0.3_dp, 0.2_dp], 0.15_dp, 0.002_dp)
      end if
      kk = cmplx(2/diameter(xt, xs), 0.0_dp, dp)
      st = cblocks(xt, xs, kk, 15, 0, z0, r)
      s12 = cblocks(xt, xs, kk, 15, 12, z12, r)
      sr = cblocks(xt, xs, kk, 15, 24, zr, r)
      call blocks_close(st + s12 + sr, z0, zr, 1.0e-6_dp, 1.0e-3_dp, &
           'thin gap, frozen: '//what(ig))
      call blocks_close(st + s12 + sr, z12, zr, 1.0e-9_dp, 1.0e-3_dp, &
           'thin gap, order 12: '//what(ig))
    end do

! Finished
    return
  end subroutine thin_sheets


!=========================================================================================
! Frozen point potentials of RWG on a strongly curved source at |k| diameter 12: checksums
! within 3e-7 of the literals per point and pair of groups (A, Phi), (grad Phi, C).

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
    st = peakmom_eval_point_curved(px, pkr, pki, rwg, 1, 3, c_null_ptr, c_null_ptr, &
         5, pp, 0, a, phi, g, c)
    do q = 1, 5
      s = [sum(wv*a(:, :, q)), sum(wv(1, :)*phi(:, q)), sum(wv*g(:, :, q)), &
           sum(wv*c(:, :, q))]
      do j = 1, 3, 2
        sc = max(abs(pref(j, q)), abs(pref(j + 1, q)))
        call check(st.eq.0 .and. max(abs(s(j) - pref(j, q)), &
             abs(s(j + 1) - pref(j + 1, q))).lt.3.0e-7_dp*sc, &
             'near points: point '//achar(48 + q)//', '// &
             merge('A, Phi      ', 'grad Phi, C ', j.eq.1))
      end do
    end do

! Finished
    return
  end subroutine near_points

!=========================================================================================
! Nearest point from a poor start (handbook eq:cv-newton): status 0; checksums of the
! frozen blocks within 1e-8, fast within 1e-5 of the literals nref.

  subroutine newton_start()
    implicit none

! Local variables
    character(len=*), parameter :: what(2) = [character(len=7) :: 'halving', 'restart']
    complex(dp) :: z(3, 3, 4), s, kk
    real(dp) :: r(3, 3, 2), wv(3, 3), tol, sc
    integer :: ig, io, op, st

    do op = 1, 3
      wv(op, :) = op + 0.37_dp*[1, 2, 3]
    end do
    do ig = 1, 2
      kk = cmplx(nk(ig), 0.0_dp, dp)
      do io = 0, -1, -1
        st = cblocks(nx(:, :, 1, ig), nx(:, :, 2, ig), kk, 15, io, z, r)
        tol = merge(1.0e-8_dp, 1.0e-5_dp, io.eq.0)
        do op = 1, 4
          s = sum(wv*z(:, :, op))
          sc = max(abs(nref(op, ig)), 1.0e-3_dp*abs(nref(1, ig)))
          call check(st.eq.0 .and. abs(s - nref(op, ig)).lt.tol*sc, &
               'Newton start, '//merge('frozen', 'fast  ', io.eq.0)//': '//what(ig)// &
               ': '//'L nLK nK'(2*op - 1:2*op))
        end do
      end do
    end do

! Finished
    return
  end subroutine newton_start

end program test_cnear
