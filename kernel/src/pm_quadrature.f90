! Rules, all fixed at compile time in pm_tables (validation/gen_tables.py): Gauss-Legendre
! on [0, 1]; symmetric triangle rules of degree 1 to 40 (Dunavant to 17, orbit rules 18 to
! 40); collapsed Gauss rules of degree 18 to 40.  Panelled sinh-mapped Gauss-Legendre on
! an interval.  Libm-free pm_fexp, pm_flog, pm_fatan2.
! Triangle nodes barycentric; weights sum to 1.

module pm_quadrature
! Constants
  use, intrinsic :: iso_fortran_env, only: int64
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument
  use pm_tables, only: gl_max, gl_x, gl_w, tri_start, pm_tri_b, pm_tri_w, prod_start, &
       prod_b, prod_w

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_gauss_max_n
  public :: pm_tri_max_degree
  public :: pm_tri_table_max_degree
  public :: pm_tri_max_points
  public :: pm_gauss_1d
  public :: pm_tri_index
  public :: pm_tri_rule
  public :: pm_tri_product
  public :: pm_sinh_rule
  public :: pm_sinh_max
  public :: pm_sinh_interval
  public :: pm_fexp
  public :: pm_flog
  public :: pm_fatan2

! Constant definitions
! Max Gauss points; symmetric rules: max degree, Dunavant max degree, max points of any
! triangle rule (product degree 40).
  integer, parameter :: pm_gauss_max_n = gl_max
  integer, parameter :: pm_tri_max_degree = 40
  integer, parameter :: pm_tri_table_max_degree = 17
  integer, parameter :: pm_tri_max_points = 441
! Rule index and rule degree per degree 1-17 (Dunavant); 18-40: next even degree.
  integer, parameter :: dun_rule(pm_tri_table_max_degree) = [1, 2, 3, 3, 4, 5, 6, 6, &
       7, 8, 9, 9, 10, 11, 12, 12, 12]
  integer, parameter :: dun_degree(pm_tri_table_max_degree) = [1, 2, 4, 4, 5, 6, 8, 8, &
       9, 10, 12, 12, 13, 14, 17, 17, 17]
! Sinh rules: points per panel, panels, max points per interval, rule array size,
! panel length in sinh variable.
  integer, parameter :: sinh_order = 48
  integer, parameter :: sinh_panels = 6
  integer, parameter :: pm_sinh_interval = sinh_panels*sinh_order
  integer, parameter :: pm_sinh_max = (sinh_panels + 3)*sinh_order
  real(dp), parameter :: sinh_step = 2.3_dp

contains

!=========================================================================================
! n-point Gauss-Legendre on [0, 1], x ascending, 1 <= n <= pm_gauss_max_n.

  pure subroutine pm_gauss_1d(n, x, w, status)
    implicit none

! Parameters
    integer, value :: n
    real(dp), intent(out) :: x(:), w(:)
    integer, intent(out) :: status

! Local variables
    integer :: i0

    status = pm_err_invalid_argument
    if (n.lt.1 .or. n.gt.pm_gauss_max_n) return
    i0 = n*(n - 1)/2
    x(1:n) = gl_x(i0 + 1:i0 + n)
    w(1:n) = gl_w(i0 + 1:i0 + n)
    status = pm_status_ok

! Finished
    return
  end subroutine pm_gauss_1d


!=========================================================================================
! Symmetric rule for degree 1 <= degree <= 40: index r (points tri_start(r) to
! tri_start(r + 1) - 1 of pm_tri_b, pm_tri_w), rule degree rd >= degree.

  pure subroutine pm_tri_index(degree, r, rd)
    implicit none

! Parameters
    integer, value :: degree
    integer, intent(out) :: r, rd

    if (degree.le.pm_tri_table_max_degree) then
      r = dun_rule(degree)
      rd = dun_degree(degree)
    else
      rd = degree + mod(degree, 2)
      r = 13 + (rd - 18)/2
    end if

! Finished
    return
  end subroutine pm_tri_index


!=========================================================================================
! Symmetric triangle rule, rule_degree >= degree, 1 <= degree <= 40: nodes
! bary(1:3, 1:npts), weights w(1:npts).

  pure subroutine pm_tri_rule(degree, rule_degree, npts, bary, w, status)
    implicit none

! Parameters
    integer, value :: degree
    integer, intent(out) :: rule_degree, npts
    real(dp), intent(out) :: bary(:, :), w(:)
    integer, intent(out) :: status

! Local variables
    integer :: r, i0

    npts = 0
    rule_degree = 0
    status = pm_err_invalid_argument
    if (degree.lt.1 .or. degree.gt.pm_tri_max_degree) return
    call pm_tri_index(degree, r, rule_degree)
    i0 = tri_start(r) - 1
    npts = tri_start(r + 1) - tri_start(r)
    bary(:, 1:npts) = pm_tri_b(:, i0 + 1:i0 + npts)
    w(1:npts) = pm_tri_w(i0 + 1:i0 + npts)
    status = pm_status_ok

! Finished
    return
  end subroutine pm_tri_rule


!=========================================================================================
! Collapsed Gauss rule on the triangle, 18 <= degree <= 40: (x, y) = (u, v(1 - u)),
! weights 2 wu wv (1 - u); (degree + 3)/2 points in u, (degree + 2)/2 in v.

  pure subroutine pm_tri_product(degree, rule_degree, npts, bary, w, status)
    implicit none

! Parameters
    integer, value :: degree
    integer, intent(out) :: rule_degree, npts
    real(dp), intent(out) :: bary(:, :), w(:)
    integer, intent(out) :: status

! Local variables
    integer :: i0

    npts = 0
    rule_degree = 0
    status = pm_err_invalid_argument
    if (degree.lt.18 .or. degree.gt.pm_tri_max_degree) return
    i0 = prod_start(degree) - 1
    npts = prod_start(degree + 1) - prod_start(degree)
    bary(:, 1:npts) = prod_b(:, i0 + 1:i0 + npts)
    w(1:npts) = prod_w(i0 + 1:i0 + npts)
    rule_degree = degree
    status = pm_status_ok

! Finished
    return
  end subroutine pm_tri_product


!=========================================================================================
! Rule s, ws on [lo, hi]: n Gauss points per panel, plus one per phase 2 of ak (phase per
! unit length) beyond phase 2, max nj more.  If on: sinh map v = cen + h sinh(sigma),
! h <= interval length, panels <= sinh_step in sigma, one exponential per point.  nk
! points total, none on an empty interval; points beyond size(s) counted, not written
! (nk > size(s): no fit).

  pure subroutine pm_sinh_rule(n, nj, ak, lo, hi, cen, h, on, s, ws, nk)
    implicit none

! Parameters
    integer, value :: n, nj
    real(dp), value :: ak, lo, hi, cen, h
    logical, value :: on
    real(dp), intent(out) :: s(:), ws(:)
    integer, intent(out) :: nk

! Local variables
    real(dp) :: gx(sinh_order), gw(sinh_order), so, si, sa, sb, va, vb, sg, ea, en, ep, t
    integer :: npan, ip, np, i, st

    nk = 0
    if (hi.le.lo) return
    so = 0
    si = hi - lo
    npan = 1
    ea = 1
    en = 1
    if (on) then
      h = min(h, hi - lo)
      so = asinh((lo - cen)/h)
      si = asinh((hi - cen)/h)
      npan = max(1, min(sinh_panels, ceiling((si - so)/sinh_step - 1.0e-9_dp)))
      ea = pm_fexp(so)
    end if
    vb = lo
    do ip = 1, npan
      sa = so + (ip - 1)*(si - so)/npan
      sb = so + ip*(si - so)/npan
      va = vb
      vb = lo + sb
      if (on) then
        ! ea = e^sa, en = e^sb; last panel ends exactly at hi.
        if (ip.gt.1) ea = en
        en = ea*pm_fexp(sb - sa)
        vb = merge(hi, cen + 0.5_dp*h*(en - 1/en), ip.eq.npan)
      end if
      np = n + min(nj, max(0, ceiling(0.4_dp*ak*(vb - va) - 1)))
      if (nk + np.gt.size(s)) then
        nk = nk + np
        cycle
      end if
      call pm_gauss_1d(np, gx, gw, st)
      do i = 1, np
        sg = (sb - sa)*gx(i)
        if (on) then
          t = pm_fexp(sg)
          ep = ea*t
          s(nk + i) = va + 0.5_dp*h*(t - 1)*(ea + 1/ep)
          ws(nk + i) = 0.5_dp*(sb - sa)*h*(ep + 1/ep)*gw(i)
        else
          s(nk + i) = va + sg
          ws(nk + i) = (sb - sa)*gw(i)
        end if
      end do
      nk = nk + np
    end do

! Finished
    return
  end subroutine pm_sinh_rule


!=========================================================================================
! exp(x) = 2**n exp(r), x = n ln2 + r (two-part ln2), degree-13 Taylor for exp(r), 2**n
! from bits; library exp for |x| > 700 (2**n not normal).

  elemental real(dp) function pm_fexp(x)
    implicit none

! Parameters
    real(dp), value :: x

! Local variables
    real(dp), parameter :: ln2_hi = 6.93147180369123816490e-01_dp
    real(dp), parameter :: ln2_lo = 1.90821492927058770002e-10_dp
    real(dp) :: r
    integer(int64) :: n

    if (abs(x).gt.700.0_dp) then
      pm_fexp = exp(x)
      return
    end if
    n = int(x*1.44269504088896338700_dp + sign(0.5_dp, x), int64)
    r = (x - real(n, dp)*ln2_hi) - real(n, dp)*ln2_lo
    pm_fexp = 1.0_dp + r*(1.0_dp + r*(0.5_dp + r*(1.0_dp/6 + r*(1.0_dp/24 + &
         r*(1.0_dp/120 + r*(1.0_dp/720 + r*(1.0_dp/5040 + r*(1.0_dp/40320 + &
         r*(1.0_dp/362880 + r*(1.0_dp/3628800 + r*(1.0_dp/39916800 + &
         r*(1.0_dp/479001600 + r/6227020800.0_dp))))))))))))
    pm_fexp = pm_fexp*transfer(ishft(n + 1023_int64, 52), 1.0_dp)

! Finished
    return
  end function pm_fexp


!=========================================================================================
! log x, x > 0, no libm, <= 2 ulp: x = 2^n m, m in [sqrt(1/2), sqrt(2)) from bits;
! log m = 2 atanh t, t = (m - 1)/(m + 1), |t| < 0.1716, series to t^21 (tail < 1e-18).
! Library log outside normal range.

  elemental real(dp) function pm_flog(x)
    implicit none

! Parameters
    real(dp), value :: x

! Local variables
    real(dp), parameter :: ln2 = 6.93147180559945309417e-01_dp
    real(dp), parameter :: rt2 = 1.41421356237309504880_dp
    integer(int64), parameter :: mmask = 4503599627370495_int64
    integer(int64), parameter :: mone = 4607182418800017408_int64
    real(dp) :: t, t2, m
    integer(int64) :: i, n

    if (.not.(x.ge.tiny(1.0_dp) .and. x.le.huge(1.0_dp))) then
      pm_flog = log(x)
      return
    end if
    i = transfer(x, 0_int64)
    n = ishft(i, -52) - 1023_int64
    m = transfer(ior(iand(i, mmask), mone), 1.0_dp)
    if (m.ge.rt2) then
      m = 0.5_dp*m
      n = n + 1
    end if
    t = (m - 1.0_dp)/(m + 1.0_dp)
    t2 = t*t
    pm_flog = real(n, dp)*ln2 + 2.0_dp*t*(1.0_dp + t2*(1.0_dp/3 + t2*(1.0_dp/5 + &
         t2*(1.0_dp/7 + t2*(1.0_dp/9 + t2*(1.0_dp/11 + t2*(1.0_dp/13 + t2*(1.0_dp/15 + &
         t2*(1.0_dp/17 + t2*(1.0_dp/19 + t2*(1.0_dp/21)))))))))))

! Finished
    return
  end function pm_flog


!=========================================================================================
! atan2(y, x), no libm, <= 2 ulp: octant, then a = min/max of |y|, |x| reduced by
! atan a = c + atan((a - tan c)/(1 + a tan c)) to |u| <= tan(pi/16) = 0.1989, series to
! u^23 (tail < 1e-17).  Library atan2 for zero or non-finite argument.

  elemental real(dp) function pm_fatan2(y, x)
    implicit none

! Parameters
    real(dp), value :: y, x

! Local variables
    real(dp), parameter :: pi_2 = 1.57079632679489661923_dp
    real(dp), parameter :: pi_4 = 7.85398163397448309616e-01_dp
    real(dp), parameter :: pi_8 = 3.92699081698724154808e-01_dp
    real(dp), parameter :: t_8 = 4.14213562373095048802e-01_dp
    real(dp), parameter :: t_16 = 1.98912367379658006911e-01_dp
    real(dp), parameter :: t_316 = 6.68178637919298919997e-01_dp
    real(dp) :: ay, ax, a, u, u2, s

    ay = abs(y)
    ax = abs(x)
    if (.not.(min(ay, ax).gt.0.0_dp .and. max(ay, ax).le.huge(1.0_dp))) then
      pm_fatan2 = atan2(y, x)
      return
    end if
    a = min(ay, ax)/max(ay, ax)
    if (a.le.t_16) then
      u = a
      s = 0.0_dp
    else if (a.le.t_316) then
      u = (a - t_8)/(1.0_dp + a*t_8)
      s = pi_8
    else
      u = (a - 1.0_dp)/(a + 1.0_dp)
      s = pi_4
    end if
    u2 = u*u
    s = s + u*(1.0_dp - u2*(1.0_dp/3 - u2*(1.0_dp/5 - u2*(1.0_dp/7 - u2*(1.0_dp/9 - &
         u2*(1.0_dp/11 - u2*(1.0_dp/13 - u2*(1.0_dp/15 - u2*(1.0_dp/17 - u2*(1.0_dp/19 - &
         u2*(1.0_dp/21 - u2*(1.0_dp/23))))))))))))
    if (ay.gt.ax) s = pi_2 - s
    if (x.lt.0.0_dp) s = 2*pi_2 - s
    pm_fatan2 = sign(s, y)

! Finished
    return
  end function pm_fatan2

end module pm_quadrature
