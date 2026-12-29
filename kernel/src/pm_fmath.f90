! Elementary functions, libm-free so that loops vectorise: exp(ikr) over strips; exp, log,
! atan2.  Own file: compiled without reassociation, so a batch equals its single calls
! bit for bit.

module pm_fmath
! Constants
  use, intrinsic :: iso_fortran_env, only: int64
  use pm_kinds, only: dp, two_over_pi, pio2_hi, pio2_lo, inv_ln2, ln2_hi, ln2_lo

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_eik
  public :: pm_fexp, pm_flog, pm_fatan2

contains

!=========================================================================================
! er + i ei = exp(ikr), r(1:n): Taylor after reducing Re(k) r mod pi/2, -Im(k) r mod
! ln 2; libm-free so loops vectorise.  exp if |k| r > 1e8 (default integers; max_kdiam of
! pm_moments) or |Im k| r > 440.

  pure subroutine pm_eik(k, r, n, er, ei)
    implicit none

! Parameters
    complex(dp), value :: k
    integer, value :: n
    real(dp), intent(in) :: r(n)
    real(dp), intent(out) :: er(n), ei(n)

! Local variables
    complex(dp) :: z
    real(dp) :: kr, ki, t, u, u2, sn, cs, e, rmax
    integer :: i, q

    kr = real(k, dp)
    ki = aimag(k)
    if (n.lt.1) return
    rmax = 0
    ! vec
    do i = 1, n
      rmax = max(rmax, abs(r(i)))
    end do
    if ((kr*kr + ki*ki)*(rmax*rmax).gt.1.0e16_dp .or. abs(ki)*rmax.gt.440) then
      do i = 1, n
        z = exp(cmplx(-ki*r(i), kr*r(i), dp))
        er(i) = real(z, dp)
        ei(i) = aimag(z)
      end do
      return
    end if

    ! cos t + i sin t, t = Re(k) r, from u = t - q pi/2 and quadrant q.
    if (abs(kr).gt.0) then
      ! vec
      do i = 1, n
        t = kr*r(i)
        q = int(t*two_over_pi + sign(0.5_dp, t))
        u = (t - q*pio2_hi) - q*pio2_lo
        u2 = u*u
        sn = u*(1 + u2*(-1/6.0_dp + u2*(1/120.0_dp + u2*(-1/5040.0_dp + &
             u2*(1/362880.0_dp + u2*(-1/39916800.0_dp + u2*(1/6227020800.0_dp + &
             u2*(-1/1307674368000.0_dp + u2*(1/355687428096000.0_dp)))))))))
        cs = 1 + u2*(-0.5_dp + u2*(1/24.0_dp + u2*(-1/720.0_dp + u2*(1/40320.0_dp + &
             u2*(-1/3628800.0_dp + u2*(1/479001600.0_dp + u2*(-1/87178291200.0_dp + &
             u2*(1/20922789888000.0_dp))))))))
        t = merge(cs, sn, iand(q, 1).eq.1)
        u = merge(-sn, cs, iand(q, 1).eq.1)
        ei(i) = merge(-t, t, iand(q, 2).eq.2)
        er(i) = merge(-u, u, iand(q, 2).eq.2)
      end do
    else
      er = 1
      ei = 0
    end if

    ! Scale by exp(t) = exp(u) 2^q, t = -Im(k) r, u = t - q ln 2 (2^q bitwise).
    if (abs(ki).gt.0) then
      ! vec
      do i = 1, n
        t = -ki*r(i)
        q = int(t*inv_ln2 + sign(0.5_dp, t))
        u = (t - q*ln2_hi) - q*ln2_lo
        e = 1 + u*(1 + u*(0.5_dp + u*(1/6.0_dp + u*(1/24.0_dp + u*(1/120.0_dp + &
             u*(1/720.0_dp + u*(1/5040.0_dp + u*(1/40320.0_dp + u*(1/362880.0_dp + &
             u*(1/3628800.0_dp + u*(1/39916800.0_dp + u*(1/479001600.0_dp + &
             u*(1/6227020800.0_dp)))))))))))))
        e = e*transfer(ishft(int(q + 1023, int64), 52), 1.0_dp)
        er(i) = e*er(i)
        ei(i) = e*ei(i)
      end do
    end if

! Finished
    return
  end subroutine pm_eik


!=========================================================================================
! exp(x) = 2**n exp(r), x = n ln2 + r (two-part ln2), degree-13 Taylor for exp(r), 2**n
! from bits; library exp for |x| > 700 (2**n not normal).

  elemental real(dp) function pm_fexp(x)
    implicit none

! Parameters
    real(dp), value :: x

! Local variables
    real(dp) :: r
    integer(int64) :: n

    if (abs(x).gt.700.0_dp) then
      pm_fexp = exp(x)
      return
    end if
    n = int(x*inv_ln2 + sign(0.5_dp, x), int64)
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
! log x, x > 0, no libm, <= 3 ulp: x = 2^n m, m in [sqrt(1/2), sqrt(2)) from bits;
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

end module pm_fmath
