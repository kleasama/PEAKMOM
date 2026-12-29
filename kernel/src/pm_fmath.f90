! Elementary functions over strips, libm-free.  Own file: compiled without reassociation,
! so a batch equals its single calls bit for bit.

module pm_fmath
! Constants
  use, intrinsic :: iso_fortran_env, only: int64
  use pm_kinds, only: dp, two_over_pi, pio2_hi, pio2_lo, inv_ln2, ln2_hi, ln2_lo

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_eik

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

end module pm_fmath
