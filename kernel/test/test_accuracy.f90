! Moments and point potentials against an independent reference: every error below gate,
! and no status ok with an error above 10 tol (tolerance not met is an honest answer).

program test_accuracy
! Constants
  use pm_kinds, only: dp, pm_status_ok
! Interfaces
  use pm_quadrature, only: pm_gauss_tables
  use pm_far, only: pm_far_tables
  use pm_moments, only: pm_opts, pm_mom_pair, pm_mom_point

  implicit none

! Local variables
  real(dp), parameter :: gate = 1.0e-9_dp
  character(len=512) :: dir, line
  character(len=40) :: name
  real(dp) :: pt(3, 3), ps(3, 3), kr, ki, est, e(4), worst, x(3), ep(2)
  real(dp), allocatable :: raw(:)
  complex(dp) :: a(10, 10), b(10, 10, 3), c(10, 10), d(10, 10, 3)
  complex(dp) :: ra(10, 10), rb(10, 10, 3), rc(10, 10), rd(10, 10, 3)
  complex(dp) :: s(10, 1), sp(10, 1), gs(3, 10, 1), rs(10), rsp(10)
  type(pm_opts) :: o
  integer :: st, u, ncase, ic, p, m, npt, ip, nfail

  call get_command_argument(1, dir)
  call pm_gauss_tables()
  call pm_far_tables()
  o%tol = 1.0e-11_dp
  nfail = 0
  worst = 0

  ! Moment matrices A, B, C, D of the reference pairs.
  open (newunit=u, file=trim(dir)//'/reference.txt', status='old', action='read')
  read (u, *) ncase
  write (*, '(a)') 'case                      p  status   est        err A      err B'// &
       '      err C      err D'
  do ic = 1, ncase
    read (u, '(a)') line
    name = line(:index(line, ' ') - 1)
    read (line(index(line, ' '):), *) p, kr, ki
    read (u, *) pt
    read (u, *) ps
    m = (p + 1)*(p + 2)/2
    ra(1:m, 1:m) = reshape(read_c(u, m*m), [m, m])
    rb(1:m, 1:m, :) = reshape(read_c(u, 3*m*m), [m, m, 3])
    rc(1:m, 1:m) = reshape(read_c(u, m*m), [m, m])
    rd(1:m, 1:m, :) = reshape(read_c(u, 3*m*m), [m, m, 3])
    call pm_mom_pair(pt, ps, p, cmplx(kr, ki, dp), 15, o, a, b, c, d, est, st)
    e(1) = relerr(a(1:m, 1:m), ra(1:m, 1:m), m*m, maxval(abs(ra(1:m, 1:m))))
    e(2) = relerr(b(1:m, 1:m, :), rb(1:m, 1:m, :), 3*m*m, maxval(abs(ra(1:m, 1:m))))
    e(3) = relerr(c(1:m, 1:m), rc(1:m, 1:m), m*m, maxval(abs(ra(1:m, 1:m))))
    e(4) = relerr(d(1:m, 1:m, :), rd(1:m, 1:m, :), 3*m*m, maxval(abs(ra(1:m, 1:m))))
    write (*, '(a24,i3,i6,5es11.2)') name, p, st, est, e
    worst = max(worst, maxval(e))
    if (maxval(e).gt.gate .or. (st.eq.pm_status_ok .and. maxval(e).gt.10*o%tol)) then
      nfail = nfail + 1
    end if
  end do
  close (u)

  ! Point potentials S and S' at the reference points.
  open (newunit=u, file=trim(dir)//'/reference_point.txt', status='old', action='read')
  read (u, *) ncase
  do ic = 1, ncase
    read (u, '(a)') line
    name = line(:index(line, ' ') - 1)
    read (line(index(line, ' '):), *) p, kr, ki, npt
    read (u, *) ps
    m = (p + 1)*(p + 2)/2
    ep = 0
    do ip = 1, npt
      read (u, *) x
      allocate (raw(4*m))
      read (u, *) raw(1:2*m)
      read (u, *) raw(2*m + 1:4*m)
      rs(1:m) = cmplx(raw(1:2*m:2), raw(2:2*m:2), dp)
      rsp(1:m) = cmplx(raw(2*m + 1:4*m:2), raw(2*m + 2:4*m:2), dp)
      deallocate (raw)
      call pm_mom_point(ps, p, cmplx(kr, ki, dp), reshape(x, [3, 1]), o, s, sp, gs, est, &
           st)
      e(1) = maxval(abs(s(1:m, 1) - rs(1:m)))/maxval(abs(rs(1:m)))
      e(2) = maxval(abs(sp(1:m, 1) - rsp(1:m)))/max(maxval(abs(rsp(1:m))), &
           maxval(abs(rs(1:m))))
      ep = max(ep, e(1:2))
      if (st.eq.pm_status_ok .and. maxval(e(1:2)).gt.10*o%tol) nfail = nfail + 1
    end do
    write (*, '(a,a6,a,2f6.1,a,2es11.2)') 'points ', trim(name), '  k =', kr, ki, &
         '  err S, Sp:', ep
    worst = max(worst, maxval(ep))
    if (maxval(ep).gt.gate) nfail = nfail + 1
  end do
  close (u)

! Finished
  write (*, '(a,es10.2,a,i0)') 'worst error ', worst, '   failures ', nfail
  if (nfail.gt.0) error stop 1

contains

!=========================================================================================
! n complex numbers read from unit u as (re, im) pairs.

  function read_c(u, n) result(z)
    implicit none

! Parameters
    integer, value :: u, n
    complex(dp) :: z(n)

! Local variables
    real(dp) :: r(2*n)

    read (u, *) r
    z = cmplx(r(1::2), r(2::2), dp)

! Finished
    return
  end function read_c


!=========================================================================================
! max |x - y| relative to max |y|, or to scale when max |y| <= 1e-12 scale.

  pure real(dp) function relerr(x, y, n, scale)
    implicit none

! Parameters
    integer, value :: n
    complex(dp), intent(in) :: x(n), y(n)
    real(dp), value :: scale

! Local variables
    real(dp) :: dy

    dy = maxval(abs(y))
    relerr = maxval(abs(x - y))/merge(dy, scale, dy.gt.1.0e-12_dp*scale)

! Finished
    return
  end function relerr

end program test_accuracy
