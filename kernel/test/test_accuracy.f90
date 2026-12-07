! Moments and point potentials against an independent reference (reference.txt,
! reference_point.txt): the default orders within 1e-6 of it, order 32 within 1e-8 (the
! worst, near/hover1e-2, is 4e-9).

program test_accuracy
! Constants
  use pm_kinds, only: dp, pm_status_ok
! Interfaces
  use pm_moments, only: pm_opts, pm_mom_pair, pm_mom_point

  implicit none

! Local variables
  integer, parameter :: ords(2) = [-1, 32]
  real(dp), parameter :: gates(2) = [1.0e-6_dp, 1.0e-8_dp]
  character(len=512) :: dir, line
  character(len=40) :: name
  real(dp) :: pt(3, 3), ps(3, 3), kr, ki, e(4, 2), worst(2), x(3), ep(2, 2)
  real(dp), allocatable :: raw(:)
  complex(dp) :: a(10, 10), b(10, 10, 3), c(10, 10), d(10, 10, 3)
  complex(dp) :: ra(10, 10), rb(10, 10, 3), rc(10, 10), rd(10, 10, 3)
  complex(dp) :: s(10, 1), sp(10, 1), gs(3, 10, 1), rs(10), rsp(10)
  integer :: st(2), u, ncase, ic, p, m, npt, ip, nfail, io

  interface
    subroutine pm_init() bind(c, name='pm_init')
      implicit none
    end subroutine pm_init
  end interface

  call get_command_argument(1, dir)
  call pm_init()
  nfail = 0
  worst = 0

  ! Moment matrices A, B, C, D of the reference pairs.
  open (newunit=u, file=trim(dir)//'/reference.txt', status='old', action='read')
  read (u, *) ncase
  write (*, '(a)') 'case                      p  err A, B, C, D (default orders)'// &
       '         order 32'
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
    do io = 1, 2
      call pm_mom_pair(pt, ps, p, cmplx(kr, ki, dp), 15, pm_opts(ords(io), 0), a, b, c, &
           d, st(io))
      e(1, io) = relerr(a(1:m, 1:m), ra(1:m, 1:m), m*m, maxval(abs(ra(1:m, 1:m))))
      e(2, io) = relerr(b(1:m, 1:m, :), rb(1:m, 1:m, :), 3*m*m, maxval(abs(ra(1:m, 1:m))))
      e(3, io) = relerr(c(1:m, 1:m), rc(1:m, 1:m), m*m, maxval(abs(ra(1:m, 1:m))))
      e(4, io) = relerr(d(1:m, 1:m, :), rd(1:m, 1:m, :), 3*m*m, maxval(abs(ra(1:m, 1:m))))
      worst(io) = max(worst(io), maxval(e(:, io)))
      if (st(io).ne.pm_status_ok .or. maxval(e(:, io)).gt.gates(io)) nfail = nfail + 1
    end do
    write (*, '(a24,i3,4es10.2,a,es10.2)') name, p, e(:, 1), '  ', maxval(e(:, 2))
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
      do io = 1, 2
        call pm_mom_point(ps, p, cmplx(kr, ki, dp), reshape(x, [3, 1]), &
             pm_opts(ords(io), 0), s, sp, gs, st(io))
        e(1, io) = maxval(abs(s(1:m, 1) - rs(1:m)))/maxval(abs(rs(1:m)))
        e(2, io) = maxval(abs(sp(1:m, 1) - rsp(1:m)))/max(maxval(abs(rsp(1:m))), &
             maxval(abs(rs(1:m))))
        ep(:, io) = max(ep(:, io), e(1:2, io))
        if (st(io).ne.pm_status_ok) nfail = nfail + 1
      end do
    end do
    write (*, '(a,a6,a,2f6.1,a,2es11.2)') 'points ', trim(name), '  k =', kr, ki, &
         '  err S, Sp:', ep(:, 1)
    do io = 1, 2
      worst(io) = max(worst(io), maxval(ep(:, io)))
      if (maxval(ep(:, io)).gt.gates(io)) nfail = nfail + 1
    end do
  end do
  close (u)

! Finished
  write (*, '(a,es10.2,a,es10.2,a,i0)') 'worst error ', worst(1), ', order 32 ', &
       worst(2), '   failures ', nfail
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
