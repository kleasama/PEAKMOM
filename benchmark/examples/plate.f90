! PEAKMOM tutorial: bistatic RCS of a 1 x 1 wavelength PEC plate, RWG Galerkin EFIE.
! Build: gfortran -I<prefix>/include plate.f90 -L<prefix>/lib -lpeakmom -Wl,-rpath,<prefix>/lib
!        (or CMakeLists.txt).
! Prints 3 lines; the first: sigma( 0 deg) =  10.2295 dB.  e^{-iwt}.

program plate
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int
  use, intrinsic :: iso_fortran_env, only: error_unit
! Interfaces
  use peakmom

  implicit none

! Constant definitions
  integer, parameter :: dp = c_double, n = 8, nt = 2*n*n
  real(dp), parameter :: pi = 3.14159265358979323846_dp, eta = 376.730313668_dp
  real(dp), parameter :: k = 2*pi

! Local variables
  real(dp) :: verts(3, 3, nt), th
  complex(c_double_complex) :: zl(3, 3)
  complex(c_double_complex), allocatable :: z(:, :), cur(:), w(:)
  integer :: tri(3, nt), dof(3, nt), nu, t, s, a, b, c, i0, m, q, deg

  ! 1. Mesh: the caller's; the library sees each triangle as 3 x 3 vertex coordinates.
  do c = 0, n*n - 1
    i0 = c/n*(n + 1) + mod(c, n)
    tri(:, c + 1) = [i0, i0 + 1, i0 + n + 2]
    tri(:, n*n + c + 1) = [i0, i0 + n + 2, i0 + n + 1]
  end do
  verts(1, :, :) = real(mod(tri, n + 1), dp)/n
  verts(2, :, :) = real(tri/(n + 1), dp)/n
  verts(3, :, :) = 0

  ! 2. RWG unknowns: the two half functions of an interior edge, signed + and -.
  dof = 0
  nu = 0
  do t = 1, nt
    do a = 1, 3
      do s = 1, t - 1
        do b = 1, 3
          if (tri(mod(b, 3) + 1, s).eq.tri(mod(a + 1, 3) + 1, t) .and. &
               tri(mod(b + 1, 3) + 1, s).eq.tri(mod(a, 3) + 1, t)) then
            nu = nu + 1
            dof(b, s) = nu
            dof(a, t) = -nu
          end if
        end do
      end do
    end do
  end do

  ! 3-4. Pair blocks zl(a, b) of the half functions, added into Z = eta T L T^T; solve Z I = V.
  allocate (z(nu, nu), cur(nu), w(nu))
  z = 0
  do s = 1, nt
    do t = 1, nt
      call check(peakmom_eval_tested_pair(verts(:, :, t), verts(:, :, s), k, 0.0_dp, &
           peakmom_rwg, peakmom_rwg, 1, 3, 3, ops=peakmom_op_l, order=0, zl=zl))
      do b = 1, 3
        do a = 1, 3
          m = abs(dof(a, t))
          q = abs(dof(b, s))
          if (m*q.gt.0) z(m, q) = z(m, q) + sign(eta, real(dof(a, t)*dof(b, s), dp))* &
               zl(a, b)
        end do
      end do
    end do
  end do
  call tested_wave([1.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, -1.0_dp], cur)
  call solve(z, cur)

  ! 6. RCS: far field from the step-5 moments at d = -r; sigma/lambda^2 of E_theta.
  do deg = 0, 60, 30
    th = deg*pi/180
    call tested_wave([cos(th), 0.0_dp, -sin(th)], [-sin(th), 0.0_dp, -cos(th)], w)
    print '(a,i2,a,f8.4,a)', 'sigma(', deg, ' deg) = ', &
         10*log10(4*pi*(abs(sum(cur*w))*k*eta/(4*pi))**2), ' dB'
  end do

contains

!=========================================================================================
! Stop unless st is peakmom_ok.

  subroutine check(st)
    implicit none

! Parameters
    integer(c_int), intent(in) :: st

! Constant definitions
    character(16), parameter :: name(4) = [character(16) :: 'null_argument', &
         'invalid_argument', 'nonfinite', 'degenerate']

    if (st.eq.peakmom_ok) return
    write (error_unit, '(2a)') 'peakmom_', name(st)
    error stop 1

! Finished
    return
  end subroutine check


!=========================================================================================
! 5. Excitation: out = <f, u exp(ik d.r)> per unknown, from the plane-wave moments.

  subroutine tested_wave(u, d, out)
    implicit none

! Parameters
    real(dp), intent(in) :: u(3), d(3)
    complex(c_double_complex), intent(out) :: out(:)

! Local variables
    real(dp) :: v(3, 3), fk(3, 3), e1(3), e2(3), a2, l
    complex(c_double_complex) :: pw(3)
    integer :: t, a, j

    out = 0
    do t = 1, nt
      v = verts(:, :, t)
      call check(peakmom_eval_pw_moments(v, k, 0.0_dp, 1, 1, d, 0, pw))
      e1 = v(:, 2) - v(:, 1)
      e2 = v(:, 3) - v(:, 1)
      a2 = norm2([e1(2)*e2(3) - e1(3)*e2(2), e1(3)*e2(1) - e1(1)*e2(3), &
           e1(1)*e2(2) - e1(2)*e2(1)])
      do a = 1, 3
        ! RWG half function f_a = l_a/(2A) (r - p_a) at the vertices.
        l = norm2(v(:, mod(a, 3) + 1) - v(:, mod(a + 1, 3) + 1))
        do j = 1, 3
          fk(:, j) = l/a2*(v(:, j) - v(:, a))
        end do
        if (dof(a, t).ne.0) out(abs(dof(a, t))) = out(abs(dof(a, t))) + &
             sign(1, dof(a, t))*sum(matmul(u, fk)*pw)
      end do
    end do

! Finished
    return
  end subroutine tested_wave


!=========================================================================================
! Solution of z x = b in place of b by Gaussian elimination with partial pivoting.

  subroutine solve(z, b)
    implicit none

! Parameters
    complex(c_double_complex), intent(inout) :: z(:, :), b(:)

! Local variables
    complex(c_double_complex) :: row(size(b)), f
    integer :: i, r, piv

    do i = 1, size(b)
      piv = i - 1 + maxloc(abs(z(i:, i)), 1)
      row = z(i, :)
      z(i, :) = z(piv, :)
      z(piv, :) = row
      f = b(i)
      b(i) = b(piv)
      b(piv) = f
      do r = i + 1, size(b)
        f = z(r, i)/z(i, i)
        z(r, i:) = z(r, i:) - f*z(i, i:)
        b(r) = b(r) - f*b(i)
      end do
    end do
    do i = size(b), 1, -1
      b(i) = (b(i) - sum(z(i, i + 1:)*b(i + 1:)))/z(i, i)
    end do

! Finished
    return
  end subroutine solve

end program plate
