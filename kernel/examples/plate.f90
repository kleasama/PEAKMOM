! PEAKMOM tutorial: bistatic RCS of a PEC plate of 1 x 1 wavelengths, RWG Galerkin EFIE
! (e^{-iwt}).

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
  real(dp), allocatable :: est(:, :)
  complex(c_double_complex), allocatable :: zl(:, :, :, :), z(:, :), cur(:), w(:)
  integer(c_int), allocatable :: status(:, :)
  integer :: tri(3, nt), dof(3, nt), nu, t, s, a, b, c, i0, m, q, deg
  type(peakmom_opts) :: opts

  ! 1. Mesh (the caller's): lower triangles of the cells, then the upper ones.  PEAKMOM
  !    only ever sees triangles as 3 x 3 vertex coordinates.
  do c = 0, n*n - 1
    i0 = c/n*(n + 1) + mod(c, n)
    tri(:, c + 1) = [i0, i0 + 1, i0 + n + 2]
    tri(:, n*n + c + 1) = [i0, i0 + n + 2, i0 + n + 1]
  end do
  verts(1, :, :) = real(mod(tri, n + 1), dp)/n
  verts(2, :, :) = real(tri/(n + 1), dp)/n
  verts(3, :, :) = 0

  ! 2. RWG unknowns: the half functions (free vertex a of triangle t) of the two triangles
  !    of an interior edge, signed + and -; 0 on the rim.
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

  ! 3. Every pair of triangles in one call, on all threads: zl(a, b, t, s) = <f_a, L f_b>.
  allocate (zl(3, 3, nt, nt), est(nt, nt), status(nt, nt), z(nu, nu), cur(nu), w(nu))
  call check(peakmom_opts_default(opts))
  opts%tol = 1.0e-6_dp
  call check(peakmom_eval_tested_blocks(nt, verts, nt, verts, k, 0.0_dp, peakmom_rwg, &
       peakmom_rwg, 1, 3, 3, ops=peakmom_op_l, sym=1, o=opts, zl=zl, est=est, &
       status=status))

  ! 4. eta Z I = V over the unknowns.
  z = 0
  do s = 1, nt
    do t = 1, nt
      do b = 1, 3
        do a = 1, 3
          m = abs(dof(a, t))
          q = abs(dof(b, s))
          if (m*q.gt.0) z(m, q) = z(m, q) + sign(eta, real(dof(a, t)*dof(b, s), dp))* &
               zl(a, b, t, s)
        end do
      end do
    end do
  end do
  opts%tol = 1.0e-10_dp
  call tested_wave([1.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, -1.0_dp], cur)
  call solve(z, cur)

  ! 6. sigma/lambda^2 of the theta component in the plane phi = 0: far field from the
  !    moments at d = -r.
  do deg = 0, 60, 30
    th = deg*pi/180
    call tested_wave([cos(th), 0.0_dp, -sin(th)], [-sin(th), 0.0_dp, -cos(th)], w)
    print '(a,i2,a,f8.4,a)', 'sigma(', deg, ' deg) = ', &
         10*log10(4*pi*(abs(sum(cur*w))*k*eta/(4*pi))**2), ' dB'
  end do

contains

!=========================================================================================
! The library's message on the error unit and stop unless st is peakmom_ok.

  subroutine check(st)
    implicit none

! Parameters
    integer(c_int), intent(in) :: st

! Local variables
    character(len=256) :: msg
    integer(c_int) :: n

    if (st.eq.peakmom_ok) return
    n = peakmom_get_last_error(msg, len(msg))
    write (error_unit, '(a,i0,2a)') 'status ', st, ': ', msg(1:min(n, len(msg) - 1))
    error stop 1

! Finished
    return
  end subroutine check


!=========================================================================================
! 5. out = <f, u exp(ik d.r)> over the unknowns, from the plane-wave moments P_j and the
!    nodal values fk(c, j, a) of the half functions f_a.

  subroutine tested_wave(u, d, out)
    implicit none

! Parameters
    real(dp), intent(in) :: u(3), d(3)
    complex(c_double_complex), intent(out) :: out(:)

! Local variables
    real(dp) :: fk(3, 3, 3), df(3, 3), dnxf(3, 3), e
    complex(c_double_complex) :: pw(3)
    integer(c_int) :: p, nbf
    integer :: t, a

    out = 0
    do t = 1, nt
      call check(peakmom_basis_builtin(peakmom_rwg, verts(:, :, t), p, nbf, fk, df, dnxf))
      call check(peakmom_eval_pw_moments(verts(:, :, t), k, 0.0_dp, 1, 1, d, opts, pw, e))
      do a = 1, 3
        if (dof(a, t).ne.0) out(abs(dof(a, t))) = out(abs(dof(a, t))) + &
             sign(1, dof(a, t))*sum(matmul(u, fk(:, :, a))*pw)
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
