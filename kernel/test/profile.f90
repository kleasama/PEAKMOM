! One single-threaded fill for gprof, built by -DPM_PROFILE=ON: an n x n plate of 2 n^2
! triangles against itself, every pair through peakmom_eval_tested_blocks.  Arguments n,
! fixed_order (0: the tol ladder), log10(1/tol), repetitions, ops (1 L, 2 nL, 4 K, 8 nK),
! and the plate widths of a second plate to fill against, so that every pair is far.

program profile
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int, c_int64_t, &
       c_loc, c_null_ptr
! Interfaces
  use pm_api, only: peakmom_opts, peakmom_opts_default, peakmom_eval_tested_blocks

  implicit none

! Local variables
  real(c_double), allocatable :: verts(:, :), est(:)
  real(c_double), allocatable, target :: i4(:, :, :, :)
  complex(c_double_complex), allocatable, target :: zb(:, :, :, :)
  integer(c_int), allocatable :: status(:)
  type(peakmom_opts) :: o
  character(len=32) :: arg
  real(c_double) :: t0
  integer(c_int64_t) :: c0, c1, rate
  real(c_double), allocatable :: away(:, :)
  integer :: n, nt, order, ltol, reps, ops, sep, c, i0, r, st, tri(3)

  n = 16
  order = 1
  ltol = 6
  reps = 40
  ops = 1
  sep = 0
  call take(1, n)
  call take(2, order)
  call take(3, ltol)
  call take(4, reps)
  call take(5, ops)
  call take(6, sep)
  nt = 2*n*n
  allocate(verts(9, nt), zb(3, 3, nt*nt, 4), i4(3, 3, nt*nt, 2), est(nt*nt), &
       status(nt*nt))
  do c = 0, n*n - 1
    i0 = c/n*(n + 1) + mod(c, n)
    tri = [i0, i0 + 1, i0 + n + 2]
    verts(:, c + 1) = corners(tri)
    tri = [i0, i0 + n + 2, i0 + n + 1]
    verts(:, n*n + c + 1) = corners(tri)
  end do

  allocate(away(9, nt))
  away = verts
  away(1::3, :) = away(1::3, :) + sep
  st = peakmom_opts_default(o)
  o%tol = 10.0_c_double**(-ltol)
  o%fixed_order = order
  o%threads = 1
  call system_clock(c0, rate)
  do r = 1, reps
    st = peakmom_eval_tested_blocks(nt, verts, nt, away, 6.283185307179586_c_double, &
         0.0_c_double, 1, 1, 1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
         c_null_ptr, c_null_ptr, ops, 0, o, c_loc(zb(1, 1, 1, 1)), &
         c_loc(zb(1, 1, 1, 2)), c_loc(zb(1, 1, 1, 3)), c_loc(zb(1, 1, 1, 4)), &
         c_loc(i4(1, 1, 1, 1)), c_loc(i4(1, 1, 1, 2)), est, status)
    if (st.ne.0) error stop 'peakmom_eval_tested_blocks'
  end do
  call system_clock(c1)
  t0 = 1e9*real(c1 - c0, c_double)/(rate*reps*real(nt, c_double)**2)
  write (*, '(a,i6,a,i9,a,i3,a,i3,a,es8.1,a,f9.1)') 'triangles', nt, '  pairs', nt*nt, &
       '  ops', ops, '  order', order, '  tol', o%tol, '  ns per pair', t0

contains

! Argument i of the command line as an integer, when it is there.

  subroutine take(i, v)
    implicit none

! Parameters
    integer, value :: i
    integer, intent(inout) :: v

! Local variables
    integer :: n

    call get_command_argument(i, arg, n)
    if (n.gt.0) read (arg, *) v

! Finished
    return
  end subroutine take

! The nine coordinates of the cell-grid triangle with the node numbers t.

  pure function corners(t)
    implicit none

! Parameters
    integer, intent(in) :: t(3)

! Result
    real(c_double) :: corners(9)

! Local variables
    integer :: j

    do j = 1, 3
      corners(3*j - 2) = real(mod(t(j), n + 1), c_double)/n
      corners(3*j - 1) = real(t(j)/(n + 1), c_double)/n
      corners(3*j) = 0
    end do

! Finished
    return
  end function corners

end program profile
