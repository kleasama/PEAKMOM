! Swap symmetry and Galerkin reciprocity of every pair class against vt, contact included:
! A(T,T') = A(T',T)^T and B(T,T') = D(T',T)^T per component at orders 1 to 3, C(T,T') =
! -C(T',T)^T for the parallel copies; every block of the four family pairs of RWG and
! n x RWG against its swap partner (swap_blocks); at k = 2 and 2 - 0.4i, tol 1e-10 (1e-8
! for the piercing pair, whose ladder dominates the run under memcheck).  Runs the checks
! named on the command line, each from the default options.

program test_symmetry
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_opts, peakmom_eval_moments_pair, peakmom_eval_tested_pair
  use test_common, only: vt, check, run_checks

  implicit none

  call run_checks(one)

contains

!=========================================================================================
! The check called name, from the options o.

  subroutine one(name, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: name
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(c_double) :: vc(9), x(3)
    integer :: i

    o%tol = merge(1.0e-8_dp, 1.0e-10_dp, index(name, 'piercing').gt.0)

    select case (name)
    case ('moments_self', 'blocks_self')
      vc = [vt(4:9), vt(1:3)]
    case ('moments_edge', 'blocks_edge')
      vc = [vt(4:6), vt(1:3), 0.9_dp, -0.6_dp, -0.4_dp]
    case ('moments_vertex', 'blocks_vertex')
      vc = [vt(1:3), vt(1:3) + [-0.9_dp, -0.2_dp, 0.3_dp], &
           vt(1:3) + [-0.4_dp, -0.9_dp, -0.2_dp]]
    case ('moments_vertex_on_edge', 'blocks_vertex_on_edge')
      x = 0.6_dp*vt(1:3) + 0.4_dp*vt(4:6)
      vc = [x, x + [0.2_dp, -0.6_dp, 0.4_dp], x + [-0.3_dp, -0.5_dp, 0.5_dp]]
    case ('moments_vertex_on_face', 'blocks_vertex_on_face')
      x = 0.3_dp*vt(1:3) + 0.3_dp*vt(4:6) + 0.4_dp*vt(7:9)
      vc = [x, x + [0.5_dp, 0.1_dp, 0.6_dp], x + [-0.2_dp, 0.4_dp, 0.5_dp]]
    case ('moments_piercing', 'blocks_piercing')
      x = (vt(1:3) + vt(4:6) + vt(7:9))/3
      vc = [x + [0.3_dp, 0.2_dp, -0.5_dp], x + [-0.4_dp, 0.1_dp, 0.6_dp], &
           x + [0.1_dp, -0.4_dp, 0.3_dp]]
    case ('moments_overlap', 'blocks_overlap')
      vc = vt + 0.3_dp*[(vt(4:6) - vt(1:3), i = 1, 3)]
    case ('moments_near', 'blocks_near')
      vc = vt + [([0.1_dp, 0.05_dp, 0.1_dp], i = 1, 3)]
    case ('moments_far', 'blocks_far')
      vc = vt + [([3.0_dp, 0.4_dp, 0.7_dp], i = 1, 3)]
    case default
      call check(.false., 'unknown check '//name)
      return
    end select
    if (name(1:7).eq.'moments') then
      call swap_moments(vc, o, name(9:))
    else
      call swap_blocks(vc, o, name(8:))
    end if

! Finished
    return
  end subroutine one


!=========================================================================================
! A, B and D of the pair (vt, vs) at orders 1 to 3 against those of (vs, vt), and C
! against minus its transpose for the parallel copies near and far, within 10 times the
! larger of tol and the two estimates of A, at k = 2 and 2 - 0.4i.

  subroutine swap_moments(vs, o, what)
    implicit none

! Parameters
    real(dp), intent(in) :: vs(9)
    type(peakmom_opts), intent(in) :: o
    character(len=*), intent(in) :: what

! Local variables
    complex(c_double_complex), allocatable, target :: x(:, :, :), y(:, :, :)
    real(dp) :: ki, est, eb, e
    integer :: st, st2, l, ik, p, m
    logical :: ok

    do ik = 1, 2
      ki = merge(0.0_dp, -0.4_dp, ik.eq.1)
      ok = .true.
      do p = 1, 3
        m = (p + 1)*(p + 2)/2
        ! The two sides filled apart, so that an unwritten output cannot agree.
        allocate(x(m, m, 8), source=(1.0_dp, 0.0_dp))
        allocate(y(m, m, 8), source=(2.0_dp, 0.0_dp))
        st = peakmom_eval_moments_pair(vt, vs, 2.0_dp, ki, p, 15, o, c_loc(x(:, :, 1)), &
             c_loc(x(:, :, 2)), c_loc(x(:, :, 5)), c_loc(x(:, :, 6)), est)
        st2 = peakmom_eval_moments_pair(vs, vt, 2.0_dp, ki, p, 15, o, c_loc(y(:, :, 1)), &
             c_loc(y(:, :, 2)), c_loc(y(:, :, 5)), c_loc(y(:, :, 6)), eb)
        e = maxval(abs(x(:, :, 1) - transpose(y(:, :, 1))))
        do l = 1, 3
          e = max(e, maxval(abs(x(:, :, 1 + l) - transpose(y(:, :, 5 + l)))), &
               maxval(abs(x(:, :, 5 + l) - transpose(y(:, :, 1 + l)))))
        end do
        if (what.eq.'near' .or. what.eq.'far') &
             e = max(e, maxval(abs(x(:, :, 5) + transpose(y(:, :, 5)))))
        ok = ok .and. any(st.eq.[0, 5]) .and. any(st2.eq.[0, 5]) .and. &
             e.le.10*max(o%tol, est, eb)*maxval(abs(x(:, :, 1)))
        deallocate(x, y)
      end do
      call check(ok, 'moments of the '//what//' pair at orders 1 to 3 under the '// &
           'swap, k = '//trim(merge('2         ', '2 - 0.4i  ', ik.eq.1)))
    end do

! Finished
    return
  end subroutine swap_moments


!=========================================================================================
! The blocks of the pair (vt, vs) with the families a and b (RWG 1, n x RWG 2) against the
! transposes of those of (vs, vt): L, K and i4K with the families swapped, i4K negated;
! nK, i4nK and, for b = n x RWG, nL as s K, -s i4K and s L with the families b and n x a,
! s = 1 for a RWG and -1 for n x RWG (an RWG source keeps in nL the edge line charges
! that L of the n x RWG source omits).  Within 10 times the larger of tol and the
! estimates of the scale of each block, at least 1e-3 of L, at k = 2 and 2 - 0.4i.

  subroutine swap_blocks(vs, o, what)
    implicit none

! Parameters
    real(dp), intent(in) :: vs(9)
    type(peakmom_opts), intent(in) :: o
    character(len=*), intent(in) :: what

! Local variables
    character(len=*), parameter :: fams(2) = ['RWG  ', 'NXRWG']
    complex(c_double_complex), target :: z(3, 3, 4, 2, 2), w(3, 3, 4, 2, 2)
    real(c_double), target :: r(3, 3, 2, 2, 2), q(3, 3, 2, 2, 2)
    real(dp) :: ki, est(2, 2, 2), e, s
    integer :: st(2, 2, 2), ik, a, b, c

    do ik = 1, 2
      ki = merge(0.0_dp, -0.4_dp, ik.eq.1)
      ! The two sides filled apart, so that an unwritten output cannot agree.
      z = 1
      w = 2
      r = 3
      q = 4
      do b = 1, 2
        do a = 1, 2
          st(a, b, 1) = blocks(vt, vs, ki, a, b, o, z(:, :, :, a, b), r(:, :, :, a, b), &
               est(a, b, 1))
          st(a, b, 2) = blocks(vs, vt, ki, a, b, o, w(:, :, :, a, b), q(:, :, :, a, b), &
               est(a, b, 2))
        end do
      end do
      do b = 1, 2
        do a = 1, 2
          c = 3 - a
          s = merge(1, -1, a.eq.1)
          e = max(dif(z(:, :, 1, a, b), w(:, :, 1, b, a), 1.0_dp, z(:, :, 1, a, b)), &
               dif(z(:, :, 3, a, b), w(:, :, 3, b, a), 1.0_dp, z(:, :, 1, a, b)), &
               dif(z(:, :, 4, a, b), w(:, :, 3, b, c), s, z(:, :, 1, a, b)))
          if (b.eq.2) e = max(e, dif(z(:, :, 2, a, b), w(:, :, 1, b, c), s, &
               z(:, :, 1, a, b)))
          call check(all(st.eq.0 .or. st.eq.5) .and. e.le.10*max(o%tol, maxval(est)) &
               .and. maxval(abs(r(:, :, 1, a, b) + transpose(q(:, :, 1, b, a))) + &
               abs(r(:, :, 2, a, b) + s*transpose(q(:, :, 1, b, c)))).le. &
               10*o%tol*maxval(abs(r(:, :, :, a, b))), 'blocks of the '//what// &
               ' pair, '//trim(fams(a))//' x '//trim(fams(b))//', under the swap, '// &
               'k = '//trim(merge('2         ', '2 - 0.4i  ', ik.eq.1)))
        end do
      end do
    end do

! Finished
    return

  end subroutine swap_blocks


!=========================================================================================
! The blocks L, nL, K, nK of the triangles u and v at k = 2 + i ki with the families a and
! b as the slices of z, i4K and i4nK those of r, with est.

  integer function blocks(u, v, ki, a, b, o, z, r, est)
    implicit none

! Parameters
    real(dp), intent(in) :: u(9), v(9)
    real(dp), value :: ki
    integer, value :: a, b
    type(peakmom_opts), intent(in) :: o
    complex(c_double_complex), intent(inout), target :: z(3, 3, 4)
    real(c_double), intent(inout), target :: r(3, 3, 2)
    real(dp), intent(out) :: est

    blocks = peakmom_eval_tested_pair(u, v, 2.0_dp, ki, a, b, 1, 3, 3, c_null_ptr, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, o, &
         c_loc(z(:, :, 1)), c_loc(z(:, :, 2)), c_loc(z(:, :, 3)), c_loc(z(:, :, 4)), &
         c_loc(r(:, :, 1)), c_loc(r(:, :, 2)), est)

! Finished
    return
  end function blocks


!=========================================================================================
! The largest difference of x from s y^T over the scale of x, at least 1e-3 of that of l.

  pure function dif(x, y, s, l) result(e)
    implicit none

! Parameters
    complex(dp), intent(in) :: x(3, 3), y(3, 3), l(3, 3)
    real(dp), value :: s
    real(dp) :: e

    e = maxval(abs(x - s*transpose(y)))/max(maxval(abs(x)), 1.0e-3_dp*maxval(abs(l)))

! Finished
    return
  end function dif

end program test_symmetry
