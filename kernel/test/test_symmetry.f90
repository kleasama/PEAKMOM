! Swap symmetry and Galerkin reciprocity of every pair class against vt:
! A(T,T') = A(T',T)^T and B(T,T') = D(T',T)^T per component at orders 1 to 3, C(T,T') =
! -C(T',T)^T for the parallel copies; A, B and D also for hard pairs of unlike
! triangles; every block of the four family pairs of RWG and n x RWG against its swap
! partner (swap_blocks); at k = 2 and 2 - 0.4i, within 1e-6 of the scale of the pair, the
! target of the default orders; identity terms within 1e-12.  Runs the checks named on
! the command line.

program test_symmetry
! Constants
  use, intrinsic :: iso_c_binding, only: c_double_complex
  use pm_kinds, only: dp
! Interfaces
  use test_common, only: check, check_lt, bound, cls, vt, partner, blocks, moments, &
       run_checks

  implicit none

! Constant definitions
! Pairs of independent triangles of kind(i).  Without a sinh map about every closest
! approach the swap error is 1e-4 (edge) and 4e-5 (slit).
  character(len=*), parameter :: kind(2) = ['edge', 'slit']
  real(dp), parameter :: hard(9, 2, 2) = reshape([ &
       0.0_dp, 0.0_dp, 0.0_dp, 0.235_dp, 0.617_dp, 0.755_dp, &
       0.264_dp, 0.679_dp, 0.683_dp, &
       0.247_dp, 0.652_dp, 0.721_dp, 0.264_dp, 0.679_dp, 0.683_dp, &
       0.235_dp, 0.617_dp, 0.755_dp, &
       0.0_dp, 0.0_dp, 0.0_dp, -0.15_dp, 0.98_dp, 0.15_dp, &
       -0.13_dp, 0.47_dp, 0.12_dp, &
       -0.07_dp, 0.47_dp, 0.07_dp, -0.15_dp, 0.96_dp, 0.15_dp, &
       -0.12_dp, 1.47_dp, 0.12_dp], [9, 2, 2])

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    integer :: i

    select case (name)
    case ('moments')
      do i = 1, size(cls)
        call swap_moments(vt, partner(trim(cls(i))), trim(cls(i)))
      end do
    case ('unlike')
      do i = 1, size(kind)
        call swap_moments(hard(:, 1, i), hard(:, 2, i), 'unlike '//kind(i))
      end do
    case ('blocks')
      do i = 1, size(cls)
        call swap_blocks(partner(trim(cls(i))), trim(cls(i)))
      end do
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! A, B and D of the pair (vu, vs) at orders 1 to 3 against those of (vs, vu), and C
! against minus its transpose for the parallel copies near and far, within bound of the
! scale of A, at k = 2 and 2 - 0.4i.

  subroutine swap_moments(vu, vs, what)
    implicit none

! Parameters
    real(dp), intent(in) :: vu(9), vs(9)
    character(len=*), intent(in) :: what

! Local variables
    complex(c_double_complex) :: x(10, 10, 8), y(10, 10, 8)
    complex(dp) :: k
    real(dp) :: e(3)
    integer :: st, st2, l, ik, p, m

    do ik = 1, 2
      k = cmplx(2.0_dp, merge(0.0_dp, -0.4_dp, ik.eq.1), dp)
      st = 0
      do p = 1, 3
        m = (p + 1)*(p + 2)/2
        ! The two sides filled apart, so that an unwritten output cannot agree.
        x = 1
        y = 2
        call moments(vu, vs, p, k, 15, 0, x, st2)
        st = st + st2
        call moments(vs, vu, p, k, 15, 0, y, st2)
        st = st + st2
        e(p) = maxval(abs(x(1:m, 1:m, 1) - transpose(y(1:m, 1:m, 1))))
        do l = 1, 3
          e(p) = max(e(p), &
               maxval(abs(x(1:m, 1:m, 1 + l) - transpose(y(1:m, 1:m, 5 + l)))), &
               maxval(abs(x(1:m, 1:m, 5 + l) - transpose(y(1:m, 1:m, 1 + l)))))
        end do
        if (what.eq.'near' .or. what.eq.'far') &
             e(p) = max(e(p), maxval(abs(x(1:m, 1:m, 5) + transpose(y(1:m, 1:m, 5)))))
        e(p) = e(p)/maxval(abs(x(1:m, 1:m, 1)))
      end do
      call check_lt(e, bound, 'moments of the '//what//' pair at orders 1 to 3 under '// &
           'the swap, k = '//trim(merge('2         ', '2 - 0.4i  ', ik.eq.1)), st)
    end do

! Finished
    return
  end subroutine swap_moments


!=========================================================================================
! The blocks of the pair (vt, vs) with the families a and b (RWG 1, n x RWG 2) against the
! transposes of those of (vs, vt): L, K and i4K with the families swapped, i4K negated;
! nK, i4nK and, for b = n x RWG, nL as s K, -s i4K and s L with the families b and n x a,
! s = 1 for a RWG and -1 for n x RWG (an RWG source keeps in nL the edge line charges
! that L of the n x RWG source omits).  Within bound of the scale of each block, at least
! 1e-3 of L, at k = 2 and 2 - 0.4i.

  subroutine swap_blocks(vs, what)
    implicit none

! Parameters
    real(dp), intent(in) :: vs(9)
    character(len=*), intent(in) :: what

! Local variables
    character(len=*), parameter :: fams(2) = ['RWG  ', 'NXRWG']
    complex(c_double_complex) :: z(3, 3, 4, 2, 2), w(3, 3, 4, 2, 2)
    real(dp) :: r(3, 3, 2, 2, 2), q(3, 3, 2, 2, 2)
    complex(dp) :: k
    real(dp) :: e, s
    integer :: st(2, 2, 2), ik, a, b, c
    character(len=:), allocatable :: label

    do ik = 1, 2
      k = cmplx(2.0_dp, merge(0.0_dp, -0.4_dp, ik.eq.1), dp)
      ! The two sides filled apart, so that an unwritten output cannot agree.
      z = 1
      w = 2
      r = 3
      q = 4
      do b = 1, 2
        do a = 1, 2
          st(a, b, 1) = blocks(vt, vs, k, a, b, 15, 0, z(:, :, :, a, b), r(:, :, :, a, b))
          st(a, b, 2) = blocks(vs, vt, k, a, b, 15, 0, w(:, :, :, a, b), q(:, :, :, a, b))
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
          label = ' of the '//what//' pair, '//trim(fams(a))//' x '//trim(fams(b))// &
               ', under the swap, k = '//trim(merge('2         ', '2 - 0.4i  ', ik.eq.1))
          call check_lt(e, bound, 'blocks'//label, sum(st))
          if (what.eq.'self') then
            call check_lt([abs(r(:, :, 1, a, b) + transpose(q(:, :, 1, b, a))), &
                 abs(r(:, :, 2, a, b) + s*transpose(q(:, :, 1, b, c)))], &
                 1.0e-12_dp*maxval(abs(r(:, :, :, a, b))), 'identity terms'//label)
          else
            call check(all(abs(r).le.0) .and. all(abs(q).le.0), 'identity terms'// &
                 label//': zero')
          end if
        end do
      end do
    end do

! Finished
    return

  end subroutine swap_blocks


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
