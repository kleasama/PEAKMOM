! Declarations and body of compose_lg3, compose_lg6 and compose_lg10 of pm_compose, which
! set the shape count m: the contractions over the shapes are compiled for m = 3, 6 and 10.

! Parameters
    integer, value :: nbt, nbs
    complex(dp), value :: k
    real(dp), intent(in) :: gk(:, :, :)
    type(pm_family), intent(in) :: fs
    complex(dp), intent(in) :: a(:, :), g(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

! Local variables
    complex(dp) :: v(3, m), ik, rk2, d, s
    integer :: ia, ib, i, j

    ik = -(0.0_dp, 1.0_dp)*k
    rk2 = 1/k**2
    do ib = 1, nbs
      v = 0
      do j = 1, m
        d = fs%df(j, ib)*rk2
        do i = 1, m
          v(:, i) = v(:, i) + a(i, j)*fs%fk(:, j, ib) + g(:, i, j)*d
        end do
      end do
      do ia = 1, nbt
        s = 0
        do i = 1, m
          s = s + gk(1, i, ia)*v(1, i) + gk(2, i, ia)*v(2, i) + gk(3, i, ia)*v(3, i)
        end do
        z(ia, ib) = ik*s
      end do
    end do

! Finished
    return
