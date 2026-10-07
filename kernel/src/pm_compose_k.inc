! Declarations and body of compose_k3, compose_k6 and compose_k10 of pm_compose, which set
! the shape count m: the contractions over the shapes are compiled for m = 3, 6 and 10.

! Parameters
    integer, value :: nbt, nbs
    real(dp), intent(in) :: gk(:, :, :), ng(:, :), w(:, :, :), mwl(:, :, :)
    type(pm_family), intent(in) :: fs
    logical, value :: anydw
    complex(dp), intent(in) :: a(:, :), c(:, :), d(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

! Local variables
    complex(dp) :: cw(3, m), dmw(m), s
    integer :: ia, ib, i, j

    do ib = 1, nbs
      cw = 0
      dmw = 0
      do j = 1, m
        do i = 1, m
          cw(:, i) = cw(:, i) + c(i, j)*w(:, j, ib)
          dmw(i) = dmw(i) + d(i, j, 1)*mwl(1, j, ib) + d(i, j, 2)*mwl(2, j, ib) + &
               d(i, j, 3)*mwl(3, j, ib)
          if (anydw) dmw(i) = dmw(i) - a(i, j)*fs%dnxf(j, ib)
        end do
      end do
      do ia = 1, nbt
        s = 0
        do i = 1, m
          s = s + ng(i, ia)*dmw(i) - (gk(1, i, ia)*cw(1, i) + gk(2, i, ia)*cw(2, i) + &
               gk(3, i, ia)*cw(3, i))
        end do
        z(ia, ib) = s
      end do
    end do

! Finished
    return
