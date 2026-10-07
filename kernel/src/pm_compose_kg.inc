! Declarations and body of compose_kg3, compose_kg6 and compose_kg10 of pm_compose, which
! set the shape count m: the contractions over the shapes are compiled for m = 3, 6 and 10.

! Parameters
    integer, value :: nbt, nbs
    real(dp), intent(in) :: gk(:, :, :)
    type(pm_family), intent(in) :: fs
    complex(dp), intent(in) :: g(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

! Local variables
    complex(dp) :: h(3, m), s
    integer :: ia, ib, i, j

    do ib = 1, nbs
      h = 0
      do j = 1, m
        do i = 1, m
          h(1, i) = h(1, i) + g(2, i, j)*fs%fk(3, j, ib) - g(3, i, j)*fs%fk(2, j, ib)
          h(2, i) = h(2, i) + g(3, i, j)*fs%fk(1, j, ib) - g(1, i, j)*fs%fk(3, j, ib)
          h(3, i) = h(3, i) + g(1, i, j)*fs%fk(2, j, ib) - g(2, i, j)*fs%fk(1, j, ib)
        end do
      end do
      do ia = 1, nbt
        s = 0
        do i = 1, m
          s = s + gk(1, i, ia)*h(1, i) + gk(2, i, ia)*h(2, i) + gk(3, i, ia)*h(3, i)
        end do
        z(ia, ib) = s
      end do
    end do

! Finished
    return
