! Declarations and body of compose_l3, compose_l6 and compose_l10 of pm_compose, which set
! the shape count m: the contractions over the shapes are compiled for m = 3, 6 and 10, so
! that they unroll and the accumulators of a source function stay in registers.

! Parameters
    integer, value :: nbt, nbs
    complex(dp), value :: k
    real(dp), intent(in) :: gk(:, :, :), dg(:, :), mgl(:, :, :)
    logical, value :: line
    type(pm_family), intent(in) :: fs
    complex(dp), intent(in) :: a(:, :), b(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

! Local variables
    complex(dp) :: af(3, m), ad(m), bd(3, m), ik, rk2, i1, i2
    integer :: ia, ib, i, j

    ik = -(0.0_dp, 1.0_dp)*k
    rk2 = 1/k**2
    do ib = 1, nbs
      af = 0
      ad = 0
      bd = 0                                        ! unguarded, else gfortran 16 warns
      do j = 1, m
        do i = 1, m
          af(:, i) = af(:, i) + a(i, j)*fs%fk(:, j, ib)
          ad(i) = ad(i) + a(i, j)*fs%df(j, ib)
          if (line) bd(:, i) = bd(:, i) + b(i, j, :)*fs%df(j, ib)
        end do
      end do
      do ia = 1, nbt
        i2 = 0
        i1 = 0
        do i = 1, m
          i2 = i2 + gk(1, i, ia)*af(1, i) + gk(2, i, ia)*af(2, i) + gk(3, i, ia)*af(3, i)
          i1 = i1 - dg(i, ia)*ad(i)
          if (line) i1 = i1 + mgl(1, i, ia)*bd(1, i) + mgl(2, i, ia)*bd(2, i) + &
               mgl(3, i, ia)*bd(3, i)
        end do
        z(ia, ib) = ik*(i2 + i1*rk2)
      end do
    end do

! Finished
    return
