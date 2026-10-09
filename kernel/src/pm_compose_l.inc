! Declarations and body of compose_l3, compose_l6 and compose_l10 of pm_compose, which set
! the shape count m: the contractions over the shapes are compiled for m = 3, 6 and 10, so
! that they unroll and the accumulators of a source function stay in registers; real and
! imaginary parts are contracted apart and joined once per entry.

! Parameters
    integer, value :: nbt, nbs
    complex(dp), value :: k
    real(dp), intent(in) :: gk(:, :, :), dg(:, :), mgl(:, :, :)
    logical, value :: line
    type(pm_family), intent(in) :: fs
    complex(dp), intent(in) :: a(:, :), b(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

! Local variables
    real(dp) :: ar(m, m), ai(m, m), br(m, m, 3), bi(m, m, 3)
    real(dp) :: fr(3, m), fi(3, m), dr(m), di(m), er(3, m), ei(3, m)
    real(dp) :: x2r, x2i, x1r, x1i
    complex(dp) :: ik, rk2
    integer :: ia, ib, i, j

    ik = -(0.0_dp, 1.0_dp)*k
    rk2 = 1/k**2
    ar = real(a(1:m, 1:m), dp)
    ai = aimag(a(1:m, 1:m))
    br = 0
    bi = 0
    if (line) then
      br = real(b(1:m, 1:m, :), dp)
      bi = aimag(b(1:m, 1:m, :))
    end if
    do ib = 1, nbs
      fr = 0
      fi = 0
      dr = 0
      di = 0
      er = 0                                        ! unguarded, else gfortran 16 warns
      ei = 0
      do j = 1, m
        do i = 1, m
          fr(:, i) = fr(:, i) + ar(i, j)*fs%fk(:, j, ib)
          fi(:, i) = fi(:, i) + ai(i, j)*fs%fk(:, j, ib)
          dr(i) = dr(i) + ar(i, j)*fs%df(j, ib)
          di(i) = di(i) + ai(i, j)*fs%df(j, ib)
          if (line) then
            er(:, i) = er(:, i) + br(i, j, :)*fs%df(j, ib)
            ei(:, i) = ei(:, i) + bi(i, j, :)*fs%df(j, ib)
          end if
        end do
      end do
      do ia = 1, nbt
        x2r = 0
        x2i = 0
        x1r = 0
        x1i = 0
        do i = 1, m
          x2r = x2r + gk(1, i, ia)*fr(1, i) + gk(2, i, ia)*fr(2, i) + &
               gk(3, i, ia)*fr(3, i)
          x2i = x2i + gk(1, i, ia)*fi(1, i) + gk(2, i, ia)*fi(2, i) + &
               gk(3, i, ia)*fi(3, i)
          x1r = x1r - dg(i, ia)*dr(i)
          x1i = x1i - dg(i, ia)*di(i)
          if (line) then
            x1r = x1r + mgl(1, i, ia)*er(1, i) + mgl(2, i, ia)*er(2, i) + &
                 mgl(3, i, ia)*er(3, i)
            x1i = x1i + mgl(1, i, ia)*ei(1, i) + mgl(2, i, ia)*ei(2, i) + &
                 mgl(3, i, ia)*ei(3, i)
          end if
        end do
        z(ia, ib) = ik*(cmplx(x2r, x2i, dp) + cmplx(x1r, x1i, dp)*rk2)
      end do
    end do

! Finished
    return
