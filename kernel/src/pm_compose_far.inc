! Body of tested_far3/6/10 (pm_compose); m, mp (m up to a multiple of 4) set by includer.
! Real arithmetic on split moments: rows padded to mp, test functions to np (multiples of
! 4), so every inner loop is whole SIMD vectors.

! Parameters
    complex(dp), value :: k
    type(pm_family), intent(in) :: ft, fs
    integer, value :: ops
    complex(dp), intent(in) :: a(:, :), g(:, :, :)
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)
    real(dp), intent(inout) :: i4k(:, :), i4nk(:, :)

! Local variables
    real(dp) :: ar(mp, m), ai(mp, m), gr(mp, m, 3), gi(mp, m, 3)
    real(dp) :: tk(pm_max_bf, m, 3), tn(pm_max_bf, m, 3), td(pm_max_bf, m)
    real(dp) :: wr(mp, 3), wi(mp, 3), dr(mp), di(mp), ur(mp, 3), ui(mp, 3)
    real(dp) :: hr(mp, 3), hi(mp, 3)
    real(dp) :: z2r(pm_max_bf), z2i(pm_max_bf), z1r(pm_max_bf), z1i(pm_max_bf)
    real(dp) :: fd, s1, s2, s3, s4, s5, s6, s7, s8
    complex(dp) :: ik, rk2
    integer :: nbt, nbs, np, ia, ib, i, j, c
    logical :: wl, wnl, wk, wnk

    nbt = ft%nbf
    nbs = fs%nbf
    np = 4*((nbt + 3)/4)
    wl = iand(ops, pm_op_l).ne.0
    wnl = iand(ops, pm_op_nl).ne.0
    wk = iand(ops, pm_op_k).ne.0
    wnk = iand(ops, pm_op_nk).ne.0
    ik = -(0.0_dp, 1.0_dp)*k
    rk2 = 0
    if (wl .or. wnl) rk2 = 1/k**2

    ! Split moments, zero pad rows.
    if (wl .or. wnl) then
      ar = 0
      ai = 0
      do j = 1, m
        do i = 1, m
          ar(i, j) = real(a(i, j), dp)
          ai(i, j) = aimag(a(i, j))
        end do
      end do
    end if
    if (wnl .or. wk .or. wnk) then
      gr = 0
      gi = 0
      do j = 1, m
        do i = 1, m
          do c = 1, 3
            gr(i, j, c) = real(g(c, i, j), dp)
            gi(i, j, c) = aimag(g(c, i, j))
          end do
        end do
      end do
    end if

    ! Tested tables, function index first: tk = g, tn = n x g, td = div g.
    tk(1:np, :, :) = 0
    tn(1:np, :, :) = 0
    td(1:np, :) = 0
    do ia = 1, nbt
      do i = 1, m
        tk(ia, i, :) = ft%fk(:, i, ia)
        td(ia, i) = ft%df(i, ia)
        if (wnl .or. wnk) then
          tn(ia, i, 1) = ft%n(2)*ft%fk(3, i, ia) - ft%n(3)*ft%fk(2, i, ia)
          tn(ia, i, 2) = ft%n(3)*ft%fk(1, i, ia) - ft%n(1)*ft%fk(3, i, ia)
          tn(ia, i, 3) = ft%n(1)*ft%fk(2, i, ia) - ft%n(2)*ft%fk(1, i, ia)
        end if
      end do
    end do

    do ib = 1, nbs
      ! Source side: w = A f, d = A div f, u = G div f, h = G x f.
      if (wl .or. wnl) then
        ! vec
        do i = 1, mp
          s1 = 0
          s2 = 0
          s3 = 0
          s4 = 0
          s5 = 0
          s6 = 0
          s7 = 0
          s8 = 0
          do j = 1, m
            s7 = s7 + ar(i, j)*fs%df(j, ib)
            s8 = s8 + ai(i, j)*fs%df(j, ib)
            s1 = s1 + ar(i, j)*fs%fk(1, j, ib)
            s2 = s2 + ar(i, j)*fs%fk(2, j, ib)
            s3 = s3 + ar(i, j)*fs%fk(3, j, ib)
            s4 = s4 + ai(i, j)*fs%fk(1, j, ib)
            s5 = s5 + ai(i, j)*fs%fk(2, j, ib)
            s6 = s6 + ai(i, j)*fs%fk(3, j, ib)
          end do
          wr(i, 1) = s1
          wr(i, 2) = s2
          wr(i, 3) = s3
          wi(i, 1) = s4
          wi(i, 2) = s5
          wi(i, 3) = s6
          dr(i) = s7
          di(i) = s8
        end do
      end if
      if (wnl) then
        ur = 0
        ui = 0
        do j = 1, m
          fd = fs%df(j, ib)
          ! vec
          do i = 1, mp
            ur(i, 1) = ur(i, 1) + gr(i, j, 1)*fd
            ur(i, 2) = ur(i, 2) + gr(i, j, 2)*fd
            ur(i, 3) = ur(i, 3) + gr(i, j, 3)*fd
            ui(i, 1) = ui(i, 1) + gi(i, j, 1)*fd
            ui(i, 2) = ui(i, 2) + gi(i, j, 2)*fd
            ui(i, 3) = ui(i, 3) + gi(i, j, 3)*fd
          end do
        end do
      end if
      if (wk .or. wnk) then
        ! vec
        do i = 1, mp
          s1 = 0
          s2 = 0
          s3 = 0
          s4 = 0
          s5 = 0
          s6 = 0
          do j = 1, m
            s1 = s1 + (gr(i, j, 2)*fs%fk(3, j, ib) - gr(i, j, 3)*fs%fk(2, j, ib))
            s2 = s2 + (gr(i, j, 3)*fs%fk(1, j, ib) - gr(i, j, 1)*fs%fk(3, j, ib))
            s3 = s3 + (gr(i, j, 1)*fs%fk(2, j, ib) - gr(i, j, 2)*fs%fk(1, j, ib))
            s4 = s4 + (gi(i, j, 2)*fs%fk(3, j, ib) - gi(i, j, 3)*fs%fk(2, j, ib))
            s5 = s5 + (gi(i, j, 3)*fs%fk(1, j, ib) - gi(i, j, 1)*fs%fk(3, j, ib))
            s6 = s6 + (gi(i, j, 1)*fs%fk(2, j, ib) - gi(i, j, 2)*fs%fk(1, j, ib))
          end do
          hr(i, 1) = s1
          hr(i, 2) = s2
          hr(i, 3) = s3
          hi(i, 1) = s4
          hi(i, 2) = s5
          hi(i, 3) = s6
        end do
      end if

      ! Tested side.
      if (wl) then
        z2r(1:np) = 0
        z2i(1:np) = 0
        z1r(1:np) = 0
        z1i(1:np) = 0
        do i = 1, m
          ! vec
          do ia = 1, np
            z2r(ia) = z2r(ia) + (tk(ia, i, 1)*wr(i, 1) + tk(ia, i, 2)*wr(i, 2) + &
                 tk(ia, i, 3)*wr(i, 3))
            z2i(ia) = z2i(ia) + (tk(ia, i, 1)*wi(i, 1) + tk(ia, i, 2)*wi(i, 2) + &
                 tk(ia, i, 3)*wi(i, 3))
            z1r(ia) = z1r(ia) - td(ia, i)*dr(i)
            z1i(ia) = z1i(ia) - td(ia, i)*di(i)
          end do
        end do
        do ia = 1, nbt
          zl(ia, ib) = ik*(cmplx(z2r(ia), z2i(ia), dp) + cmplx(z1r(ia), z1i(ia), dp)*rk2)
        end do
      end if
      if (wnl) then
        call far_dot(np, m, mp, tn, wr, wi, z2r, z2i)
        call far_dot(np, m, mp, tn, ur, ui, z1r, z1i)
        do ia = 1, nbt
          znl(ia, ib) = ik*(cmplx(z2r(ia), z2i(ia), dp) + cmplx(z1r(ia), z1i(ia), dp)*rk2)
        end do
      end if
      if (wk) then
        call far_dot(np, m, mp, tk, hr, hi, z2r, z2i)
        do ia = 1, nbt
          zk(ia, ib) = cmplx(z2r(ia), z2i(ia), dp)
          i4k(ia, ib) = 0
        end do
      end if
      if (wnk) then
        call far_dot(np, m, mp, tn, hr, hi, z2r, z2i)
        do ia = 1, nbt
          znk(ia, ib) = cmplx(z2r(ia), z2i(ia), dp)
          i4nk(ia, ib) = 0
        end do
      end if
    end do

! Finished
    return
