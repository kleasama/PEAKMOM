! Declarations and body of far_core3, far_core6, far_core10 of pm_far, which set the shape
! count m: the loops over the shapes are compiled for m = 3, 6 and 10, and the strips and the
! weighted shapes are only as wide as m, not as the largest order.

! Parameters
    integer, value :: n, p, deg, lev
    real(dp), intent(in) :: pt(3, 3, n), ps(3, 3)
    complex(dp), value :: k
    logical, value :: want_a, want_c, want_g
    complex(dp), intent(inout), contiguous :: a(:, :, :), c(:, :, :), g(:, :, :, :)
    real(dp), intent(out), dimension(strip_len) :: r, er, ei, gr, gi
    real(dp), intent(out), dimension(strip_len, m, 2) :: ha, hc
    real(dp), intent(out) :: hy(strip_len, m, 3, 2)

! Local variables
    real(dp) :: bq(3, max_points), wq(max_points), nw(m, max_points)
    real(dp) :: b2(max_points), b3(max_points)
    real(dp) :: x(max_obs, 3), y(max_points, 3), w0(max_obs), s(max_obs)
    real(dp) :: e2(3), e3(3), f2(3), f3(3), nrm(3), wy(3), cs(m), cw(m), sa, kr, ki
    real(dp) :: tr(m, m), ti(m, m)
    complex(dp) :: t(3)
    integer :: ip(max_obs), iq(max_obs), nq, ng, nb, i0, b0, a0, na, i, ia, ib, j, pr
    integer :: ie, ja, jq
    logical :: wf

    call far_setup(deg, p, nq, bq, wq, nw)
    b2(1:nq) = bq(2, 1:nq)
    b3(1:nq) = bq(3, 1:nq)

    ! Source points y and normal; sa = |T'|/(8 pi).
    f2 = ps(:, 2) - ps(:, 1)
    f3 = ps(:, 3) - ps(:, 1)
    nrm = cross3(f2, f3)
    sa = 0.25_dp*norm2(nrm)/pi4
    nrm = nrm/norm2(nrm)
    do j = 1, 3
      y(1:nq, j) = ps(j, 1) + b2(1:nq)*f2(j) + b3(1:nq)*f3(j)
    end do
    kr = real(k, dp)
    ki = aimag(k)
    wf = want_c .or. want_g

    ! nb pairs at a time: their points x side by side (point b0 + iq of the strips is
    ! point iq of pair i0 + ip), s = |T| |T'|/(4 pi) per pair and, for C,
    ! w0 = s (y - x).n'.
    ng = max(1, max_obs/nq)
    do i0 = 0, n - 1, ng
      nb = min(ng, n - i0)
      do i = 1, nb
        b0 = (i - 1)*nq
        e2 = pt(:, 2, i0 + i) - pt(:, 1, i0 + i)
        e3 = pt(:, 3, i0 + i) - pt(:, 1, i0 + i)
        s(i) = sa*norm2(cross3(e2, e3))
        do j = 1, nq
          ip(b0 + j) = i
          iq(b0 + j) = j
        end do
        do j = 1, 3
          x(b0 + 1:b0 + nq, j) = pt(j, 1, i0 + i) + b2(1:nq)*e2(j) + b3(1:nq)*e3(j)
        end do
        if (want_c) w0(b0 + 1:b0 + nq) = -s(i)*((x(b0 + 1:b0 + nq, 1) - ps(1, 1))*nrm(1) &
             + (x(b0 + 1:b0 + nq, 2) - ps(2, 1))*nrm(2) + &
             (x(b0 + 1:b0 + nq, 3) - ps(3, 1))*nrm(3))
      end do
      if (want_a) a(1:m, 1:m, i0 + 1:i0 + nb) = 0
      if (want_c) c(1:m, 1:m, i0 + 1:i0 + nb) = 0
      if (want_g) g(:, 1:m, 1:m, i0 + 1:i0 + nb) = 0

      ! Per strip of observation points x, ha, hc and hy(:, :, q, :) sum wq N_j(y) times
      ! exp(ikR)/R, 4 pi F and 4 pi y_q F over the source points y; r is 1/R after pm_eik.
      do a0 = 0, nb*nq - 1, strip_len
        na = min(strip_len, nb*nq - a0)
        if (want_a) ha(1:na, 1:m, :) = 0
        if (wf) hc(1:na, 1:m, :) = 0
        if (want_g) hy(1:na, 1:m, :, :) = 0
        do ib = 1, nq
          do ia = 1, na
            r(ia) = sqrt((x(a0 + ia, 1) - y(ib, 1))**2 + (x(a0 + ia, 2) - y(ib, 2))**2 + &
                 (x(a0 + ia, 3) - y(ib, 3))**2)
          end do
          call far_eik(k, r, na, lev, er, ei)
          r(1:na) = 1/r(1:na)
          if (want_a) then
            do ia = 1, na
              gr(ia) = er(ia)*r(ia)
              gi(ia) = ei(ia)*r(ia)
            end do
            do j = 1, m
              do ia = 1, na
                ha(ia, j, 1) = ha(ia, j, 1) + nw(j, ib)*gr(ia)
                ha(ia, j, 2) = ha(ia, j, 2) + nw(j, ib)*gi(ia)
              end do
            end do
          end if
          if (wf) then
            do ia = 1, na
              gr(ia) = ((-ki*er(ia) - kr*ei(ia)) - er(ia)*r(ia))*r(ia)*r(ia)
              gi(ia) = ((kr*er(ia) - ki*ei(ia)) - ei(ia)*r(ia))*r(ia)*r(ia)
            end do
            do j = 1, m
              wy = nw(j, ib)*y(ib, :)
              do ia = 1, na
                hc(ia, j, 1) = hc(ia, j, 1) + nw(j, ib)*gr(ia)
                hc(ia, j, 2) = hc(ia, j, 2) + nw(j, ib)*gi(ia)
              end do
              if (want_g) then
                do ia = 1, na
                  hy(ia, j, 1, 1) = hy(ia, j, 1, 1) + wy(1)*gr(ia)
                  hy(ia, j, 1, 2) = hy(ia, j, 1, 2) + wy(1)*gi(ia)
                  hy(ia, j, 2, 1) = hy(ia, j, 2, 1) + wy(2)*gr(ia)
                  hy(ia, j, 2, 2) = hy(ia, j, 2, 2) + wy(2)*gi(ia)
                  hy(ia, j, 3, 1) = hy(ia, j, 3, 1) + wy(3)*gr(ia)
                  hy(ia, j, 3, 2) = hy(ia, j, 3, 2) + wy(3)*gi(ia)
                end do
              end if
            end do
          end if
        end do

        ! A by pair: real sums of wq N_i(x) ha over the pair's points in this strip, in
        ! point order from the sums of its points before, kept in a until scaled by s.
        ia = 1
        do while (want_a .and. ia.le.na)
          pr = i0 + ip(a0 + ia)
          ie = min(na, ia + nq - iq(a0 + ia))
          tr = real(a(1:m, 1:m, pr), dp)
          ti = aimag(a(1:m, 1:m, pr))
          do ja = ia, ie
            jq = iq(a0 + ja)
            do j = 1, m
              tr(:, j) = tr(:, j) + nw(:, jq)*ha(ja, j, 1)
              ti(:, j) = ti(:, j) + nw(:, jq)*ha(ja, j, 2)
            end do
          end do
          a(1:m, 1:m, pr) = cmplx(tr, ti, dp)
          ia = ie + 1
        end do

        ! C and G point by point into its pair: the weighted test shapes once per point.
        do ia = 1, merge(na, 0, wf)
          pr = i0 + ip(a0 + ia)
          if (want_c) then
            cw = w0(a0 + ia)*nw(1:m, iq(a0 + ia))
            do j = 1, m
              c(1:m, j, pr) = c(1:m, j, pr) + cw*cmplx(hc(ia, j, 1), hc(ia, j, 2), dp)
            end do
          end if
          if (want_g) then
            cs = s(ip(a0 + ia))*nw(1:m, iq(a0 + ia))
            do j = 1, m
              t = cmplx(x(a0 + ia, :)*hc(ia, j, 1) - hy(ia, j, :, 1), &
                   x(a0 + ia, :)*hc(ia, j, 2) - hy(ia, j, :, 2), dp)
              do i = 1, m
                g(:, i, j, pr) = g(:, i, j, pr) + cs(i)*t
              end do
            end do
          end if
        end do
      end do
      if (want_a) then
        do i = 1, nb
          a(1:m, 1:m, i0 + i) = s(i)*a(1:m, 1:m, i0 + i)
        end do
      end if
    end do

! Finished
    return
