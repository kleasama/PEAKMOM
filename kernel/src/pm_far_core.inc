! Body of far_core3/6/10 (pm_far); m set by includer, fixed so loops and strips are only
! m wide.

! Parameters
    integer, value :: p, deg
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    complex(dp), value :: k
    logical, value :: want_a, want_c, want_g
    complex(dp), intent(inout), contiguous :: a(:, :), c(:, :), g(:, :, :)
    real(dp), intent(out), dimension(strip_len) :: r, er, ei, gr, gi
    real(dp), intent(out), dimension(strip_len, m, 2) :: ha, hc
    real(dp), intent(out) :: hy(strip_len, m, 3, 2)

! Local variables
    real(dp) :: bq(3, max_points), nw(m, max_points), nt(max_points, m)
    real(dp) :: x(max_points, 3), y(max_points, 3), w0(max_points)
    real(dp) :: e2(3), e3(3), f2(3), f3(3), nrm(3), wy(3), s, sr, si, kr, ki
    integer :: nq, a0, na, i, ia, ib, j, q
    logical :: wf

    call far_setup(deg, p, nq, bq, nw)
    nt(1:nq, :) = transpose(nw(:, 1:nq))

    ! Source points y, normal; test points x; s = |T| |T'|/(4 pi), w0 = (y - x).n'.
    f2 = ps(:, 2) - ps(:, 1)
    f3 = ps(:, 3) - ps(:, 1)
    nrm = cross3(f2, f3)
    e2 = pt(:, 2) - pt(:, 1)
    e3 = pt(:, 3) - pt(:, 1)
    s = 0.25_dp*norm2(nrm)*norm2(cross3(e2, e3))/pi4
    nrm = nrm/norm2(nrm)
    do j = 1, 3
      y(1:nq, j) = ps(j, 1) + bq(2, 1:nq)*f2(j) + bq(3, 1:nq)*f3(j)
      x(1:nq, j) = pt(j, 1) + bq(2, 1:nq)*e2(j) + bq(3, 1:nq)*e3(j)
    end do
    w0(1:nq) = -s*((x(1:nq, 1) - ps(1, 1))*nrm(1) + (x(1:nq, 2) - ps(2, 1))*nrm(2) + &
         (x(1:nq, 3) - ps(3, 1))*nrm(3))
    kr = real(k, dp)
    ki = aimag(k)
    wf = want_c .or. want_g
    if (want_a) a(1:m, 1:m) = 0
    if (want_c) c(1:m, 1:m) = 0
    if (want_g) g(:, 1:m, 1:m) = 0

    ! Per strip of x: ha, hc, hy(:, :, q, :) = sum_y wq N_j(y) times exp(ikR)/R, 4 pi F,
    ! 4 pi y_q F; r = 1/R after pm_eik.
    do a0 = 0, nq - 1, strip_len
      na = min(strip_len, nq - a0)
      if (want_a) ha(1:na, 1:m, :) = 0
      if (wf) hc(1:na, 1:m, :) = 0
      if (want_g) hy(1:na, 1:m, :, :) = 0
      do ib = 1, nq
        ! vec
        do ia = 1, na
          r(ia) = sqrt((x(a0 + ia, 1) - y(ib, 1))**2 + (x(a0 + ia, 2) - y(ib, 2))**2 + &
               (x(a0 + ia, 3) - y(ib, 3))**2)
        end do
        call pm_eik(k, r, na, er, ei)
        r(1:na) = 1/r(1:na)
        if (want_a) then
          ! vec
          do ia = 1, na
            gr(ia) = er(ia)*r(ia)
            gi(ia) = ei(ia)*r(ia)
          end do
          do j = 1, m
            ! vec
            do ia = 1, na
              ha(ia, j, 1) = ha(ia, j, 1) + nw(j, ib)*gr(ia)
              ha(ia, j, 2) = ha(ia, j, 2) + nw(j, ib)*gi(ia)
            end do
          end do
        end if
        if (wf) then
          ! vec
          do ia = 1, na
            gr(ia) = ((-ki*er(ia) - kr*ei(ia)) - er(ia)*r(ia))*r(ia)*r(ia)
            gi(ia) = ((kr*er(ia) - ki*ei(ia)) - ei(ia)*r(ia))*r(ia)*r(ia)
          end do
          do j = 1, m
            wy = nw(j, ib)*y(ib, :)
            ! vec
            do ia = 1, na
              hc(ia, j, 1) = hc(ia, j, 1) + nw(j, ib)*gr(ia)
              hc(ia, j, 2) = hc(ia, j, 2) + nw(j, ib)*gi(ia)
            end do
            if (want_g) then
              ! vec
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

      ! Test side: sums over the strip, weighted test shapes nt.
      do j = 1, m
        do i = 1, m
          if (want_a) then
            sr = 0
            si = 0
            ! vec
            do ia = 1, na
              sr = sr + nt(a0 + ia, i)*ha(ia, j, 1)
              si = si + nt(a0 + ia, i)*ha(ia, j, 2)
            end do
            a(i, j) = a(i, j) + s*cmplx(sr, si, dp)
          end if
          if (want_c) then
            sr = 0
            si = 0
            ! vec
            do ia = 1, na
              sr = sr + w0(a0 + ia)*nt(a0 + ia, i)*hc(ia, j, 1)
              si = si + w0(a0 + ia)*nt(a0 + ia, i)*hc(ia, j, 2)
            end do
            c(i, j) = c(i, j) + cmplx(sr, si, dp)
          end if
          if (.not.want_g) cycle
          do q = 1, 3
            sr = 0
            si = 0
            ! vec
            do ia = 1, na
              sr = sr + nt(a0 + ia, i)*(x(a0 + ia, q)*hc(ia, j, 1) - hy(ia, j, q, 1))
              si = si + nt(a0 + ia, i)*(x(a0 + ia, q)*hc(ia, j, 2) - hy(ia, j, q, 2))
            end do
            g(q, i, j) = g(q, i, j) + s*cmplx(sr, si, dp)
          end do
        end do
      end do
    end do

! Finished
    return
