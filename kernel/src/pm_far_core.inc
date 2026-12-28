! Body of far_core3/6/10 (pm_far); m, mp (m up to a multiple of 4) set by includer, fixed
! so loops are only m wide.  A alone: strips of test points x, sums in memory.  With F:
! lanes of 4 test points x, sums over the source points y stay in registers (vector loop
! outside, source loop inside).

! Parameters
    integer, value :: p, deg
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    complex(dp), value :: k
    logical, value :: want_a, want_c, want_g
    complex(dp), intent(inout), contiguous :: a(:, :), c(:, :), g(:, :, :)

! Local variables
    real(dp) :: bq(3, max_points), nw(mp, max_points), wj(max_points, 4, m)
    real(dp) :: tar(mp, m), tai(mp, m), tcr(mp, m), tci(mp, m)
    real(dp) :: tgr(mp, 3, m), tgi(mp, 3, m)
    real(dp) :: x(max_points + 3, 3), y(max_points, 3), w0(max_points + 3)
    real(dp), dimension(strip_len) :: rs, es, fs
    real(dp), dimension(4, max_points) :: r, gr, gi, fr, fi
    real(dp) :: ha(strip_len, m, 2), hc(4, m, 2), hy(4, m, 3, 2)
    real(dp) :: e2(3), e3(3), f2(3), f3(3), nrm(3), s, sr, si, kr, ki
    real(dp) :: s1, s2, s3, s4, s5, s6, s7, s8, s9, s10
    integer :: nq, nb, na, a0, i, ia, ib, j, q
    logical :: wf

    call far_setup(deg, p, nq, bq, nw)
    nq = max(1, nq)       ! sums below have a term: the compiler can use lanes
    nw(m + 1:mp, 1:nq) = 0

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
    ! Idle lanes: the last point; the test side skips them.
    do j = 1, 3
      x(nq + 1:nq + 3, j) = x(nq, j)
    end do
    kr = real(k, dp)
    ki = aimag(k)
    wf = want_c .or. want_g
    tar = 0
    tai = 0
    tcr = 0
    tci = 0
    tgr = 0
    tgi = 0
    ! Source weights by point: N_j, N_j y.
    if (wf) then
      do j = 1, m
        do ib = 1, nq
          wj(ib, 1, j) = nw(j, ib)
        end do
        do q = 1, 3
          ! vec
          do ib = 1, nq
            wj(ib, q + 1, j) = wj(ib, 1, j)*y(ib, q)
          end do
        end do
      end do
    end if

    ! Per block of points x: ha, hc, hy(:, :, q, :) = sum_y wq N_j(y) times exp(ikR)/R,
    ! 4 pi F, 4 pi y_q F.
    nb = merge(4, strip_len, wf)
    do a0 = 0, nq - 1, nb
      na = min(nb, nq - a0)
      if (.not.wf) then
        ha(1:na, :, :) = 0
        do ib = 1, nq
          ! vec
          do ia = 1, na
            rs(ia) = sqrt((x(a0 + ia, 1) - y(ib, 1))**2 + (x(a0 + ia, 2) - y(ib, 2))**2 &
                 + (x(a0 + ia, 3) - y(ib, 3))**2)
          end do
          call pm_eik(k, rs, na, es, fs)
          ! vec
          do ia = 1, na
            rs(ia) = 1/rs(ia)
            es(ia) = es(ia)*rs(ia)
            fs(ia) = fs(ia)*rs(ia)
          end do
          do j = 1, m
            ! vec
            do ia = 1, na
              ha(ia, j, 1) = ha(ia, j, 1) + nw(j, ib)*es(ia)
              ha(ia, j, 2) = ha(ia, j, 2) + nw(j, ib)*fs(ia)
            end do
          end do
        end do
      else
        do ib = 1, nq
          ! vec
          do ia = 1, 4
            r(ia, ib) = sqrt((x(a0 + ia, 1) - y(ib, 1))**2 + &
                 (x(a0 + ia, 2) - y(ib, 2))**2 + (x(a0 + ia, 3) - y(ib, 3))**2)
          end do
        end do
        call pm_eik(k, r, 4*nq, gr, gi)
        call far_kernel(kr, ki, 4*nq, r, gr, gi, fr, fi)
        do j = 1, m
          ! vec
          do ia = 1, 4
            s1 = 0
            s2 = 0
            s3 = 0
            s4 = 0
            s5 = 0
            s6 = 0
            s7 = 0
            s8 = 0
            s9 = 0
            s10 = 0
            do ib = 1, nq
              s1 = s1 + wj(ib, 1, j)*fr(ia, ib)
              s2 = s2 + wj(ib, 1, j)*fi(ia, ib)
              s3 = s3 + wj(ib, 2, j)*fr(ia, ib)
              s4 = s4 + wj(ib, 2, j)*fi(ia, ib)
              s5 = s5 + wj(ib, 3, j)*fr(ia, ib)
              s6 = s6 + wj(ib, 3, j)*fi(ia, ib)
              s7 = s7 + wj(ib, 4, j)*fr(ia, ib)
              s8 = s8 + wj(ib, 4, j)*fi(ia, ib)
              s9 = s9 + wj(ib, 1, j)*gr(ia, ib)
              s10 = s10 + wj(ib, 1, j)*gi(ia, ib)
            end do
            hc(ia, j, 1) = s1
            hc(ia, j, 2) = s2
            hy(ia, j, 1, 1) = s3
            hy(ia, j, 1, 2) = s4
            hy(ia, j, 2, 1) = s5
            hy(ia, j, 2, 2) = s6
            hy(ia, j, 3, 1) = s7
            hy(ia, j, 3, 2) = s8
            ha(ia, j, 1) = s9
            ha(ia, j, 2) = s10
          end do
        end do
      end if

      ! Test side, lanes over the test shape i: a(:, j) = sum_x N(:, x) s ha(x, j), ...;
      ! j inner: successive sums go to different columns.
      do ia = 1, na
        do j = 1, m
          if (want_a) then
            sr = s*ha(ia, j, 1)
            si = s*ha(ia, j, 2)
            ! vec
            do i = 1, mp
              tar(i, j) = tar(i, j) + nw(i, a0 + ia)*sr
              tai(i, j) = tai(i, j) + nw(i, a0 + ia)*si
            end do
          end if
          if (want_c) then
            sr = w0(a0 + ia)*hc(ia, j, 1)
            si = w0(a0 + ia)*hc(ia, j, 2)
            ! vec
            do i = 1, mp
              tcr(i, j) = tcr(i, j) + nw(i, a0 + ia)*sr
              tci(i, j) = tci(i, j) + nw(i, a0 + ia)*si
            end do
          end if
          if (.not.want_g) cycle
          do q = 1, 3
            sr = s*(x(a0 + ia, q)*hc(ia, j, 1) - hy(ia, j, q, 1))
            si = s*(x(a0 + ia, q)*hc(ia, j, 2) - hy(ia, j, q, 2))
            ! vec
            do i = 1, mp
              tgr(i, q, j) = tgr(i, q, j) + nw(i, a0 + ia)*sr
              tgi(i, q, j) = tgi(i, q, j) + nw(i, a0 + ia)*si
            end do
          end do
        end do
      end do
    end do
    do j = 1, m
      do i = 1, m
        if (want_a) a(i, j) = cmplx(tar(i, j), tai(i, j), dp)
        if (want_c) c(i, j) = cmplx(tcr(i, j), tci(i, j), dp)
        if (want_g) g(:, i, j) = cmplx(tgr(i, :, j), tgi(i, :, j), dp)
      end do
    end do

! Finished
    return
