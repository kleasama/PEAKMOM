! Potentials of an order-p nodal density on the triangle T' at a point x: S_j = int g N_j,
! S'_j = int dg/dn' N_j and grad S_j = int grad_x g N_j, g = e^(ikR)/(4 pi R), by direct
! rules under an error model or by a polar split of T' with sinh maps.

module pm_point
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_shapes, only: pm_shape_nodes
  use pm_quadrature, only: pm_gauss_1d, pm_tri_dunavant, pm_tri_product, &
       pm_tri_table_max_degree, pm_tri_product_max_points, pm_fexp, pm_flog
  use pm_geom, only: cross3, tri_diam
  use pm_far, only: pm_eik

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: pm_point_eval

! Constant definitions
  integer, parameter :: max_gauss = 64
  integer, parameter :: strip = 8
! Series of v0 = (z - 1) e^z + 1 = z^2/2 + z^3/3 + ... in ascending powers of z.
  real(dp), parameter :: v0c(0:11) = [0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp/3, 1.0_dp/8, &
       1.0_dp/30, 1.0_dp/144, 1.0_dp/840, 1.0_dp/5760, 1.0_dp/45360, 1.0_dp/403200, &
       1.0_dp/3991680]

! Panel limits: length in the sinh variables, and |k| times the physical length.
  real(dp), parameter :: max_sinh_step = 2.5_dp
  real(dp), parameter :: max_phase_step = 3.0_dp

! Heights and distances up to coplanar_tol*diam, or to the rounding of the coordinates the
! point and the triangle came with (coord_ulps units in the last place of their largest
! magnitude), count as zero.
  real(dp), parameter :: coplanar_tol = 1.0e-13_dp
  real(dp), parameter :: coord_ulps = 64.0_dp

! Direct rules: degree and error model log10 e = err_offset - err_slope*log10(dist/diam).
  integer, parameter :: nrules = 10
  integer, parameter :: rule_degree(nrules) = [8, 10, 12, 14, 17, 20, 25, 30, 35, 40]
  real(dp), parameter :: err_offset(nrules) = [-3.98_dp, -5.42_dp, -6.45_dp, -7.73_dp, &
       -9.53_dp, -11.72_dp, -14.33_dp, -16.82_dp, -16.37_dp, -21.24_dp]
  real(dp), parameter :: err_slope(nrules) = [5.9_dp, 8.47_dp, 10.8_dp, 12.3_dp, &
       15.1_dp, 16.5_dp, 18.5_dp, 20.1_dp, 15.2_dp, 22.6_dp]

contains

!=========================================================================================
! s(j) = S_j, sp(j) = S'_j and gs(:, j) = grad S_j at x for T' = ps, n Gauss points per
! panel; sp or gs may be zero-sized to skip them.  For x inside T', sp = 0 and gs is the
! tangential principal value; cmag is the largest magnitude of the coordinates x and ps
! were given in, whose rounding bounds the heights that can be told from zero.

  pure subroutine pm_point_eval(x, ps, p, k, n, cmag, s, sp, gs)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3), ps(3, 3)
    integer, value :: p, n
    complex(dp), value :: k
    real(dp), value :: cmag
    complex(dp), intent(out) :: s(:), sp(:), gs(:, :)

! Local variables
    real(dp) :: q(3, 3), nrm(3), xr(3), rho(3), lam(3), lamc(3), cpt(3), rc(3)
    real(dp) :: a2, diam, w0, r0, e(3), c0(3), t, dd, best, leps, ztol
    integer :: abc(3, 10), status
    integer :: m, l, ia, ib, nn, irule, iv
    logical :: wc, wg

    m = ((p + 1)*(p + 2))/2
    wc = size(sp).gt.0
    wg = size(gs).gt.0
    s(1:m) = (0.0_dp, 0.0_dp)
    if (wc) sp(1:m) = (0.0_dp, 0.0_dp)
    if (wg) gs(1:3, 1:m) = (0.0_dp, 0.0_dp)
    call pm_shape_nodes(p, abc, status)

    ! Origin at the vertex nearest to x: vertices q and xr = x - origin.  nrm is the unit
    ! normal, a2 twice the area, w0 the height of x and rho its projection.
    iv = minloc([norm2(x - ps(:, 1)), norm2(x - ps(:, 2)), norm2(x - ps(:, 3))], 1)
    do l = 1, 3
      q(:, l) = ps(:, l) - ps(:, iv)
    end do
    nrm = cross3(ps(:, 2) - ps(:, 1), ps(:, 3) - ps(:, 1))
    a2 = norm2(nrm)
    nrm = nrm/a2
    diam = tri_diam(ps)
    ztol = max(coplanar_tol*diam, coord_ulps*epsilon(1.0_dp)*cmag)
    xr = x - ps(:, iv)
    w0 = dot_product(xr, nrm)
    if (abs(w0).le.ztol) w0 = 0.0_dp
    rho = xr - w0*nrm

    ! Barycentric coordinates lam of rho, each from the nearer endpoint of its edge.
    do l = 1, 3
      ia = 1 + mod(l, 3)
      ib = 1 + mod(ia, 3)
      e = q(:, ib) - q(:, ia)
      if (norm2(rho - q(:, ia)).le.norm2(rho - q(:, ib))) then
        lam(l) = dot_product(cross3(e, rho - q(:, ia)), nrm)/a2
      else
        lam(l) = dot_product(cross3(e, rho - q(:, ib)), nrm)/a2
      end if
    end do

    ! Apex cpt: the point of T' closest to rho, with barycentric coordinates lamc.
    cpt = rho
    lamc = lam
    if (minval(lam).lt.0.0_dp) then
      best = huge(1.0_dp)
      do l = 1, 3
        if (lam(l).ge.0.0_dp) cycle
        ia = 1 + mod(l, 3)
        ib = 1 + mod(ia, 3)
        e = q(:, ib) - q(:, ia)
        t = min(1.0_dp, max(0.0_dp, dot_product(rho - q(:, ia), e)/dot_product(e, e)))
        if (t.le.0.5_dp) then
          c0 = q(:, ia) + t*e
        else
          t = 1.0_dp - min(1.0_dp, max(0.0_dp, dot_product(q(:, ib) - rho, e)/ &
               dot_product(e, e)))
          c0 = q(:, ib) - (1.0_dp - t)*e
        end if
        dd = norm2(rho - c0)
        if (dd.lt.best) then
          best = dd
          cpt = c0
          lamc = 0.0_dp
          lamc(ia) = 1.0_dp - t
          lamc(ib) = t
        end if
      end do
    end if
    rc = rho - cpt
    r0 = sqrt(dot_product(rc, rc) + w0*w0)
    if (r0.le.ztol) then
      r0 = 0.0_dp
      rc = 0.0_dp
      cpt = rho
      lamc = lam
    end if

    ! Target log10 relative error leps of the Gauss order nn.
    nn = min(max(n, 2), max_gauss)
    leps = max(-14.5_dp, 5.0_dp - 1.2_dp*real(nn, dp))
    irule = pick_rule(r0/diam, abs(k)*diam, leps)
    if (irule.gt.0) then
      call direct(rule_degree(irule), q, nrm, a2, xr, w0, k, p, m, abc, wc, wg, s, sp, gs)
    else
      call polar(q, nrm, w0, cpt, rc, r0, lamc, k, p, m, abc, nn, wc, wg, s, sp, gs)
    end if

! Finished
    return
  end subroutine pm_point_eval


!=========================================================================================
! Index of the cheapest direct rule whose singular error model at ratio = dist/diam and
! oscillation error 10**1.4 (e kd/(4 q))**q (kd = |k| diam, q = degree + 1) are at most
! 10**leps; 0 when there is none.

  pure integer function pick_rule(ratio, kd, leps)
    implicit none

! Parameters
    real(dp), value :: ratio, kd, leps

! Local variables
    real(dp), parameter :: log_q(nrules) = log10(real(rule_degree + 1, dp))
    real(dp) :: lr, lk, eo
    integer :: i

    pick_rule = 0
    if (ratio.le.0.0_dp) return
    lr = log10(ratio)
    lk = -huge(1.0_dp)
    if (kd.gt.0.0_dp) lk = log10(exp(1.0_dp)*kd/4.0_dp)
    do i = 1, nrules
      eo = -huge(1.0_dp)
      if (kd.gt.0.0_dp) eo = 1.4_dp + real(rule_degree(i) + 1, dp)*(lk - log_q(i))
      if (err_offset(i) - err_slope(i)*lr.le.leps .and. eo.le.leps) then
        pick_rule = i
        return
      end if
    end do

! Finished
    return
  end function pick_rule


!=========================================================================================
! Adds the degree-deg rule values of S_j, S'_j (wc) and grad S_j (wg) to s, sp and gs, for
! T' with vertices q, twice area a2 and unit normal nrm, and x = xr at height w0.

  pure subroutine direct(deg, q, nrm, a2, xr, w0, k, p, m, abc, wc, wg, s, sp, gs)
    implicit none

! Parameters
    integer, value :: deg, p, m
    real(dp), intent(in) :: q(3, 3), nrm(3), xr(3)
    real(dp), value :: a2, w0
    complex(dp), value :: k
    integer, intent(in) :: abc(3, m)
    logical, value :: wc, wg
    complex(dp), intent(inout) :: s(:), sp(:), gs(:, :)

! Local variables
    real(dp) :: bary(3, pm_tri_product_max_points), w(pm_tri_product_max_points)
    real(dp) :: nv(10), dx(3), r, wq
    complex(dp) :: ex, g, f
    integer :: rd, np, status, iq

    if (deg.le.pm_tri_table_max_degree) then
      call pm_tri_dunavant(deg, rd, np, bary, w, status)
    else
      call pm_tri_product(deg, rd, np, bary, w, status)
    end if
    do iq = 1, np
      dx = xr - bary(1, iq)*q(:, 1) - bary(2, iq)*q(:, 2) - bary(3, iq)*q(:, 3)
      dx = dx + (w0 - dot_product(dx, nrm))*nrm
      r = norm2(dx)
      ex = eikr(k, r)
      wq = 0.5_dp*a2*w(iq)
      g = wq*ex/(pi4*r)
      call shape_vals(p, m, abc, bary(:, iq), nv)
      s(1:m) = s(1:m) + g*nv(1:m)
      if (wc .or. wg) then
        f = g*((0.0_dp, 1.0_dp)*k*r - 1.0_dp)/(r*r)
        if (wc) sp(1:m) = sp(1:m) - (w0*f)*nv(1:m)
        if (wg) then
          gs(1, 1:m) = gs(1, 1:m) + (dx(1)*f)*nv(1:m)
          gs(2, 1:m) = gs(2, 1:m) + (dx(2)*f)*nv(1:m)
          gs(3, 1:m) = gs(3, 1:m) + (dx(3)*f)*nv(1:m)
        end if
      end if
    end do

! Finished
    return
  end subroutine direct


!=========================================================================================
! Adds S_j, S'_j (wc) and grad S_j (wg) over the sub-triangles (cpt, q_a, q_b) of T' to s,
! sp and gs, with rc = rho - cpt, r0 = |x - cpt|, lamc the barycentric coordinates of cpt,
! and sinh maps along each edge (scale dist(x, edge)) and each ray (scale r0).

  pure subroutine polar(q, nrm, w0, cpt, rc, r0, lamc, k, p, m, abc, n, wc, wg, s, sp, gs)
    implicit none

! Parameters
    real(dp), intent(in) :: q(3, 3), nrm(3), cpt(3), rc(3), lamc(3)
    real(dp), value :: w0, r0
    complex(dp), value :: k
    integer, value :: p, m, n
    integer, intent(in) :: abc(3, m)
    logical, value :: wc, wg
    complex(dp), intent(inout) :: s(:), sp(:), gs(:, :)

! Local variables
    real(dp) :: xg(max_gauss), wg1(max_gauss), v(3, 3), ex(3), pa(3), ec(3), eb(3)
    real(dp) :: cf(10, 0:3)
    real(dp) :: fac, ell, ell2, tau0, tau1, hh, slo, shi, plen, s1, s2, sa, sb, dl
    real(dp) :: es, ts, jt, tau, omt, d, beta, wt, ak
    complex(dp) :: ms(0:3), m1(0:3), m2(0:3), zs, z1, z2
    integer :: status, l, ia, ib, ip, npan, ig, j
    logical :: need1

    call pm_gauss_1d(n, xg, wg1, status)
    ak = abs(k)
    need1 = wc .or. wg
    do l = 1, 3
      v(:, l) = q(:, l) - cpt
    end do
    do l = 1, 3
      ia = 1 + mod(l, 3)
      ib = 1 + mod(ia, 3)
      fac = dot_product(cross3(v(:, ia), v(:, ib)), nrm)
      if (fac.le.0.0_dp) cycle

      ! Edge point cpt + ec at parameter tau from q_a, tau = tau0 + (hh/ell) sinh(s), with
      ! hh the distance of x from the edge.
      ex = v(:, ib) - v(:, ia)
      ell2 = dot_product(ex, ex)
      ell = sqrt(ell2)
      pa = rc - v(:, ia)
      tau0 = dot_product(pa, ex)/ell2
      tau1 = dot_product(v(:, ib) - rc, ex)/ell2
      if (tau0.le.0.5_dp) then
        hh = norm2(pa - max(0.0_dp, tau0)*ex)
      else
        hh = norm2(rc - v(:, ib) + max(0.0_dp, tau1)*ex)
      end if
      hh = sqrt(hh*hh + w0*w0)
      slo = asinh(-tau0*ell/hh)
      shi = asinh(tau1*ell/hh)
      npan = max(1, ceiling((shi - slo)/max_sinh_step - 1.0e-9_dp))
      plen = (shi - slo)/real(npan, dp)
      do ip = 1, npan
        s1 = slo + real(ip - 1, dp)*plen
        s2 = shi
        if (ip.lt.npan) s2 = s1 + plen
        sa = s1
        do while (sa.lt.s2)
          sb = s2
          if (ak.gt.0.0_dp) sb = min(s2, asinh(sinh(sa) + max_phase_step/(ak*hh)))
          dl = sb - sa
          do ig = 1, n
            es = pm_fexp(sa + dl*xg(ig))
            ts = 0.5_dp*(hh/ell)*(es - 1.0_dp/es)
            jt = 0.5_dp*(hh/ell)*(es + 1.0_dp/es)
            if (ts.le.0.5_dp - tau0) then
              tau = tau0 + ts
              omt = 1.0_dp - tau
              ec = v(:, ia) + tau*ex
            else
              omt = tau1 - ts
              tau = 1.0_dp - omt
              ec = v(:, ib) - omt*ex
            end if
            eb(l) = 0.0_dp
            eb(ia) = omt
            eb(ib) = tau
            d = norm2(ec)
            beta = -dot_product(ec, rc)
            call ray_coef(p, m, abc, lamc, eb - lamc, cf)
            call ray_moments(r0, d, beta, k, p, n, xg, wg1, need1, wg, ms, m1, m2)
            wt = fac*dl*wg1(ig)*jt/pi4
            do j = 1, m
              zs = sum(cf(j, 0:p)*ms(0:p))
              s(j) = s(j) + wt*zs
              if (.not.need1) cycle
              z1 = sum(cf(j, 0:p)*m1(0:p))
              if (wc) sp(j) = sp(j) - (w0*wt)*z1
              if (wg) then
                z2 = sum(cf(j, 0:p)*m2(0:p))
                if (r0.gt.0.0_dp) then
                  gs(1:3, j) = gs(1:3, j) + wt*(rc*z1 - ec*z2 + w0*z1*nrm)
                else
                  ! Principal value: the ray integral of -N_j(cpt)/(u d^3) is replaced
                  ! by its finite part -N_j(cpt) log(d)/d^3.
                  gs(1:3, j) = gs(1:3, j) - wt*(z2 - cf(j, 0)*pm_flog(d)/d**3)*ec
                end if
              end if
            end do
          end do
          sa = sb
        end do
      end do
    end do

! Finished
    return
  end subroutine polar


!=========================================================================================
! ms(e), m1(e), m2(e) = int_0^1 u^(e+1) e^(ikR)/R, u^(e+1) F, u^(e+2) F du (m1 if need1,
! m2 if need2), F = (ikR - 1) e^(ikR)/R^3, R^2 = u^2 d^2 + 2 u beta + r0^2.  For r0 = 0,
! m1 = 0 and the integrand of m2(0) is u^2 F + 1/(u d^3).

  pure subroutine ray_moments(r0, d, beta, k, p, n, xg, wg1, need1, need2, ms, m1, m2)
    implicit none

! Parameters
    real(dp), value :: r0, d, beta
    complex(dp), value :: k
    integer, value :: p, n
    real(dp), intent(in) :: xg(:), wg1(:)
    logical, value :: need1, need2
    complex(dp), intent(out) :: ms(0:3), m1(0:3), m2(0:3)

! Local variables
    real(dp) :: smax, plen, s1, s2, sa, sb, ds, u, ak, uu, rt, kr, ki
    real(dp), dimension(strip) :: ve, vu, vr, ver, vei, vw, vsr, vsi, v1r, v1i, vn, vt
    logical :: sml(strip)
    real(dp) :: sr(strip, 0:3), si(strip, 0:3), s1r(strip, 0:3), s1i(strip, 0:3)
    real(dp) :: s2r(strip, 0:3), s2i(strip, 0:3)
    integer :: npan, ip, e, k0, ns, i

    ms = (0.0_dp, 0.0_dp)
    m1 = (0.0_dp, 0.0_dp)
    m2 = (0.0_dp, 0.0_dp)
    ak = abs(k)
    if (r0.gt.0.0_dp) then
      kr = real(k, dp)
      ki = aimag(k)
      sr = 0
      si = 0
      s1r = 0
      s1i = 0
      s2r = 0
      s2i = 0
      v1r = 0
      v1i = 0
      ! u = (r0/d) sinh(s) on panels of at most max_phase_step in |k| R.
      smax = asinh(d/r0)
      npan = max(1, ceiling(smax/max_sinh_step - 1.0e-9_dp))
      plen = smax/real(npan, dp)
      do ip = 1, npan
        s1 = real(ip - 1, dp)*plen
        s2 = smax
        if (ip.lt.npan) s2 = s1 + plen
        sa = s1
        do while (sa.lt.s2)
          sb = s2
          if (ak.gt.0.0_dp) then
            u = r0*sinh(sa)/d
            rt = sqrt(u*u*d*d + 2.0_dp*u*beta + r0*r0) + max_phase_step/ak
            uu = (-beta + sqrt(max(0.0_dp, beta*beta + d*d*(rt*rt - r0*r0))))/(d*d)
            sb = min(s2, asinh(uu*d/r0))
          end if
          ds = sb - sa
          ! Strips of nodes: u and R of the lanes, e^(ikR) over the strip, and the powers
          ! of u accumulated per lane.  A padded lane has weight zero and R = r0.
          do k0 = 1, n, strip
            ns = min(strip, n - k0 + 1)
            ve = 1.0_dp
            vw = 0.0_dp
            do i = 1, ns
              ve(i) = pm_fexp(sa + ds*xg(k0 + i - 1))
              vw(i) = ds*wg1(k0 + i - 1)
            end do
            vu = 0.5_dp*r0*(ve - 1.0_dp/ve)/d
            vr = sqrt(vu*vu*d*d + 2.0_dp*vu*beta + r0*r0)
            call pm_eik(k, vr, strip, ver, vei)
            vw = vw*vu*(r0/d)*0.5_dp*(ve + 1.0_dp/ve)/vr
            vsr = vw*ver
            vsi = vw*vei
            if (need1) then
              ! (i k R - 1)/R^2 times the kernel, in real and imaginary lanes.
              vw = 1.0_dp/(vr*vr)
              v1r = ((-1.0_dp - ki*vr)*vsr - (kr*vr)*vsi)*vw
              v1i = ((-1.0_dp - ki*vr)*vsi + (kr*vr)*vsr)*vw
            end if
            vn = 1.0_dp
            do e = 0, p
              sr(:, e) = sr(:, e) + vsr*vn
              si(:, e) = si(:, e) + vsi*vn
              if (need1) then
                s1r(:, e) = s1r(:, e) + v1r*vn
                s1i(:, e) = s1i(:, e) + v1i*vn
                if (need2) then
                  s2r(:, e) = s2r(:, e) + (v1r*vu)*vn
                  s2i(:, e) = s2i(:, e) + (v1i*vu)*vn
                end if
              end if
              vn = vn*vu
            end do
          end do
          sa = sb
        end do
      end do
      do e = 0, p
        ms(e) = cmplx(sum(sr(:, e)), sum(si(:, e)), dp)
        if (need1) m1(e) = cmplx(sum(s1r(:, e)), sum(s1i(:, e)), dp)
        if (need2) m2(e) = cmplx(sum(s2r(:, e)), sum(s2i(:, e)), dp)
      end do
    else
      ! R = u d and z = i k R, in strips of nodes as above.
      kr = real(k, dp)
      ki = aimag(k)
      sr = 0
      si = 0
      s2r = 0
      s2i = 0
      npan = max(1, ceiling(ak*d/max_phase_step - 1.0e-9_dp))
      do ip = 1, npan
        do k0 = 1, n, strip
          ns = min(strip, n - k0 + 1)
          vu = 1.0_dp
          vw = 0.0_dp
          do i = 1, ns
            vu(i) = (real(ip - 1, dp) + xg(k0 + i - 1))/real(npan, dp)
            vw(i) = wg1(k0 + i - 1)/real(npan, dp)
          end do
          vr = vu*d
          call pm_eik(k, vr, strip, ver, vei)
          vsr = vw*ver/d
          vsi = vw*vei/d
          vn = 1.0_dp
          do e = 0, p
            sr(:, e) = sr(:, e) + vsr*vn
            si(:, e) = si(:, e) + vsi*vn
            vn = vn*vu
          end do
          if (.not.need2) cycle
          ! v1 = w (z - 1) e^z/(u d^3) carries m2(e); m2(0) takes w v0/(u d^3) with
          ! v0 = (z - 1) e^z + 1 = v1 u d^3/w + 1, by its series where the two cancel.
          ve = -ki*vr
          vsr = kr*vr
          vsi = vw/(vu*d**3)
          v1r = vsi*((ve - 1.0_dp)*ver - vsr*vei)
          v1i = vsi*((ve - 1.0_dp)*vei + vsr*ver)
          ver = v0c(11)
          vei = 0.0_dp
          do e = 10, 0, -1
            vt = v0c(e) + ve*ver - vsr*vei
            vei = ve*vei + vsr*ver
            ver = vt
          end do
          sml = ve*ve + vsr*vsr.lt.0.04_dp
          s2r(:, 0) = s2r(:, 0) + merge(vsi*ver, v1r + vsi, sml)
          s2i(:, 0) = s2i(:, 0) + merge(vsi*vei, v1i, sml)
          vn = 1.0_dp
          do e = 1, p
            vn = vn*vu
            s2r(:, e) = s2r(:, e) + v1r*vn
            s2i(:, e) = s2i(:, e) + v1i*vn
          end do
        end do
      end do
      do e = 0, p
        ms(e) = cmplx(sum(sr(:, e)), sum(si(:, e)), dp)
        if (need2) m2(e) = cmplx(sum(s2r(:, e)), sum(s2i(:, e)), dp)
      end do
    end if

! Finished
    return
  end subroutine ray_moments


!=========================================================================================
! nv(j) = N_j(b) = R_i1(b(1)) R_i2(b(2)) R_i3(b(3)) with (i1, i2, i3) = abc(:, j) and
! R_i(t) = prod_{l=1..i} (p t - l + 1)/l.

  pure subroutine shape_vals(p, m, abc, b, nv)
    implicit none

! Parameters
    integer, value :: p, m
    integer, intent(in) :: abc(3, m)
    real(dp), intent(in) :: b(3)
    real(dp), intent(out) :: nv(:)

! Local variables
    real(dp) :: r(0:3, 3)
    integer :: c, i, j

    do c = 1, 3
      r(0, c) = 1.0_dp
      do i = 1, p
        r(i, c) = r(i - 1, c)*(real(p, dp)*b(c) - real(i - 1, dp))/real(i, dp)
      end do
    end do
    do j = 1, m
      nv(j) = r(abc(1, j), 1)*r(abc(2, j), 2)*r(abc(3, j), 3)
    end do

! Finished
    return
  end subroutine shape_vals


!=========================================================================================
! cf(j, e) = coefficient of u**e in N_j(b0 + u db).

  pure subroutine ray_coef(p, m, abc, b0, db, cf)
    implicit none

! Parameters
    integer, value :: p, m
    integer, intent(in) :: abc(3, m)
    real(dp), intent(in) :: b0(3), db(3)
    real(dp), intent(out) :: cf(:, 0:)

! Local variables
    real(dp) :: pc(0:3, 0:3, 3), t(0:3), a0, a1
    integer :: c, i, e, j, e1, e2

    ! pc(e, i, c) = coefficient of u**e in R_i(b0(c) + u db(c)).
    pc = 0.0_dp
    do c = 1, 3
      pc(0, 0, c) = 1.0_dp
      do i = 1, p
        a0 = (real(p, dp)*b0(c) - real(i - 1, dp))/real(i, dp)
        a1 = real(p, dp)*db(c)/real(i, dp)
        pc(0, i, c) = a0*pc(0, i - 1, c)
        do e = 1, i
          pc(e, i, c) = a0*pc(e, i - 1, c) + a1*pc(e - 1, i - 1, c)
        end do
      end do
    end do
    do j = 1, m
      t = 0.0_dp
      do e1 = 0, abc(1, j)
        do e2 = 0, abc(2, j)
          t(e1 + e2) = t(e1 + e2) + pc(e1, abc(1, j), 1)*pc(e2, abc(2, j), 2)
        end do
      end do
      cf(j, 0:p) = 0.0_dp
      do e1 = 0, abc(1, j) + abc(2, j)
        do e2 = 0, abc(3, j)
          cf(j, e1 + e2) = cf(j, e1 + e2) + t(e1)*pc(e2, abc(3, j), 3)
        end do
      end do
    end do

! Finished
    return
  end subroutine ray_coef


!=========================================================================================
! exp(i th) for th = kr*r, with th = iq pi/2 + t (33-bit two-part pi/2) and the degree-15
! and degree-14 Taylor polynomials of sin t and cos t; cos and sin beyond |th| = 1e8,
! where iq leaves the integer range.

  elemental complex(dp) function feik(kr, r)
    implicit none

! Parameters
    real(dp), value :: kr, r

! Local variables
    real(dp), parameter :: pio2_hi = 1.57079632673412561417e+00_dp
    real(dp), parameter :: pio2_lo = 6.07710050650619224932e-11_dp
    real(dp) :: th, t, t2, sn, cs, a, b
    integer :: iq

    th = kr*r
    if (abs(th).gt.1.0e8_dp) then
      feik = cmplx(cos(th), sin(th), dp)
      return
    end if
    iq = int(th*6.36619772367581382433e-01_dp + sign(0.5_dp, th))
    t = (th - real(iq, dp)*pio2_hi) - real(iq, dp)*pio2_lo
    t2 = t*t
    sn = t*(1.0_dp + t2*(-1.0_dp/6 + t2*(1.0_dp/120 + t2*(-1.0_dp/5040 + &
         t2*(1.0_dp/362880 + t2*(-1.0_dp/39916800 + t2*(1.0_dp/6227020800.0_dp - &
         t2/1307674368000.0_dp)))))))
    cs = 1.0_dp + t2*(-0.5_dp + t2*(1.0_dp/24 + t2*(-1.0_dp/720 + t2*(1.0_dp/40320 + &
         t2*(-1.0_dp/3628800 + t2*(1.0_dp/479001600 - t2/87178291200.0_dp))))))
    a = merge(cs, -sn, iand(iq, 1).eq.0)
    b = merge(sn, cs, iand(iq, 1).eq.0)
    if (iand(iq, 2).ne.0) then
      a = -a
      b = -b
    end if
    feik = cmplx(a, b, dp)

! Finished
    return
  end function feik


!=========================================================================================
! exp(ikr) for complex k.

  elemental complex(dp) function eikr(k, r)
    implicit none

! Parameters
    complex(dp), value :: k
    real(dp), value :: r

    eikr = (1.0_dp, 0.0_dp)
    if (abs(real(k, dp)).gt.0.0_dp) eikr = feik(real(k, dp), r)
    if (abs(aimag(k)).gt.0.0_dp) eikr = eikr*pm_fexp(-aimag(k)*r)

! Finished
    return
  end function eikr

end module pm_point
