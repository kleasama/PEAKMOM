! Curved (6-node, quadratic) triangles: geometry, Piola weights, pair classes, far and
! touching routes.
! Handbook chapter 12.  y(u) = sum_m c_m u^m; f dS = J fh du, div f dS = dh du.
! Blocks as pm_compose: zl = -ik [<f, A> - <div f, Phi>/k^2],
! znl = -ik <n x f, A + grad Phi/k^2>, zk = <f, C>, znk = <n x f, C>, C = curl A.

module pm_curved
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pi4, pm_status_ok, pm_err_invalid_argument, &
       pm_err_nonfinite_input, pm_err_not_implemented
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_eval
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n
  use pm_geom, only: cross3, tri_check
  use pm_far, only: pm_eik
  use pm_compose, only: pm_max_bf

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_cfamily
  public :: pm_cfamily_set
  public :: pm_cpoint
  public :: pm_cclassify
  public :: pm_cfar_order
  public :: pm_ctouch_order
  public :: pm_ctested_pair
  public :: pm_ckind_far, pm_ckind_vertex, pm_ckind_edge, pm_ckind_self, pm_ckind_near

! Constant definitions
  integer, parameter :: ms = pm_max_shapes
! Pair classes; 1, 2, 3 = shared vertices.
  integer, parameter :: pm_ckind_far = 0
  integer, parameter :: pm_ckind_vertex = 1
  integer, parameter :: pm_ckind_edge = 2
  integer, parameter :: pm_ckind_self = 3
  integer, parameter :: pm_ckind_near = 4
! Near: no shared vertex and gap / larger diameter < far_ratio.  Gap: sg + 1 samples per
! edge; sampled if the sphere gap ratio is below sphere_far.
  real(dp), parameter :: far_ratio = 0.25_dp
  real(dp), parameter :: sphere_far = 4.0_dp
  integer, parameter :: sg = 4
! Frozen far orders (Table 12.3): n(kd band, r band) at p = 1; + (p - 1).
  real(dp), parameter :: far_r(5) = [0.35_dp, 0.5_dp, 1.0_dp, 1.5_dp, 3.0_dp]
  real(dp), parameter :: far_kd(2) = [1.0_dp, 4.0_dp]
  integer, parameter :: far_n(3, 6) = reshape([12, 12, 12, 10, 10, 12, 8, 8, 10, &
       6, 6, 10, 5, 6, 10, 4, 6, 10], [3, 6])
! Frozen touching orders at p = 1 for vertex, edge, self; vertex if kd > touch_kd.
  integer, parameter :: touch_n(3) = [10, 12, 10]
  integer, parameter :: touch_phase = 14
  real(dp), parameter :: touch_kd = 4.0_dp
! Points per dimension of the identity terms.
  integer, parameter :: gram_n = 12
! Regions of the relative rules: vertex, edge, self.
  integer, parameter :: regions(3) = [2, 5, 6]

! Type definitions
! Degree-p family on one triangle: monomial coefficients c of 1, u, v, u^2, uv, v^2;
! reference tables fh (2, m, nbf), dh (m, nbf) at the Lagrange nodes; chord diameter dm;
! vertices v.
  type pm_cfamily
    integer :: p = 0, nbf = 0
    real(dp) :: c(3, 6), dm, v(3, 3)
    real(dp) :: fh(2, ms, pm_max_bf), dh(ms, pm_max_bf)
  end type pm_cfamily


contains

!=========================================================================================
! Family on nodes x (3, 6): vertices 1 to 3, then the mid node of the edge opposite
! vertex l.  rwg: fh_a = l_a (u - u_a), dh = 2 l_a, l_a chord of edge a (flat: half-RWG).
! Else caller tables fh (2, m, nbf), dh (m, nbf).

  pure subroutine pm_cfamily_set(x, p, nbf, rwg, fh, dh, fam, status)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3, 6)
    integer, value :: p, nbf
    logical, value :: rwg
    real(dp), intent(in) :: fh(:, :, :), dh(:, :)
    type(pm_cfamily), intent(out) :: fam
    integer, intent(out) :: status

! Local variables
    real(dp), parameter :: uv(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp], [2, 3])
    real(dp) :: l, cond
    integer :: m, a, j

    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. nbf.lt.1 .or. nbf.gt.pm_max_bf) return
    if (rwg .and. (p.ne.1 .or. nbf.ne.3)) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(x))) return
    call tri_check(x(:, 1:3), fam%dm, cond, status)
    if (status.ne.pm_status_ok) return
    m = (p + 1)*(p + 2)/2
    fam%p = p
    fam%nbf = nbf
    fam%v = x(:, 1:3)
    fam%c(:, 1) = x(:, 1)
    fam%c(:, 2) = 4*x(:, 6) - 3*x(:, 1) - x(:, 2)
    fam%c(:, 3) = 4*x(:, 5) - 3*x(:, 1) - x(:, 3)
    fam%c(:, 4) = 2*(x(:, 1) + x(:, 2)) - 4*x(:, 6)
    fam%c(:, 5) = 4*(x(:, 1) + x(:, 4) - x(:, 5) - x(:, 6))
    fam%c(:, 6) = 2*(x(:, 1) + x(:, 3)) - 4*x(:, 5)
    if (rwg) then
      do a = 1, 3
        l = norm2(x(:, mod(a, 3) + 1) - x(:, mod(a + 1, 3) + 1))
        do j = 1, 3
          fam%fh(:, j, a) = l*(uv(:, j) - uv(:, a))
        end do
        fam%dh(1:3, a) = 2*l
      end do
    else
      status = pm_err_nonfinite_input
      if (.not.(all(ieee_is_finite(fh(:, 1:m, 1:nbf))) .and. &
           all(ieee_is_finite(dh(1:m, 1:nbf))))) return
      fam%fh(:, 1:m, 1:nbf) = fh(:, 1:m, 1:nbf)
      fam%dh(1:m, 1:nbf) = dh(1:m, 1:nbf)
      status = pm_status_ok
    end if

! Finished
    return
  end subroutine pm_cfamily_set


!=========================================================================================
! Point y and tangents j1, j2 at the reference point (u, v), eq. (12.1).

  pure subroutine pm_cpoint(c, u, v, y, j1, j2)
    implicit none

! Parameters
    real(dp), intent(in) :: c(3, 6)
    real(dp), value :: u, v
    real(dp), intent(out) :: y(3), j1(3), j2(3)

    y = c(:, 1) + u*(c(:, 2) + u*c(:, 4) + v*c(:, 5)) + v*(c(:, 3) + v*c(:, 6))
    j1 = c(:, 2) + 2*u*c(:, 4) + v*c(:, 5)
    j2 = c(:, 3) + u*c(:, 5) + 2*v*c(:, 6)

! Finished
    return
  end subroutine pm_cpoint


!=========================================================================================
! Class kind (pm_ckind_*) and r = gap / larger chord diameter of the pair (Table 12.1).
! Shared vertices: equal coordinates.

  pure subroutine pm_cclassify(ft, fs, kind, r)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(out) :: kind
    real(dp), intent(out) :: r

! Local variables
    integer, parameter :: np = (sg + 1)*(sg + 2)/2
    real(dp) :: vt(3, 3), vs(3, 3), ct(3), cs(3), rt, rs, dm, d2
    real(dp) :: pt(3, np), ps(3, np), j1(3), j2(3)
    integer :: i, j, n

    vt = ft%v
    vs = fs%v
    kind = 0
    do i = 1, 3
      do j = 1, 3
        if (sum(abs(vt(:, i) - vs(:, j))).le.0.0_dp) kind = kind + 1
      end do
    end do
    dm = max(ft%dm, fs%dm)
    ct = sum(vt, 2)/3
    cs = sum(vs, 2)/3
    rt = 0
    rs = 0
    do i = 1, 3
      rt = max(rt, norm2(vt(:, i) - ct))
      rs = max(rs, norm2(vs(:, i) - cs))
    end do
    r = (norm2(ct - cs) - rt - rs)/dm
    if (r.ge.sphere_far .and. kind.eq.0) return
    n = 0
    do i = 0, sg
      do j = 0, sg - i
        n = n + 1
        call pm_cpoint(ft%c, real(i, dp)/sg, real(j, dp)/sg, pt(:, n), j1, j2)
        call pm_cpoint(fs%c, real(i, dp)/sg, real(j, dp)/sg, ps(:, n), j1, j2)
      end do
    end do
    d2 = huge(d2)
    do i = 1, np
      do j = 1, np
        d2 = min(d2, sum((pt(:, i) - ps(:, j))**2))
      end do
    end do
    r = sqrt(d2)/dm
    if (kind.eq.0 .and. r.lt.far_ratio) kind = pm_ckind_near

! Finished
    return
  end subroutine pm_cclassify


!=========================================================================================
! Frozen far order: points per dimension for distance r, kd = |k| diameter, degree p.

  pure integer function pm_cfar_order(r, kd, p)
    implicit none

! Parameters
    real(dp), value :: r, kd
    integer, value :: p

    pm_cfar_order = far_n(1 + count(kd.ge.far_kd), 1 + count(r.ge.far_r)) + p - 1

! Finished
    return
  end function pm_cfar_order


!=========================================================================================
! Blocks zl, znl, zk, znk and identity terms i4k, i4nk (ft%nbf, fs%nbf) of one pair;
! ops as pm_compose.  order 0 or -1: frozen; > 0: points per dimension.
! Near pairs: pm_err_not_implemented.

  pure subroutine pm_ctested_pair(ft, fs, k, ops, order, zl, znl, zk, znk, i4k, i4nk, &
       status)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: ops, order
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)
    real(dp), intent(inout) :: i4k(:, :), i4nk(:, :)
    integer, intent(out) :: status

! Local variables
    real(dp) :: r, ka, kd
    integer :: kind, n

    status = pm_err_invalid_argument
    if (ft%p.lt.1 .or. ft%p.ne.fs%p .or. ops.lt.1 .or. ops.gt.15 .or. order.lt.-1 .or. &
         order.gt.pm_gauss_max_n) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    status = pm_err_invalid_argument
    ka = abs(k)
    if (iand(ops, 3).ne.0 .and. .not.(ka.gt.0.0_dp)) return
    call pm_cclassify(ft, fs, kind, r)
    status = pm_err_not_implemented
    if (kind.eq.pm_ckind_near) return
    kd = ka*max(ft%dm, fs%dm)
    n = order
    if (iand(ops, 4).ne.0) i4k(1:ft%nbf, 1:fs%nbf) = 0
    if (iand(ops, 8).ne.0) i4nk(1:ft%nbf, 1:fs%nbf) = 0
    if (kind.eq.pm_ckind_far) then
      if (n.le.0) n = pm_cfar_order(r, kd, ft%p)
      call far_blocks(ft, fs, k, ops, n, zl, znl, zk, znk)
    else
      if (n.le.0) n = pm_ctouch_order(kind, kd, ft%p)
      call touch_blocks(ft, fs, kind, k, ops, n, zl, znl, zk, znk)
      if (kind.eq.pm_ckind_self .and. iand(ops, 12).ne.0) &
           call identity_terms(ft, fs, ops, i4k, i4nk)
    end if
    status = pm_status_ok

! Finished
    return
  end subroutine pm_ctested_pair


!=========================================================================================
! Frozen touching order: points per dimension for class kind, kd, degree p.

  pure integer function pm_ctouch_order(kind, kd, p)
    implicit none

! Parameters
    integer, value :: kind, p
    real(dp), value :: kd

    pm_ctouch_order = touch_n(kind) + p - 1
    if (kind.eq.pm_ckind_vertex .and. kd.gt.touch_kd) &
         pm_ctouch_order = touch_phase + p - 1

! Finished
    return
  end function pm_ctouch_order


!=========================================================================================
! Local vertex orders ot, os of a touching pair: shared vertices first, same sequence.

  pure subroutine local_orders(ft, fs, ot, os)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(out) :: ot(3), os(3)

! Local variables
    integer :: i, j, n
    logical :: ut(3), us(3)

    n = 0
    ut = .false.
    us = .false.
    do i = 1, 3
      do j = 1, 3
        if (sum(abs(ft%v(:, i) - fs%v(:, j))).le.0.0_dp) then
          n = n + 1
          ot(n) = i
          os(n) = j
          ut(i) = .true.
          us(j) = .true.
        end if
      end do
    end do
    j = n
    do i = 1, 3
      if (.not.ut(i)) then
        n = n + 1
        ot(n) = i
      end if
      if (.not.us(i)) then
        j = j + 1
        os(j) = i
      end if
    end do

! Finished
    return
  end subroutine local_orders


!=========================================================================================
! Region ir of the relative rule of class kind (quad.py, Sauter and Schwab): local points
! x, y of the two triangles and the Jacobian from the cube point (xi, e1, e2, e3).

  pure subroutine touch_region(kind, ir, xi, e1, e2, e3, x, y, jac)
    implicit none

! Parameters
    integer, value :: kind, ir
    real(dp), value :: xi, e1, e2, e3
    real(dp), intent(out) :: x(2), y(2), jac

! Local variables
    real(dp) :: a(2), b(2)
    logical :: swap

    swap = .false.
    if (kind.eq.pm_ckind_self) then
      jac = xi**3*e1**2*e2
      swap = ir.gt.3
      select case (ir - merge(3, 0, swap))
      case (1)
        a = [xi, xi*(1 - e1 + e1*e2)]
        b = [xi*(1 - e1*e2*e3), xi*(1 - e1)]
      case (2)
        a = [xi, xi*e1*(1 - e2 + e2*e3)]
        b = [xi*(1 - e1*e2), xi*e1*(1 - e2)]
      case default
        a = [xi*(1 - e1*e2*e3), xi*e1*(1 - e2*e3)]
        b = [xi, xi*e1*(1 - e2)]
      end select
    else if (kind.eq.pm_ckind_edge) then
      jac = xi**3*e1**2*merge(1.0_dp, e2, ir.eq.1)
      select case (ir)
      case (1)
        a = [xi, xi*e1*e3]
        b = [xi*(1 - e1*e2), xi*e1*(1 - e2)]
      case (2)
        a = [xi, xi*e1]
        b = [xi*(1 - e1*e2*e3), xi*e1*e2*(1 - e3)]
      case (3)
        a = [xi*(1 - e1*e2), xi*e1*(1 - e2)]
        b = [xi, xi*e1*e2*e3]
      case (4)
        a = [xi*(1 - e1*e2*e3), xi*e1*e2*(1 - e3)]
        b = [xi, xi*e1]
      case default
        a = [xi*(1 - e1*e2*e3), xi*e1*(1 - e2*e3)]
        b = [xi, xi*e1*e2]
      end select
    else
      jac = xi**3*e2
      swap = ir.eq.2
      a = [xi, xi*e1]
      b = [xi*e2, xi*e2*e3]
    end if
    if (swap) then
      x = [b(1) - b(2), b(2)]
      y = [a(1) - a(2), a(2)]
    else
      x = [a(1) - a(2), a(2)]
      y = [b(1) - b(2), b(2)]
    end if

! Finished
    return
  end subroutine touch_region


!=========================================================================================
! Own reference point (u, v) of the local point l in the frame with vertex order o.

  pure function own_point(o, l) result(u)
    implicit none

! Parameters
    integer, intent(in) :: o(3)
    real(dp), intent(in) :: l(2)
    real(dp) :: u(2)

! Local variables
    real(dp) :: b(3)

    b(o(1)) = 1 - l(1) - l(2)
    b(o(2)) = l(1)
    b(o(3)) = l(2)
    u = b(2:3)

! Finished
    return
  end function own_point


!=========================================================================================
! Values at the own point u of fam: w (4, nbf) = J fh, dh; wn (3, nbf) = n x J fh;
! point y.

  pure subroutine point_weights(fam, u, y, w, wn)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    real(dp), intent(in) :: u(2)
    real(dp), intent(out) :: y(3), w(:, :), wn(:, :)

! Local variables
    real(dp) :: sh(ms), j1(3), j2(3), nn(3), f(2)
    integer :: a, m, st

    m = (fam%p + 1)*(fam%p + 2)/2
    call pm_cpoint(fam%c, u(1), u(2), y, j1, j2)
    call pm_shape_eval(fam%p, [1 - u(1) - u(2), u(1), u(2)], sh, st)
    nn = cross3(j1, j2)
    nn = nn/norm2(nn)
    do a = 1, fam%nbf
      f = matmul(fam%fh(:, 1:m, a), sh(1:m))
      w(1:3, a) = f(1)*j1 + f(2)*j2
      w(4, a) = dot_product(fam%dh(1:m, a), sh(1:m))
      wn(:, a) = cross3(nn, w(1:3, a))
    end do

! Finished
    return
  end subroutine point_weights


!=========================================================================================
! Touching blocks (self, edge, vertex) by the relative rules with n points per cube
! dimension, eq. (12.16); no extraction.  Self pair, nL: mean of the integrand at (x, y)
! and (y, x), eq. (12.20).  Real integrand factors are summed with the complex kernels
! g, kappa in strips of n points.

  pure subroutine touch_blocks(ft, fs, kind, k, ops, n, zl, znl, zk, znk)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: kind, ops, n
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)

! Local variables
    integer, parameter :: mb = pm_max_bf
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), xl(2), yl(2), jac
    real(dp) :: x(3), y(3), wt(4, mb), wnt(3, mb), ws(4, mb), wns(3, mb)
    real(dp) :: wty(4, mb), wnty(3, mb), wsx(4, mb), wnsx(3, mb), d(3), dxf(3)
    real(dp) :: r(n), er(n), ei(n), w(n), nd(mb), ndy(mb)
    real(dp) :: tl(mb, mb, n), td(mb, mb, n), tnl(mb, mb, n), tnd(mb, mb, n)
    real(dp) :: tk(mb, mb, n), tnk(mb, mb, n)
    complex(dp) :: sl(mb, mb), sd(mb, mb), snl(mb, mb), snd(mb, mb), sk(mb, mb)
    complex(dp) :: snk(mb, mb), gg, kap, ik
    integer :: ot(3), os(3), ir, i1, i2, i3, i4, ia, ib, nbt, nbs, st
    logical :: wl, wnl, wk, wnk, pv

    nbt = ft%nbf
    nbs = fs%nbf
    wl = iand(ops, 1).ne.0
    wnl = iand(ops, 2).ne.0
    wk = iand(ops, 4).ne.0
    wnk = iand(ops, 8).ne.0
    pv = wnl .and. kind.eq.pm_ckind_self
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    call pm_gauss_1d(n, g, gw, st)
    call local_orders(ft, fs, ot, os)
    sl(1:nbt, 1:nbs) = 0
    sd(1:nbt, 1:nbs) = 0
    snl(1:nbt, 1:nbs) = 0
    snd(1:nbt, 1:nbs) = 0
    sk(1:nbt, 1:nbs) = 0
    snk(1:nbt, 1:nbs) = 0
    do ir = 1, regions(kind)
      do i1 = 1, n
        do i2 = 1, n
          do i3 = 1, n
            do i4 = 1, n
              call touch_region(kind, ir, g(i1), g(i2), g(i3), g(i4), xl, yl, jac)
              w(i4) = jac*gw(i1)*gw(i2)*gw(i3)*gw(i4)
              call point_weights(ft, own_point(ot, xl), x, wt, wnt)
              call point_weights(fs, own_point(os, yl), y, ws, wns)
              d = y - x
              r(i4) = norm2(d)
              if (pv) then
                call point_weights(ft, own_point(ot, yl), y, wty, wnty)
                call point_weights(fs, own_point(os, xl), x, wsx, wnsx)
              end if
              do ia = 1, nbt
                nd(ia) = dot_product(wnt(:, ia), d)
                if (pv) ndy(ia) = dot_product(wnty(:, ia), d)
              end do
              do ib = 1, nbs
                dxf = cross3(d, ws(1:3, ib))
                do ia = 1, nbt
                  if (wl) then
                    tl(ia, ib, i4) = dot_product(wt(1:3, ia), ws(1:3, ib))
                    td(ia, ib, i4) = wt(4, ia)*ws(4, ib)
                  end if
                  if (wnl) then
                    tnl(ia, ib, i4) = dot_product(wnt(:, ia), ws(1:3, ib))
                    tnd(ia, ib, i4) = nd(ia)*ws(4, ib)
                    if (pv) tnd(ia, ib, i4) = (tnd(ia, ib, i4) - ndy(ia)*wsx(4, ib))/2
                  end if
                  if (wk) tk(ia, ib, i4) = dot_product(wt(1:3, ia), dxf)
                  if (wnk) tnk(ia, ib, i4) = dot_product(wnt(:, ia), dxf)
                end do
              end do
            end do
            call pm_eik(k, r, n, er, ei)
            do i4 = 1, n
              gg = w(i4)*cmplx(er(i4), ei(i4), dp)/(pi4*r(i4))
              kap = (ik*r(i4) - 1)*gg/r(i4)**2
              do ib = 1, nbs
                do ia = 1, nbt
                  if (wl) then
                    sl(ia, ib) = sl(ia, ib) + gg*tl(ia, ib, i4)
                    sd(ia, ib) = sd(ia, ib) + gg*td(ia, ib, i4)
                  end if
                  if (wnl) then
                    snl(ia, ib) = snl(ia, ib) + gg*tnl(ia, ib, i4)
                    snd(ia, ib) = snd(ia, ib) + kap*tnd(ia, ib, i4)
                  end if
                  if (wk) sk(ia, ib) = sk(ia, ib) + kap*tk(ia, ib, i4)
                  if (wnk) snk(ia, ib) = snk(ia, ib) + kap*tnk(ia, ib, i4)
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    if (wl) zl(1:nbt, 1:nbs) = -ik*(sl(1:nbt, 1:nbs) - sd(1:nbt, 1:nbs)/k**2)
    if (wnl) znl(1:nbt, 1:nbs) = -ik*(snl(1:nbt, 1:nbs) - snd(1:nbt, 1:nbs)/k**2)
    if (wk) zk(1:nbt, 1:nbs) = -sk(1:nbt, 1:nbs)
    if (wnk) znk(1:nbt, 1:nbs) = -snk(1:nbt, 1:nbs)

! Finished
    return
  end subroutine touch_blocks


!=========================================================================================
! Identity terms of a self pair by the rule gram_n x gram_n: i4k (a, b) = int f_a.(n x
! f_b) dS, i4nk (a, b) = int (n x f_a).(n x f_b) dS; any vertex order of the two sides.

  pure subroutine identity_terms(ft, fs, ops, i4k, i4nk)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, value :: ops
    real(dp), intent(inout) :: i4k(:, :), i4nk(:, :)

! Local variables
    integer, parameter :: mb = pm_max_bf
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), y(3), j1(3), j2(3), l(2), wq
    real(dp) :: wt(4, mb), wnt(3, mb), ws(4, mb), wns(3, mb)
    integer :: ot(3), os(3), i, j, ia, ib, st

    call pm_gauss_1d(gram_n, g, gw, st)
    call local_orders(ft, fs, ot, os)
    do i = 1, gram_n
      do j = 1, gram_n
        l = [g(i), g(j)*(1 - g(i))]
        call point_weights(ft, own_point(ot, l), y, wt, wnt)
        call point_weights(fs, own_point(os, l), y, ws, wns)
        call pm_cpoint(ft%c, l(1), l(2), y, j1, j2)
        wq = gw(i)*gw(j)*(1 - g(i))/norm2(cross3(j1, j2))
        do ib = 1, fs%nbf
          do ia = 1, ft%nbf
            if (iand(ops, 4).ne.0) i4k(ia, ib) = i4k(ia, ib) + &
                 wq*dot_product(wt(1:3, ia), wns(:, ib))
            if (iand(ops, 8).ne.0) i4nk(ia, ib) = i4nk(ia, ib) + &
                 wq*dot_product(wnt(:, ia), wns(:, ib))
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine identity_terms


!=========================================================================================
! Collapsed Gauss rule n x n of fam: points y (3, nq), weights w (4, nbf, nq) = f dS,
! div f dS at the points, and wn (3, nbf, nq) = n x f dS.

  pure subroutine rule_weights(fam, n, y, w, wn)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    integer, value :: n
    real(dp), intent(out) :: y(:, :), w(:, :, :), wn(:, :, :)

! Local variables
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), sh(ms), j1(3), j2(3), nn(3)
    real(dp) :: u, v, wq, f(2)
    integer :: i, j, q, a, m, st

    call pm_gauss_1d(n, g, gw, st)
    m = (fam%p + 1)*(fam%p + 2)/2
    q = 0
    do i = 1, n
      do j = 1, n
        q = q + 1
        u = g(i)
        v = g(j)*(1 - u)
        wq = gw(i)*gw(j)*(1 - u)
        call pm_cpoint(fam%c, u, v, y(:, q), j1, j2)
        call pm_shape_eval(fam%p, [1 - u - v, u, v], sh, st)
        nn = cross3(j1, j2)
        nn = nn/norm2(nn)
        do a = 1, fam%nbf
          f = matmul(fam%fh(:, 1:m, a), sh(1:m))
          w(1:3, a, q) = wq*(f(1)*j1 + f(2)*j2)
          w(4, a, q) = wq*dot_product(fam%dh(1:m, a), sh(1:m))
          wn(:, a, q) = cross3(nn, w(1:3, a, q))
        end do
      end do
    end do

! Finished
    return
  end subroutine rule_weights


!=========================================================================================
! Far blocks by the product rule n x n on both triangles.  Per test point: potentials
! A, Phi, grad Phi, C of the source functions (eq. 12.17), then the test sums.

  pure subroutine far_blocks(ft, fs, k, ops, n, zl, znl, zk, znk)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: ops, n
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)

! Local variables
    real(dp) :: yt(3, n*n), ys(3, n*n), wt(4, pm_max_bf, n*n), ws(4, pm_max_bf, n*n)
    real(dp) :: wnt(3, pm_max_bf, n*n), wns(3, pm_max_bf, n*n)
    real(dp) :: d(3, n*n), r(n*n), er(n*n), ei(n*n)
    complex(dp) :: g(n*n), kap(n*n), a(3), phi, dphi(3), c(3), e, ik
    complex(dp) :: al(pm_max_bf, pm_max_bf), anl(pm_max_bf, pm_max_bf)
    integer :: nq, q, s, ia, ib, nbt, nbs
    logical :: grad

    nq = n*n
    nbt = ft%nbf
    nbs = fs%nbf
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    grad = iand(ops, 14).ne.0
    call rule_weights(ft, n, yt, wt, wnt)
    call rule_weights(fs, n, ys, ws, wns)
    al(1:nbt, 1:nbs) = 0
    anl(1:nbt, 1:nbs) = 0
    if (iand(ops, 4).ne.0) zk(1:nbt, 1:nbs) = 0
    if (iand(ops, 8).ne.0) znk(1:nbt, 1:nbs) = 0
    do q = 1, nq
      do s = 1, nq
        d(:, s) = ys(:, s) - yt(:, q)
        r(s) = sqrt(d(1, s)**2 + d(2, s)**2 + d(3, s)**2)
      end do
      call pm_eik(k, r, nq, er, ei)
      do s = 1, nq
        e = cmplx(er(s), ei(s), dp)/(pi4*r(s))
        g(s) = e
        kap(s) = (ik*r(s) - 1)*e/r(s)**2
      end do
      do ib = 1, nbs
        a = 0
        phi = 0
        dphi = 0
        c = 0
        do s = 1, nq
          a = a + g(s)*ws(1:3, ib, s)
          phi = phi + g(s)*ws(4, ib, s)
        end do
        if (grad) then
          ! grad g = -kappa D, D = y - x, eq. (12.18).
          do s = 1, nq
            dphi = dphi - kap(s)*ws(4, ib, s)*d(:, s)
            c = c - kap(s)*cross3(d(:, s), ws(1:3, ib, s))
          end do
        end if
        do ia = 1, nbt
          if (iand(ops, 1).ne.0) al(ia, ib) = al(ia, ib) + &
               sum(wt(1:3, ia, q)*a) - wt(4, ia, q)*phi/k**2
          if (iand(ops, 2).ne.0) anl(ia, ib) = anl(ia, ib) + &
               sum(wnt(:, ia, q)*(a + dphi/k**2))
          if (iand(ops, 4).ne.0) zk(ia, ib) = zk(ia, ib) + sum(wt(1:3, ia, q)*c)
          if (iand(ops, 8).ne.0) znk(ia, ib) = znk(ia, ib) + sum(wnt(:, ia, q)*c)
        end do
      end do
    end do
    if (iand(ops, 1).ne.0) zl(1:nbt, 1:nbs) = -ik*al(1:nbt, 1:nbs)
    if (iand(ops, 2).ne.0) znl(1:nbt, 1:nbs) = -ik*anl(1:nbt, 1:nbs)

! Finished
    return
  end subroutine far_blocks

end module pm_curved
