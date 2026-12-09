! Curved (6-node, quadratic) triangles: geometry, Piola weights, pair classes, far,
! touching and near routes, point potentials, plane-wave moments.
! Handbook chapter 12.  y(u) = sum_m c_m u^m; f dS = J fh du, div f dS = dh du.
! Blocks as pm_compose: zl = -ik [<f, A> - <div f, Phi>/k^2],
! znl = -ik <n x f, A + grad Phi/k^2>, zk = <f, C>, znk = <n x f, C>, C = curl A.

module pm_curved
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pi4, pm_status_ok, pm_err_invalid_argument, &
       pm_err_nonfinite_input
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_eval
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n, pm_sinh_max
  use pm_geom, only: cross3, tri_check, tri_normal, pt_tri, pt_seg_at, seg_seg_at, &
       seg_tri_at
  use pm_far, only: pm_eik
  use pm_pw, only: pm_pw_order
  use pm_compose, only: pm_max_bf
  use pm_near, only: pm_near_level, pm_near_center, pm_near_collapsed, pm_near_line
  use pm_cnear, only: pm_cnear_src, pm_cnear_setup, pm_cnear_potentials, &
       pm_cnear_monomials, pm_crot_weights

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_cfamily
  public :: pm_cfamily_set
  public :: pm_cfamily_rotate
  public :: pm_cpoint
  public :: pm_cclassify
  public :: pm_cfar_order
  public :: pm_ctouch_order
  public :: pm_cnear_order
  public :: pm_cfast_far
  public :: pm_cfast_touch
  public :: pm_ctested_pair
  public :: pm_cpotentials
  public :: pm_cpw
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
! Frozen touching orders at p = 1 (Table 12.3): n (4) per kd band (limits touch_kd) of
! vertex, edge, self.
  real(dp), parameter :: touch_kd(3, 3) = reshape([4.0_dp, 12.0_dp, 12.0_dp, 4.0_dp, &
       6.0_dp, 12.0_dp, 4.0_dp, 12.0_dp, 12.0_dp], [3, 3])
  integer, parameter :: touch_n(4, 4, 3) = reshape([ &
       9, 12, 9, 12, 14, 14, 10, 14, 14, 14, 10, 14, 20, 14, 12, 14, &
       8, 8, 10, 10, 10, 10, 10, 10, 12, 12, 12, 12, 14, 14, 14, 14, &
       7, 7, 7, 12, 10, 10, 10, 12, 10, 10, 10, 12, 12, 12, 12, 14], [4, 4, 3])
! Fast preset (order -1, kd < fast_kd; entry error 1e-4): touching n (4) of vertex, edge,
! self; near outer base order and remainder points; far n by kd < 1, kd < fast_kd, one
! more for r < 1.
  real(dp), parameter :: fast_kd = 4.0_dp
  integer, parameter :: fast_touch(4, 3) = reshape([6, 5, 5, 6, 5, 5, 5, 5, 5, 5, 5, 6], &
       [4, 3])
  integer, parameter :: fast_near = 6
  integer, parameter :: fast_far(2) = [3, 4]
! Thin shapes: height / diameter q below touch_q (i) adds touch_add (i) points to the
! sinh variables of the class (touch_dim: vertex, edge, self).
  real(dp), parameter :: touch_q(2) = [0.12_dp, 0.06_dp]
  integer, parameter :: touch_add(0:2) = [0, 6, 14]
  logical, parameter :: touch_dim(4, 3) = reshape([.false., .true., .true., .true., &
       .false., .false., .true., .true., .false., .false., .false., .true.], [4, 3])
! Rotated source, edge pair: sagitta / chord of the source above rot_q adds rot_add
! points per dimension (weights with 1 / |j1 x j2|).
  real(dp), parameter :: rot_q = 0.2_dp
  integer, parameter :: rot_add = 6
! Remainder points of near pairs: near_phase if kd > near_kd.
  real(dp), parameter :: near_kd = 4.0_dp
! Frozen near orders: base order of the outer sinh rule; remainder points per dimension,
! near_phase if kd > near_kd.  Oscillation points per panel: at most near_extra.
  integer, parameter :: near_outer = 12
  integer, parameter :: near_rem = 12
  integer, parameter :: near_phase = 14
  integer, parameter :: near_extra = 16
! Samples per edge of the point to triangle distance (point potentials).
  integer, parameter :: sp = 6
! Frozen remainder points per dimension of near point potentials, by kd band.
  real(dp), parameter :: point_kd(4) = [2.0_dp, 4.0_dp, 6.0_dp, 8.0_dp]
  integer, parameter :: point_rem(5) = [12, 16, 20, 28, 32]
! Points per dimension of the identity terms.
  integer, parameter :: gram_n = 12
! Regions of the relative rules: vertex, edge, self.
  integer, parameter :: regions(3) = [2, 5, 6]

! Type definitions
! Degree-p family on one triangle: monomial coefficients c of 1, u, v, u^2, uv, v^2;
! reference tables fh (2, m, nbf), dh (m, nbf) at the Lagrange nodes; chord diameter dm;
! vertices v.  rot: the functions are n x f (source only); fm (lane, m, 1:2) = monomial
! coefficients of fh.
  type pm_cfamily
    integer :: p = 0, nbf = 0
    logical :: rot = .false.
    real(dp) :: c(3, 6), dm, v(3, 3)
    real(dp) :: fh(2, ms, pm_max_bf), dh(ms, pm_max_bf), fm(pm_max_bf, ms, 2)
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
! Family n x f of the functions f of fam (source side only), eq. (12.21).

  pure subroutine pm_cfamily_rotate(fam)
    implicit none

! Parameters
    type(pm_cfamily), intent(inout) :: fam

    fam%rot = .true.
    call pm_cnear_monomials(fam%p, fam%nbf, fam%fh, fam%fm)

! Finished
    return
  end subroutine pm_cfamily_rotate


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
! ops as pm_compose.  order 0: frozen; -1: fast preset (kd < fast_kd, else frozen); > 0:
! points per dimension.
! Near pairs, order > 0: outer base order and remainder points per dimension.
! pm_err_invalid_argument: near pair too far for the curvature of the source triangle.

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
    integer :: kind, n, nrem, nt(4)
    real(dp) :: qs
    logical :: fast

    status = pm_err_invalid_argument
    if (ft%p.lt.1 .or. ft%p.ne.fs%p .or. ops.lt.1 .or. ops.gt.15 .or. order.lt.-1 .or. &
         order.gt.pm_gauss_max_n .or. ft%rot) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    status = pm_err_invalid_argument
    ka = abs(k)
    if (iand(ops, 3).ne.0 .and. .not.(ka.gt.0.0_dp)) return
    call pm_cclassify(ft, fs, kind, r)
    kd = ka*max(ft%dm, fs%dm)
    n = order
    fast = order.eq.-1 .and. kd.lt.fast_kd
    if (iand(ops, 4).ne.0) i4k(1:ft%nbf, 1:fs%nbf) = 0
    if (iand(ops, 8).ne.0) i4nk(1:ft%nbf, 1:fs%nbf) = 0
    if (kind.eq.pm_ckind_near) then
      nrem = n
      if (n.le.0) call pm_cnear_order(kd, n, nrem)
      if (fast) n = fast_near
      if (fast) nrem = fast_near
      call near_blocks(ft, fs, k, ops, n, nrem, zl, znl, zk, znk, status)
      return
    else if (kind.eq.pm_ckind_far) then
      if (n.le.0) n = pm_cfar_order(r, kd, ft%p)
      if (fast) n = pm_cfast_far(r, kd, ft%p)
      call far_blocks(ft, fs, k, ops, n, zl, znl, zk, znk)
    else
      nt = n
      qs = min(shape_q(ft), shape_q(fs))
      if (n.le.0) call pm_ctouch_order(kind, kd, ft%p, qs, nt)
      if (n.le.0 .and. fs%rot .and. kind.eq.pm_ckind_edge) then
        if (sagitta_q(fs).gt.rot_q) nt = min(nt + rot_add, pm_gauss_max_n)
      end if
      if (fast) nt = pm_cfast_touch(kind, ft%p, qs)
      call touch_blocks(ft, fs, kind, k, ops, nt, zl, znl, zk, znk)
      if (kind.eq.pm_ckind_self .and. iand(ops, 12).ne.0) &
           call identity_terms(ft, fs, ops, i4k, i4nk)
    end if
    status = pm_status_ok

! Finished
    return
  end subroutine pm_ctested_pair


!=========================================================================================
! Frozen touching orders n (4) for class kind, kd, degree p, least height / diameter q of
! the pair: points in xi, e1 and the two last variables of the rule (self, vertex: e2,
! e3; edge: side, ray of edge_rule).

  pure subroutine pm_ctouch_order(kind, kd, p, q, n)
    implicit none

! Parameters
    integer, value :: kind, p
    real(dp), value :: kd, q
    integer, intent(out) :: n(4)

    n = touch_n(:, 1 + count(kd.gt.touch_kd(:, kind)), kind) + p - 1
    n = n + merge(touch_add(count(q.lt.touch_q)), 0, touch_dim(:, kind))

! Finished
    return
  end subroutine pm_ctouch_order


!=========================================================================================
! Fast preset: far points per dimension for distance r, kd < fast_kd, degree p.

  pure integer function pm_cfast_far(r, kd, p)
    implicit none

! Parameters
    real(dp), value :: r, kd
    integer, value :: p

    pm_cfast_far = fast_far(merge(1, 2, kd.lt.1)) + merge(1, 0, r.lt.1) + p - 1

! Finished
    return
  end function pm_cfast_far


!=========================================================================================
! Fast preset: touching orders n (4) for class kind, degree p, height / diameter q.

  pure function pm_cfast_touch(kind, p, q) result(n)
    implicit none

! Parameters
    integer, value :: kind, p
    real(dp), value :: q
    integer :: n(4)

    n = fast_touch(:, kind) + p - 1
    n = n + merge(touch_add(count(q.lt.touch_q)), 0, touch_dim(:, kind))

! Finished
    return
  end function pm_cfast_touch


!=========================================================================================
! Height on the longest chord / diameter of the chord triangle of f.

  pure real(dp) function shape_q(f)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: f

    shape_q = norm2(cross3(f%v(:, 2) - f%v(:, 1), f%v(:, 3) - f%v(:, 1)))/f%dm**2

! Finished
    return
  end function shape_q


!=========================================================================================
! Largest sagitta / chord of the edges of f.

  pure real(dp) function sagitta_q(f)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: f

    sagitta_q = max(norm2(f%c(:, 4))/norm2(f%v(:, 2) - f%v(:, 1)), &
         norm2(f%c(:, 6))/norm2(f%v(:, 3) - f%v(:, 1)), &
         norm2(f%c(:, 4) - f%c(:, 5) + f%c(:, 6))/norm2(f%v(:, 3) - f%v(:, 2)))/4

! Finished
    return
  end function sagitta_q


!=========================================================================================
! Frozen near orders for kd: outer base order n, remainder points per dimension nrem.

  pure subroutine pm_cnear_order(kd, n, nrem)
    implicit none

! Parameters
    real(dp), value :: kd
    integer, intent(out) :: n, nrem

    n = near_outer
    nrem = merge(near_phase, near_rem, kd.gt.near_kd)

! Finished
    return
  end subroutine pm_cnear_order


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
! point y.  Rotated family: w of n x f, eq. (12.21).

  pure subroutine point_weights(fam, u, y, w, wn)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    real(dp), intent(in) :: u(2)
    real(dp), intent(out) :: y(3), w(:, :), wn(:, :)

! Local variables
    real(dp) :: sh(ms), j1(3), j2(3), nn(3), f(2), rw(pm_max_bf, 4)
    integer :: a, m, st

    m = (fam%p + 1)*(fam%p + 2)/2
    call pm_cpoint(fam%c, u(1), u(2), y, j1, j2)
    call pm_shape_eval(fam%p, [1 - u(1) - u(2), u(1), u(2)], sh, st)
    nn = cross3(j1, j2)
    nn = nn/norm2(nn)
    if (fam%rot) then
      call pm_crot_weights(fam%c, fam%p, fam%nbf, fam%fm, u, rw)
      w(1:4, 1:fam%nbf) = transpose(rw(1:fam%nbf, :))
    end if
    do a = 1, fam%nbf
      if (.not.fam%rot) then
        f = matmul(fam%fh(:, 1:m, a), sh(1:m))
        w(1:3, a) = f(1)*j1 + f(2)*j2
        w(4, a) = dot_product(fam%dh(1:m, a), sh(1:m))
      end if
      wn(:, a) = cross3(nn, w(1:3, a))
    end do

! Finished
    return
  end subroutine point_weights


!=========================================================================================
! Sinh rule of a variable e in [0, 1] of a kernel nearly singular where |a + e b| is
! least: Gauss points g and weights gw (n) on [0, 1] become e = t0 + h sinh(s), t0 the
! least point clamped to [0, 1], h its distance to the complex root (at least h_min).

  pure subroutine line_rule(a, b, n, g, gw)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3)
    integer, value :: n
    real(dp), intent(inout) :: g(:), gw(:)

! Local variables
    real(dp), parameter :: h_min = 1.0e-6_dp
    real(dp) :: bb, t0, tc, h, sa, sb, s
    integer :: i

    bb = dot_product(b, b)
    if (.not.(bb.gt.0.0_dp)) return
    t0 = -dot_product(a, b)/bb
    h = max(dot_product(a, a)/bb - t0*t0, 0.0_dp)
    ! Least point outside [0, 1]: centre at the nearer end, h the distance to the root.
    tc = min(max(t0, 0.0_dp), 1.0_dp)
    h = max(sqrt(h + (t0 - tc)**2), h_min)
    t0 = tc
    sa = asinh(-t0/h)
    sb = asinh((1 - t0)/h)
    do i = 1, n
      s = sa + (sb - sa)*g(i)
      g(i) = t0 + h*sinh(s)
      gw(i) = gw(i)*(sb - sa)*h*cosh(s)
    end do

! Finished
    return
  end subroutine line_rule


!=========================================================================================
! line_rule of a direction variable e: the local point of fam (vertex order o) moves
! along the line p + e q of the chord frame.

  pure subroutine direction_rule(fam, o, p, q, n, g, gw)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    integer, intent(in) :: o(3)
    real(dp), intent(in) :: p(2), q(2)
    integer, value :: n
    real(dp), intent(inout) :: g(:), gw(:)

! Local variables
    real(dp) :: t(3, 2)

    t(:, 1) = fam%v(:, o(2)) - fam%v(:, o(1))
    t(:, 2) = fam%v(:, o(3)) - fam%v(:, o(1))
    call line_rule(p(1)*t(:, 1) + p(2)*t(:, 2), q(1)*t(:, 1) + q(2)*t(:, 2), n, g, gw)

! Finished
    return
  end subroutine direction_rule


!=========================================================================================
! Edge pair, region ir: x - y = xi e1 D, D = c + u a + v b on the chords, (u, v) =
! (e2, e3) on the unit square (region 1) or (e2, e2 e3) on the triangle v <= u.  Rule in
! (u, v): triangles from the apex (point of the domain nearest to the foot of 0 on the
! plane of D) to each side; nth points along the side, nrh along the ray, both by
! line_rule.  Rows of nrh points: e2, e3, weight w (nrh, nrow); nrow <= 4 nth.

  pure subroutine edge_rule(ft, fs, ot, os, ir, nth, nrh, e2, e3, w, nrow)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, intent(in) :: ot(3), os(3)
    integer, value :: ir, nth, nrh
    real(dp), intent(out) :: e2(:, :), e3(:, :), w(:, :)
    integer, intent(out) :: nrow

! Local variables
    real(dp), parameter :: sq(2, 4) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, &
         1.0_dp, 0.0_dp, 1.0_dp], [2, 4])
    real(dp) :: t1(3), t2(3), tp(3), c(3), a(3), b(3), poly(2, 4), f(2), apex(2), q(2)
    real(dp) :: gaa, gab, gbb, det, d2, best, s, p1(2), p2(2), jd, da(3), dir(2), e(3)
    real(dp) :: gt(pm_gauss_max_n), wt(pm_gauss_max_n), gr(pm_gauss_max_n)
    real(dp) :: wr(pm_gauss_max_n), u, v
    integer :: np, l, it, i, st
    logical :: inside

    t1 = ft%v(:, ot(2)) - ft%v(:, ot(1))
    t2 = ft%v(:, ot(3)) - ft%v(:, ot(1))
    tp = fs%v(:, os(3)) - fs%v(:, os(1))
    select case (ir)
    case (1)
      c = t1 - tp
      a = tp
      b = t2 - t1
    case (2)
      c = t2 - t1
      a = t1 - tp
      b = tp
    case (3)
      c = t2 - t1
      a = -t2
      b = t1 - tp
    case (4)
      c = t1 - tp
      a = t2 - t1
      b = -t2
    case default
      c = t2 - t1
      a = t1 - tp
      b = -t2
    end select
    np = merge(4, 3, ir.eq.1)
    poly = sq
    if (ir.ne.1) poly(:, 3) = [1.0_dp, 1.0_dp]
    ! Foot of 0 on the plane of D; parallel a, b: centroid.
    gaa = dot_product(a, a)
    gab = dot_product(a, b)
    gbb = dot_product(b, b)
    det = gaa*gbb - gab*gab
    f = sum(poly(:, 1:np), 2)/np
    if (det.gt.1.0e-12_dp*gaa*gbb) then
      f(1) = (-dot_product(a, c)*gbb + dot_product(b, c)*gab)/det
      f(2) = (-dot_product(b, c)*gaa + dot_product(a, c)*gab)/det
    end if
    ! Apex: f, or the nearest point of the sides.
    inside = .true.
    best = huge(best)
    apex = f
    do l = 1, np
      p1 = poly(:, l)
      p2 = poly(:, mod(l, np) + 1)
      if ((p2(1) - p1(1))*(f(2) - p1(2)) - (p2(2) - p1(2))*(f(1) - p1(1)).lt.0) &
           inside = .false.
      s = min(max(dot_product(f - p1, p2 - p1)/dot_product(p2 - p1, p2 - p1), 0.0_dp), &
           1.0_dp)
      q = p1 + s*(p2 - p1)
      d2 = sum((f - q)**2)
      if (d2.lt.best) then
        best = d2
        apex = q
      end if
    end do
    if (inside) apex = f
    da = c + apex(1)*a + apex(2)*b
    nrow = 0
    do l = 1, np
      p1 = poly(:, l)
      p2 = poly(:, mod(l, np) + 1)
      jd = abs((p1(1) - apex(1))*(p2(2) - apex(2)) - (p1(2) - apex(2))*(p2(1) - apex(1)))
      if (jd.lt.1.0e-12_dp) cycle
      call pm_gauss_1d(nth, gt, wt, st)
      ! D along the side: c + p1 (a, b) + theta (p2 - p1) (a, b).
      call line_rule(c + p1(1)*a + p1(2)*b, (p2(1) - p1(1))*a + (p2(2) - p1(2))*b, nth, &
           gt, wt)
      do it = 1, nth
        nrow = nrow + 1
        dir = p1 + gt(it)*(p2 - p1) - apex
        e = dir(1)*a + dir(2)*b
        call pm_gauss_1d(nrh, gr, wr, st)
        call line_rule(da, e, nrh, gr, wr)
        do i = 1, nrh
          u = apex(1) + gr(i)*dir(1)
          v = apex(2) + gr(i)*dir(2)
          e2(i, nrow) = u
          e3(i, nrow) = merge(v, v/u, ir.eq.1)
          w(i, nrow) = wt(it)*wr(i)*gr(i)*jd/merge(1.0_dp, u, ir.eq.1)
        end do
      end do
    end do

! Finished
    return
  end subroutine edge_rule


!=========================================================================================
! Touching blocks (self, edge, vertex) by the relative rules with n points per cube
! dimension, eq. (12.16); no extraction.  Self pair, nL: mean of the integrand at (x, y)
! and (y, x), eq. (12.20).  Real integrand factors are summed with the complex kernels
! g, kappa in strips of n points.

  pure subroutine touch_blocks(ft, fs, kind, k, ops, nn, zl, znl, zk, znk)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: kind, ops
    integer, intent(in) :: nn(4)
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)

! Local variables
    integer, parameter :: mb = pm_max_bf, mg = pm_gauss_max_n, ncomp = 11
    ! Lanes of 4 functions: pm_max_bf is a multiple of 4.
    integer, parameter :: mv = mb
    real(dp), parameter :: pl(2, 3) = reshape([-1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, &
         1.0_dp], [2, 3])
    real(dp), parameter :: ql(2, 3) = reshape([1.0_dp, 0.0_dp, -1.0_dp, 1.0_dp, 0.0_dp, &
         -1.0_dp], [2, 3])
    real(dp) :: g(mg, 4), gw(mg, 4), g2(mg), gw2(mg), g4(mg), gw4(mg), xl(2), yl(2), jac
    real(dp) :: e2r(nn(4), 4*nn(3)), e3r(nn(4), 4*nn(3)), w23(nn(4), 4*nn(3))
    real(dp) :: xp(3, nn(4)), yp(3, nn(4)), ut(2, nn(4)), us(2, nn(4)), vt(2, nn(4))
    real(dp) :: vs(2, nn(4)), r(nn(4)), er(nn(4)), ei(nn(4)), w(nn(4))
    real(dp) :: jt(3, 2, nn(4)), js(3, 2, nn(4))
    real(dp) :: x(3), j1(3), j2(3), k1(3), k2(3), d(3), nv(3), v(3, 2), e(2), cf
    real(dp) :: dw(3)
    real(dp) :: sht(ms), shs(ms), shy(ms), shx(ms), tfs(mv, ms, 3), f1(mv), f2(mv)
    real(dp) :: wsx(mv), wsy(mv), wsz(mv), dv(mv), dx(mv), t(mv), rw(mb, 4)
    real(dp) :: ur(mv, ms, ncomp), ui(mv, ms, ncomp), gr, gi, kr, ki
    complex(dp) :: sl(mb, mb), sd(mb, mb), snl(mb, mb), snd(mb, mb), sk(mb, mb)
    complex(dp) :: snk(mb, mb), kap, ik
    integer :: ot(3), os(3), ir, i1, i2, i3, i4, nbt, nbs, st, n, nrow, m, c, b, nv4
    logical :: wl, wnl, wk, wnk, pv

    nbt = ft%nbf
    nbs = fs%nbf
    wl = iand(ops, 1).ne.0
    wnl = iand(ops, 2).ne.0
    wk = iand(ops, 4).ne.0
    wnk = iand(ops, 8).ne.0
    pv = wnl .and. kind.eq.pm_ckind_self
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    do i1 = 1, 4
      call pm_gauss_1d(nn(i1), g(:, i1), gw(:, i1), st)
    end do
    n = nn(4)
    call local_orders(ft, fs, ot, os)
    m = (ft%p + 1)*(ft%p + 2)/2
    nv4 = 4*((nbs + 3)/4)
    tfs(:, 1:m, :) = 0
    do b = 1, nbs
      tfs(b, 1:m, 1) = fs%fh(1, 1:m, b)
      tfs(b, 1:m, 2) = fs%fh(2, 1:m, b)
      tfs(b, 1:m, 3) = fs%dh(1:m, b)
    end do
    ur(:, 1:m, :) = 0
    ui(:, 1:m, :) = 0
    do ir = 1, regions(kind)
      ! Direction variables by sinh rules.  Self: x - y = xi e1 e2 (p + e3 q).  Vertex:
      ! x = xi (1 - e, e), y = xi e2 (1 - e', e'); (e, e') = (e1, e3), region 2: (e3, e1).
      g2 = g(:, 2)
      gw2 = gw(:, 2)
      g4 = g(:, 4)
      gw4 = gw(:, 4)
      if (kind.eq.pm_ckind_self) then
        i1 = ir - merge(3, 0, ir.gt.3)
        call direction_rule(ft, ot, pl(:, i1), ql(:, i1), n, g4, gw4)
      else if (kind.eq.pm_ckind_vertex .and. ir.eq.1) then
        call direction_rule(ft, ot, pl(:, 2), ql(:, 2), nn(2), g2, gw2)
        call direction_rule(fs, os, pl(:, 2), ql(:, 2), n, g4, gw4)
      else if (kind.eq.pm_ckind_vertex) then
        call direction_rule(fs, os, pl(:, 2), ql(:, 2), nn(2), g2, gw2)
        call direction_rule(ft, ot, pl(:, 2), ql(:, 2), n, g4, gw4)
      end if
      ! Rows of n points in (e2, e3): product rule, or the edge rule.
      if (kind.eq.pm_ckind_edge) then
        call edge_rule(ft, fs, ot, os, ir, nn(3), n, e2r, e3r, w23, nrow)
      else
        nrow = nn(3)
        do i3 = 1, nrow
          e2r(:, i3) = g(i3, 3)
          e3r(:, i3) = g4(1:n)
          w23(:, i3) = gw(i3, 3)*gw4(1:n)
        end do
      end if
      do i1 = 1, nn(1)
        do i2 = 1, nn(2)
          do i3 = 1, nrow
            ! Points of the strip, then g and kappa of the strip.
            do i4 = 1, n
              call touch_region(kind, ir, g(i1, 1), g2(i2), e2r(i4, i3), e3r(i4, i3), &
                   xl, yl, jac)
              w(i4) = jac*gw(i1, 1)*gw2(i2)*w23(i4, i3)
              ut(:, i4) = own_point(ot, xl)
              us(:, i4) = own_point(os, yl)
              vt(:, i4) = own_point(ot, yl)
              vs(:, i4) = own_point(os, xl)
              call pm_cpoint(ft%c, ut(1, i4), ut(2, i4), xp(:, i4), jt(:, 1, i4), &
                   jt(:, 2, i4))
              call pm_cpoint(fs%c, us(1, i4), us(2, i4), yp(:, i4), js(:, 1, i4), &
                   js(:, 2, i4))
              r(i4) = norm2(yp(:, i4) - xp(:, i4))
            end do
            call pm_eik(k, r, n, er, ei)
            do i4 = 1, n
              gr = w(i4)*er(i4)/(pi4*r(i4))
              gi = w(i4)*ei(i4)/(pi4*r(i4))
              kap = (ik*r(i4) - 1)*cmplx(gr, gi, dp)/r(i4)**2
              kr = real(kap)
              ki = aimag(kap)
              j1 = jt(:, 1, i4)
              j2 = jt(:, 2, i4)
              k1 = js(:, 1, i4)
              k2 = js(:, 2, i4)
              d = yp(:, i4) - xp(:, i4)
              call pm_shape_eval(ft%p, bary3(ut(:, i4)), sht, st)
              ! Source weights J f, div f of all functions; rotated source, eq. (12.21).
              if (fs%rot) then
                call pm_crot_weights(fs%c, fs%p, nv4, fs%fm, us(:, i4), rw)
                wsx(1:nv4) = rw(1:nv4, 1)
                wsy(1:nv4) = rw(1:nv4, 2)
                wsz(1:nv4) = rw(1:nv4, 3)
                dv(1:nv4) = rw(1:nv4, 4)
              else
                call pm_shape_eval(fs%p, bary3(us(:, i4)), shs, st)
                f1(1:nv4) = 0
                f2(1:nv4) = 0
                dv(1:nv4) = 0
                do c = 1, m
                  f1(1:nv4) = f1(1:nv4) + shs(c)*tfs(1:nv4, c, 1)
                  f2(1:nv4) = f2(1:nv4) + shs(c)*tfs(1:nv4, c, 2)
                  dv(1:nv4) = dv(1:nv4) + shs(c)*tfs(1:nv4, c, 3)
                end do
                wsx(1:nv4) = f1(1:nv4)*k1(1) + f2(1:nv4)*k2(1)
                wsy(1:nv4) = f1(1:nv4)*k1(2) + f2(1:nv4)*k2(2)
                wsz(1:nv4) = f1(1:nv4)*k1(3) + f2(1:nv4)*k2(3)
              end if
              if (wl) then
                dw = j1
                t(1:nv4) = dw(1)*wsx(1:nv4) + dw(2)*wsy(1:nv4) + dw(3)*wsz(1:nv4)
                call rank1(nv4, m, t, gr, gi, sht, ur(:, :, 1), &
                     ui(:, :, 1))
                dw = j2
                t(1:nv4) = dw(1)*wsx(1:nv4) + dw(2)*wsy(1:nv4) + dw(3)*wsz(1:nv4)
                call rank1(nv4, m, t, gr, gi, sht, ur(:, :, 2), &
                     ui(:, :, 2))
                call rank1(nv4, m, dv, gr, gi, sht, ur(:, :, 3), &
                     ui(:, :, 3))
              end if
              if (wnl .or. wnk) then
                nv = cross3(j1, j2)
                nv = nv/norm2(nv)
                v(:, 1) = cross3(nv, j1)
                v(:, 2) = cross3(nv, j2)
              end if
              if (wnl) then
                dw = v(:, 1)
                t(1:nv4) = dw(1)*wsx(1:nv4) + dw(2)*wsy(1:nv4) + dw(3)*wsz(1:nv4)
                call rank1(nv4, m, t, gr, gi, sht, ur(:, :, 4), &
                     ui(:, :, 4))
                dw = v(:, 2)
                t(1:nv4) = dw(1)*wsx(1:nv4) + dw(2)*wsy(1:nv4) + dw(3)*wsz(1:nv4)
                call rank1(nv4, m, t, gr, gi, sht, ur(:, :, 5), &
                     ui(:, :, 5))
                cf = merge(0.5_dp, 1.0_dp, pv)
                e = cf*[dot_product(v(:, 1), d), dot_product(v(:, 2), d)]
                call rank1(nv4, m, dv, kr*e(1), ki*e(1), sht, ur(:, :, 6), &
                     ui(:, :, 6))
                call rank1(nv4, m, dv, kr*e(2), ki*e(2), sht, ur(:, :, 7), &
                     ui(:, :, 7))
              end if
              if (pv) then
                ! Mirror term: test function at y, source divergence at x.
                call pm_cpoint(ft%c, vt(1, i4), vt(2, i4), x, k1, k2)
                nv = cross3(k1, k2)
                nv = nv/norm2(nv)
                e = -0.5_dp*[dot_product(cross3(nv, k1), d), &
                     dot_product(cross3(nv, k2), d)]
                call pm_shape_eval(ft%p, bary3(vt(:, i4)), shy, st)
                call pm_shape_eval(fs%p, bary3(vs(:, i4)), shx, st)
                if (fs%rot) then
                  call pm_crot_weights(fs%c, fs%p, nv4, fs%fm, vs(:, i4), rw)
                  dx(1:nv4) = rw(1:nv4, 4)
                else
                  dx(1:nv4) = 0
                  do c = 1, m
                    dx(1:nv4) = dx(1:nv4) + shx(c)*tfs(1:nv4, c, 3)
                  end do
                end if
                call rank1(nv4, m, dx, kr*e(1), ki*e(1), shy, ur(:, :, 6), ui(:, :, 6))
                call rank1(nv4, m, dx, kr*e(2), ki*e(2), shy, ur(:, :, 7), ui(:, :, 7))
              end if
              if (wk) then
                dw = cross3(j1, d)
                t(1:nv4) = dw(1)*wsx(1:nv4) + dw(2)*wsy(1:nv4) + dw(3)*wsz(1:nv4)
                call rank1(nv4, m, t, kr, ki, sht, ur(:, :, 8), &
                     ui(:, :, 8))
                dw = cross3(j2, d)
                t(1:nv4) = dw(1)*wsx(1:nv4) + dw(2)*wsy(1:nv4) + dw(3)*wsz(1:nv4)
                call rank1(nv4, m, t, kr, ki, sht, ur(:, :, 9), &
                     ui(:, :, 9))
              end if
              if (wnk) then
                dw = cross3(v(:, 1), d)
                t(1:nv4) = dw(1)*wsx(1:nv4) + dw(2)*wsy(1:nv4) + dw(3)*wsz(1:nv4)
                call rank1(nv4, m, t, kr, ki, sht, ur(:, :, 10), &
                     ui(:, :, 10))
                dw = cross3(v(:, 2), d)
                t(1:nv4) = dw(1)*wsx(1:nv4) + dw(2)*wsy(1:nv4) + dw(3)*wsz(1:nv4)
                call rank1(nv4, m, t, kr, ki, sht, ur(:, :, 11), &
                     ui(:, :, 11))
              end if
            end do
          end do
        end do
      end do
    end do

    ! Test side: shape space to the functions of ft.
    call contract(ft, nbs, 1, 2, ur, ui, sl)
    call contract(ft, nbs, 3, 3, ur, ui, sd)
    call contract(ft, nbs, 4, 5, ur, ui, snl)
    call contract(ft, nbs, 6, 7, ur, ui, snd)
    call contract(ft, nbs, 8, 9, ur, ui, sk)
    call contract(ft, nbs, 10, 11, ur, ui, snk)
    if (wl) zl(1:nbt, 1:nbs) = -ik*(sl(1:nbt, 1:nbs) - sd(1:nbt, 1:nbs)/k**2)
    if (wnl) znl(1:nbt, 1:nbs) = -ik*(snl(1:nbt, 1:nbs) - snd(1:nbt, 1:nbs)/k**2)
    if (wk) zk(1:nbt, 1:nbs) = -sk(1:nbt, 1:nbs)
    if (wnk) znk(1:nbt, 1:nbs) = -snk(1:nbt, 1:nbs)

! Finished
    return

  end subroutine touch_blocks


!=========================================================================================
! Barycentric point of the own point u.

  pure function bary3(u) result(b)
    implicit none

! Parameters
    real(dp), intent(in) :: u(2)
    real(dp) :: b(3)

    b = [1 - u(1) - u(2), u(1), u(2)]

! Finished
    return
  end function bary3


!=========================================================================================
! ur, ui (1:nb, 1:m) += (cr, ci) sh (m) tb (nb): one point of a real term with a complex
! kernel factor.  nb: multiple of 4 (lanes; padded entries are zero).

  pure subroutine rank1(nb, m, tb, cr, ci, sh, ur, ui)
    implicit none

! Parameters
    integer, value :: nb, m
    real(dp), intent(in) :: tb(*), sh(ms)
    real(dp), value :: cr, ci
    real(dp), intent(inout) :: ur(pm_max_bf, ms), ui(pm_max_bf, ms)

! Local variables
    integer :: mm
    real(dp) :: ar, ai

    do mm = 1, m
      ar = cr*sh(mm)
      ai = ci*sh(mm)
      ur(1:nb, mm) = ur(1:nb, mm) + ar*tb(1:nb)
      ui(1:nb, mm) = ui(1:nb, mm) + ai*tb(1:nb)
    end do

! Finished
    return
  end subroutine rank1


!=========================================================================================
! s (a, b) = sum over components c0 to c1 and shapes m of the table of ft (fh; dh if
! c0 = 3) times ur + i ui (b, m, c).

  pure subroutine contract(ft, nbs, c0, c1, ur, ui, s)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft
    integer, value :: nbs, c0, c1
    real(dp), intent(in) :: ur(:, :, :), ui(:, :, :)
    complex(dp), intent(out) :: s(:, :)

! Local variables
    integer :: c, mm, a
    real(dp) :: tv

    s(1:ft%nbf, 1:nbs) = 0
    do c = c0, c1
      do mm = 1, (ft%p + 1)*(ft%p + 2)/2
        do a = 1, ft%nbf
          tv = merge(ft%dh(mm, a), ft%fh(min(c - c0 + 1, 2), mm, a), c0.eq.3)
          s(a, 1:nbs) = s(a, 1:nbs) + tv*cmplx(ur(1:nbs, mm, c), ui(1:nbs, mm, c), dp)
        end do
      end do
    end do

! Finished
    return
  end subroutine contract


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
! div f dS at the points, and wn (3, nbf, nq) = n x f dS.  Rotated family: w of n x f.

  pure subroutine rule_weights(fam, n, y, w, wn)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    integer, value :: n
    real(dp), intent(out) :: y(:, :), w(:, :, :), wn(:, :, :)

! Local variables
    real(dp) :: g(pm_gauss_max_n), gw(pm_gauss_max_n), sh(ms), j1(3), j2(3), nn(3)
    real(dp) :: u, v, wq, f(2), rw(pm_max_bf, 4)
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
        if (fam%rot) then
          call pm_crot_weights(fam%c, fam%p, fam%nbf, fam%fm, [u, v], rw)
          w(:, 1:fam%nbf, q) = wq*transpose(rw(1:fam%nbf, :))
        end if
        do a = 1, fam%nbf
          if (.not.fam%rot) then
            f = matmul(fam%fh(:, 1:m, a), sh(1:m))
            w(1:3, a, q) = wq*(f(1)*j1 + f(2)*j2)
            w(4, a, q) = wq*dot_product(fam%dh(1:m, a), sh(1:m))
          end if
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
    integer, parameter :: mb = pm_max_bf
    real(dp) :: yt(3, n*n), ys(3, n*n), wt(4, mb, n*n), ws(4, mb, n*n)
    real(dp) :: wnt(3, mb, n*n), wns(3, mb, n*n), wl(mb, 4, n*n)
    real(dp) :: d(3, n*n), r(n*n), er(n*n), ei(n*n), gr, gi, kr(3), ki(3), ri
    real(dp) :: ar(mb, 3), ai(mb, 3), pr(mb), pi(mb), dr(mb, 3), di(mb, 3)
    real(dp) :: cr(mb, 3), ci(mb, 3)
    complex(dp) :: a(3), phi, dphi(3), c(3), kap, ik
    complex(dp) :: al(mb, mb), anl(mb, mb)
    integer :: nq, q, s, ia, ib, nbt, nbs, nv, i, j, l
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
    ! Lanes of 4 source functions (pm_max_bf is a multiple of 4; padded entries zero).
    nv = 4*((nbs + 3)/4)
    wl(:, :, 1:nq) = 0
    do s = 1, nq
      wl(1:nbs, :, s) = transpose(ws(:, 1:nbs, s))
    end do
    do q = 1, nq
      do s = 1, nq
        d(:, s) = ys(:, s) - yt(:, q)
        r(s) = sqrt(d(1, s)**2 + d(2, s)**2 + d(3, s)**2)
      end do
      call pm_eik(k, r, nq, er, ei)
      ar(1:nv, :) = 0
      ai(1:nv, :) = 0
      pr(1:nv) = 0
      pi(1:nv) = 0
      dr(1:nv, :) = 0
      di(1:nv, :) = 0
      cr(1:nv, :) = 0
      ci(1:nv, :) = 0
      do s = 1, nq
        ri = 1/r(s)
        gr = er(s)*ri/pi4
        gi = ei(s)*ri/pi4
        do i = 1, 3
          ar(1:nv, i) = ar(1:nv, i) + gr*wl(1:nv, i, s)
          ai(1:nv, i) = ai(1:nv, i) + gi*wl(1:nv, i, s)
        end do
        pr(1:nv) = pr(1:nv) + gr*wl(1:nv, 4, s)
        pi(1:nv) = pi(1:nv) + gi*wl(1:nv, 4, s)
        if (grad) then
          ! grad g = -kappa D, D = y - x, eq. (12.18).
          kap = -(ik*r(s) - 1)*cmplx(gr, gi, dp)*ri*ri
          kr = real(kap)*d(:, s)
          ki = aimag(kap)*d(:, s)
          do i = 1, 3
            j = 1 + mod(i, 3)
            l = 1 + mod(j, 3)
            dr(1:nv, i) = dr(1:nv, i) + kr(i)*wl(1:nv, 4, s)
            di(1:nv, i) = di(1:nv, i) + ki(i)*wl(1:nv, 4, s)
            cr(1:nv, i) = cr(1:nv, i) + kr(j)*wl(1:nv, l, s) - kr(l)*wl(1:nv, j, s)
            ci(1:nv, i) = ci(1:nv, i) + ki(j)*wl(1:nv, l, s) - ki(l)*wl(1:nv, j, s)
          end do
        end if
      end do
      do ib = 1, nbs
        a = cmplx(ar(ib, :), ai(ib, :), dp)
        phi = cmplx(pr(ib), pi(ib), dp)
        dphi = cmplx(dr(ib, :), di(ib, :), dp)
        c = cmplx(cr(ib, :), ci(ib, :), dp)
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


!=========================================================================================
! Potentials of the functions of fs at points x (3, npts) off the surface, eq. (12.17):
! a = int g f dS, dphi = grad int g div f dS, c = curl a (3, nbf, npts);
! phi = int g div f dS (nbf, npts).  Near points (r < far_ratio): extraction with
! add-back, remainder points point_rem(kd band); else the product rule at the frozen far
! order.  order > 0: points per dimension of both.
! pm_err_invalid_argument: near point too far for the curvature of the triangle.

  pure subroutine pm_cpotentials(fs, k, npts, x, order, a, phi, dphi, c, status)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fs
    complex(dp), value :: k
    integer, value :: npts, order
    real(dp), intent(in) :: x(3, npts)
    complex(dp), intent(out) :: a(:, :, :), phi(:, :), dphi(:, :, :), c(:, :, :)
    integer, intent(out) :: status

! Local variables
    integer, parameter :: np = (sp + 1)*(sp + 2)/2
    type(pm_cnear_src) :: src
    real(dp), allocatable :: ys(:, :), ws(:, :, :), wns(:, :, :)
    real(dp), allocatable :: d(:, :), r(:), er(:), ei(:)
    complex(dp), allocatable :: g(:), kap(:)
    real(dp) :: pt(3, np), j1(3), j2(3), kd, d2, rr
    complex(dp) :: e, ik
    integer :: i, j, n, nrem, nq, nlast, nmax, q, s, ib, nb
    logical :: ok, ready

    status = pm_err_invalid_argument
    if (fs%p.lt.1 .or. npts.lt.1 .or. order.lt.-1 .or. order.gt.pm_gauss_max_n) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)) .and. &
         all(ieee_is_finite(x)))) return
    nb = fs%nbf
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    kd = abs(k)*fs%dm
    n = 0
    do i = 0, sp
      do j = 0, sp - i
        n = n + 1
        call pm_cpoint(fs%c, real(i, dp)/sp, real(j, dp)/sp, pt(:, n), j1, j2)
      end do
    end do
    nmax = max(order, far_n(3, 1) + fs%p - 1)
    allocate (ys(3, nmax*nmax), ws(4, pm_max_bf, nmax*nmax), wns(3, pm_max_bf, nmax*nmax))
    allocate (d(3, nmax*nmax), r(nmax*nmax), er(nmax*nmax), ei(nmax*nmax))
    allocate (g(nmax*nmax), kap(nmax*nmax))
    ready = .false.
    nlast = 0
    do q = 1, npts
      d2 = huge(d2)
      do i = 1, np
        d2 = min(d2, sum((pt(:, i) - x(:, q))**2))
      end do
      rr = sqrt(d2)/fs%dm
      if (rr.lt.far_ratio) then
        if (.not.ready) then
          nrem = order
          if (order.le.0) nrem = point_rem(1 + count(kd.gt.point_kd))
          call pm_cnear_setup(fs%c, fs%p, nb, fs%fh, fs%dh, k, nrem, .true., &
               fs%rot, src)
          ready = .true.
        end if
        call pm_cnear_potentials(src, x(:, q), a(:, 1:nb, q), phi(1:nb, q), &
             dphi(:, 1:nb, q), c(:, 1:nb, q), ok)
        status = pm_err_invalid_argument
        if (.not.ok) return
        cycle
      end if
      n = order
      if (n.le.0) n = pm_cfar_order(rr, kd, fs%p)
      nq = n*n
      if (n.ne.nlast) call rule_weights(fs, n, ys, ws, wns)
      nlast = n
      do s = 1, nq
        d(:, s) = ys(:, s) - x(:, q)
        r(s) = sqrt(d(1, s)**2 + d(2, s)**2 + d(3, s)**2)
      end do
      call pm_eik(k, r, nq, er, ei)
      do s = 1, nq
        e = cmplx(er(s), ei(s), dp)/(pi4*r(s))
        g(s) = e
        kap(s) = (ik*r(s) - 1)*e/r(s)**2
      end do
      do ib = 1, nb
        a(:, ib, q) = 0
        phi(ib, q) = 0
        dphi(:, ib, q) = 0
        c(:, ib, q) = 0
        do s = 1, nq
          a(:, ib, q) = a(:, ib, q) + g(s)*ws(1:3, ib, s)
          phi(ib, q) = phi(ib, q) + g(s)*ws(4, ib, s)
          dphi(:, ib, q) = dphi(:, ib, q) - kap(s)*ws(4, ib, s)*d(:, s)
          c(:, ib, q) = c(:, ib, q) - kap(s)*cross3(d(:, s), ws(1:3, ib, s))
        end do
      end do
    end do
    status = pm_status_ok

! Finished
    return
  end subroutine pm_cpotentials


!=========================================================================================
! Plane-wave moments pm (3, nbf, nd) = int f exp(ik d.y) dS of fam, unit directions
! dirs (3, nd); rot: n x f.  order <= 0: pm_pw_order(kd) + (p + 1)/2 points per
! dimension.

  pure subroutine pm_cpw(fam, k, nd, dirs, order, rot, pm, status)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: fam
    complex(dp), value :: k
    integer, value :: nd, order
    real(dp), intent(in) :: dirs(3, nd)
    logical, value :: rot
    complex(dp), intent(out) :: pm(:, :, :)
    integer, intent(out) :: status

! Local variables
    real(dp), allocatable :: y(:, :), w(:, :, :), wn(:, :, :)
    complex(dp) :: e, ik
    integer :: n, q, id, ib

    status = pm_err_invalid_argument
    if (fam%p.lt.1 .or. nd.lt.1 .or. order.lt.-1 .or. order.gt.pm_gauss_max_n) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)) .and. &
         all(ieee_is_finite(dirs)))) return
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    n = order
    if (n.le.0) n = min(pm_pw_order(abs(k)*fam%dm) + (fam%p + 1)/2, pm_gauss_max_n)
    allocate (y(3, n*n), w(4, pm_max_bf, n*n), wn(3, pm_max_bf, n*n))
    call rule_weights(fam, n, y, w, wn)
    pm(:, 1:fam%nbf, 1:nd) = 0
    do id = 1, nd
      do q = 1, n*n
        e = exp(ik*dot_product(dirs(:, id), y(:, q)))
        do ib = 1, fam%nbf
          if (rot) then
            pm(:, ib, id) = pm(:, ib, id) + e*wn(:, ib, q)
          else
            pm(:, ib, id) = pm(:, ib, id) + e*w(1:3, ib, q)
          end if
        end do
      end do
    end do
    status = pm_status_ok

! Finished
    return
  end subroutine pm_cpw

!=========================================================================================
! Near blocks: outer sinh rule of pm_near_tri on the chord triangles (base order n),
! mapped to the curved test triangle; potentials of the source functions by extraction
! with add-back (pm_cnear, remainder nrem x nrem).

  pure subroutine near_blocks(ft, fs, k, ops, n, nrem, zl, znl, zk, znk, status)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    complex(dp), value :: k
    integer, value :: ops, n, nrem
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)
    integer, intent(out) :: status

! Local variables
    integer, parameter :: mb = pm_max_bf
    type(pm_cnear_src) :: src
    type(pm_near_level) :: lv, lu
    real(dp) :: sv(pm_sinh_max), wv(pm_sinh_max), su(pm_sinh_max), wu(pm_sinh_max)
    real(dp) :: pt(3, 3), ps(3, 3), nt(3), a0(3), eb(3), ec(3), e(3), xc(3), dv(3)
    real(dp) :: x(3), wt(4, mb), wnt(3, mb), bary(3), u, v, d, el, en, t, wq, ak, dmax
    complex(dp) :: a(3, mb), phi(mb), dphi(3, mb), c(3, mb), ik
    complex(dp) :: al(mb, mb), anl(mb, mb), ck(mb, mb), cnk(mb, mb)
    integer :: ia, ib, ic, l, i, j, iv, iu, nvp, nup, iv1, iu1, nbt, nbs, nb, ne
    logical :: grad, ok

    status = pm_err_invalid_argument
    nbt = ft%nbf
    nbs = fs%nbf
    ik = cmplx(0.0_dp, 1.0_dp, dp)*k
    grad = iand(ops, 14).ne.0
    call pm_cnear_setup(fs%c, fs%p, nbs, fs%fh, fs%dh, k, nrem, grad, fs%rot, src)
    pt = ft%v
    ps = fs%v
    nt = tri_normal(pt)
    ak = abs(k)
    dmax = 0
    do i = 1, 3
      do j = 1, 3
        dmax = max(dmax, norm2(pt(:, i) - ps(:, j)))
      end do
    end do
    nb = min(max(n, 1), 32)
    ne = min(near_extra, ceiling(0.5_dp*ak*dmax))
    al(1:nbt, 1:nbs) = 0
    anl(1:nbt, 1:nbs) = 0
    ck(1:nbt, 1:nbs) = 0
    cnk(1:nbt, 1:nbs) = 0

    ! Apex a0: vertex of T farthest from T'; rays to edge (b, c).  Centres as pm_near_tri.
    do l = 1, 3
      dv(l) = pt_tri(pt(:, l), ps)
    end do
    ia = maxloc(dv, 1)
    ib = mod(ia, 3) + 1
    ic = mod(ib, 3) + 1
    a0 = pt(:, ia)
    eb = pt(:, ib) - a0
    ec = pt(:, ic) - a0
    el = norm2(ec - eb)
    lv%nc = 0
    call pm_near_center(lv, 0.0_dp, pt_tri(pt(:, ib), ps)/el)
    call pm_near_center(lv, 1.0_dp, pt_tri(pt(:, ic), ps)/el)
    do l = 1, 3
      call seg_tri_at(ps(:, l), ps(:, mod(l, 3) + 1), pt, xc, d)
      call pm_near_collapsed(xc - a0, eb, ec, nt, u, v)
      if (u.gt.1.0e-6_dp) call pm_near_center(lv, v, d/(max(u, 0.1_dp)*el))
      call pt_seg_at(a0, ps(:, l), ps(:, mod(l, 3) + 1), xc, d)
      call pm_near_collapsed(xc - a0, eb, ec, nt, u, v)
      if (u.gt.1.0e-6_dp) call pm_near_center(lv, v, d/(max(u, 0.1_dp)*el))
      call seg_seg_at(pt(:, ib), pt(:, ic), ps(:, l), ps(:, mod(l, 3) + 1), v, t, d)
      call pm_near_center(lv, v, d/el)
      d = dot_product(ps(:, l) - a0, nt)
      call pm_near_collapsed(ps(:, l) - d*nt - a0, eb, ec, nt, u, v)
      if (u.gt.1.0e-6_dp .and. u.lt.1 .and. v.gt.0 .and. v.lt.1) then
        call pm_near_center(lv, v, abs(d)/(max(u, 0.1_dp)*el))
      end if
    end do
    iv1 = 1
    do while (iv1.gt.0)
      call pm_near_line(nb, ne, lv, ak*el, sv, wv, nvp, iv1)
      do iv = 1, nvp
        v = sv(iv)
        e = (1 - v)*eb + v*ec
        en = norm2(e)
        lu%nc = 0
        call seg_tri_at(a0, a0 + e, ps, xc, d)
        call pm_near_center(lu, min(max(dot_product(xc - a0, e)/(en*en), 0.0_dp), &
             1.0_dp), d/en)
        do l = 1, 3
          call seg_seg_at(a0, a0 + e, ps(:, l), ps(:, mod(l, 3) + 1), u, t, d)
          call pm_near_center(lu, u, d/en)
        end do
        iu1 = 1
        do while (iu1.gt.0)
          call pm_near_line(nb, ne, lu, ak*en, su, wu, nup, iu1)
          do iu = 1, nup
            ! Point of the curved test triangle at the barycentric point of the rule.
            u = su(iu)
            bary(ia) = 1 - u
            bary(ib) = u*(1 - v)
            bary(ic) = u*v
            wq = u*wu(iu)*wv(iv)
            call point_weights(ft, bary(2:3), x, wt, wnt)
            call pm_cnear_potentials(src, x, a, phi, dphi, c, ok)
            if (.not.ok) return
            do j = 1, nbs
              do i = 1, nbt
                if (iand(ops, 1).ne.0) al(i, j) = al(i, j) + wq* &
                     (sum(wt(1:3, i)*a(:, j)) - wt(4, i)*phi(j)/k**2)
                if (iand(ops, 2).ne.0) anl(i, j) = anl(i, j) + wq* &
                     sum(wnt(:, i)*(a(:, j) + dphi(:, j)/k**2))
                if (iand(ops, 4).ne.0) ck(i, j) = ck(i, j) + wq*sum(wt(1:3, i)*c(:, j))
                if (iand(ops, 8).ne.0) cnk(i, j) = cnk(i, j) + &
                     wq*sum(wnt(:, i)*c(:, j))
              end do
            end do
          end do
        end do
      end do
    end do
    if (iand(ops, 1).ne.0) zl(1:nbt, 1:nbs) = -ik*al(1:nbt, 1:nbs)
    if (iand(ops, 2).ne.0) znl(1:nbt, 1:nbs) = -ik*anl(1:nbt, 1:nbs)
    if (iand(ops, 4).ne.0) zk(1:nbt, 1:nbs) = ck(1:nbt, 1:nbs)
    if (iand(ops, 8).ne.0) znk(1:nbt, 1:nbs) = cnk(1:nbt, 1:nbs)
    status = pm_status_ok

! Finished
    return
  end subroutine near_blocks

end module pm_curved
