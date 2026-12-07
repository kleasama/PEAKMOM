! Moments A, B, C, D of triangle pairs, point potentials, plane-wave moments at a-priori
! orders.  Touching: regularised quadrature; near: collapsed sinh rules over exact
! potentials; far: symmetric triangle rules.  Contact without shared vertex: split into
! touching pieces.

module pm_moments
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument, pm_err_nonfinite_input, &
       pm_err_degenerate_triangle, pm_err_overlapping
! Interfaces
  use pm_shapes, only: pm_max_shapes, pm_shape_nodes, pm_shape_eval
  use pm_geom, only: dist2, cross3, tri_check, tri_diam, tri_radius, tri_dist, &
       seg_tri_dist
  use pm_contact, only: pm_max_contacts, pm_max_pieces, pm_contact_points, pm_overlap, &
       pm_split, pm_overlap_pieces
  use pm_touch, only: pm_touch_tri, pm_touch_edge
  use pm_near, only: pm_near_tri, pm_near_edge
  use pm_far, only: pm_far_tri, pm_far_edge
  use pm_point, only: pm_point_eval
  use pm_pw, only: pm_pw_eval, pm_pw_order
  use pm_quadrature, only: pm_gauss_max_n

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_mom_a
  public :: pm_mom_b
  public :: pm_mom_c
  public :: pm_mom_d
  public :: pm_snap
  public :: pm_opts
  public :: pm_pair
  public :: pm_kind_far
  public :: pm_kind_near
  public :: pm_kind_touch
  public :: pm_kind_overlap
  public :: pm_kind_contact
  public :: pm_mom_pair
  public :: pm_classify
  public :: pm_pair_moments
  public :: pm_mom_point
  public :: pm_mom_pw
  public :: opts_ok

! Constant definitions
! parts bits: A_ij = int_T N_i int_T' g N_j, C_ij = int_T N_i int_T' dg/dn' N_j,
! B^(l)_ij = int_e_l N_i int_T' g N_j, D^(l)_ij = int_e'_l N_j int_T g N_i; e_l, e'_l edge
! l of T, T' from vertex l + 1 to l + 2 (arc length).
  integer, parameter :: pm_mom_a = 1
  integer, parameter :: pm_mom_b = 2
  integer, parameter :: pm_mom_c = 4
  integer, parameter :: pm_mom_d = 8

! Frozen orders (1e-6 on good and fair triangles): near and point orders; touching
! orders for T = T', common edge, common vertex, and either below frz_angle degrees;
! near-remainder degrees by |k| diam band (upper edges frz_kd, last band above); far
! degrees by band and distance ratio (upper edges frz_r, last row above; edges: first
! row, as nL sums edge terms that cancel).
  integer, parameter :: frz_near = 12, frz_point = 12
  integer, parameter :: frz_self = 10, frz_edge = 14, frz_vertex = 12, frz_narrow = 22
  real(dp), parameter :: frz_angle = 20.0_dp
! Degrees per radian.
  real(dp), parameter :: deg_rad = 57.295779513082320877_dp
  real(dp), parameter :: frz_kd(5) = [1.0_dp, 2.0_dp, 4.0_dp, 8.0_dp, 16.0_dp]
  integer, parameter :: frz_rem(6) = [6, 8, 10, 14, 22, 40]
  real(dp), parameter :: frz_r(2) = [0.5_dp, 1.0_dp]
  integer, parameter :: frz_far(6, 3) = reshape([24, 24, 24, 24, 28, 32, &
       12, 12, 14, 16, 26, 32, 8, 10, 12, 16, 26, 32], [6, 3])
  integer, parameter :: route_near = 2, route_rem = 4, route_point = 5
! Far from distance/diameter far_ratio; bounding-sphere gap from far_sphere; vertices
! within pm_snap diameters are one.
  real(dp), parameter :: far_ratio = 0.25_dp
  real(dp), parameter :: far_sphere = 4.0_dp
  real(dp), parameter :: pm_snap = 1.0e-10_dp
! Piece splits stop two deep; deeper piece pairs (skipped) are left out by the parent.
  integer, parameter :: piece_depth = 2
  integer, parameter :: skipped = -1
! Max |k| diam: phase reductions use default integers.
  real(dp), parameter :: max_kdiam = 1.0e8_dp

! Type definitions
! order: -1 frozen table, > 0 that order on every route; piece-split depth above pair.
  type pm_opts
    integer :: order = -1
    integer :: depth = 0
  end type pm_opts

! Classified pair in frame of T' (pm_classify): snapped local triangles, larger diameter
! dm, shared vertices nsh, distance ratio r, far-rule degree, kind; contact beyond shared
! vertices: nc points cp.
  integer, parameter :: pm_kind_far = 1
  integer, parameter :: pm_kind_near = 2
  integer, parameter :: pm_kind_touch = 3
  integer, parameter :: pm_kind_overlap = 4
  integer, parameter :: pm_kind_contact = 5
  type pm_pair
    real(dp) :: pt(3, 3), ps(3, 3), dm, r, cp(3, pm_max_contacts)
    integer :: nsh, deg, kind, nc
  end type pm_pair

contains

!=========================================================================================
! True if order is -1 or 1 to 64.

  pure logical function opts_ok(o)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: o

    opts_ok = o%order.eq.-1 .or. (o%order.ge.1 .and. o%order.le.64)

! Finished
    return
  end function opts_ok


!=========================================================================================
! Snap each pt vertex within eps onto an unmatched ps vertex, exact matches first (else
! two pt vertices could end on one point); nshared = distinct shared vertices.

  pure subroutine snap_pair(pt, ps, eps, nshared)
    implicit none

! Parameters
    real(dp), intent(inout) :: pt(3, 3)
    real(dp), intent(in) :: ps(3, 3)
    real(dp), value :: eps
    integer, intent(out) :: nshared

! Local variables
    real(dp) :: d2, lim
    integer :: pass, i, j
    logical :: matched(3), done(3)

    nshared = 0
    matched = .false.
    done = .false.
    do pass = 1, 2
      lim = merge(0.0_dp, eps*eps, pass.eq.1)
      do i = 1, 3
        if (done(i)) cycle
        do j = 1, 3
          d2 = dist2(pt(:, i), ps(:, j))
          if (.not.matched(j) .and. d2.le.lim) then
            pt(:, i) = ps(:, j)
            matched(j) = .true.
            done(i) = .true.
            nshared = nshared + 1
            exit
          end if
        end do
      end do
    end do

! Finished
    return
  end subroutine snap_pair


!=========================================================================================
! Classified pair pc of checked triangles (larger diameter dm, vertex sums tsum, ssum,
! radii trad, srad), translated by -ps0(:, 1).  nsh shared vertices (only if sphere gap
! < far_sphere).  r = distance/dm: sphere gap from far_sphere, else exact distance if no
! shared vertex.  No shared vertex: far if r >= far_ratio, else near; shared: touching.
! Contact beyond shared vertices: overlap or contact.  kabs dm > max_kdiam: rejected.

  pure subroutine pm_classify(pt0, ps0, dm, kabs, opts, tsum, ssum, trad, srad, pc, &
       status)
    implicit none

! Parameters
    real(dp), intent(in) :: pt0(3, 3), ps0(3, 3), tsum(3), ssum(3)
    real(dp), value :: dm, kabs, trad, srad
    type(pm_opts), intent(in) :: opts
    type(pm_pair), intent(out) :: pc
    integer, intent(out) :: status

! Local variables
    real(dp) :: o(3)
    integer :: i

    pc%dm = dm
    pc%deg = 0
    pc%nsh = 0
    pc%nc = 0
    pc%kind = pm_kind_near
    status = pm_err_invalid_argument
    if (kabs*dm.gt.max_kdiam) return
    status = pm_status_ok
    o = ps0(:, 1)
    do i = 1, 3
      pc%pt(:, i) = pt0(:, i) - o
      pc%ps(:, i) = ps0(:, i) - o
    end do
    pc%r = (sqrt(dist2(tsum, ssum))/3 - trad - srad)/dm
    if (pc%r.lt.far_sphere) then
      call snap_pair(pc%pt, pc%ps, pm_snap*dm, pc%nsh)
      ! Vertices not distinct at snap distance: collapsed.
      if (min(dist2(pc%pt(:, 1), pc%pt(:, 2)), dist2(pc%pt(:, 2), pc%pt(:, 3)), &
           dist2(pc%pt(:, 3), pc%pt(:, 1))).le.0.0_dp) status = pm_err_degenerate_triangle
      if (status.ne.pm_status_ok) return
      if (pc%nsh.eq.0) pc%r = tri_dist(pc%pt, pc%ps)/dm
    end if
    if (pc%nsh.eq.0) then
      pc%deg = far_degree(opts, kabs*dm, pc%r)
      if (pc%r.ge.far_ratio) pc%kind = pm_kind_far
    else
      pc%kind = pm_kind_touch
    end if
    if (pc%nsh.lt.3 .and. (pc%nsh.gt.0 .or. pc%r.le.pm_snap)) then
      if (pm_overlap(pc%pt, pc%ps, pm_snap)) then
        pc%kind = pm_kind_overlap
      else
        call pm_contact_points(pc%pt, pc%ps, pm_snap*dm, pc%nc, pc%cp)
        if (pc%nc.ne.0) pc%kind = pm_kind_contact
      end if
    end if

! Finished
    return
  end subroutine pm_classify


!=========================================================================================
! Parts of T = pt0, T' = ps0, order p (pm_pair_moments of classified pair).

  pure recursive subroutine pm_mom_pair(pt0, ps0, p, k, parts, opts, a, b, c, d, status, &
       g, with_g)
    implicit none

! Parameters
    real(dp), intent(in) :: pt0(3, 3), ps0(3, 3)
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    integer, intent(out) :: status
    complex(dp), intent(inout), optional :: g(:, :, :)
    logical, intent(out), optional :: with_g

! Local variables
    type(pm_pair) :: pc
    real(dp) :: dm, d2, cond, ct0(3), cs0(3)
    integer :: l

    if (present(with_g)) with_g = .false.
    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. .not.opts_ok(opts)) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    call tri_check(pt0, dm, cond, status)
    if (status.eq.pm_status_ok) call tri_check(ps0, d2, cond, status)
    if (status.ne.pm_status_ok) return
    do l = 1, 3
      ct0(l) = pt0(l, 1) + pt0(l, 2) + pt0(l, 3)
      cs0(l) = ps0(l, 1) + ps0(l, 2) + ps0(l, 3)
    end do
    call pm_classify(pt0, ps0, max(dm, d2), abs(k), opts, ct0, cs0, tri_radius(pt0), &
         tri_radius(ps0), pc, status)
    if (status.ne.pm_status_ok) return
    call pm_pair_moments(pc, p, k, parts, opts, a, b, c, d, status, g, with_g)

! Finished
    return
  end subroutine pm_mom_pair


!=========================================================================================
! Parts of pc, order p.  With g: far pair wanting B, C, D returns G_ij = int_T N_i
! int_T' grad g N_j instead, with_g = .true.

  pure recursive subroutine pm_pair_moments(pc, p, k, parts, opts, a, b, c, d, status, &
       g, with_g)
    implicit none

! Parameters
    type(pm_pair), intent(in) :: pc
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    integer, intent(out) :: status
    complex(dp), intent(inout), optional :: g(:, :, :)
    logical, intent(out), optional :: with_g

! Local variables
    complex(dp), dimension(pm_max_shapes, pm_max_shapes, 1) :: a1, c1
    complex(dp) :: g1(3, pm_max_shapes, pm_max_shapes, 1), w(pm_max_shapes, pm_max_shapes)
    real(dp) :: pt(3, 3, 1), kd
    integer :: l, m
    logical :: wa, wc, wg, ok, done

    if (present(with_g)) with_g = .false.
    status = pm_err_invalid_argument
    if (parts.lt.1 .or. parts.gt.15) return
    m = (p + 1)*(p + 2)/2
    if (pc%kind.eq.pm_kind_overlap) then
      call overlap_pair(pc%pt, pc%ps, p, k, parts, opts, a, b, c, d, status)
      return
    end if
    if (pc%kind.eq.pm_kind_contact) then
      call contact_pair(pc%pt, pc%ps, p, k, parts, pc%nc, pc%cp, opts, a, b, c, d, &
           status, done)
      if (done) return
    end if
    status = pm_status_ok
    wa = iand(parts, pm_mom_a).ne.0
    wc = iand(parts, pm_mom_c).ne.0
    wg = present(g) .and. pc%kind.eq.pm_kind_far .and. &
         iand(parts, pm_mom_b + pm_mom_c + pm_mom_d).ne.0
    if (present(with_g)) with_g = wg
    kd = abs(k)*pc%dm
    if (pc%kind.eq.pm_kind_far .and. (wg .or. wa .or. wc)) then
      pt(:, :, 1) = pc%pt
      call pm_far_tri(1, pt, pc%ps, p, k, pc%deg, .true., wc .and. .not.wg, wg, a1, c1, &
           g1)
      a(1:m, 1:m) = a1(1:m, 1:m, 1)
      if (wc .and. .not.wg) c(1:m, 1:m) = c1(1:m, 1:m, 1)
      if (wg) g(:, 1:m, 1:m) = g1(:, 1:m, 1:m, 1)
    else if ((wa .or. wc) .and. pc%nsh.eq.0) then
      call pm_near_tri(pc%pt, pc%ps, p, k, route_order(opts, route_near, kd), &
           route_order(opts, route_rem, kd), wc, a, c)
    else if (wa .or. wc) then
      call pm_touch_tri(pc%pt, pc%ps, p, k, touch_order(opts, pc%pt, pc%ps), wc, a, c)
    end if
    do l = 1, 3
      if (iand(parts, pm_mom_b).ne.0 .and. .not.wg) then
        call edge_block(pc%pt, l, pc%ps, p, k, opts, b(:, :, l))
      end if
      if (iand(parts, pm_mom_d).ne.0 .and. .not.wg) then
        call edge_block(pc%ps, l, pc%pt, p, k, opts, w)
        d(1:m, 1:m, l) = transpose(w(1:m, 1:m))
      end if
    end do

    ! Overflow (lossy k far from pair) is an error.
    ok = .true.
    if (wa) ok = finite_block(a(1:m, 1:m))
    if (wc .and. .not.wg) ok = ok .and. finite_block(c(1:m, 1:m))
    do l = 1, 3
      if (wg) then
        ok = ok .and. finite_block(g(l, 1:m, 1:m))
      else
        if (iand(parts, pm_mom_b).ne.0) ok = ok .and. finite_block(b(1:m, 1:m, l))
        if (iand(parts, pm_mom_d).ne.0) ok = ok .and. finite_block(d(1:m, 1:m, l))
      end if
    end do
    if (.not.ok) status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_pair_moments


!=========================================================================================
! True if all z finite.

  pure logical function finite_block(z)
    implicit none

! Parameters
    complex(dp), intent(in) :: z(:, :)

    finite_block = all(ieee_is_finite(real(z))) .and. all(ieee_is_finite(aimag(z)))

! Finished
    return
  end function finite_block


!=========================================================================================
! Contact at nc points cp beyond shared vertices: both triangles split there into pieces
! (pieces_pair does the rest).  nc < 0 (> pm_max_contacts) reported as overlapping;
! done false if no split.

  pure recursive subroutine contact_pair(pt, ps, p, k, parts, nc, cp, opts, a, b, c, d, &
       status, done)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3), cp(3, pm_max_contacts)
    integer, value :: p, parts, nc
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    integer, intent(out) :: status
    logical, intent(out) :: done

! Local variables
    real(dp), dimension(3, 3 + pm_max_contacts) :: xt, xs, lt, ls
    integer :: st(3, pm_max_pieces), ss(3, pm_max_pieces), nt, ns

    status = pm_err_overlapping
    done = .true.
    if (nc.lt.0) return
    xt(:, 1:3) = pt
    xt(:, 4:3 + nc) = cp(:, 1:nc)
    xs(:, 1:3) = ps
    xs(:, 4:3 + nc) = cp(:, 1:nc)
    call pm_split(pt, nc, cp, pm_snap, nt, st, lt)
    call pm_split(ps, nc, cp, pm_snap, ns, ss, ls)
    done = nt.gt.1 .or. ns.gt.1
    if (.not.done) return
    call pieces_pair(p, k, parts, nt, st, lt, xt, ns, ss, ls, xs, opts, a, b, c, d, &
         status)

! Finished
    return
  end subroutine contact_pair


!=========================================================================================
! Coplanar overlapping pair via arrangement pieces (pm_overlap_pieces); C = 0;
! pm_err_overlapping if overlap degenerate.

  pure recursive subroutine overlap_pair(pt, ps, p, k, parts, opts, a, b, c, d, status)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: p, parts
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    integer, intent(out) :: status

! Local variables
    real(dp), dimension(3, 3 + pm_max_contacts) :: xt, xs, lt, ls
    real(dp) :: q(3, 6)
    integer :: st(3, pm_max_pieces), ss(3, pm_max_pieces), nt, ns, nq

    status = pm_err_overlapping
    call pm_overlap_pieces(pt, ps, pm_snap, nq, q, nt, st, lt, ns, ss, ls)
    if (nq.lt.3) return
    xt(:, 1:3) = pt
    xt(:, 4:3 + nq) = q(:, 1:nq)
    xs(:, 1:3) = ps
    xs(:, 4:3 + nq) = q(:, 1:nq)
    if (iand(parts, pm_mom_c).ne.0) c(1:(p + 1)*(p + 2)/2, 1:(p + 1)*(p + 2)/2) = 0
    status = pm_status_ok
    if (iand(parts, not(pm_mom_c)).eq.0) return
    call pieces_pair(p, k, iand(parts, not(pm_mom_c)), nt, st, lt, xt, ns, ss, ls, xs, &
         opts, a, b, c, d, status)

! Finished
    return
  end subroutine overlap_pair


!=========================================================================================
! Pair moments from pieces (index triples st, ss into xt, xs; barycentrics lt, ls):
! piece-pair moments mapped by parent shapes (N_i = sum_k N_i(node k) N'_k) and summed;
! B, D from sub-edges on parent edges.  Piece pair skipped (below piece_depth) or
! non-finite: left out.  At piece_depth: status skipped.

  pure recursive subroutine pieces_pair(p, k, parts, nt, st, lt, xt, ns, ss, ls, xs, &
       opts, a, b, c, d, status)
    implicit none

! Parameters
    integer, value :: p, parts, nt, ns
    complex(dp), value :: k
    integer, intent(in) :: st(3, pm_max_pieces), ss(3, pm_max_pieces)
    real(dp), intent(in), dimension(3, 3 + pm_max_contacts) :: lt, xt, ls, xs
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: a(:, :), b(:, :, :), c(:, :), d(:, :, :)
    integer, intent(out) :: status

! Local variables
    real(dp) :: mt(pm_max_shapes, pm_max_shapes, pm_max_pieces)
    real(dp) :: ms(pm_max_shapes, pm_max_shapes, pm_max_pieces)
    real(dp) :: ta(3, 3), tb(3, 3), qa(3, 3), qb(3, 3)
    complex(dp), dimension(pm_max_shapes, pm_max_shapes) :: wa, wc, w
    complex(dp), dimension(pm_max_shapes, pm_max_shapes, 3) :: wb, wd
    type(pm_opts) :: o
    integer :: ia, ib, l, ll, m, nsh, sub, s

    status = skipped
    if (opts%depth.ge.piece_depth) return
    o = opts
    o%depth = opts%depth + 1
    m = (p + 1)*(p + 2)/2
    call shape_matrix(p, m, nt, st, lt, mt)
    call shape_matrix(p, m, ns, ss, ls, ms)
    sub = iand(parts, pm_mom_a + pm_mom_c)
    if (iand(parts, pm_mom_a).ne.0) a(1:m, 1:m) = 0
    if (iand(parts, pm_mom_b).ne.0) b(1:m, 1:m, :) = 0
    if (iand(parts, pm_mom_c).ne.0) c(1:m, 1:m) = 0
    if (iand(parts, pm_mom_d).ne.0) d(1:m, 1:m, :) = 0
    do ia = 1, nt
      ta = xt(:, st(:, ia))
      do ib = 1, ns
        tb = xs(:, ss(:, ib))
        if (sub.ne.0) then
          call pm_mom_pair(ta, tb, p, k, sub, o, wa, wb, wc, wd, s)
          if (s.eq.pm_status_ok) then
            if (iand(parts, pm_mom_a).ne.0) call add_mapped(m, mt(:, :, ia), wa, &
                 ms(:, :, ib), a)
            if (iand(parts, pm_mom_c).ne.0) call add_mapped(m, mt(:, :, ia), wc, &
                 ms(:, :, ib), c)
          else if (s.ne.skipped .and. s.ne.pm_err_nonfinite_input) then
            status = s
            return
          end if
        end if
        do ll = 1, 3
          qa(:, ll) = ta(:, ll) - tb(:, 1)
          qb(:, ll) = tb(:, ll) - tb(:, 1)
        end do
        call snap_pair(qa, qb, pm_snap*max(tri_diam(ta), tri_diam(tb)), nsh)
        ! Piece edge ll on parent edge l if both ends have lam(l) = 0.
        do ll = 1, 3
          if (iand(parts, pm_mom_b).ne.0) then
            l = parent_edge(lt(:, st(mod(ll, 3) + 1, ia)), &
                 lt(:, st(mod(ll + 1, 3) + 1, ia)))
            if (l.gt.0) then
              call edge_block(qa, ll, qb, p, k, opts, w)
              if (finite_block(w(1:m, 1:m))) &
                   call add_mapped(m, mt(:, :, ia), w, ms(:, :, ib), b(:, :, l))
            end if
          end if
          if (iand(parts, pm_mom_d).ne.0) then
            l = parent_edge(ls(:, ss(mod(ll, 3) + 1, ib)), &
                 ls(:, ss(mod(ll + 1, 3) + 1, ib)))
            if (l.gt.0) then
              call edge_block(qb, ll, qa, p, k, opts, w)
              if (finite_block(w(1:m, 1:m))) then
                w(1:m, 1:m) = transpose(w(1:m, 1:m))
                call add_mapped(m, mt(:, :, ia), w, ms(:, :, ib), d(:, :, l))
              end if
            end if
          end if
        end do
      end do
    end do
    status = pm_status_ok

! Finished
    return
  end subroutine pieces_pair


!=========================================================================================
! mat(i, j, ia) = parent N_i at node j of piece ia; pieces sub, vertex barycentrics lam.

  pure subroutine shape_matrix(p, m, n, sub, lam, mat)
    implicit none

! Parameters
    integer, value :: p, m, n
    integer, intent(in) :: sub(3, pm_max_pieces)
    real(dp), intent(in) :: lam(3, 3 + pm_max_contacts)
    real(dp), intent(out) :: mat(pm_max_shapes, pm_max_shapes, pm_max_pieces)

! Local variables
    real(dp) :: bary(3), vals(pm_max_shapes)
    integer :: abc(3, pm_max_shapes), ia, j, st

    call pm_shape_nodes(p, abc, st)
    do ia = 1, n
      do j = 1, m
        bary = matmul(lam(:, sub(:, ia)), real(abc(:, j), dp)/p)
        call pm_shape_eval(p, bary, vals, st)
        mat(1:m, j, ia) = vals(1:m)
      end do
    end do

! Finished
    return
  end subroutine shape_matrix


!=========================================================================================
! z = z + mt w ms^T, first m shapes.

  pure subroutine add_mapped(m, mt, w, ms, z)
    implicit none

! Parameters
    integer, value :: m
    real(dp), intent(in) :: mt(:, :), ms(:, :)
    complex(dp), intent(in) :: w(:, :)
    complex(dp), intent(inout) :: z(:, :)

! Local variables
    complex(dp) :: t(pm_max_shapes, pm_max_shapes)
    integer :: i, j

    do j = 1, m
      do i = 1, m
        t(i, j) = sum(w(i, 1:m)*ms(j, 1:m))
      end do
    end do
    do j = 1, m
      do i = 1, m
        z(i, j) = z(i, j) + sum(mt(i, 1:m)*t(1:m, j))
      end do
    end do

! Finished
    return
  end subroutine add_mapped


!=========================================================================================
! Parent edge l (opposite vertex l) holding both points l1, l2, else 0.

  pure integer function parent_edge(l1, l2)
    implicit none

! Parameters
    real(dp), intent(in) :: l1(3), l2(3)

    parent_edge = findloc(l1.le.0 .and. l2.le.0, .true., 1)

! Finished
    return
  end function parent_edge


!=========================================================================================
! Near, remainder, point order at |k| diam kd: opts%order if positive (not the
! remainder), else the frozen table.

  pure integer function route_order(opts, route, kd)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: opts
    integer, value :: route
    real(dp), value :: kd

! Local variables
    integer :: band

    route_order = opts%order
    if (opts%order.gt.0 .and. route.ne.route_rem) return
    band = count(kd.gt.frz_kd) + 1
    select case (route)
    case (route_near)
      route_order = frz_near
    case (route_rem)
      route_order = frz_rem(band)
    case default
      route_order = frz_point
    end select

! Finished
    return
  end function route_order


!=========================================================================================
! Far degree at |k| diam kd, distance ratio r: opts%order if positive, else frz_far.

  pure integer function far_degree(opts, kd, r)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: opts
    real(dp), value :: kd, r

    far_degree = opts%order
    if (opts%order.gt.0) return
    far_degree = frz_far(count(kd.gt.frz_kd) + 1, count(r.ge.frz_r) + 1)

! Finished
    return
  end function far_degree


!=========================================================================================
! Touching order of pt, ps (shared vertices exactly equal): opts%order if positive; else
! frz_self, or frz_edge, frz_vertex unless the wedge angle is below frz_angle
! (frz_narrow).  Common edge: face angle (180 flat).  Common vertex: least angle between
! edge rays, between ray and its projection on the other plane (if inside the other
! cone), 0 if the planes' line enters both cones.

  pure integer function touch_order(opts, pt, ps)
    implicit none

! Parameters
    type(pm_opts), intent(in) :: opts
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)

! Local variables
    real(dp) :: r(3, 2, 2), nrm(3, 2), e(3), x(3), y(3), t(3), a
    integer :: i, j, l, m, s, ij(2, 3)

    touch_order = opts%order
    if (opts%order.gt.0) return
    l = 0
    do i = 1, 3
      do j = 1, 3
        if (dist2(pt(:, i), ps(:, j)).le.0.0_dp) then
          l = l + 1
          ij(:, l) = [i, j]
        end if
      end do
    end do
    touch_order = frz_self
    if (l.ge.3) return
    a = huge(a)
    if (l.eq.2) then
      touch_order = frz_edge
      e = pt(:, ij(1, 2)) - pt(:, ij(1, 1))
      x = pt(:, 6 - ij(1, 1) - ij(1, 2)) - pt(:, ij(1, 1))
      y = ps(:, 6 - ij(2, 1) - ij(2, 2)) - pt(:, ij(1, 1))
      a = ang(x - dot_product(x, e)/dot_product(e, e)*e, &
           y - dot_product(y, e)/dot_product(e, e)*e)
    else
      touch_order = frz_vertex
      do m = 1, 2
        r(:, m, 1) = pt(:, mod(ij(1, 1) + m - 1, 3) + 1) - pt(:, ij(1, 1))
        r(:, m, 2) = ps(:, mod(ij(2, 1) + m - 1, 3) + 1) - ps(:, ij(2, 1))
      end do
      nrm(:, 1) = cross3(r(:, 1, 1), r(:, 2, 1))
      nrm(:, 2) = cross3(r(:, 1, 2), r(:, 2, 2))
      do s = 1, 2
        do i = 1, 2
          a = min(a, ang(r(:, i, 1), r(:, s, 2)))
          x = nrm(:, 3 - s)
          t = r(:, i, s) - dot_product(r(:, i, s), x)/dot_product(x, x)*x
          if (cone(t, r(:, :, 3 - s))) a = min(a, ang(r(:, i, s), t))
        end do
      end do
      t = cross3(nrm(:, 1), nrm(:, 2))
      if (dot_product(t, t).gt.1.0e-24_dp*dot_product(nrm(:, 1), nrm(:, 1))* &
           dot_product(nrm(:, 2), nrm(:, 2))) then
        if (cone(t, r(:, :, 1)) .and. cone(t, r(:, :, 2)) .or. &
             cone(-t, r(:, :, 1)) .and. cone(-t, r(:, :, 2))) a = 0
      end if
    end if
    if (a.lt.frz_angle) touch_order = frz_narrow

! Finished
    return

  contains

    ! Degrees between u, v.
    pure real(dp) function ang(u, v)
      real(dp), intent(in) :: u(3), v(3)

      ang = acos(max(-1.0_dp, min(1.0_dp, dot_product(u, v)/norm2(u)/norm2(v))))*deg_rad
    end function ang

    ! True if v in cone of rays w (both coefficients >= 0).
    pure logical function cone(v, w)
      real(dp), intent(in) :: v(3), w(3, 2)

      cone = dot_product(w(:, 2), w(:, 2))*dot_product(w(:, 1), v) - &
           dot_product(w(:, 1), w(:, 2))*dot_product(w(:, 2), v).ge.0.0_dp .and. &
           dot_product(w(:, 1), w(:, 1))*dot_product(w(:, 2), v) - &
           dot_product(w(:, 1), w(:, 2))*dot_product(w(:, 1), v).ge.0.0_dp
    end function cone
  end function touch_order


!=========================================================================================
! B_ij = int_{edge l of T} N_i int_T' g N_j (T = pt, T' = ps): touching if an end is a
! T' vertex; near if distance/diameter < far_ratio; else far.

  pure subroutine edge_block(pt, l, ps, p, k, opts, b)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    integer, value :: l, p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: b(:, :)

! Local variables
    real(dp) :: ea(3), eb(3), dm, kd, r
    integer :: j
    logical :: touch

    ea = pt(:, mod(l, 3) + 1)
    eb = pt(:, mod(l + 1, 3) + 1)
    touch = .false.
    do j = 1, 3
      touch = touch .or. sum(abs(ea - ps(:, j))).le.0.0_dp .or. &
           sum(abs(eb - ps(:, j))).le.0.0_dp
    end do
    dm = max(tri_diam(pt), tri_diam(ps))
    kd = abs(k)*dm
    if (touch) then
      call pm_touch_edge(pt, l, ps, p, k, touch_order(opts, pt, ps), b)
      return
    end if
    r = seg_tri_dist(ea, eb, ps)/dm
    if (r.lt.far_ratio) then
      call pm_near_edge(pt, l, ps, p, k, route_order(opts, route_near, kd), &
           route_order(opts, route_rem, kd), b)
    else
      call pm_far_edge(pt, l, ps, p, k, far_degree(opts, kd, 0.0_dp), b)
    end if

! Finished
    return
  end subroutine edge_block


!=========================================================================================
! S_j = int_T' g N_j, S'_j = int_T' dg/dn' N_j, grad S_j (T' = ps0) at pts(:, i).

  pure subroutine pm_mom_point(ps0, p, k, pts, opts, s, sp, gs, status)
    implicit none

! Parameters
    real(dp), intent(in) :: ps0(3, 3), pts(:, :)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: s(:, :), sp(:, :), gs(:, :, :)
    integer, intent(out) :: status

! Local variables
    real(dp) :: o(3), ps(3, 3), dm
    integer :: ip, i, m, n, np

    call source_check(ps0, p, k, opts, dm, status)
    if (status.ne.pm_status_ok) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(pts))) return
    m = (p + 1)*(p + 2)/2
    np = size(pts, 2)
    n = route_order(opts, route_point, 0.0_dp)
    o = ps0(:, 1)
    do i = 1, 3
      ps(:, i) = ps0(:, i) - o
    end do
    do ip = 1, np
      call pm_point_eval(pts(:, ip) - o, ps, p, k, n, max(maxval(abs(ps0)), &
           maxval(abs(pts(:, ip)))), s(:, ip), sp(:, ip), gs(:, :, ip))
    end do
    status = pm_status_ok
    if (.not.(finite_block(s(1:m, 1:np)) .and. finite_block(sp(1:m, 1:np)) .and. &
         finite_block(gs(1, 1:m, 1:np)) .and. finite_block(gs(2, 1:m, 1:np)) .and. &
         finite_block(gs(3, 1:m, 1:np)))) status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_mom_point


!=========================================================================================
! P_j(d) = int_T' N_j exp(ik d.y) (T' = ps), unit d = dirs(:, i), collapsed rule of
! order pm_pw_order (or opts%order).

  pure subroutine pm_mom_pw(ps, p, k, dirs, opts, pmom, status)
    implicit none

! Parameters
    real(dp), intent(in) :: ps(3, 3), dirs(:, :)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(out) :: pmom(:, :)
    integer, intent(out) :: status

! Local variables
    real(dp) :: dm
    integer :: m, n

    call source_check(ps, p, k, opts, dm, status)
    if (status.ne.pm_status_ok) return
    status = pm_err_nonfinite_input
    if (.not.all(ieee_is_finite(dirs))) return
    status = pm_err_invalid_argument
    if (.not.all(abs(norm2(dirs, dim=1) - 1.0_dp).le.1.0e-9_dp)) return
    n = merge(opts%order, pm_pw_order(abs(k)*dm), opts%order.gt.0)
    if (n.gt.pm_gauss_max_n) return
    m = (p + 1)*(p + 2)/2
    call pm_pw_eval(ps, p, k, dirs, n, pmom)
    status = pm_status_ok
    if (.not.finite_block(pmom(1:m, 1:size(dirs, 2)))) status = pm_err_nonfinite_input

! Finished
    return
  end subroutine pm_mom_pw


!=========================================================================================
! Input status of one triangle ps: 1 <= p <= 3, valid options, finite k, |k| dm <=
! max_kdiam; dm its diameter.

  pure subroutine source_check(ps, p, k, opts, dm, status)
    implicit none

! Parameters
    real(dp), intent(in) :: ps(3, 3)
    integer, value :: p
    complex(dp), value :: k
    type(pm_opts), intent(in) :: opts
    real(dp), intent(out) :: dm
    integer, intent(out) :: status

! Local variables
    real(dp) :: cond

    dm = 0
    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. .not.opts_ok(opts)) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    call tri_check(ps, dm, cond, status)
    if (status.ne.pm_status_ok) return
    if (abs(k)*dm.gt.max_kdiam) status = pm_err_invalid_argument

! Finished
    return
  end subroutine source_check

end module pm_moments
