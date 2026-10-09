! Tested operator blocks L, nL, K, nK as contractions of the moment matrices with nodal
! basis tables fk = f(p_j), df = div f(p_j), dnxf = div(n x f)(p_j).
! K^(+/-) = zk -/+ i4/2 with i4 = int_T g_a.(n' x f_b), nonzero only for T = T'.

module pm_compose
! Constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument, pm_err_nonfinite_input, &
       pm_err_tolerance_not_met
! Interfaces
  use pm_shapes, only: pm_shape_eval, pm_max_shapes
  use pm_quadrature, only: pm_tri_dunavant
  use pm_geom, only: cross3
  use pm_contact, only: pm_max_contacts, pm_max_pieces, pm_overlap, pm_overlap_pieces
  use pm_moments, only: pm_opts, pm_pair, pm_edge_ladder, pm_classify, pm_pair_moments, &
       pm_edge_more, pm_kind_far, pm_kind_overlap, pm_kind_contact, opts_ok, pm_mom_a, &
       pm_mom_b, pm_mom_c, pm_mom_d

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: pm_max_bf
  public :: pm_family
  public :: pm_family_rwg
  public :: pm_family_tables
  public :: pm_tangential
  public :: pm_far_pair
  public :: pm_tested_pair
  public :: pm_tested_far

! Constant definitions
  integer, parameter :: pm_op_l = 1
  integer, parameter :: pm_op_nl = 2
  integer, parameter :: pm_op_k = 4
  integer, parameter :: pm_op_nk = 8
  integer, parameter :: pm_max_bf = 20
  integer, parameter :: ms = pm_max_shapes

! Type definitions
! Family of order p: nbf functions by their nodal tables, with the unit normal n, the
! diameter dm, the vertex sum csum and the radius rad of its triangle, which the classifier
! takes instead of recomputing them for every pair of a tile; a caller that builds its own
! tables sets n and checks them against it (pm_tangential).  A built-in family (rwg) also
! keeps f_i = w_i (x - v_i) by its weights w and vertices vc about the centroid (turned by
! n x for n x RWG), and div whether div f_i = 2 w_i.
  type pm_family
    integer :: p = 0, nbf = 0
    real(dp) :: n(3), dm, cond, csum(3), rad
    real(dp) :: fk(3, ms, pm_max_bf), df(ms, pm_max_bf), dnxf(ms, pm_max_bf)
    real(dp) :: w(3), vc(3, 3)
    logical :: rwg = .false., div = .false.
  end type pm_family

! A far pair that pm_tested_pair leaves to pm_mom_far (deg > 0): the rule degree, rate,
! distance ratio, conditioning, larger diameter and sphere-gap flag of pm_classify and the
! triangles in the frame of the source.
  type pm_far_pair
    integer :: deg = 0
    real(dp) :: rate, r, cond, dm, pt(3, 3), ps(3, 3)
    logical :: gap
  end type pm_far_pair

contains

!=========================================================================================
! Half-RWG functions f_i = l_i/(2A) (r - p_i) of triangle pv, l_i the length of the edge
! opposite p_i, div f_i = l_i/A; rotated: g_i = n x f_i, div g_i = 0,
! div(n x g_i) = -l_i/A.  Tangential to pv by construction, whose normal it returns.

  pure subroutine pm_family_rwg(pv, rotated, fam)
    implicit none

! Parameters
    real(dp), intent(in) :: pv(3, 3)
    logical, value :: rotated
    type(pm_family), intent(out) :: fam

! Local variables
    real(dp) :: w(3), n(3), c(3), a2
    integer :: i, j

    n = cross3(pv(:, 2) - pv(:, 1), pv(:, 3) - pv(:, 1))
    a2 = norm2(n)
    w = [norm2(pv(:, 3) - pv(:, 2)), norm2(pv(:, 1) - pv(:, 3)), &
         norm2(pv(:, 2) - pv(:, 1))]/a2
    n = n/a2
    fam%p = 1
    fam%nbf = 3
    fam%n = n
    fam%rwg = .true.
    fam%div = .not.rotated
    fam%w = w
    c = (pv(:, 1) + pv(:, 2) + pv(:, 3))/3
    do i = 1, 3
      fam%vc(:, i) = pv(:, i) - c
      if (rotated) fam%vc(:, i) = cross3(n, fam%vc(:, i))
    end do
    fam%df(1:3, 1:3) = 0
    fam%dnxf(1:3, 1:3) = 0
    do i = 1, 3
      do j = 1, 3
        fam%fk(:, j, i) = w(i)*(pv(:, j) - pv(:, i))
        if (rotated) fam%fk(:, j, i) = cross3(n, fam%fk(:, j, i))
      end do
      if (rotated) then
        fam%dnxf(1:3, i) = -2*w(i)
      else
        fam%df(1:3, i) = 2*w(i)
      end if
    end do

! Finished
    return
  end subroutine pm_family_rwg


!=========================================================================================
! Family of nbf functions of order p from the caller tables fk(3, m, nbf), df(m, nbf) and
! dnxf(m, nbf) at the m = (p + 1)(p + 2)/2 nodes.

  pure subroutine pm_family_tables(p, nbf, fk, df, dnxf, fam, status)
    implicit none

! Parameters
    integer, value :: p, nbf
    real(dp), intent(in) :: fk(:, :, :), df(:, :), dnxf(:, :)
    type(pm_family), intent(out) :: fam
    integer, intent(out) :: status

! Local variables
    integer :: m

    status = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. nbf.lt.1 .or. nbf.gt.pm_max_bf) return
    m = (p + 1)*(p + 2)/2
    status = pm_err_nonfinite_input
    if (.not.(all(ieee_is_finite(fk(:, 1:m, 1:nbf))) .and. &
         all(ieee_is_finite(df(1:m, 1:nbf))) .and. &
         all(ieee_is_finite(dnxf(1:m, 1:nbf))))) return
    fam%p = p
    fam%nbf = nbf
    fam%fk(:, 1:m, 1:nbf) = fk(:, 1:m, 1:nbf)
    fam%df(1:m, 1:nbf) = df(1:m, 1:nbf)
    fam%dnxf(1:m, 1:nbf) = dnxf(1:m, 1:nbf)
    status = pm_status_ok

! Finished
    return
  end subroutine pm_family_tables


!=========================================================================================
! Blocks zl, znl, zk, znk and identity terms i4k, i4nk (ft%nbf, fs%nbf) of the family ft
! on pt tested against the family fs on ps, for the operators in ops (a sum of pm_op_*);
! the triangles are those of the families, which carry their normals and diameters, and b
! is the tolerance term of the degree model (pm_far_b).
! With far present, a pair that pm_classify finds far is checked and returned in far for
! pm_mom_far and pm_tested_far (far%deg > 0) instead of being evaluated.

  pure subroutine pm_tested_pair(pt, ps, k, ft, fs, ops, opts, b, zl, znl, zk, znk, i4k, &
       i4nk, est, status, far)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    complex(dp), value :: k
    type(pm_family), intent(in) :: ft, fs
    integer, value :: ops
    type(pm_opts), intent(in) :: opts
    real(dp), value :: b
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)
    real(dp), intent(inout) :: i4k(:, :), i4nk(:, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status
    type(pm_far_pair), intent(out), optional :: far

! Local variables
    type(pm_pair) :: pc
    real(dp) :: ka

    est = -1.0_dp
    status = pm_err_invalid_argument
    if (ft%p.lt.1 .or. ft%p.ne.fs%p .or. ops.lt.1 .or. ops.gt.15 .or. &
         .not.opts_ok(opts)) return
    status = pm_err_nonfinite_input
    if (.not.(ieee_is_finite(real(k)) .and. ieee_is_finite(aimag(k)))) return
    status = pm_err_invalid_argument
    ka = abs(k)
    if (iand(ops, pm_op_l + pm_op_nl).ne.0 .and. .not.(ka.gt.0.0_dp)) return
    call pm_classify(pt, ps, max(ft%dm, fs%dm), max(ft%cond, fs%cond), ft%p, ka, b, &
         opts, ft%csum, fs%csum, ft%rad, fs%rad, pc, status)
    if (status.ne.pm_status_ok) return
    if (present(far) .and. pc%kind.eq.pm_kind_far) then
      far = pm_far_pair(pc%deg, pc%rate, pc%r, pc%cond, pc%dm, pc%pt, pc%ps, pc%gap)
      return
    end if
    call tested_direct(pc, k, ft, fs, ops, opts, zl, znl, zk, znk, i4k, i4nk, est, &
         status)

! Finished
    return
  end subroutine pm_tested_pair


!=========================================================================================
! The blocks of pm_tested_pair for the classified pair pc evaluated in place.  Its work
! arrays are why the pairs deferred to the far batch leave pm_tested_pair before this
! call.

  pure subroutine tested_direct(pc, k, ft, fs, ops, opts, zl, znl, zk, znk, i4k, i4nk, &
       est, status)
    implicit none

! Parameters
    type(pm_pair), intent(in) :: pc
    complex(dp), value :: k
    type(pm_family), intent(in) :: ft, fs
    integer, value :: ops
    type(pm_opts), intent(in) :: opts
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)
    real(dp), intent(inout) :: i4k(:, :), i4nk(:, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: status

! Local variables
    complex(dp) :: a(ms, ms), b(ms, ms, 3), c(ms, ms), d(ms, ms, 3)
    complex(dp) :: b0(ms, ms, 3), d0(ms, ms, 3), z0(pm_max_bf, pm_max_bf)
    complex(dp) :: bl(ms, ms, 3), dl(ms, ms, 3)
    real(dp) :: gn(3, ms, pm_max_bf), w(3, ms, pm_max_bf), mgl(3, ms, pm_max_bf)
    real(dp) :: mwl(3, ms, pm_max_bf), ngp(ms, pm_max_bf), ngr(ms, pm_max_bf)
    real(dp) :: nt(3), ns(3), mhat(3, 3), e, e1, e2, sk, amp, fnt(ms), fns(ms)
    real(dp) :: qt(3, 3), qs(3, 3)
    type(pm_opts) :: o2
    type(pm_edge_ladder) :: lad(6)
    integer :: m, nbt, nbs, parts, i, j, l, pass
    logical :: coin, over, anydw, wk, pieces

    m = (ft%p + 1)*(ft%p + 2)/2
    nbt = ft%nbf
    nbs = fs%nbf
    nt = ft%n
    ns = fs%n
    qt = pc%pt
    qs = pc%ps
    coin = pc%nsh.eq.3 .and. iand(ops, pm_op_k + pm_op_nk).ne.0
    over = .not.coin .and. iand(ops, pm_op_k + pm_op_nk).ne.0 .and. &
         pc%kind.eq.pm_kind_overlap
    pieces = pc%kind.eq.pm_kind_overlap .or. pc%kind.eq.pm_kind_contact

    ! Tested side: gn = n x g, mg_l = gn.mhat_l (unit edge normals mhat_l), n'.g, n'.gn.
    do l = 1, 3
      mhat(:, l) = cross3(qt(:, mod(l + 1, 3) + 1) - qt(:, mod(l, 3) + 1), nt)
      mhat(:, l) = mhat(:, l)/norm2(mhat(:, l))
    end do
    do i = 1, nbt
      do j = 1, m
        gn(:, j, i) = cross3(nt, ft%fk(:, j, i))
        mgl(:, j, i) = mhat(1, :)*gn(1, j, i) + mhat(2, :)*gn(2, j, i) + &
             mhat(3, :)*gn(3, j, i)
        ngp(j, i) = dot_product(ns, ft%fk(:, j, i))
        ngr(j, i) = dot_product(ns, gn(:, j, i))
      end do
    end do

    ! Source side: w = n' x f and mw_l = w.mhat'_l.
    anydw = any(abs(fs%dnxf(1:m, 1:nbs)).gt.0.0_dp)
    do l = 1, 3
      mhat(:, l) = cross3(qs(:, mod(l + 1, 3) + 1) - qs(:, mod(l, 3) + 1), ns)
      mhat(:, l) = mhat(:, l)/norm2(mhat(:, l))
    end do
    do i = 1, nbs
      do j = 1, m
        w(:, j, i) = cross3(ns, fs%fk(:, j, i))
        mwl(:, j, i) = mhat(1, :)*w(1, j, i) + mhat(2, :)*w(2, j, i) + &
             mhat(3, :)*w(3, j, i)
      end do
    end do

    ! A for L and nL, B for nL; K and nK need C, D and A (for the scale of the block, and
    ! for its own term when div w is nonzero), except for T = T' where only the identity
    ! term remains, and for coplanar overlapping triangles, whose C, D vanish and whose
    ! identity term runs over the overlap.
    wk = iand(ops, pm_op_k + pm_op_nk).ne.0 .and. .not.coin
    parts = 0
    if (iand(ops, pm_op_l + pm_op_nl).ne.0 .or. (wk .and. (anydw .or. .not.over))) &
         parts = pm_mom_a
    if (iand(ops, pm_op_nl).ne.0) parts = ior(parts, pm_mom_b)
    if (wk .and. .not.over) parts = ior(parts, pm_mom_c + pm_mom_d)
    if (over) then
      c(1:m, 1:m) = 0
      d(1:m, 1:m, :) = 0
      d0(1:m, 1:m, :) = 0
    end if
    if (iand(ops, pm_op_k).ne.0) then
      zk(1:nbt, 1:nbs) = 0
      i4k(1:nbt, 1:nbs) = 0
      if (coin) call identity(qt, qs, ft%p, m, nbt, nbs, ft%fk, fs, ns, i4k)
      if (over) call overlap_identity(qt, qs, ft%p, m, nbt, nbs, ft%fk, fs, ns, &
           opts%snap, i4k)
    end if
    if (iand(ops, pm_op_nk).ne.0) then
      znk(1:nbt, 1:nbs) = 0
      i4nk(1:nbt, 1:nbs) = 0
      if (coin) call identity(qt, qs, ft%p, m, nbt, nbs, gn, fs, ns, i4nk)
      if (over) call overlap_identity(qt, qs, ft%p, m, nbt, nbs, gn, fs, ns, &
           opts%snap, i4nk)
    end if
    est = merge(-1.0_dp, 0.0_dp, opts%fixed_order.gt.0)
    status = pm_status_ok
    if (parts.eq.0) return

    ! The composed nL, K and nK sum edge terms that cancel by the aspect ratio of a thin
    ! triangle, so the change of a block between the two rungs of the edge ladders is its
    ! estimate; when it exceeds tol the edge ladders are taken further, to tol over the
    ! amplification of the change of an edge, so that every ladder climbs enough (the
    ! pieces of a pair in contact are taken again at that tolerance).  A null K (a
    ! coplanar pair) is judged at the scale of A, as C.
    o2 = opts
    sk = 0
    e1 = 0
    e = 0
    do pass = 1, 2
      if (pass.eq.1) then
        call pm_pair_moments(pc, ft%p, k, parts, opts, a, b, c, d, e1, status, lad=lad)
      else if (pieces) then
        call pm_pair_moments(pc, ft%p, k, iand(parts, pm_mom_b + pm_mom_d), o2, a, b, c, &
             d, e, status, lad=lad)
      else
        call pm_edge_more(pc, ft%p, k, o2, lad)
      end if
      if (status.ne.pm_status_ok .and. status.ne.pm_err_tolerance_not_met) return
      do l = 1, 3
        if (iand(parts, pm_mom_b).ne.0) then
          b(1:m, 1:m, l) = lad(l)%b(1:m, 1:m)
          b0(1:m, 1:m, l) = lad(l)%b0(1:m, 1:m)
        end if
        if (iand(parts, pm_mom_d).ne.0) then
          d(1:m, 1:m, l) = transpose(lad(l + 3)%b(1:m, 1:m))
          d0(1:m, 1:m, l) = transpose(lad(l + 3)%b0(1:m, 1:m))
        end if
      end do
      if (pass.eq.1) then
        est = e1
        if (iand(ops, pm_op_l).ne.0) then
          call compose_l(m, nbt, nbs, k, ft%fk, ft%df, .false., mgl, fs, a, b, zl)
        end if
        if (wk .and. .not.over) then
          do i = 1, m
            fnt(i) = sum(norm2(ft%fk(:, i, 1:nbt), 1))
            fns(i) = sum(norm2(fs%fk(:, i, 1:nbs), 1))
          end do
          do j = 1, m
            sk = sk + sum(abs(a(1:m, j))*fnt(1:m))*fns(j)
          end do
          sk = 1.0e-3_dp*sk/max(ft%dm, fs%dm)
        end if
      end if
      if (iand(ops, pm_op_nl).ne.0) then
        call compose_l(m, nbt, nbs, k, gn, ft%dnxf, .true., mgl, fs, a, b, znl)
      end if
      if (iand(ops, pm_op_k).ne.0 .and. wk) then
        call compose_k(m, nbt, nbs, ft%fk, ngp, fs, anydw, w, mwl, a, c, d, zk)
      end if
      if (iand(ops, pm_op_nk).ne.0 .and. wk) then
        call compose_k(m, nbt, nbs, gn, ngr, fs, anydw, w, mwl, a, c, d, znk)
      end if
      if (opts%fixed_order.ne.0 .or. iand(parts, pm_mom_b + pm_mom_d).eq.0) exit
      ! The change of a block from the blocks b0, d0 of all edges at once, and the
      ! largest amplification of the change of one edge, which sets the tolerance of the
      ! second pass.
      e2 = 0
      amp = 1
      do l = 0, 3
        e = 0
        if (iand(ops, pm_op_nl).ne.0) then
          bl(1:m, 1:m, :) = b(1:m, 1:m, :)
          bl(1:m, 1:m, max(l, 1):max(l, 3)) = b0(1:m, 1:m, max(l, 1):max(l, 3))
          call compose_l(m, nbt, nbs, k, gn, ft%dnxf, .true., mgl, fs, a, bl, z0)
          e = change(znl, z0, 0.0_dp)
          if (l.gt.0) amp = max(amp, e/max(layer(b, b0, l), tiny(1.0_dp)))
        end if
        if (wk) then
          dl(1:m, 1:m, :) = d(1:m, 1:m, :)
          dl(1:m, 1:m, max(l, 1):max(l, 3)) = d0(1:m, 1:m, max(l, 1):max(l, 3))
          if (iand(ops, pm_op_k).ne.0) then
            call compose_k(m, nbt, nbs, ft%fk, ngp, fs, anydw, w, mwl, a, c, dl, z0)
            e = max(e, change(zk, z0, sk))
          end if
          if (iand(ops, pm_op_nk).ne.0) then
            call compose_k(m, nbt, nbs, gn, ngr, fs, anydw, w, mwl, a, c, dl, z0)
            e = max(e, change(znk, z0, sk))
          end if
          if (l.gt.0) amp = max(amp, e/max(layer(d, d0, l), tiny(1.0_dp)))
        end if
        if (l.eq.0) e2 = e
      end do
      est = max(e1, e2)
      if (e2.le.opts%tol .or. e1.gt.opts%tol) exit
      o2%tol = max(0.3_dp*opts%tol/amp, 1.0e-16_dp)
    end do
    status = pm_status_ok
    if (est.gt.opts%tol) status = pm_err_tolerance_not_met

! Finished
    return

  contains

!=========================================================================================
! Relative change of the block z against z0 on its leading nbt x nbs entries, at least
! at the scale s.

    pure real(dp) function change(z, z0, s)
      implicit none

! Parameters
      complex(dp), intent(in) :: z(:, :), z0(:, :)
      real(dp), value :: s

      change = sum(abs(z(1:nbt, 1:nbs) - z0(1:nbt, 1:nbs)))/ &
           max(sum(abs(z(1:nbt, 1:nbs))), s, tiny(1.0_dp))
      if (.not.ieee_is_finite(change)) change = huge(1.0_dp)

! Finished
      return
    end function change


!=========================================================================================
! Relative change of edge l of the moments x against x0.

    pure real(dp) function layer(x, x0, l)
      implicit none

! Parameters
      complex(dp), intent(in) :: x(:, :, :), x0(:, :, :)
      integer, value :: l

      layer = sum(abs(x(1:m, 1:m, l) - x0(1:m, 1:m, l)))/ &
           max(sum(abs(x(1:m, 1:m, l))), tiny(1.0_dp))

! Finished
      return
    end function layer
  end subroutine tested_direct


!=========================================================================================
! The blocks of pm_tested_pair for a far pair from its moments a and g (pm_mom_pair with
! g, pm_mom_far); the identity terms vanish.

  pure subroutine pm_tested_far(k, ft, fs, ops, a, g, zl, znl, zk, znk, i4k, i4nk)
    implicit none

! Parameters
    complex(dp), value :: k
    type(pm_family), intent(in) :: ft, fs
    integer, value :: ops
    complex(dp), intent(in) :: a(:, :), g(:, :, :)
    complex(dp), intent(inout) :: zl(:, :), znl(:, :), zk(:, :), znk(:, :)
    real(dp), intent(inout) :: i4k(:, :), i4nk(:, :)

! Local variables
    real(dp) :: gn(3, ms, pm_max_bf)
    integer :: m, nbt, nbs, i, j

    m = (ft%p + 1)*(ft%p + 2)/2
    nbt = ft%nbf
    nbs = fs%nbf
    do i = 1, merge(nbt, 0, iand(ops, pm_op_nl + pm_op_nk).ne.0)
      do j = 1, m
        gn(:, j, i) = cross3(ft%n, ft%fk(:, j, i))
      end do
    end do
    if (iand(ops, pm_op_l).ne.0 .and. ft%rwg .and. fs%rwg) then
      call compose_rwg(k, ft, fs, a, zl)
    else if (iand(ops, pm_op_l).ne.0) then
      call compose_l(m, nbt, nbs, k, ft%fk, ft%df, .false., gn, fs, a, g, zl)
    end if
    if (iand(ops, pm_op_nl).ne.0) call compose_lg(m, nbt, nbs, k, gn, fs, a, g, znl)
    if (iand(ops, pm_op_k).ne.0) then
      i4k(1:nbt, 1:nbs) = 0
      call compose_kg(m, nbt, nbs, ft%fk, fs, g, zk)
    end if
    if (iand(ops, pm_op_nk).ne.0) then
      i4nk(1:nbt, 1:nbs) = 0
      call compose_kg(m, nbt, nbs, gn, fs, g, znk)
    end if

! Finished
    return
  end subroutine pm_tested_far


!=========================================================================================
! L of two built-in families, f_m = w_m (x - v_m) on T and f'_n = w'_n (y - v'_n) on T',
! from the order-1 moments a: with x - v_m = sum_i N_i (vc_i - vc_m) and G_ij = vc_i.vc'_j,
! z_mn = -ik w_m w'_n (P - T_n - U_m + G_mn S - 4 delta S/k^2), S = sum_ij A_ij,
! P = sum_ij A_ij G_ij, T_n = sum_ij A_ij G_in, U_m = sum_ij A_ij G_mj; delta = 1 when
! both families have div f = 2 w, else 0.

  pure subroutine compose_rwg(k, ft, fs, a, z)
    implicit none

! Parameters
    complex(dp), value :: k
    type(pm_family), intent(in) :: ft, fs
    complex(dp), intent(in) :: a(:, :)
    complex(dp), intent(inout) :: z(:, :)

! Local variables
    real(dp) :: gm(3, 3)
    complex(dp) :: rs(3), cs(3), tn(3), um(3), s, q, ik
    integer :: i, j

    ik = -(0.0_dp, 1.0_dp)*k
    do j = 1, 3
      do i = 1, 3
        gm(i, j) = ft%vc(1, i)*fs%vc(1, j) + ft%vc(2, i)*fs%vc(2, j) + &
             ft%vc(3, i)*fs%vc(3, j)
      end do
    end do
    q = 0
    do j = 1, 3
      rs(j) = a(j, 1) + a(j, 2) + a(j, 3)
      cs(j) = a(1, j) + a(2, j) + a(3, j)
      q = q + a(1, j)*gm(1, j) + a(2, j)*gm(2, j) + a(3, j)*gm(3, j)
    end do
    s = cs(1) + cs(2) + cs(3)
    if (ft%div .and. fs%div) q = q - 4*s/k**2
    do i = 1, 3
      tn(i) = rs(1)*gm(1, i) + rs(2)*gm(2, i) + rs(3)*gm(3, i)
      um(i) = cs(1)*gm(i, 1) + cs(2)*gm(i, 2) + cs(3)*gm(i, 3)
    end do
    do j = 1, 3
      do i = 1, 3
        z(i, j) = ik*((ft%w(i)*fs%w(j))*(q - tn(j) - um(i) + gm(i, j)*s))
      end do
    end do

! Finished
    return
  end subroutine compose_rwg


!=========================================================================================
! z = -ik [sum_c [g_c] A [f_c]^T + (-[dg] A [df]^T + line: sum_l [mg_l] B_l [df]^T)/k^2]
! for the tested tables gk, dg, mgl and the source family fs, through the core compiled for
! the shape count of the order.

  pure subroutine compose_l(m, nbt, nbs, k, gk, dg, line, mgl, fs, a, b, z)
    implicit none

! Parameters
    integer, value :: m, nbt, nbs
    complex(dp), value :: k
    real(dp), intent(in) :: gk(:, :, :), dg(:, :), mgl(:, :, :)
    logical, value :: line
    type(pm_family), intent(in) :: fs
    complex(dp), intent(in) :: a(:, :), b(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

    select case (m)
    case (3)
      call compose_l3(nbt, nbs, k, gk, dg, line, mgl, fs, a, b, z)
    case (6)
      call compose_l6(nbt, nbs, k, gk, dg, line, mgl, fs, a, b, z)
    case default
      call compose_l10(nbt, nbs, k, gk, dg, line, mgl, fs, a, b, z)
    end select

! Finished
    return
  end subroutine compose_l


!=========================================================================================
! compose_l for the 3 shapes of order 1.

  pure subroutine compose_l3(nbt, nbs, k, gk, dg, line, mgl, fs, a, b, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 3

    include 'pm_compose_l.inc'
  end subroutine compose_l3


!=========================================================================================
! compose_l for the 6 shapes of order 2.

  pure subroutine compose_l6(nbt, nbs, k, gk, dg, line, mgl, fs, a, b, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 6

    include 'pm_compose_l.inc'
  end subroutine compose_l6


!=========================================================================================
! compose_l for the 10 shapes of order 3.

  pure subroutine compose_l10(nbt, nbs, k, gk, dg, line, mgl, fs, a, b, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 10

    include 'pm_compose_l.inc'
  end subroutine compose_l10


!=========================================================================================
! z = -sum_c [g_c] C [w_c]^T + sum_l [ng] D_l [mw_l]^T - [ng] A [dw]^T with w = n' x f and
! dw = div w; the last term only when anydw, through the core compiled for the shape count.

  pure subroutine compose_k(m, nbt, nbs, gk, ng, fs, anydw, w, mwl, a, c, d, z)
    implicit none

! Parameters
    integer, value :: m, nbt, nbs
    real(dp), intent(in) :: gk(:, :, :), ng(:, :), w(:, :, :), mwl(:, :, :)
    type(pm_family), intent(in) :: fs
    logical, value :: anydw
    complex(dp), intent(in) :: a(:, :), c(:, :), d(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

    select case (m)
    case (3)
      call compose_k3(nbt, nbs, gk, ng, fs, anydw, w, mwl, a, c, d, z)
    case (6)
      call compose_k6(nbt, nbs, gk, ng, fs, anydw, w, mwl, a, c, d, z)
    case default
      call compose_k10(nbt, nbs, gk, ng, fs, anydw, w, mwl, a, c, d, z)
    end select

! Finished
    return
  end subroutine compose_k


!=========================================================================================
! compose_k for the 3 shapes of order 1.

  pure subroutine compose_k3(nbt, nbs, gk, ng, fs, anydw, w, mwl, a, c, d, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 3

    include 'pm_compose_k.inc'
  end subroutine compose_k3


!=========================================================================================
! compose_k for the 6 shapes of order 2.

  pure subroutine compose_k6(nbt, nbs, gk, ng, fs, anydw, w, mwl, a, c, d, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 6

    include 'pm_compose_k.inc'
  end subroutine compose_k6


!=========================================================================================
! compose_k for the 10 shapes of order 3.

  pure subroutine compose_k10(nbt, nbs, gk, ng, fs, anydw, w, mwl, a, c, d, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 10

    include 'pm_compose_k.inc'
  end subroutine compose_k10


!=========================================================================================
! Far pairs: z = -ik sum_ij [A_ij g_i.f_j + (g_i.G_ij) div f_j/k^2] = -ik sum_i g_i.v_i
! with v_i = sum_j [A_ij f_j + G_ij div f_j/k^2], over the source functions.

  pure subroutine compose_lg(m, nbt, nbs, k, gk, fs, a, g, z)
    implicit none

! Parameters
    integer, value :: m, nbt, nbs
    complex(dp), value :: k
    real(dp), intent(in) :: gk(:, :, :)
    type(pm_family), intent(in) :: fs
    complex(dp), intent(in) :: a(:, :), g(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

    select case (m)
    case (3)
      call compose_lg3(nbt, nbs, k, gk, fs, a, g, z)
    case (6)
      call compose_lg6(nbt, nbs, k, gk, fs, a, g, z)
    case default
      call compose_lg10(nbt, nbs, k, gk, fs, a, g, z)
    end select

! Finished
    return
  end subroutine compose_lg


!=========================================================================================
! compose_lg for the 3 shapes of order 1.

  pure subroutine compose_lg3(nbt, nbs, k, gk, fs, a, g, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 3

    include 'pm_compose_lg.inc'
  end subroutine compose_lg3


!=========================================================================================
! compose_lg for the 6 shapes of order 2.

  pure subroutine compose_lg6(nbt, nbs, k, gk, fs, a, g, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 6

    include 'pm_compose_lg.inc'
  end subroutine compose_lg6


!=========================================================================================
! compose_lg for the 10 shapes of order 3.

  pure subroutine compose_lg10(nbt, nbs, k, gk, fs, a, g, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 10

    include 'pm_compose_lg.inc'
  end subroutine compose_lg10


!=========================================================================================
! Far pairs: z = sum_ij G_ij.(f_j x g_i) = sum_i g_i.h_i with h_i = sum_j G_ij x f_j.

  pure subroutine compose_kg(m, nbt, nbs, gk, fs, g, z)
    implicit none

! Parameters
    integer, value :: m, nbt, nbs
    real(dp), intent(in) :: gk(:, :, :)
    type(pm_family), intent(in) :: fs
    complex(dp), intent(in) :: g(:, :, :)
    complex(dp), intent(inout) :: z(:, :)

    select case (m)
    case (3)
      call compose_kg3(nbt, nbs, gk, fs, g, z)
    case (6)
      call compose_kg6(nbt, nbs, gk, fs, g, z)
    case default
      call compose_kg10(nbt, nbs, gk, fs, g, z)
    end select

! Finished
    return
  end subroutine compose_kg


!=========================================================================================
! compose_kg for the 3 shapes of order 1.

  pure subroutine compose_kg3(nbt, nbs, gk, fs, g, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 3

    include 'pm_compose_kg.inc'
  end subroutine compose_kg3


!=========================================================================================
! compose_kg for the 6 shapes of order 2.

  pure subroutine compose_kg6(nbt, nbs, gk, fs, g, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 6

    include 'pm_compose_kg.inc'
  end subroutine compose_kg6


!=========================================================================================
! compose_kg for the 10 shapes of order 3.

  pure subroutine compose_kg10(nbt, nbs, gk, fs, g, z)
    implicit none

! Constant definitions
    integer, parameter :: m = 10

    include 'pm_compose_kg.inc'
  end subroutine compose_kg10


!=========================================================================================
! out(a, b) = int_T g_a.(n' x f_b) for T = T' with any vertex permutation, from the exact
! Gram matrix of the order-p nodal shapes.

  pure subroutine identity(qt, qs, p, m, nbt, nbs, gk, fs, ns, out)
    implicit none

! Parameters
    real(dp), intent(in) :: qt(3, 3), qs(3, 3), gk(:, :, :), ns(3)
    integer, value :: p, m, nbt, nbs
    type(pm_family), intent(in) :: fs
    real(dp), intent(inout) :: out(:, :)

! Local variables
    real(dp) :: bq(3, 16), wq(16), lt(ms), ls(ms), g(ms, ms), nxf(3, ms), a2, mu(3)
    integer :: rd, nq, st, q, i, j, ia, perm(3)

    do j = 1, 3
      perm(j) = findloc([(sum(abs(qs(:, j) - qt(:, i))).le.0.0_dp, i = 1, 3)], .true., &
           dim=1)
    end do
    a2 = norm2(cross3(qt(:, 2) - qt(:, 1), qt(:, 3) - qt(:, 1)))
    call pm_tri_dunavant(2*p, rd, nq, bq, wq, st)
    g = 0
    do q = 1, nq
      mu = bq(perm, q)
      call pm_shape_eval(p, bq(:, q), lt, st)
      call pm_shape_eval(p, mu, ls, st)
      do j = 1, m
        g(1:m, j) = g(1:m, j) + (0.5_dp*a2*wq(q)*ls(j))*lt(1:m)
      end do
    end do
    do j = 1, nbs
      do i = 1, m
        nxf(:, i) = cross3(ns, fs%fk(:, i, j))
      end do
      do ia = 1, nbt
        out(ia, j) = 0
        do q = 1, m
          do i = 1, m
            out(ia, j) = out(ia, j) + g(i, q)*dot_product(gk(:, i, ia), nxf(:, q))
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine identity


!=========================================================================================
! out(a, b) = int_P g_a.(n' x f_b) over the overlap P of the coplanar T, T' with the
! tested tables gk and the source family fs: a piece of the arrangement at a time, by
! the rule of degree 2p (exact for the polynomial bases).

  pure subroutine overlap_identity(qt, qs, p, m, nbt, nbs, gk, fs, ns, tol, out)
    implicit none

! Parameters
    real(dp), intent(in) :: qt(3, 3), qs(3, 3), gk(:, :, :), ns(3)
    integer, value :: p, m, nbt, nbs
    type(pm_family), intent(in) :: fs
    real(dp), value :: tol
    real(dp), intent(inout) :: out(:, :)

! Local variables
    real(dp) :: q(3, 6), lt(3, 3 + pm_max_contacts), ls(3, 3 + pm_max_contacts)
    real(dp) :: bq(3, 16), wq(16), nt(ms), nsv(ms), ga(3), fb(3), a2, w
    integer :: st(3, pm_max_pieces), ss(3, pm_max_pieces), nq, np, nsp, rd, nr, i, r
    integer :: ia, ib, stt, v(3)

    call pm_overlap_pieces(qt, qs, tol, nq, q, np, st, lt, nsp, ss, ls)
    if (nq.lt.3) return
    call pm_tri_dunavant(2*p, rd, nr, bq, wq, stt)
    ! The pieces of P come first in both lists, fanned from q(:, 1).
    do i = 1, nq - 2
      v = st(:, i)
      a2 = norm2(cross3(q(:, v(2) - 3) - q(:, v(1) - 3), q(:, v(3) - 3) - q(:, v(1) - 3)))
      do r = 1, nr
        call pm_shape_eval(p, matmul(lt(:, v), bq(:, r)), nt, stt)
        call pm_shape_eval(p, matmul(ls(:, v), bq(:, r)), nsv, stt)
        w = 0.5_dp*a2*wq(r)
        do ib = 1, nbs
          fb = cross3(ns, matmul(fs%fk(:, 1:m, ib), nsv(1:m)))
          do ia = 1, nbt
            ga = matmul(gk(:, 1:m, ia), nt(1:m))
            out(ia, ib) = out(ia, ib) + w*dot_product(ga, fb)
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine overlap_identity


!=========================================================================================
! True when every nodal value of fam is orthogonal to fam%n within 1e-9 of the largest
! entry.

  pure logical function pm_tangential(fam)
    implicit none

! Parameters
    type(pm_family), intent(in) :: fam

! Local variables
    real(dp) :: big, off
    integer :: i, j

    big = 0
    off = 0
    do j = 1, fam%nbf
      do i = 1, (fam%p + 1)*(fam%p + 2)/2
        big = max(big, maxval(abs(fam%fk(:, i, j))))
        off = max(off, abs(dot_product(fam%n, fam%fk(:, i, j))))
      end do
    end do
    pm_tangential = off.le.1.0e-9_dp*big

! Finished
    return
  end function pm_tangential

end module pm_compose
