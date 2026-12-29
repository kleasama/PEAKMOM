! peakmom C ABI (handbook ch:api): tested pair, point and plane-wave entries, planar and
! curved.  Column-major arrays; k as (kre, kim).  Each entry returns a status: 0 ok, else
! no valid result (tab:status).
! order: 0 default orders, > 0 that order (not the near remainder), -1 fast preset
! (pm_fast_order, curved fast_kd: |k| diam < 4, else 0; point and plane wave: 0).

module pm_api
! Constants
  use, intrinsic :: iso_c_binding, only: c_associated, c_double, c_double_complex, &
       c_f_pointer, c_int, c_ptr
  use pm_kinds, only: dp, pm_status_ok, pm_err_null_argument, &
       pm_err_invalid_argument, pm_err_nonfinite_input
  use pm_quadrature, only: pm_gauss_max_n
! Interfaces
  use pm_geom, only: cross3, tri_check, tri_diam, tri_normal, tri_radius
  use pm_moments, only: pm_opts, pm_mom_point, pm_mom_pw, pm_fast_order, &
       pm_pair_order_max, pm_point_order_max, pm_snap, snap_pair, finite_block
  use pm_shapes, only: pm_max_shapes
  use pm_compose, only: pm_max_bf, pm_family, pm_family_rwg, pm_family_tables, &
       pm_tangential, pm_tested_pair, pm_op_l, pm_op_nl, pm_op_k, pm_op_nk
  use pm_curved, only: pm_cfamily, pm_cfamily_set, pm_cfamily_rotate, &
       pm_ctested_pair, pm_cpotentials, pm_cpw, gap_min

  implicit none

! Private by default.
  private

! Public entities.
  public :: peakmom_version
  public :: peakmom_eval_tested_pair
  public :: peakmom_eval_tested_pair_curved
  public :: peakmom_eval_point_moments
  public :: peakmom_eval_pw_moments
  public :: peakmom_eval_point_curved
  public :: peakmom_eval_pw_curved

! Constant definitions
  integer, parameter :: version(3) = [1, 1, 0]
  integer, parameter :: basis_tables = 0
  integer, parameter :: basis_rwg = 1
  integer, parameter :: basis_nxrwg = 2
  integer, parameter :: basis_nxtables = 3

contains

!=========================================================================================
! Version major.minor.patch.

  integer(c_int) function peakmom_version(major, minor, patch) &
       bind(c, name='peakmom_version')
    implicit none

! Parameters
    integer(c_int), intent(out) :: major, minor, patch

    major = version(1)
    minor = version(2)
    patch = version(3)
    peakmom_version = pm_status_ok

! Finished
    return
  end function peakmom_version


!=========================================================================================
! Tested blocks L, nL, K, nK (ops: sum of pm_op_*), identity terms i4k, i4nk (nbf_t,
! nbf_s) of one pair; families RWG, n x RWG (p = 1, nbf = 3) or caller tables fk (3, m,
! nbf), df, dnxf (m, nbf), m = (p + 1)(p + 2)/2 (NXTABLES: tables of f, n x f used).

  integer(c_int) function peakmom_eval_tested_pair(vt, vs, kre, kim, fam_t, fam_s, p, &
       nbf_t, nbf_s, fkt, dft, dnxft, fks, dfs, dnxfs, ops, order, zl, znl, zk, znk, &
       i4k, i4nk) bind(c, name='peakmom_eval_tested_pair')
    implicit none

! Parameters
    real(c_double), intent(in) :: vt(3, 3), vs(3, 3)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops, order
    type(c_ptr), value :: fkt, dft, dnxft, fks, dfs, dnxfs, zl, znl, zk, znk, i4k, i4nk

! Local variables
    complex(dp) :: wl(pm_max_bf, pm_max_bf), wnl(pm_max_bf, pm_max_bf)
    complex(dp) :: wk(pm_max_bf, pm_max_bf), wnk(pm_max_bf, pm_max_bf)
    real(dp) :: w4k(pm_max_bf, pm_max_bf), w4nk(pm_max_bf, pm_max_bf)
    type(pm_family) :: ft, fs
    type(pm_opts) :: o
    integer :: st

    peakmom_eval_tested_pair = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. ops.lt.1 .or. ops.gt.15 .or. order.lt.-1 .or. &
         order.gt.pm_pair_order_max .or. .not.(fam_ok(fam_t, p, nbf_t) .and. &
         fam_ok(fam_s, p, nbf_s))) return
    peakmom_eval_tested_pair = pm_err_null_argument
    if (.not.blocks_ok(ops, zl, znl, zk, znk, i4k, i4nk)) return
    if (is_tables(fam_t) .and. .not.(c_associated(fkt) .and. &
         c_associated(dft) .and. c_associated(dnxft))) return
    if (is_tables(fam_s) .and. .not.(c_associated(fks) .and. &
         c_associated(dfs) .and. c_associated(dnxfs))) return
    call side(fam_t, nbf_t, vt, fkt, dft, dnxft, ft, st)
    if (st.eq.pm_status_ok) call side(fam_s, nbf_s, vs, fks, dfs, dnxfs, fs, st)
    o%order = max(order, 0)
    if (order.eq.-1) o%order = pm_fast_order(vt, vs, cmplx(kre, kim, dp), &
         iand(ops, pm_op_k + pm_op_nk).ne.0)
    if (st.eq.pm_status_ok) call pm_tested_pair(vt, vs, cmplx(kre, kim, dp), ft, fs, &
         ops, o, wl, wnl, wk, wnk, w4k, w4nk, st)
    peakmom_eval_tested_pair = st
    if (st.ne.pm_status_ok) return
    call put_blocks(ops, nbf_t, nbf_s, wl, wnl, wk, wnk, w4k, w4nk, zl, znl, zk, znk, &
         i4k, i4nk)

! Finished
    return

  contains

!=========================================================================================
! Family fam of triangle v (built-in or caller tables), status st; tables tangential.

    subroutine side(family, nbf, v, fk, df, dnx, fam, st)
      implicit none

! Parameters
      integer, value :: family, nbf
      real(dp), intent(in) :: v(3, 3)
      type(c_ptr), value :: fk, df, dnx
      type(pm_family), intent(out) :: fam
      integer, intent(out) :: st

! Local variables
      real(dp), pointer, contiguous :: f3(:, :, :), f2(:, :), g2(:, :)
      real(dp) :: d, c
      integer :: i, j, m

      call tri_check(v, d, c, st)
      if (st.ne.pm_status_ok) return
      if (is_tables(family)) then
        m = (p + 1)*(p + 2)/2
        call c_f_pointer(fk, f3, [3, m, nbf])
        call c_f_pointer(df, f2, [m, nbf])
        call c_f_pointer(dnx, g2, [m, nbf])
        call pm_family_tables(p, nbf, f3, f2, g2, fam, st)
        fam%n = tri_normal(v)
        if (st.eq.pm_status_ok .and. .not.pm_tangential(fam)) st = pm_err_invalid_argument
        ! NXTABLES: n x f, div (n x f) = dnxf, div (n x n x f) = -df.
        if (st.eq.pm_status_ok .and. family.eq.basis_nxtables) then
          do i = 1, nbf
            do j = 1, m
              fam%fk(:, j, i) = cross3(fam%n, fam%fk(:, j, i))
            end do
          end do
          fam%df(1:m, 1:nbf) = g2(1:m, 1:nbf)
          fam%dnxf(1:m, 1:nbf) = -f2(1:m, 1:nbf)
        end if
      else
        call pm_family_rwg(v, family.eq.basis_nxrwg, fam)
      end if
      fam%dm = d
      do i = 1, 3
        fam%csum(i) = v(i, 1) + v(i, 2) + v(i, 3)
      end do
      fam%rad = tri_radius(v)

! Finished
      return
    end subroutine side
  end function peakmom_eval_tested_pair


!=========================================================================================
! peakmom_eval_tested_pair on curved triangles: nodes xt, xs (3, 6) = vertices, then the
! mid nodes of the edges (2, 3), (3, 1), (1, 2).  Families RWG (p = 1, nbf = 3) or caller
! reference tables fh (2, m, nbf), dh (m, nbf): f dS = J fh du, div f dS = dh du.
! n x f on either side: NXRWG, or NXTABLES (tables fh of f; dh not used).

  integer(c_int) function peakmom_eval_tested_pair_curved(xt, xs, kre, kim, fam_t, &
       fam_s, p, nbf_t, nbf_s, fht, dht, fhs, dhs, ops, order, zl, znl, zk, znk, i4k, &
       i4nk) bind(c, name='peakmom_eval_tested_pair_curved')
    implicit none

! Parameters
    real(c_double), intent(in) :: xt(3, 6), xs(3, 6)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops, order
    type(c_ptr), value :: fht, dht, fhs, dhs, zl, znl, zk, znk, i4k, i4nk

! Local variables
    complex(dp) :: wl(pm_max_bf, pm_max_bf), wnl(pm_max_bf, pm_max_bf)
    complex(dp) :: wk(pm_max_bf, pm_max_bf), wnk(pm_max_bf, pm_max_bf)
    real(dp) :: w4k(pm_max_bf, pm_max_bf), w4nk(pm_max_bf, pm_max_bf)
    type(pm_cfamily) :: ft, fs
    real(dp) :: xq(3, 6)
    integer :: st

    peakmom_eval_tested_pair_curved = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. ops.lt.1 .or. ops.gt.15 .or. order.lt.-1 .or. &
         order.gt.pm_pair_order_max .or. &
         .not.(fam_ok(fam_t, p, nbf_t) .and. fam_ok(fam_s, p, nbf_s))) return
    peakmom_eval_tested_pair_curved = pm_err_null_argument
    if (.not.blocks_ok(ops, zl, znl, zk, znk, i4k, i4nk)) return
    if (.not.(ctables_ok(fam_t, fht, dht) .and. ctables_ok(fam_s, fhs, dhs))) return
    call cside(fam_t, p, nbf_t, xt, fht, dht, ft, st)
    xq = xs
    if (st.eq.pm_status_ok) call csnap(xt(:, 1:3), xq(:, 1:3), st)
    if (st.eq.pm_status_ok) call cside(fam_s, p, nbf_s, xq, fhs, dhs, fs, st)
    if (st.eq.pm_status_ok) call pm_ctested_pair(ft, fs, cmplx(kre, kim, dp), ops, &
         order, wl, wnl, wk, wnk, w4k, w4nk, st)
    if (st.eq.pm_status_ok) st = ops_status(ops, nbf_t, nbf_s, wl, wnl, wk, wnk)
    peakmom_eval_tested_pair_curved = st
    if (st.ne.pm_status_ok) return
    call put_blocks(ops, nbf_t, nbf_s, wl, wnl, wk, wnk, w4k, w4nk, zl, znl, zk, znk, &
         i4k, i4nk)

! Finished
    return
  end function peakmom_eval_tested_pair_curved


!=========================================================================================
! Point potentials S, S' (m, npts), grad S (3, m, npts) of source vs at field points
! pts(3, npts).

  integer(c_int) function peakmom_eval_point_moments(vs, kre, kim, p, npts, pts, order, &
       s, sp, gs) bind(c, name='peakmom_eval_point_moments')
    implicit none

! Parameters
    real(c_double), intent(in) :: vs(3, 3)
    real(c_double), value :: kre, kim
    integer(c_int), value :: p, npts, order
    real(c_double), intent(in) :: pts(3, *)
    complex(c_double_complex), intent(out), optional :: s((p + 1)*(p + 2)/2, *)
    complex(c_double_complex), intent(out), optional :: sp((p + 1)*(p + 2)/2, *)
    complex(c_double_complex), intent(out), optional :: gs(3, (p + 1)*(p + 2)/2, *)

! Local variables
    type(pm_opts) :: o
    integer :: st

    peakmom_eval_point_moments = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. npts.lt.1 .or. order.lt.-1 .or. &
         order.gt.pm_point_order_max) return
    peakmom_eval_point_moments = pm_err_null_argument
    if (.not.(present(s) .and. present(sp) .and. present(gs))) return
    o%order = max(order, 0)
    call pm_mom_point(vs, p, cmplx(kre, kim, dp), pts(:, 1:npts), o, &
         s(:, 1:npts), sp(:, 1:npts), gs(:, :, 1:npts), st)
    peakmom_eval_point_moments = st

! Finished
    return
  end function peakmom_eval_point_moments


!=========================================================================================
! Plane-wave moments P_j(d) = int_T N_j exp(ik d.y) of triangle vs, pmom (m, ndir),
! unit directions dirs(3, ndir).

  integer(c_int) function peakmom_eval_pw_moments(vs, kre, kim, p, ndir, dirs, order, &
       pmom) bind(c, name='peakmom_eval_pw_moments')
    implicit none

! Parameters
    real(c_double), intent(in) :: vs(3, 3), dirs(3, *)
    real(c_double), value :: kre, kim
    integer(c_int), value :: p, ndir, order
    complex(c_double_complex), intent(out), optional :: pmom((p + 1)*(p + 2)/2, *)

! Local variables
    type(pm_opts) :: o
    integer :: st

    peakmom_eval_pw_moments = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. ndir.lt.1 .or. order.lt.-1 .or. &
         order.gt.pm_point_order_max) return
    peakmom_eval_pw_moments = pm_err_null_argument
    if (.not.present(pmom)) return
    o%order = max(order, 0)
    call pm_mom_pw(vs, p, cmplx(kre, kim, dp), dirs(:, 1:ndir), o, pmom(:, 1:ndir), st)
    peakmom_eval_pw_moments = st

! Finished
    return
  end function peakmom_eval_pw_moments


!=========================================================================================
! Vertices ps within pm_snap diameters of a vertex of pt take its coordinates (as the
! planar pair).  Invalid argument: other vertices closer than gap_min diameters.

  pure subroutine csnap(pt, ps, st)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3)
    real(dp), intent(inout) :: ps(3, 3)
    integer, intent(out) :: st

! Local variables
    real(dp) :: q(3, 3), dm
    integer :: ns, nc

    dm = max(tri_diam(pt), tri_diam(ps))
    call snap_pair(ps, pt, pm_snap*dm, ns)
    q = ps
    call snap_pair(q, pt, gap_min*dm, nc)
    st = merge(pm_status_ok, pm_err_invalid_argument, nc.eq.ns)

! Finished
    return
  end subroutine csnap


!=========================================================================================
! Curved family fam of degree p on nodes x (built-in RWG or caller reference tables;
! NXRWG, NXTABLES: n x f), status st.

  subroutine cside(family, p, nbf, x, fh, dh, fam, st)
    implicit none

! Parameters
    integer, value :: family, p, nbf
    real(dp), intent(in) :: x(3, 6)
    type(c_ptr), value :: fh, dh
    type(pm_cfamily), intent(out) :: fam
    integer, intent(out) :: st

! Local variables
    real(dp), pointer :: f3(:, :, :), f2(:, :)
    real(dp), target :: e3(1, 1, 1), e2(1, 1)
    real(dp), target :: z2(pm_max_shapes, pm_max_bf)

    e3 = 0
    e2 = 0
    f3 => e3
    f2 => e2
    if (is_tables(family)) then
      call c_f_pointer(fh, f3, [2, (p + 1)*(p + 2)/2, nbf])
      if (family.eq.basis_tables) then
        call c_f_pointer(dh, f2, [(p + 1)*(p + 2)/2, nbf])
      else
        z2 = 0
        f2 => z2
      end if
    end if
    call pm_cfamily_set(x, p, nbf, family.eq.basis_rwg .or. family.eq.basis_nxrwg, f3, &
         f2, fam, st)
    if (st.eq.pm_status_ok .and. family.ge.basis_nxrwg) call pm_cfamily_rotate(fam)

! Finished
    return
  end subroutine cside


!=========================================================================================
! Curved source xs (nodes, family as the curved pair) at field points pts (3, npts) off
! the surface: a = int g f dS, gphi = grad phi, c = curl a (3, nbf, npts);
! phi = int g div f dS (nbf, npts).  fam NXRWG, NXTABLES: f replaced by n x f.

  integer(c_int) function peakmom_eval_point_curved(xs, kre, kim, fam, p, nbf, fh, dh, &
       npts, pts, order, a, phi, gphi, c) bind(c, name='peakmom_eval_point_curved')
    implicit none

! Parameters
    real(c_double), intent(in) :: xs(3, 6)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam, p, nbf, npts, order
    type(c_ptr), value :: fh, dh
    real(c_double), intent(in) :: pts(3, *)
    complex(c_double_complex), intent(out), optional :: a(3, nbf, *), phi(nbf, *)
    complex(c_double_complex), intent(out), optional :: gphi(3, nbf, *), c(3, nbf, *)

! Local variables
    type(pm_cfamily) :: fs
    integer :: st

    peakmom_eval_point_curved = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. npts.lt.1 .or. order.lt.-1 .or. &
         order.gt.pm_gauss_max_n .or. .not.fam_ok(fam, p, nbf)) return
    peakmom_eval_point_curved = pm_err_null_argument
    if (.not.(present(a) .and. present(phi) .and. present(gphi) .and. present(c))) return
    if (.not.ctables_ok(fam, fh, dh)) return
    call cside(fam, p, nbf, xs, fh, dh, fs, st)
    if (st.eq.pm_status_ok) call pm_cpotentials(fs, cmplx(kre, kim, dp), npts, &
         pts(:, 1:npts), order, a(:, :, 1:npts), phi(:, 1:npts), gphi(:, :, 1:npts), &
         c(:, :, 1:npts), st)
    peakmom_eval_point_curved = st

! Finished
    return
  end function peakmom_eval_point_curved


!=========================================================================================
! Plane-wave moments pmom (3, nbf, ndir) = int f exp(ik d.y) dS of curved triangle x,
! unit directions dirs (3, ndir); rot 1: n x f.

  integer(c_int) function peakmom_eval_pw_curved(x, kre, kim, fam, p, nbf, fh, dh, rot, &
       ndir, dirs, order, pmom) bind(c, name='peakmom_eval_pw_curved')
    implicit none

! Parameters
    real(c_double), intent(in) :: x(3, 6), dirs(3, *)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam, p, nbf, rot, ndir, order
    type(c_ptr), value :: fh, dh
    complex(c_double_complex), intent(out), optional :: pmom(3, nbf, *)

! Local variables
    type(pm_cfamily) :: ft
    integer :: st

    peakmom_eval_pw_curved = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. ndir.lt.1 .or. order.lt.-1 .or. &
         order.gt.pm_gauss_max_n .or. rot.lt.0 .or. rot.gt.1 .or. &
         .not.fam_ok(fam, p, nbf)) return
    peakmom_eval_pw_curved = pm_err_null_argument
    if (.not.present(pmom)) return
    if (.not.ctables_ok(fam, fh, dh)) return
    call cside(fam, p, nbf, x, fh, dh, ft, st)
    if (st.eq.pm_status_ok) call pm_cpw(ft, cmplx(kre, kim, dp), ndir, dirs(:, 1:ndir), &
         order, rot.eq.1, pmom(:, :, 1:ndir), st)
    peakmom_eval_pw_curved = st

! Finished
    return
  end function peakmom_eval_pw_curved


!=========================================================================================
! Status of the blocks of ops: ok, or non-finite (overflow: growing wave, |k| near 0).

  pure integer function ops_status(ops, nt, ns, wl, wnl, wk, wnk)
    implicit none

! Parameters
    integer, value :: ops, nt, ns
    complex(dp), intent(in) :: wl(:, :), wnl(:, :), wk(:, :), wnk(:, :)

! Local variables
    logical :: ok

    ok = .true.
    if (iand(ops, pm_op_l).ne.0) ok = finite_block(wl(1:nt, 1:ns))
    if (iand(ops, pm_op_nl).ne.0) ok = ok .and. finite_block(wnl(1:nt, 1:ns))
    if (iand(ops, pm_op_k).ne.0) ok = ok .and. finite_block(wk(1:nt, 1:ns))
    if (iand(ops, pm_op_nk).ne.0) ok = ok .and. finite_block(wnk(1:nt, 1:ns))
    ops_status = merge(pm_status_ok, pm_err_nonfinite_input, ok)

! Finished
    return
  end function ops_status


!=========================================================================================
! Copies the blocks of ops to the caller arrays (nbf_t, nbf_s).

  subroutine put_blocks(ops, nbf_t, nbf_s, wl, wnl, wk, wnk, w4k, w4nk, zl, znl, zk, &
       znk, i4k, i4nk)
    implicit none

! Parameters
    integer, value :: ops, nbf_t, nbf_s
    complex(dp), intent(in) :: wl(:, :), wnl(:, :), wk(:, :), wnk(:, :)
    real(dp), intent(in) :: w4k(:, :), w4nk(:, :)
    type(c_ptr), value :: zl, znl, zk, znk, i4k, i4nk

! Local variables
    complex(dp), pointer :: z(:, :)
    real(dp), pointer :: r(:, :)

    if (iand(ops, pm_op_l).ne.0) then
      call c_f_pointer(zl, z, [nbf_t, nbf_s])
      z = wl(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, pm_op_nl).ne.0) then
      call c_f_pointer(znl, z, [nbf_t, nbf_s])
      z = wnl(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, pm_op_k).ne.0) then
      call c_f_pointer(zk, z, [nbf_t, nbf_s])
      z = wk(1:nbf_t, 1:nbf_s)
      call c_f_pointer(i4k, r, [nbf_t, nbf_s])
      r = w4k(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, pm_op_nk).ne.0) then
      call c_f_pointer(znk, z, [nbf_t, nbf_s])
      z = wnk(1:nbf_t, 1:nbf_s)
      call c_f_pointer(i4nk, r, [nbf_t, nbf_s])
      r = w4nk(1:nbf_t, 1:nbf_s)
    end if

! Finished
    return
  end subroutine put_blocks


!=========================================================================================
! True if every block of ops has an output pointer.

  pure logical function blocks_ok(ops, zl, znl, zk, znk, i4k, i4nk)
    implicit none

! Parameters
    integer, value :: ops
    type(c_ptr), intent(in) :: zl, znl, zk, znk, i4k, i4nk

    blocks_ok = &
         (iand(ops, pm_op_l).eq.0 .or. c_associated(zl)) .and. &
         (iand(ops, pm_op_nl).eq.0 .or. c_associated(znl)) .and. &
         (iand(ops, pm_op_k).eq.0 .or. (c_associated(zk) .and. c_associated(i4k))) .and. &
         (iand(ops, pm_op_nk).eq.0 .or. (c_associated(znk) .and. c_associated(i4nk)))

! Finished
    return
  end function blocks_ok


!=========================================================================================
! True for caller tables (TABLES, NXTABLES).

  pure logical function is_tables(fam)
    implicit none

! Parameters
    integer, value :: fam

    is_tables = fam.eq.basis_tables .or. fam.eq.basis_nxtables

! Finished
    return
  end function is_tables


!=========================================================================================
! True if the curved tables that fam needs are there: fh and dh (TABLES), fh (NXTABLES).

  pure logical function ctables_ok(fam, fh, dh)
    implicit none

! Parameters
    integer, value :: fam
    type(c_ptr), intent(in) :: fh, dh

    ctables_ok = .not.is_tables(fam) .or. (c_associated(fh) .and. &
         (fam.eq.basis_nxtables .or. c_associated(dh)))

! Finished
    return
  end function ctables_ok


!=========================================================================================
! True for caller tables (TABLES, NXTABLES) with 1 <= nbf <= pm_max_bf, or built-in
! families with p = 1, nbf = 3.

  pure logical function fam_ok(fam, p, nbf)
    implicit none

! Parameters
    integer, value :: fam, p, nbf

    fam_ok = ((fam.eq.basis_rwg .or. fam.eq.basis_nxrwg) .and. p.eq.1 .and. &
         nbf.eq.3) .or. (is_tables(fam) .and. nbf.ge.1 .and. nbf.le.pm_max_bf)

! Finished
    return
  end function fam_ok

end module pm_api
