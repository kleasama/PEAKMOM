! peakmom C ABI: three callbacks.  Column-major arrays; k as (kre, kim).  Each entry
! returns a status: 0 ok, else invalid input (peakmom.h).  order: 0 default orders, > 0
! that order on every route, -1 fast preset (pm_fast_order; point and plane-wave: 0).

module pm_api
! Constants
  use, intrinsic :: iso_c_binding, only: c_associated, c_double, c_double_complex, &
       c_f_pointer, c_int, c_ptr
  use pm_kinds, only: dp, pm_status_ok, pm_err_null_argument, pm_err_invalid_argument
  use pm_quadrature, only: pm_gauss_max_n
  use pm_curved, only: pm_cfamily, pm_cfamily_set, pm_ctested_pair
! Interfaces
  use pm_geom, only: tri_check, tri_normal, tri_radius
  use pm_moments, only: pm_opts, pm_mom_point, pm_mom_pw, pm_fast_order
  use pm_compose, only: pm_max_bf, pm_family, pm_family_rwg, pm_family_tables, &
       pm_tangential, pm_tested_pair

  implicit none

! Private by default.
  private

! Public entities.
  public :: peakmom_version
  public :: peakmom_eval_tested_pair
  public :: peakmom_eval_tested_pair_curved
  public :: peakmom_eval_point_moments
  public :: peakmom_eval_pw_moments

! Constant definitions
  integer, parameter :: version(3) = [1, 1, 0]
  integer, parameter :: basis_tables = 0
  integer, parameter :: basis_rwg = 1
  integer, parameter :: basis_nxrwg = 2
  integer, parameter :: max_order = 64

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
! Tested blocks L, nL, K, nK (ops 1, 2, 4, 8), identity terms i4k, i4nk (nbf_t, nbf_s)
! of one pair; families RWG, n x RWG (p = 1, nbf = 3) or caller tables fk (3, m, nbf),
! df, dnxf (m, nbf), m = (p + 1)(p + 2)/2.

  integer(c_int) function peakmom_eval_tested_pair(vt, vs, kre, kim, fam_t, fam_s, p, &
       nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, order, zl, znl, zk, znk, i4k, &
       i4nk) bind(c, name='peakmom_eval_tested_pair')
    implicit none

! Parameters
    real(c_double), intent(in) :: vt(3, 3), vs(3, 3)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops, order
    type(c_ptr), value :: fkt, dft, dnxt, fks, dfs, dnxs, zl, znl, zk, znk, i4k, i4nk

! Local variables
    complex(dp) :: wl(pm_max_bf, pm_max_bf), wnl(pm_max_bf, pm_max_bf)
    complex(dp) :: wk(pm_max_bf, pm_max_bf), wnk(pm_max_bf, pm_max_bf)
    real(dp) :: w4k(pm_max_bf, pm_max_bf), w4nk(pm_max_bf, pm_max_bf)
    complex(dp), pointer :: z(:, :)
    real(dp), pointer :: r(:, :)
    type(pm_family) :: ft, fs
    type(pm_opts) :: o
    integer :: st

    peakmom_eval_tested_pair = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. ops.lt.1 .or. ops.gt.15 .or. order.lt.-1 .or. &
         order.gt.max_order .or. .not.(fam_ok(fam_t, p, nbf_t) .and. &
         fam_ok(fam_s, p, nbf_s))) return
    peakmom_eval_tested_pair = pm_err_null_argument
    if (.not.(want(ops, 1, zl) .and. want(ops, 2, znl) .and. want(ops, 4, zk) .and. &
         want(ops, 8, znk) .and. want(ops, 4, i4k) .and. want(ops, 8, i4nk))) return
    if (fam_t.eq.basis_tables .and. &
         .not.(c_associated(fkt) .and. c_associated(dft) .and. c_associated(dnxt))) return
    if (fam_s.eq.basis_tables .and. &
         .not.(c_associated(fks) .and. c_associated(dfs) .and. c_associated(dnxs))) return
    call side(fam_t, nbf_t, vt, fkt, dft, dnxt, ft, st)
    if (st.eq.pm_status_ok) call side(fam_s, nbf_s, vs, fks, dfs, dnxs, fs, st)
    o%order = max(order, 0)
    if (order.eq.-1) o%order = pm_fast_order(vt, vs, cmplx(kre, kim, dp), &
         iand(ops, 12).ne.0)
    if (st.eq.pm_status_ok) call pm_tested_pair(vt, vs, cmplx(kre, kim, dp), ft, fs, &
         ops, o, wl, wnl, wk, wnk, w4k, w4nk, st)
    peakmom_eval_tested_pair = st
    if (st.ne.pm_status_ok) return
    if (iand(ops, 1).ne.0) then
      call c_f_pointer(zl, z, [nbf_t, nbf_s])
      z = wl(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, 2).ne.0) then
      call c_f_pointer(znl, z, [nbf_t, nbf_s])
      z = wnl(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, 4).ne.0) then
      call c_f_pointer(zk, z, [nbf_t, nbf_s])
      z = wk(1:nbf_t, 1:nbf_s)
      call c_f_pointer(i4k, r, [nbf_t, nbf_s])
      r = w4k(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, 8).ne.0) then
      call c_f_pointer(znk, z, [nbf_t, nbf_s])
      z = wnk(1:nbf_t, 1:nbf_s)
      call c_f_pointer(i4nk, r, [nbf_t, nbf_s])
      r = w4nk(1:nbf_t, 1:nbf_s)
    end if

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
      real(dp), pointer :: f3(:, :, :), f2(:, :), g2(:, :)
      real(dp) :: d, c
      integer :: i, m

      call tri_check(v, d, c, st)
      if (st.ne.pm_status_ok) return
      if (family.eq.basis_tables) then
        m = (p + 1)*(p + 2)/2
        call c_f_pointer(fk, f3, [3, m, nbf])
        call c_f_pointer(df, f2, [m, nbf])
        call c_f_pointer(dnx, g2, [m, nbf])
        call pm_family_tables(p, nbf, f3, f2, g2, fam, st)
        fam%n = tri_normal(v)
        if (st.eq.pm_status_ok .and. .not.pm_tangential(fam)) st = pm_err_invalid_argument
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
! mid node of the edge opposite vertex l.  Families RWG (p = 1, nbf = 3) or caller
! reference tables fh (2, m, nbf), dh (m, nbf): f dS = J fh du, div f dS = dh du.
! n x f test: ops nL, nK.  Far pairs; other classes return 5 (port in progress).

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
    complex(dp), pointer :: z(:, :)
    real(dp), pointer :: r(:, :)
    type(pm_cfamily) :: ft, fs
    integer :: st

    peakmom_eval_tested_pair_curved = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. ops.lt.1 .or. ops.gt.15 .or. order.lt.-1 .or. &
         order.gt.pm_gauss_max_n .or. fam_t.eq.basis_nxrwg .or. &
         fam_s.eq.basis_nxrwg .or. &
         .not.(fam_ok(fam_t, p, nbf_t) .and. fam_ok(fam_s, p, nbf_s))) return
    peakmom_eval_tested_pair_curved = pm_err_null_argument
    if (.not.(want(ops, 1, zl) .and. want(ops, 2, znl) .and. want(ops, 4, zk) .and. &
         want(ops, 8, znk) .and. want(ops, 4, i4k) .and. want(ops, 8, i4nk))) return
    if (fam_t.eq.basis_tables .and. &
         .not.(c_associated(fht) .and. c_associated(dht))) return
    if (fam_s.eq.basis_tables .and. &
         .not.(c_associated(fhs) .and. c_associated(dhs))) return
    call cside(fam_t, nbf_t, xt, fht, dht, ft, st)
    if (st.eq.pm_status_ok) call cside(fam_s, nbf_s, xs, fhs, dhs, fs, st)
    if (st.eq.pm_status_ok) call pm_ctested_pair(ft, fs, cmplx(kre, kim, dp), ops, &
         order, wl, wnl, wk, wnk, w4k, w4nk, st)
    peakmom_eval_tested_pair_curved = st
    if (st.ne.pm_status_ok) return
    if (iand(ops, 1).ne.0) then
      call c_f_pointer(zl, z, [nbf_t, nbf_s])
      z = wl(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, 2).ne.0) then
      call c_f_pointer(znl, z, [nbf_t, nbf_s])
      z = wnl(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, 4).ne.0) then
      call c_f_pointer(zk, z, [nbf_t, nbf_s])
      z = wk(1:nbf_t, 1:nbf_s)
      call c_f_pointer(i4k, r, [nbf_t, nbf_s])
      r = w4k(1:nbf_t, 1:nbf_s)
    end if
    if (iand(ops, 8).ne.0) then
      call c_f_pointer(znk, z, [nbf_t, nbf_s])
      z = wnk(1:nbf_t, 1:nbf_s)
      call c_f_pointer(i4nk, r, [nbf_t, nbf_s])
      r = w4nk(1:nbf_t, 1:nbf_s)
    end if

! Finished
    return

  contains

!=========================================================================================
! Curved family fam of nodes x (built-in RWG or caller reference tables), status st.

    subroutine cside(family, nbf, x, fh, dh, fam, st)
      implicit none

! Parameters
      integer, value :: family, nbf
      real(dp), intent(in) :: x(3, 6)
      type(c_ptr), value :: fh, dh
      type(pm_cfamily), intent(out) :: fam
      integer, intent(out) :: st

! Local variables
      real(dp), pointer :: f3(:, :, :), f2(:, :)
      real(dp), target :: e3(1, 1, 1), e2(1, 1)

      e3 = 0
      e2 = 0
      f3 => e3
      f2 => e2
      if (family.eq.basis_tables) then
        call c_f_pointer(fh, f3, [2, (p + 1)*(p + 2)/2, nbf])
        call c_f_pointer(dh, f2, [(p + 1)*(p + 2)/2, nbf])
      end if
      call pm_cfamily_set(x, p, nbf, family.eq.basis_rwg, f3, f2, fam, st)

! Finished
      return
    end subroutine cside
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
    if (p.lt.1 .or. p.gt.3 .or. npts.lt.1 .or. order.lt.-1 .or. order.gt.max_order) return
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
! Plane-wave moments P_j(d) = int_T N_j exp(ik d.y) of test triangle vs, pmom (m, ndir),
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
    if (p.lt.1 .or. p.gt.3 .or. ndir.lt.1 .or. order.lt.-1 .or. order.gt.max_order) return
    peakmom_eval_pw_moments = pm_err_null_argument
    if (.not.present(pmom)) return
    o%order = max(order, 0)
    call pm_mom_pw(vs, p, cmplx(kre, kim, dp), dirs(:, 1:ndir), o, pmom(:, 1:ndir), st)
    peakmom_eval_pw_moments = st

! Finished
    return
  end function peakmom_eval_pw_moments


!=========================================================================================
! False if bit set in mask and ptr null.

  pure logical function want(mask, bit, ptr)
    implicit none

! Parameters
    integer, value :: mask, bit
    type(c_ptr), intent(in) :: ptr

    want = iand(mask, bit).eq.0 .or. c_associated(ptr)

! Finished
    return
  end function want


!=========================================================================================
! True for caller tables with 1 <= nbf <= pm_max_bf, or built-in families with p = 1,
! nbf = 3.

  pure logical function fam_ok(fam, p, nbf)
    implicit none

! Parameters
    integer, value :: fam, p, nbf

    fam_ok = (fam.eq.basis_tables .and. nbf.ge.1 .and. nbf.le.pm_max_bf) .or. &
         ((fam.eq.basis_rwg .or. fam.eq.basis_nxrwg) .and. p.eq.1 .and. nbf.eq.3)

! Finished
    return
  end function fam_ok

end module pm_api
