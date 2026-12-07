! Test-side calls with tolerance, options and estimate, routed to kernel internals (the C
! ABI is checked by test_api.f90 and test_c.c).

module test_shim
! Constants
  use, intrinsic :: iso_c_binding, only: c_associated, c_double, c_double_complex, &
       c_f_pointer, c_int, c_ptr
  use pm_kinds, only: dp, pm_status_ok, pm_err_null_argument, pm_err_invalid_argument, &
       pm_err_tolerance_not_met
! Interfaces
  use pm_shapes, only: pm_max_shapes
  use pm_geom, only: tri_check, tri_normal, tri_radius
  use pm_far, only: pm_far_b
  use pm_moments, only: pm_opts, pm_mom_pair, pm_mom_point, pm_mom_pw
  use pm_compose, only: pm_max_bf, pm_family, pm_family_rwg, pm_family_tables, &
       pm_tangential, pm_tested_pair

  implicit none

  private
  public :: peakmom_opts, peakmom_opts_default, peakmom_basis_builtin
  public :: peakmom_eval_moments_pair, peakmom_eval_point_moments
  public :: peakmom_eval_pw_moments, peakmom_eval_tested_pair

  integer, parameter :: basis_tables = 0
  integer, parameter :: basis_rwg = 1
  integer, parameter :: basis_nxrwg = 2

! Options: tolerance, far ratio, snap ratio (0: default), fixed order, threads (unused).
  type, bind(c) :: peakmom_opts
    real(c_double) :: tol, far_ratio, snap
    integer(c_int) :: fixed_order, threads
  end type peakmom_opts

  interface
    subroutine init() bind(c, name='pm_init')
      implicit none
    end subroutine init
  end interface

contains

!=========================================================================================
! Default options: tol, far_ratio, snap of pm_opts; integers 0.

  integer(c_int) function peakmom_opts_default(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(out) :: o

! Local variables
    type(pm_opts) :: d

    o = peakmom_opts(d%tol, d%far_ratio, d%snap, 0, 0)
    peakmom_opts_default = pm_status_ok

! Finished
    return
  end function peakmom_opts_default


!=========================================================================================
! Half-RWG (family 1) or n x RWG (family 2) on triangle vertices: p = 1, nbf = 3,
! tables fk(3, 3, 3), df(3, 3) = div f, dnxf(3, 3) = div(n x f).

  integer(c_int) function peakmom_basis_builtin(family, vertices, p, nbf, fk, df, dnxf) 
    implicit none

! Parameters
    integer(c_int), value :: family
    real(c_double), intent(in) :: vertices(9)
    integer(c_int), intent(out) :: p, nbf
    real(c_double), intent(out) :: fk(3, 3, 3), df(3, 3), dnxf(3, 3)

! Local variables
    type(pm_family) :: fam
    real(dp) :: d, c
    integer :: st

    if (family.ne.basis_rwg .and. family.ne.basis_nxrwg) then
      peakmom_basis_builtin = pm_err_invalid_argument
      return
    end if
    call tri_check(reshape(vertices, [3, 3]), d, c, st)
    if (st.eq.pm_status_ok) then
      call pm_family_rwg(reshape(vertices, [3, 3]), family.eq.basis_nxrwg, fam)
      p = fam%p
      nbf = fam%nbf
      fk = fam%fk(:, 1:3, 1:3)
      df = fam%df(1:3, 1:3)
      dnxf = fam%dnxf(1:3, 1:3)
    end if
    peakmom_basis_builtin = st

! Finished
    return
  end function peakmom_basis_builtin


!=========================================================================================
! Moments A, C (m, m), B, D (m, m, 3), m = (p + 1)(p + 2)/2, of vt, vs; parts bits
! A 1, B 2, C 4, D 8, each via its pointer.

  integer(c_int) function peakmom_eval_moments_pair(vt, vs, kre, kim, p, parts, opts, a, &
       b, c, d, est)
    implicit none

! Parameters
    real(c_double), intent(in) :: vt(9), vs(9)
    real(c_double), value :: kre, kim
    integer(c_int), value :: p, parts
    type(peakmom_opts), intent(in) :: opts
    type(c_ptr), value :: a, b, c, d
    real(c_double), intent(out) :: est

! Local variables
    complex(dp) :: wa(pm_max_shapes, pm_max_shapes), wb(pm_max_shapes, pm_max_shapes, 3)
    complex(dp) :: wc(pm_max_shapes, pm_max_shapes), wd(pm_max_shapes, pm_max_shapes, 3)
    complex(dp), pointer :: q2(:, :), q3(:, :, :)
    integer :: st, m

    if (p.lt.1 .or. p.gt.3 .or. parts.lt.1 .or. parts.gt.15) then
      peakmom_eval_moments_pair = pm_err_invalid_argument
      return
    end if
    if (.not.(want(parts, 1, a) .and. want(parts, 2, b) .and. want(parts, 4, c) .and. &
         want(parts, 8, d))) then
      peakmom_eval_moments_pair = pm_err_null_argument
      return
    end if
    m = (p + 1)*(p + 2)/2
    call init()
    call pm_mom_pair(reshape(vt, [3, 3]), reshape(vs, [3, 3]), p, cmplx(kre, kim, dp), &
         parts, to_opts(opts), wa, wb, wc, wd, est, st)
    if (st.eq.pm_status_ok .or. st.eq.pm_err_tolerance_not_met) then
      if (iand(parts, 1).ne.0) then
        call c_f_pointer(a, q2, [m, m])
        q2 = wa(1:m, 1:m)
      end if
      if (iand(parts, 2).ne.0) then
        call c_f_pointer(b, q3, [m, m, 3])
        q3 = wb(1:m, 1:m, :)
      end if
      if (iand(parts, 4).ne.0) then
        call c_f_pointer(c, q2, [m, m])
        q2 = wc(1:m, 1:m)
      end if
      if (iand(parts, 8).ne.0) then
        call c_f_pointer(d, q3, [m, m, 3])
        q3 = wd(1:m, 1:m, :)
      end if
    end if
    peakmom_eval_moments_pair = st

! Finished
    return
  end function peakmom_eval_moments_pair


!=========================================================================================
! Point potentials of vs at pts (serial); est, status of pm_mom_point.

  integer(c_int) function peakmom_eval_point_moments(vs, kre, kim, p, npts, pts, opts, &
       s, sp, gs, est)
    implicit none

! Parameters
    real(c_double), intent(in) :: vs(9)
    real(c_double), value :: kre, kim
    integer(c_int), value :: p, npts
    real(c_double), intent(in) :: pts(3, *)
    type(peakmom_opts), intent(in) :: opts
    complex(c_double_complex), intent(out), optional :: s((p + 1)*(p + 2)/2, *)
    complex(c_double_complex), intent(out), optional :: sp((p + 1)*(p + 2)/2, *)
    complex(c_double_complex), intent(out), optional :: gs(3, (p + 1)*(p + 2)/2, *)
    real(c_double), intent(out) :: est

! Local variables
    integer :: st

    est = -1
    peakmom_eval_point_moments = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. npts.lt.1) return
    peakmom_eval_point_moments = pm_err_null_argument
    if (.not.(present(s) .and. present(sp) .and. present(gs))) return
    call init()
    call pm_mom_point(reshape(vs, [3, 3]), p, cmplx(kre, kim, dp), pts(:, 1:npts), &
         to_opts(opts), s(:, 1:npts), sp(:, 1:npts), gs(:, :, 1:npts), est, st)
    peakmom_eval_point_moments = st

! Finished
    return
  end function peakmom_eval_point_moments


!=========================================================================================
! Plane-wave moments of vs at unit dirs (serial); est, status of pm_mom_pw.

  integer(c_int) function peakmom_eval_pw_moments(vs, kre, kim, p, ndir, dirs, opts, &
       pmom, est)
    implicit none

! Parameters
    real(c_double), intent(in) :: vs(9)
    real(c_double), value :: kre, kim
    integer(c_int), value :: p, ndir
    real(c_double), intent(in) :: dirs(3, *)
    type(peakmom_opts), intent(in) :: opts
    complex(c_double_complex), intent(out), optional :: pmom((p + 1)*(p + 2)/2, *)
    real(c_double), intent(out) :: est

! Local variables
    integer :: st

    est = -1
    peakmom_eval_pw_moments = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. ndir.lt.1) return
    peakmom_eval_pw_moments = pm_err_null_argument
    if (.not.present(pmom)) return
    call init()
    call pm_mom_pw(reshape(vs, [3, 3]), p, cmplx(kre, kim, dp), dirs(:, 1:ndir), &
         to_opts(opts), pmom(:, 1:ndir), est, st)
    peakmom_eval_pw_moments = st

! Finished
    return
  end function peakmom_eval_pw_moments


!=========================================================================================
! One tested pair through pm_tested_pair at the options given.

  integer(c_int) function peakmom_eval_tested_pair(vt, vs, kre, kim, fam_t, fam_s, p, &
       nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, opts, zl, znl, zk, znk, i4k, &
       i4nk, est)
    implicit none

! Parameters
    real(c_double), intent(in) :: vt(9), vs(9)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops
    type(c_ptr), value :: fkt, dft, dnxt, fks, dfs, dnxs, zl, znl, zk, znk, i4k, i4nk
    type(peakmom_opts), intent(in) :: opts
    real(c_double), intent(out) :: est

! Local variables
    complex(dp) :: wl(pm_max_bf, pm_max_bf), wnl(pm_max_bf, pm_max_bf)
    complex(dp) :: wk(pm_max_bf, pm_max_bf), wnk(pm_max_bf, pm_max_bf)
    real(dp) :: w4k(pm_max_bf, pm_max_bf), w4nk(pm_max_bf, pm_max_bf)
    complex(dp), pointer :: z(:, :)
    real(dp), pointer :: r(:, :)
    type(pm_family) :: ft, fs
    type(pm_opts) :: o
    integer :: st

    est = -1
    peakmom_eval_tested_pair = pm_err_invalid_argument
    if (p.lt.1 .or. p.gt.3 .or. ops.lt.1 .or. ops.gt.15 .or. &
         .not.(fam_ok(fam_t, p, nbf_t) .and. fam_ok(fam_s, p, nbf_s))) return
    peakmom_eval_tested_pair = pm_err_null_argument
    if (.not.(want(ops, 1, zl) .and. want(ops, 2, znl) .and. want(ops, 4, zk) .and. &
         want(ops, 8, znk) .and. want(ops, 4, i4k) .and. want(ops, 8, i4nk))) return
    if (fam_t.eq.0 .and. &
         .not.(c_associated(fkt) .and. c_associated(dft) .and. c_associated(dnxt))) return
    if (fam_s.eq.0 .and. &
         .not.(c_associated(fks) .and. c_associated(dfs) .and. c_associated(dnxs))) return
    call init()
    o = to_opts(opts)
    call side(fam_t, nbf_t, reshape(vt, [3, 3]), fkt, dft, dnxt, ft, st)
    if (st.eq.pm_status_ok) call side(fam_s, nbf_s, reshape(vs, [3, 3]), fks, dfs, dnxs, &
         fs, st)
    if (st.eq.pm_status_ok) call pm_tested_pair(reshape(vt, [3, 3]), &
         reshape(vs, [3, 3]), cmplx(kre, kim, dp), ft, fs, ops, o, pm_far_b(o%tol), wl, &
         wnl, wk, wnk, w4k, w4nk, est, st)
    peakmom_eval_tested_pair = st
    if (st.ne.pm_status_ok .and. st.ne.pm_err_tolerance_not_met) return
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

    subroutine side(family, nbf, v, fk, df, dnx, fam, st)
      integer, value :: family, nbf
      real(dp), intent(in) :: v(3, 3)
      type(c_ptr), value :: fk, df, dnx
      type(pm_family), intent(out) :: fam
      integer, intent(out) :: st
      real(dp), pointer :: f3(:, :, :), f2(:, :), g2(:, :)
      real(dp) :: d, c
      integer :: i, m

      call tri_check(v, d, c, st)
      if (st.ne.pm_status_ok) return
      if (family.eq.0) then
        m = (p + 1)*(p + 2)/2
        call c_f_pointer(fk, f3, [3, m, nbf])
        call c_f_pointer(df, f2, [m, nbf])
        call c_f_pointer(dnx, g2, [m, nbf])
        call pm_family_tables(p, nbf, f3, f2, g2, fam, st)
        fam%n = tri_normal(v)
        if (st.eq.pm_status_ok .and. .not.pm_tangential(fam)) st = pm_err_invalid_argument
      else
        call pm_family_rwg(v, family.eq.2, fam)
      end if
      fam%dm = d
      fam%cond = c
      do i = 1, 3
        fam%csum(i) = v(i, 1) + v(i, 2) + v(i, 3)
      end do
      fam%rad = tri_radius(v)
    end subroutine side
  end function peakmom_eval_tested_pair


!=========================================================================================
! Solver options from C options; non-positive snap ratio = default.

  pure function to_opts(c) result(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(in) :: c
    type(pm_opts) :: o

    o%tol = c%tol
    o%far_ratio = c%far_ratio
    if (c%snap.gt.0.0_dp) o%snap = c%snap
    o%fixed_order = c%fixed_order

! Finished
    return
  end function to_opts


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

end module test_shim
