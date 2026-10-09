! C ABI of the peakmom library.  Arrays are column-major, k is passed as (kre, kim), and
! every entry returns a status code (0 ok, 5 tolerance not met with the best values
! returned); the message of a failure is kept for peakmom_get_last_error.

module pm_api
! Constants
  use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_double, &
       c_double_complex, c_f_pointer, c_funloc, c_funptr, c_int, c_loc, c_ptr
  use pm_kinds, only: dp, pm_status_ok, pm_err_null_argument, pm_err_invalid_argument, &
       pm_err_tolerance_not_met
! Interfaces
  use pm_shapes, only: pm_max_shapes
  use pm_geom, only: tri_check, tri_normal, tri_radius
  use pm_far, only: pm_far_b
  use pm_moments, only: pm_opts, pm_mom_pair, pm_mom_far, pm_mom_point, pm_mom_pw
  use pm_compose, only: pm_max_bf, pm_family, pm_family_rwg, pm_family_tables, &
       pm_tangential, pm_far_pair, pm_tested_pair, pm_tested_far

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: peakmom_opts
  public :: peakmom_version
  public :: peakmom_get_last_error
  public :: peakmom_opts_default
  public :: peakmom_basis_builtin
  public :: peakmom_eval_moments_pair
  public :: peakmom_eval_point_moments
  public :: peakmom_eval_pw_moments
  public :: peakmom_eval_tested_pair
  public :: peakmom_eval_tested_pairs
  public :: peakmom_eval_tested_blocks

! Constant definitions
  integer, parameter :: version(3) = [1, 2, 0]
  integer, parameter :: basis_tables = 0
  integer, parameter :: basis_rwg = 1
  integer, parameter :: basis_nxrwg = 2
  integer, parameter :: pw_chunk = 64
! Test and source triangles of the tile a loop item of the grid job covers; far pairs
! integrated together: far_size over the square of their shape count.
  integer, parameter :: tile_t = 16
  integer, parameter :: tile_s = 4
  integer, parameter :: far_size = 144
  character(len=25), parameter :: status_text(0:6) = [character(len=25) :: '', &
       'null argument', 'invalid argument', 'nonfinite input or result', &
       'degenerate triangle', 'tolerance not met', 'overlapping triangles']

! Type definitions
! C options: tolerance, far ratio, snapping ratio of shared vertices (0: the default),
! fixed quadrature order (0: adaptive) and threads of the batched entries (0: automatic).
  type, bind(c) :: peakmom_opts
    real(c_double) :: tol, far_ratio, snap
    integer(c_int) :: fixed_order, threads
  end type peakmom_opts

! Batched tested-pair job over nt test and ns source triangles: pair i is (i, i) of the
! stacked lists (grid false) or (it, is) = (mod(i - 1, nt) + 1, (i - 1)/nt + 1) of the
! two lists (grid true); with sym only is >= it is computed.  The last index of every
! array view is the triangle (vt, vs as 3 x 3 vertex columns, tables) or the pair
! (blocks, est, status).
  type pairs_job
    integer :: fam_t, fam_s, p, nbf_t, nbf_s, ops, nt, ns
    logical :: grid, sym
    complex(dp) :: k
    real(dp) :: b
    type(pm_opts) :: o
    ! Caller arrays, all contiguous.
    real(dp), pointer, contiguous :: vt(:, :, :), vs(:, :, :), est(:)
    integer, pointer, contiguous :: status(:)
    real(dp), pointer, contiguous :: fkt(:, :, :, :), dft(:, :, :), dnxt(:, :, :)
    real(dp), pointer, contiguous :: fks(:, :, :, :), dfs(:, :, :), dnxs(:, :, :)
    complex(dp), pointer, contiguous :: zl(:, :, :), znl(:, :, :), zk(:, :, :)
    complex(dp), pointer, contiguous :: znk(:, :, :)
    real(dp), pointer, contiguous :: i4k(:, :, :), i4nk(:, :, :)
  end type pairs_job

! Point-potential and plane-wave jobs of one triangle; item i is a point or a chunk of
! pw_chunk directions.
  type points_job
    integer :: p, n
    complex(dp) :: k
    type(pm_opts) :: o
    real(dp) :: ps(3, 3)
    real(dp), pointer :: pts(:, :), est(:)
    integer, pointer :: status(:)
    complex(dp), pointer :: s(:, :), sp(:, :), gs(:, :, :), pmom(:, :)
  end type points_job

! Interface definitions
! pm_init fills the quadrature tables once; pm_parallel_for runs body(ctx, i), i = 1..n,
! on the calling thread and up to nt - 1 pool threads (nt <= 0: OMP_NUM_THREADS or the
! available CPUs); pm_fpenv_enter sets the floating-point environment of the library and
! returns the previous one.
  interface
    subroutine init() bind(c, name='pm_init')
      implicit none
    end subroutine init

    subroutine parallel_for(n, nt, body, ctx) bind(c, name='pm_parallel_for')
      import :: c_int, c_funptr, c_ptr
      implicit none
      integer(c_int), value :: n, nt
      type(c_funptr), value :: body
      type(c_ptr), value :: ctx
    end subroutine parallel_for

    integer(c_int) function fpenv_enter() bind(c, name='pm_fpenv_enter')
      import :: c_int
      implicit none
    end function fpenv_enter

    subroutine fpenv_leave(saved) bind(c, name='pm_fpenv_leave')
      import :: c_int
      implicit none
      integer(c_int), value :: saved
    end subroutine fpenv_leave

    subroutine lasterr_set(msg, n) bind(c, name='pm_lasterr_set')
      import :: c_char, c_int
      implicit none
      character(kind=c_char), intent(in) :: msg(*)
      integer(c_int), value :: n
    end subroutine lasterr_set

    integer(c_int) function lasterr_get(buf, n) bind(c, name='pm_lasterr_get')
      import :: c_char, c_int
      implicit none
      character(kind=c_char), intent(inout) :: buf(*)
      integer(c_int), value :: n
    end function lasterr_get
  end interface

contains

!=========================================================================================
! Library version major.minor.patch.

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
! Last error message of the calling thread into buf, at most buflen - 1 characters and a
! NUL; returns the length of the message.

  integer(c_int) function peakmom_get_last_error(buf, buflen) &
       bind(c, name='peakmom_get_last_error')
    implicit none

! Parameters
    character(kind=c_char), intent(inout) :: buf(*)
    integer(c_int), value :: buflen

    peakmom_get_last_error = lasterr_get(buf, buflen)

! Finished
    return
  end function peakmom_get_last_error


!=========================================================================================
! Default options: tol, far_ratio and snap of pm_opts, every integer field 0.

  integer(c_int) function peakmom_opts_default(o) bind(c, name='peakmom_opts_default')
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
! Half-RWG (family 1) or n x RWG (family 2) functions of the triangle vertices: p = 1,
! nbf = 3 and the nodal tables fk(3, 3, 3), df(3, 3) = div f, dnxf(3, 3) = div(n x f).

  integer(c_int) function peakmom_basis_builtin(family, vertices, p, nbf, fk, df, dnxf) &
       bind(c, name='peakmom_basis_builtin')
    implicit none

! Parameters
    integer(c_int), value :: family
    real(c_double), intent(in) :: vertices(9)
    integer(c_int), intent(out) :: p, nbf
    real(c_double), intent(out) :: fk(3, 3, 3), df(3, 3), dnxf(3, 3)

! Local variables
    type(pm_family) :: fam
    real(dp) :: d, c
    integer :: fp, st

    if (family.ne.basis_rwg .and. family.ne.basis_nxrwg) then
      peakmom_basis_builtin = report(pm_err_invalid_argument, &
           'peakmom_basis_builtin: family must be RWG or nxRWG')
      return
    end if
    fp = fpenv_enter()
    call tri_check(reshape(vertices, [3, 3]), d, c, st)
    if (st.eq.pm_status_ok) then
      call pm_family_rwg(reshape(vertices, [3, 3]), family.eq.basis_nxrwg, fam)
      p = fam%p
      nbf = fam%nbf
      fk = fam%fk(:, 1:3, 1:3)
      df = fam%df(1:3, 1:3)
      dnxf = fam%dnxf(1:3, 1:3)
    end if
    call fpenv_leave(fp)
    peakmom_basis_builtin = report(st, 'peakmom_basis_builtin')

! Finished
    return
  end function peakmom_basis_builtin


!=========================================================================================
! Moment matrices A, C (m, m) and B, D (m, m, 3), m = (p + 1)(p + 2)/2, of the triangles
! vt and vs; parts selects A 1, B 2, C 4, D 8, each written through its pointer.

  integer(c_int) function peakmom_eval_moments_pair(vt, vs, kre, kim, p, parts, opts, a, &
       b, c, d, est) bind(c, name='peakmom_eval_moments_pair')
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
    integer :: fp, st, m

    if (p.lt.1 .or. p.gt.3 .or. parts.lt.1 .or. parts.gt.15) then
      peakmom_eval_moments_pair = report(pm_err_invalid_argument, &
           'peakmom_eval_moments_pair: bad p or parts')
      return
    end if
    if (.not.(want(parts, 1, a) .and. want(parts, 2, b) .and. want(parts, 4, c) .and. &
         want(parts, 8, d))) then
      peakmom_eval_moments_pair = report(pm_err_null_argument, &
           'peakmom_eval_moments_pair: null requested output')
      return
    end if
    m = (p + 1)*(p + 2)/2
    call init()
    fp = fpenv_enter()
    call pm_mom_pair(reshape(vt, [3, 3]), reshape(vs, [3, 3]), p, cmplx(kre, kim, dp), &
         parts, to_opts(opts), wa, wb, wc, wd, est, st)
    call fpenv_leave(fp)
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
    peakmom_eval_moments_pair = report(st, 'peakmom_eval_moments_pair')

! Finished
    return
  end function peakmom_eval_moments_pair


!=========================================================================================
! Point potentials S, S' (m, npts) and grad S (3, m, npts) of the triangle vs at the
! points pts(3, npts), on opts%threads threads; each output is requested (none null).

  integer(c_int) function peakmom_eval_point_moments(vs, kre, kim, p, npts, pts, opts, &
       s, sp, gs, est) bind(c, name='peakmom_eval_point_moments')
    implicit none

! Parameters
    real(c_double), intent(in) :: vs(9)
    real(c_double), value :: kre, kim
    integer(c_int), value :: p, npts
    real(c_double), intent(in), target :: pts(3, *)
    type(peakmom_opts), intent(in) :: opts
    complex(c_double_complex), intent(out), target, optional :: s((p + 1)*(p + 2)/2, *)
    complex(c_double_complex), intent(out), target, optional :: sp((p + 1)*(p + 2)/2, *)
    complex(c_double_complex), intent(out), target, optional :: &
         gs(3, (p + 1)*(p + 2)/2, *)
    real(c_double), intent(out) :: est

! Local variables
    type(points_job), target :: job
    real(dp), allocatable, target :: e(:)
    integer, allocatable, target :: st(:)

    if (p.lt.1 .or. p.gt.3 .or. npts.lt.1) then
      peakmom_eval_point_moments = report(pm_err_invalid_argument, &
           'peakmom_eval_point_moments: bad p or npts')
      return
    end if
    if (.not.(present(s) .and. present(sp) .and. present(gs))) then
      peakmom_eval_point_moments = report(pm_err_null_argument, &
           'peakmom_eval_point_moments: null requested output')
      return
    end if
    allocate (e(npts), st(npts))
    call setup_points(job, vs, kre, kim, p, npts, opts, e, st)
    job%pts => pts(:, 1:npts)
    job%s => s(:, 1:npts)
    job%sp => sp(:, 1:npts)
    job%gs => gs(:, :, 1:npts)
    call parallel_for(npts, opts%threads, c_funloc(point_i), c_loc(job))
    peakmom_eval_point_moments = finish(e, st, 1, npts, est, &
         'peakmom_eval_point_moments', 'points')

! Finished
    return
  end function peakmom_eval_point_moments


!=========================================================================================
! Plane-wave moments P_j(d) = int N_j exp(ik d.y) (m, ndir) of the triangle vs for the
! unit directions dirs(3, ndir), on opts%threads threads; pmom is requested (not null).

  integer(c_int) function peakmom_eval_pw_moments(vs, kre, kim, p, ndir, dirs, opts, &
       pmom, est) bind(c, name='peakmom_eval_pw_moments')
    implicit none

! Parameters
    real(c_double), intent(in) :: vs(9)
    real(c_double), value :: kre, kim
    integer(c_int), value :: p, ndir
    real(c_double), intent(in), target :: dirs(3, *)
    type(peakmom_opts), intent(in) :: opts
    complex(c_double_complex), intent(out), target, optional :: &
         pmom((p + 1)*(p + 2)/2, *)
    real(c_double), intent(out) :: est

! Local variables
    type(points_job), target :: job
    real(dp), allocatable, target :: e(:)
    integer, allocatable, target :: st(:)
    integer :: nchunk

    if (p.lt.1 .or. p.gt.3 .or. ndir.lt.1) then
      peakmom_eval_pw_moments = report(pm_err_invalid_argument, &
           'peakmom_eval_pw_moments: bad p or ndir')
      return
    end if
    if (.not.present(pmom)) then
      peakmom_eval_pw_moments = report(pm_err_null_argument, &
           'peakmom_eval_pw_moments: null requested output')
      return
    end if
    nchunk = (ndir + pw_chunk - 1)/pw_chunk
    allocate (e(nchunk), st(nchunk))
    call setup_points(job, vs, kre, kim, p, ndir, opts, e, st)
    job%pts => dirs(:, 1:ndir)
    job%pmom => pmom(:, 1:ndir)
    call parallel_for(nchunk, opts%threads, c_funloc(pw_i), c_loc(job))
    peakmom_eval_pw_moments = finish(e, st, pw_chunk, ndir, est, &
         'peakmom_eval_pw_moments', 'directions')

! Finished
    return
  end function peakmom_eval_pw_moments


!=========================================================================================
! Tested blocks of a single pair: peakmom_eval_tested_pairs with npairs = 1, its
! messages under its own name and without counts.

  integer(c_int) function peakmom_eval_tested_pair(vt, vs, kre, kim, fam_t, fam_s, p, &
       nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, opts, zl, znl, zk, znk, i4k, &
       i4nk, est) bind(c, name='peakmom_eval_tested_pair')
    implicit none

! Parameters
    real(c_double), intent(in) :: vt(9), vs(9)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops
    type(c_ptr), value :: fkt, dft, dnxt, fks, dfs, dnxs, zl, znl, zk, znk, i4k, i4nk
    type(peakmom_opts), intent(in) :: opts
    real(c_double), intent(out) :: est

! Local variables
    real(dp) :: e(1)
    integer :: st(1)

    peakmom_eval_tested_pair = tested_batch(.false., 0, 1, 1, vt, vs, kre, kim, fam_t, &
         fam_s, p, nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, opts, zl, znl, zk, &
         znk, i4k, i4nk, e, st, 'peakmom_eval_tested_pair', '')
    est = e(1)

! Finished
    return
  end function peakmom_eval_tested_pair


!=========================================================================================
! Tested blocks L, nL, K, nK (ops 1, 2, 4, 8) and identity terms i4k, i4nk of npairs pairs
! on opts%threads threads, stacked per pair: vt, vs (9, npairs), tables (..., npairs),
! blocks (nbf_t, nbf_s, npairs), est and status (npairs).

  integer(c_int) function peakmom_eval_tested_pairs(npairs, vt, vs, kre, kim, fam_t, &
       fam_s, p, nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, opts, zl, znl, zk, &
       znk, i4k, i4nk, est, status) bind(c, name='peakmom_eval_tested_pairs')
    implicit none

! Parameters
    integer(c_int), value :: npairs
    real(c_double), intent(in), target :: vt(9, *), vs(9, *)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops
    type(c_ptr), value :: fkt, dft, dnxt, fks, dfs, dnxs, zl, znl, zk, znk, i4k, i4nk
    type(peakmom_opts), intent(in) :: opts
    real(c_double), intent(out), target :: est(*)
    integer(c_int), intent(out), target :: status(*)

    peakmom_eval_tested_pairs = tested_batch(.false., 0, npairs, npairs, vt, vs, kre, &
         kim, fam_t, fam_s, p, nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, opts, &
         zl, znl, zk, znk, i4k, i4nk, est, status, 'peakmom_eval_tested_pairs', 'pairs')

! Finished
    return
  end function peakmom_eval_tested_pairs


!=========================================================================================
! Tested blocks of every pair (it, is) of nt test and ns source triangles on
! opts%threads threads: vt (9, nt), vs (9, ns), tables (..., nt) and (..., ns), blocks
! (nbf_t, nbf_s, nt, ns), est and status (nt, ns).  With sym = 1 (nt = ns, the same
! family on both sides, ops within L and K) only is >= it is computed and the rest is
! the transpose of its mirror pair.

  integer(c_int) function peakmom_eval_tested_blocks(nt, vt, ns, vs, kre, kim, fam_t, &
       fam_s, p, nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, sym, opts, zl, znl, &
       zk, znk, i4k, i4nk, est, status) bind(c, name='peakmom_eval_tested_blocks')
    implicit none

! Parameters
    integer(c_int), value :: nt, ns
    real(c_double), intent(in), target :: vt(9, *), vs(9, *)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops, sym
    type(c_ptr), value :: fkt, dft, dnxt, fks, dfs, dnxs, zl, znl, zk, znk, i4k, i4nk
    type(peakmom_opts), intent(in) :: opts
    real(c_double), intent(out), target :: est(*)
    integer(c_int), intent(out), target :: status(*)

    if (sym.ne.0 .and. (nt.ne.ns .or. fam_t.ne.fam_s .or. nbf_t.ne.nbf_s .or. &
         iand(ops, 10).ne.0 .or. (fam_t.eq.basis_tables .and. .not.(c_associated(fkt, &
         fks) .and. c_associated(dft, dfs) .and. c_associated(dnxt, dnxs))))) then
      peakmom_eval_tested_blocks = report(pm_err_invalid_argument, &
           'peakmom_eval_tested_blocks: sym needs equal lists and families, ops in L, K')
      return
    end if
    peakmom_eval_tested_blocks = tested_batch(.true., sym, nt, ns, vt, vs, kre, kim, &
         fam_t, fam_s, p, nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, opts, zl, &
         znl, zk, znk, i4k, i4nk, est, status, 'peakmom_eval_tested_blocks', 'pairs')

! Finished
    return
  end function peakmom_eval_tested_blocks


!=========================================================================================
! The batched job of peakmom_eval_tested_pairs (grid false: nt = ns = npairs) and
! peakmom_eval_tested_blocks (grid true); name labels the messages, which count the
! items not at status 0 unless items is empty (a single pair).

  integer(c_int) function tested_batch(grid, sym, nt, ns, vt, vs, kre, kim, fam_t, &
       fam_s, p, nbf_t, nbf_s, fkt, dft, dnxt, fks, dfs, dnxs, ops, opts, zl, znl, zk, &
       znk, i4k, i4nk, est, status, name, items)
    implicit none

! Parameters
    logical, value :: grid
    integer(c_int), value :: sym, nt, ns
    real(c_double), intent(in), target :: vt(9, *), vs(9, *)
    real(c_double), value :: kre, kim
    integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops
    type(c_ptr), value :: fkt, dft, dnxt, fks, dfs, dnxs, zl, znl, zk, znk, i4k, i4nk
    type(peakmom_opts), intent(in) :: opts
    real(c_double), intent(out), target :: est(*)
    integer(c_int), intent(out), target :: status(*)
    character(len=*), intent(in) :: name, items

! Local variables
    type(pairs_job), target :: job
    integer :: npairs, m
    character(len=160) :: msg

    npairs = merge(nt*ns, nt, grid)
    if (nt.lt.1 .or. ns.lt.1 .or. p.lt.1 .or. p.gt.3 .or. ops.lt.1 .or. ops.gt.15 .or. &
         .not.(fam_ok(fam_t, p, nbf_t) .and. fam_ok(fam_s, p, nbf_s))) then
      tested_batch = report(pm_err_invalid_argument, &
           name//': bad counts, p, ops or family')
      return
    end if
    if (.not.(want(ops, 1, zl) .and. want(ops, 2, znl) .and. want(ops, 4, zk) .and. &
         want(ops, 8, znk) .and. want(ops, 4, i4k) .and. want(ops, 8, i4nk)) .or. &
         (fam_t.eq.basis_tables .and. &
         .not.(c_associated(fkt) .and. c_associated(dft) .and. c_associated(dnxt))) .or. &
         (fam_s.eq.basis_tables .and. &
         .not.(c_associated(fks) .and. c_associated(dfs) .and. c_associated(dnxs)))) then
      tested_batch = report(pm_err_null_argument, name//': null block or table')
      return
    end if
    call init()
    m = (p + 1)*(p + 2)/2
    if (fam_t.eq.basis_tables) then
      call c_f_pointer(fkt, job%fkt, [3, m, nbf_t, nt])
      call c_f_pointer(dft, job%dft, [m, nbf_t, nt])
      call c_f_pointer(dnxt, job%dnxt, [m, nbf_t, nt])
    end if
    if (fam_s.eq.basis_tables) then
      call c_f_pointer(fks, job%fks, [3, m, nbf_s, ns])
      call c_f_pointer(dfs, job%dfs, [m, nbf_s, ns])
      call c_f_pointer(dnxs, job%dnxs, [m, nbf_s, ns])
    end if
    if (iand(ops, 1).ne.0) call c_f_pointer(zl, job%zl, [nbf_t, nbf_s, npairs])
    if (iand(ops, 2).ne.0) call c_f_pointer(znl, job%znl, [nbf_t, nbf_s, npairs])
    if (iand(ops, 4).ne.0) call c_f_pointer(zk, job%zk, [nbf_t, nbf_s, npairs])
    if (iand(ops, 4).ne.0) call c_f_pointer(i4k, job%i4k, [nbf_t, nbf_s, npairs])
    if (iand(ops, 8).ne.0) call c_f_pointer(znk, job%znk, [nbf_t, nbf_s, npairs])
    if (iand(ops, 8).ne.0) call c_f_pointer(i4nk, job%i4nk, [nbf_t, nbf_s, npairs])
    job%vt(1:3, 1:3, 1:nt) => vt(:, 1:nt)
    job%vs(1:3, 1:3, 1:ns) => vs(:, 1:ns)
    job%est => est(1:npairs)
    job%status => status(1:npairs)
    job%grid = grid
    job%sym = sym.ne.0
    job%nt = nt
    job%ns = ns
    job%fam_t = fam_t
    job%fam_s = fam_s
    job%p = p
    job%nbf_t = nbf_t
    job%nbf_s = nbf_s
    job%ops = ops
    job%k = cmplx(kre, kim, dp)
    job%o = to_opts(opts)
    job%b = pm_far_b(job%o%tol)
    call parallel_for(merge((nt + tile_t - 1)/tile_t*((ns + tile_s - 1)/tile_s), npairs, &
         grid), opts%threads, c_funloc(tested_tile_i), c_loc(job))

    ! Returned: the first pair error other than tolerance not met, else tolerance not met
    ! when any pair missed it.
    tested_batch = worst_of(status(1:npairs))
    if (tested_batch.ne.pm_status_ok .and. len(items).eq.0) then
      tested_batch = report(tested_batch, name)
    else if (tested_batch.ne.pm_status_ok) then
      write (msg, '(a,i0,a,i0,4a)') name//': ', count(status(1:npairs).ne.pm_status_ok), &
           ' of ', npairs, ' ', items, ': ', trim(status_text(tested_batch))
      tested_batch = report(tested_batch, trim(msg))
    end if

! Finished
    return
  end function tested_batch


!=========================================================================================
! Item c of the tested_batch job ctx, the loop body of pm_parallel_for: one pair of the
! stacked lists, or a tile of up to tile_t test by tile_s source triangles of the
! grid.  A triangle of a tile is checked and its family built once (side), and the far
! pairs of one source triangle that share a rule degree are integrated together
! (pm_mom_far), with the same values as alone.  With sym the pair (it, is >= it) also
! writes its mirror (is, it), the transposes (- for i4k).

  subroutine tested_tile_i(ctx, c) bind(c, name='pm_tested_tile_i')
    implicit none

! Parameters
    type(c_ptr), value :: ctx
    integer(c_int), value :: c

! Local variables
    type(pairs_job), pointer :: job
    complex(dp) :: wl(pm_max_bf, pm_max_bf), wnl(pm_max_bf, pm_max_bf)
    complex(dp) :: wk(pm_max_bf, pm_max_bf), wnk(pm_max_bf, pm_max_bf)
    real(dp) :: w4k(pm_max_bf, pm_max_bf), w4nk(pm_max_bf, pm_max_bf)
    type(pm_family) :: ft(tile_t), fs
    type(pm_far_pair) :: far(tile_t)
    real(dp) :: tt(3, 3, tile_t), ts(3, 3)
    integer :: idx(tile_t), fdx(tile_t), stt(tile_t), sts, st, nf, nc, m, n
    integer :: i, it, is, j, j0, t0, t1, s0, s1, jt

    call c_f_pointer(ctx, job)
    t0 = c
    t1 = c
    s0 = c
    s1 = c
    if (job%grid) then
      nc = (job%nt + tile_t - 1)/tile_t
      t0 = tile_t*mod(c - 1, nc) + 1
      t1 = min(t0 + tile_t - 1, job%nt)
      s0 = tile_s*((c - 1)/nc) + 1
      s1 = min(s0 + tile_s - 1, job%ns)
    end if
    stt = -1
    m = (job%p + 1)*(job%p + 2)/2

    ! Per source triangle every pair but the far ones, which are left in far with the
    ! index fdx of their family in ft.
    do is = s0, s1
      if (job%sym .and. is.lt.t0) cycle
      ts = job%vs(:, :, is)
      call side(job%fam_s, job%nbf_s, ts, job%fks, job%dfs, job%dnxs, is, fs, sts)
      nf = 0
      do it = t0, t1
        if (job%sym .and. is.lt.it) cycle
        jt = it - t0 + 1
        i = merge(job%nt*(is - 1) + it, it, job%grid)
        job%est(i) = -1
        st = sts
        if (stt(jt).eq.-1) then
          tt(:, :, jt) = job%vt(:, :, it)
          if (st.eq.pm_status_ok) call side(job%fam_t, job%nbf_t, tt(:, :, jt), job%fkt, &
               job%dft, job%dnxt, it, ft(jt), stt(jt))
        end if
        if (st.eq.pm_status_ok) st = stt(jt)
        if (st.eq.pm_status_ok) call pm_tested_pair(tt(:, :, jt), ts, &
             job%k, ft(jt), fs, job%ops, job%o, job%b, wl, wnl, wk, wnk, w4k, w4nk, &
             job%est(i), st, far(nf + 1))
        if (st.eq.pm_status_ok .and. far(nf + 1)%deg.gt.0) then
          nf = nf + 1
          idx(nf) = i
          fdx(nf) = jt
        else
          call store(i, st)
        end if
      end do

      ! The far pairs of this source triangle, those of one degree at a time; deg = 0
      ! marks the ones done.
      do j0 = 1, nf
        if (far(j0)%deg.eq.0) cycle
        block
          complex(dp) :: a(m, m, max(1, far_size/m**2)), g(3, m, m, max(1, far_size/m**2))
          real(dp) :: qt(3, 3, size(a, 3)), rate(size(a, 3)), est(size(a, 3))
          real(dp) :: rd(size(a, 3)), cnd(size(a, 3))
          integer :: member(size(a, 3)), status(size(a, 3))

          n = 0
          do j = j0, nf
            if (far(j)%deg.eq.far(j0)%deg .and. n.lt.size(a, 3)) then
              n = n + 1
              member(n) = j
              qt(:, :, n) = far(j)%pt
              rate(n) = far(j)%rate
              rd(n) = far(j)%r
              cnd(n) = far(j)%cond
            end if
          end do
          call pm_mom_far(n, qt, far(j0)%ps, job%p, job%k, far(j0)%deg, rate, rd, cnd, &
               iand(job%ops, 14).ne.0, job%o, a, g, est, status)
          do j = 1, n
            i = idx(member(j))
            call pm_tested_far(job%k, ft(fdx(member(j))), fs, job%ops, a(:, :, j), &
                 g(:, :, :, j), wl, wnl, wk, wnk, w4k, w4nk)
            job%est(i) = est(j)
            call store(i, status(j))
            far(member(j))%deg = 0
          end do
        end block
      end do
    end do

! Finished
    return

  contains

!=========================================================================================
! Status st of triangle v and its family fam, built in or tables j of the caller, with the
! normal and the diameter of v; tables must be tangential to the normal.

    subroutine side(family, nbf, v, fk, df, dnx, j, fam, st)
      implicit none

! Parameters
      integer, value :: family, nbf, j
      real(dp), intent(in) :: v(3, 3)
      real(dp), pointer, intent(in) :: fk(:, :, :, :), df(:, :, :), dnx(:, :, :)
      type(pm_family), intent(out) :: fam
      integer, intent(out) :: st

! Local variables
      real(dp) :: d, c
      integer :: i

      call tri_check(v, d, c, st)
      if (st.ne.pm_status_ok) return
      if (family.eq.basis_tables) then
        call pm_family_tables(job%p, nbf, fk(:, :, :, j), df(:, :, j), dnx(:, :, j), &
             fam, st)
        fam%n = tri_normal(v)
        if (st.eq.pm_status_ok .and. .not.pm_tangential(fam)) st = pm_err_invalid_argument
      else
        call pm_family_rwg(v, family.eq.basis_nxrwg, fam)
      end if
      fam%dm = d
      fam%cond = c
      do i = 1, 3
        fam%csum(i) = v(i, 1) + v(i, 2) + v(i, 3)
      end do
      fam%rad = tri_radius(v)

! Finished
      return
    end subroutine side


!=========================================================================================
! Blocks, estimate and status st of pair i into the job, with its mirror under sym.

    subroutine store(i, st)
      implicit none

! Parameters
      integer, value :: i, st

! Local variables
      integer :: nt, ns, q

      q = merge(is + job%nt*(i - job%nt*(is - 1) - 1), i, job%sym)
      if (st.eq.pm_status_ok .or. st.eq.pm_err_tolerance_not_met) then
        nt = job%nbf_t
        ns = job%nbf_s
        if (iand(job%ops, 1).ne.0) job%zl(:, :, i) = wl(1:nt, 1:ns)
        if (iand(job%ops, 2).ne.0) job%znl(:, :, i) = wnl(1:nt, 1:ns)
        if (iand(job%ops, 4).ne.0) job%zk(:, :, i) = wk(1:nt, 1:ns)
        if (iand(job%ops, 4).ne.0) job%i4k(:, :, i) = w4k(1:nt, 1:ns)
        if (iand(job%ops, 8).ne.0) job%znk(:, :, i) = wnk(1:nt, 1:ns)
        if (iand(job%ops, 8).ne.0) job%i4nk(:, :, i) = w4nk(1:nt, 1:ns)
        if (q.ne.i) then
          if (iand(job%ops, 1).ne.0) job%zl(:, :, q) = transpose(wl(1:nt, 1:ns))
          if (iand(job%ops, 4).ne.0) job%zk(:, :, q) = transpose(wk(1:nt, 1:ns))
          if (iand(job%ops, 4).ne.0) job%i4k(:, :, q) = -transpose(w4k(1:nt, 1:ns))
        end if
      end if
      job%est(q) = job%est(i)
      job%status(i) = st
      job%status(q) = st

! Finished
      return
    end subroutine store
  end subroutine tested_tile_i


!=========================================================================================
! The common part of the point and plane-wave jobs: triangle, k, order, options and the
! per-item estimates e and statuses st.

  subroutine setup_points(job, vs, kre, kim, p, n, opts, e, st)
    implicit none

! Parameters
    type(points_job), intent(out) :: job
    real(c_double), intent(in) :: vs(9)
    real(c_double), value :: kre, kim
    integer(c_int), value :: p, n
    type(peakmom_opts), intent(in) :: opts
    real(dp), intent(in), target :: e(:)
    integer, intent(in), target :: st(:)

    call init()
    job%ps = reshape(vs, [3, 3])
    job%k = cmplx(kre, kim, dp)
    job%p = p
    job%n = n
    job%o = to_opts(opts)
    job%est => e
    job%status => st

! Finished
    return
  end subroutine setup_points


!=========================================================================================
! Point i of the point-potential job ctx.

  subroutine point_i(ctx, i) bind(c, name='pm_point_i')
    implicit none

! Parameters
    type(c_ptr), value :: ctx
    integer(c_int), value :: i

! Local variables
    type(points_job), pointer :: job
    integer :: fp

    call c_f_pointer(ctx, job)
    fp = fpenv_enter()
    call pm_mom_point(job%ps, job%p, job%k, job%pts(:, i:i), job%o, job%s(:, i:i), &
         job%sp(:, i:i), job%gs(:, :, i:i), job%est(i), job%status(i))
    call fpenv_leave(fp)

! Finished
    return
  end subroutine point_i


!=========================================================================================
! Chunk i of pw_chunk directions of the plane-wave job ctx.

  subroutine pw_i(ctx, i) bind(c, name='pm_pw_i')
    implicit none

! Parameters
    type(c_ptr), value :: ctx
    integer(c_int), value :: i

! Local variables
    type(points_job), pointer :: job
    integer :: fp, j0, j1

    call c_f_pointer(ctx, job)
    j0 = pw_chunk*(i - 1) + 1
    j1 = min(pw_chunk*i, job%n)
    fp = fpenv_enter()
    call pm_mom_pw(job%ps, job%p, job%k, job%pts(:, j0:j1), job%o, job%pmom(:, j0:j1), &
         job%est(i), job%status(i))
    call fpenv_leave(fp)

! Finished
    return
  end subroutine pw_i


!=========================================================================================
! Status of a job over n items in chunks of chunk (the last one shorter), e and st per
! chunk: the largest estimate and the worst status (the first error other than tolerance
! not met, else tolerance not met when any chunk missed it), with the message name: nbad
! of n items: text, nbad the items of the chunks not at status 0.

  integer function finish(e, st, chunk, n, est, name, items)
    implicit none

! Parameters
    real(dp), intent(in) :: e(:)
    integer, intent(in) :: st(:)
    integer, value :: chunk, n
    real(dp), intent(out) :: est
    character(len=*), intent(in) :: name, items

! Local variables
    character(len=160) :: msg
    integer :: i, nbad

    est = maxval(e)
    finish = worst_of(st)
    if (finish.ne.pm_status_ok) then
      nbad = 0
      do i = 1, size(st)
        if (st(i).ne.pm_status_ok) nbad = nbad + min(chunk, n - chunk*(i - 1))
      end do
      write (msg, '(a,i0,a,i0,4a)') name//': ', nbad, ' of ', n, ' ', items, ': ', &
           trim(status_text(finish))
      finish = report(finish, trim(msg))
    end if

! Finished
    return
  end function finish


!=========================================================================================
! The first status other than ok and tolerance not met, else tolerance not met when
! present, else ok.

  pure integer function worst_of(st)
    implicit none

! Parameters
    integer, intent(in) :: st(:)

! Local variables
    integer :: i

    worst_of = pm_status_ok
    do i = 1, size(st)
      if (st(i).ne.pm_status_ok .and. (worst_of.eq.pm_status_ok .or. &
           worst_of.eq.pm_err_tolerance_not_met)) worst_of = st(i)
    end do

! Finished
    return
  end function worst_of


!=========================================================================================
! Solver options of the C options struct; a snap ratio that is not positive is the
! default.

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
! False when bit is set in mask and ptr is null.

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
! True for caller tables with 1 <= nbf <= pm_max_bf and for the built-in families with
! p = 1 and nbf = 3.

  pure logical function fam_ok(fam, p, nbf)
    implicit none

! Parameters
    integer, value :: fam, p, nbf

    fam_ok = (fam.eq.basis_tables .and. nbf.ge.1 .and. nbf.le.pm_max_bf) .or. &
         ((fam.eq.basis_rwg .or. fam.eq.basis_nxrwg) .and. p.eq.1 .and. nbf.eq.3)

! Finished
    return
  end function fam_ok


!=========================================================================================
! Status st; a status other than ok stores ctx as the last error of the thread, followed
! by the text of st when ctx holds no colon.

  integer function report(st, ctx)
    implicit none

! Parameters
    integer, value :: st
    character(len=*), intent(in) :: ctx

! Local variables
    character(len=256) :: s

    report = st
    if (st.eq.pm_status_ok) return
    s = ctx
    if (st.ge.1 .and. st.le.6 .and. index(ctx, ':').eq.0) then
      s = ctx//': '//trim(status_text(st))
    end if
    call lasterr_set(s, len_trim(s))

! Finished
    return
  end function report

end module pm_api
