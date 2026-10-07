! Fortran interface of the C ABI of peakmom.dll (peakmom.h): compile it with the caller
! and link the DLL.  Arrays are passed whole in any rank (vertices (3, 3, n), blocks
! (nbf_t, nbf_s, nt, ns), ...); outputs that are not requested and the tables of the
! built-in families are left out by keyword.

module peakmom
! Constants
  use, intrinsic :: iso_c_binding, only: c_char, c_double, c_double_complex, c_int

  implicit none

! Declare all entities private by default.
  private

! Declare the public entities.
  public :: peakmom_opts
  public :: peakmom_version, peakmom_cpu_v3, peakmom_cpu_v4, peakmom_get_last_error
  public :: peakmom_opts_default
  public :: peakmom_basis_builtin, peakmom_eval_moments_pair, peakmom_eval_point_moments
  public :: peakmom_eval_pw_moments, peakmom_eval_tested_pair, peakmom_eval_tested_pairs
  public :: peakmom_eval_tested_blocks

! Constant definitions
! Status codes, basis families, moment parts and operator bits.
  integer(c_int), parameter, public :: peakmom_ok = 0, peakmom_null_argument = 1, &
       peakmom_invalid_argument = 2, peakmom_nonfinite = 3, peakmom_degenerate = 4, &
       peakmom_not_met = 5, peakmom_overlapping = 6
  integer(c_int), parameter, public :: peakmom_tables = 0, peakmom_rwg = 1, &
       peakmom_nxrwg = 2
  integer(c_int), parameter, public :: peakmom_part_a = 1, peakmom_part_b = 2, &
       peakmom_part_c = 4, peakmom_part_d = 8
  integer(c_int), parameter, public :: peakmom_op_l = 1, peakmom_op_nl = 2, &
       peakmom_op_k = 4, peakmom_op_nk = 8

! Type definitions
  type, bind(c) :: peakmom_opts
    real(c_double) :: tol, far_ratio, snap
    integer(c_int) :: fixed_order, threads
  end type peakmom_opts

! Interface definitions
  interface
    integer(c_int) function peakmom_version(major, minor, patch) bind(c)
      import :: c_int
      implicit none
      integer(c_int), intent(out) :: major, minor, patch
    end function peakmom_version

    integer(c_int) function peakmom_cpu_v4() bind(c)
      import :: c_int
      implicit none
    end function peakmom_cpu_v4

    integer(c_int) function peakmom_cpu_v3() bind(c)
      import :: c_int
      implicit none
    end function peakmom_cpu_v3

    integer(c_int) function peakmom_get_last_error(buf, buflen) bind(c)
      import :: c_char, c_int
      implicit none
      character(kind=c_char), intent(inout) :: buf(*)
      integer(c_int), value :: buflen
    end function peakmom_get_last_error

    integer(c_int) function peakmom_opts_default(o) bind(c)
      import :: c_int, peakmom_opts
      implicit none
      type(peakmom_opts), intent(out) :: o
    end function peakmom_opts_default

    integer(c_int) function peakmom_basis_builtin(family, v, p, nbf, fk, df, dnxf) bind(c)
      import :: c_double, c_int
      implicit none
      integer(c_int), value :: family
      real(c_double), intent(in) :: v(*)
      integer(c_int), intent(out) :: p, nbf
      real(c_double), intent(out) :: fk(*), df(*), dnxf(*)
    end function peakmom_basis_builtin

    integer(c_int) function peakmom_eval_moments_pair(vt, vs, kre, kim, p, parts, o, a, &
         b, c, d, est) bind(c)
      import :: c_double, c_double_complex, c_int, peakmom_opts
      implicit none
      real(c_double), intent(in) :: vt(*), vs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: p, parts
      type(peakmom_opts), intent(in) :: o
      complex(c_double_complex), intent(out), optional :: a(*), b(*), c(*), d(*)
      real(c_double), intent(out) :: est
    end function peakmom_eval_moments_pair

    integer(c_int) function peakmom_eval_point_moments(vs, kre, kim, p, npts, pts, o, s, &
         sp, gs, est) bind(c)
      import :: c_double, c_double_complex, c_int, peakmom_opts
      implicit none
      real(c_double), intent(in) :: vs(*), pts(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: p, npts
      type(peakmom_opts), intent(in) :: o
      complex(c_double_complex), intent(out) :: s(*), sp(*), gs(*)
      real(c_double), intent(out) :: est
    end function peakmom_eval_point_moments

    integer(c_int) function peakmom_eval_pw_moments(vs, kre, kim, p, ndir, dirs, o, &
         pmom, est) bind(c)
      import :: c_double, c_double_complex, c_int, peakmom_opts
      implicit none
      real(c_double), intent(in) :: vs(*), dirs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: p, ndir
      type(peakmom_opts), intent(in) :: o
      complex(c_double_complex), intent(out) :: pmom(*)
      real(c_double), intent(out) :: est
    end function peakmom_eval_pw_moments

    integer(c_int) function peakmom_eval_tested_pair(vt, vs, kre, kim, fam_t, fam_s, p, &
         nbf_t, nbf_s, fkt, dft, dnxft, fks, dfs, dnxfs, ops, o, zl, znl, zk, znk, i4k, &
         i4nk, est) bind(c)
      import :: c_double, c_double_complex, c_int, peakmom_opts
      implicit none
      real(c_double), intent(in) :: vt(*), vs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops
      real(c_double), intent(in), optional :: fkt(*), dft(*), dnxft(*)
      real(c_double), intent(in), optional :: fks(*), dfs(*), dnxfs(*)
      type(peakmom_opts), intent(in) :: o
      complex(c_double_complex), intent(out), optional :: zl(*), znl(*), zk(*), znk(*)
      real(c_double), intent(out), optional :: i4k(*), i4nk(*)
      real(c_double), intent(out) :: est
    end function peakmom_eval_tested_pair

    integer(c_int) function peakmom_eval_tested_pairs(npairs, vt, vs, kre, kim, fam_t, &
         fam_s, p, nbf_t, nbf_s, fkt, dft, dnxft, fks, dfs, dnxfs, ops, o, zl, znl, zk, &
         znk, i4k, i4nk, est, status) bind(c)
      import :: c_double, c_double_complex, c_int, peakmom_opts
      implicit none
      integer(c_int), value :: npairs
      real(c_double), intent(in) :: vt(*), vs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops
      real(c_double), intent(in), optional :: fkt(*), dft(*), dnxft(*)
      real(c_double), intent(in), optional :: fks(*), dfs(*), dnxfs(*)
      type(peakmom_opts), intent(in) :: o
      complex(c_double_complex), intent(out), optional :: zl(*), znl(*), zk(*), znk(*)
      real(c_double), intent(out), optional :: i4k(*), i4nk(*)
      real(c_double), intent(out) :: est(*)
      integer(c_int), intent(out) :: status(*)
    end function peakmom_eval_tested_pairs

    integer(c_int) function peakmom_eval_tested_blocks(nt, vt, ns, vs, kre, kim, fam_t, &
         fam_s, p, nbf_t, nbf_s, fkt, dft, dnxft, fks, dfs, dnxfs, ops, sym, o, zl, znl, &
         zk, znk, i4k, i4nk, est, status) bind(c)
      import :: c_double, c_double_complex, c_int, peakmom_opts
      implicit none
      integer(c_int), value :: nt, ns
      real(c_double), intent(in) :: vt(*), vs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops, sym
      real(c_double), intent(in), optional :: fkt(*), dft(*), dnxft(*)
      real(c_double), intent(in), optional :: fks(*), dfs(*), dnxfs(*)
      type(peakmom_opts), intent(in) :: o
      complex(c_double_complex), intent(out), optional :: zl(*), znl(*), zk(*), znk(*)
      real(c_double), intent(out), optional :: i4k(*), i4nk(*)
      real(c_double), intent(out) :: est(*)
      integer(c_int), intent(out) :: status(*)
    end function peakmom_eval_tested_blocks
  end interface

end module peakmom
