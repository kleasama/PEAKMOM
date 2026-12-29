! Fortran interface to the peakmom C ABI (peakmom.h); compile with caller, link the library.
! Arrays whole, any rank; omit unused outputs and built-in family tables by keyword.

module peakmom
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int

  implicit none

! Private by default.
  private

! Public entities.
  public :: peakmom_version
  public :: peakmom_eval_tested_pair, peakmom_eval_point_moments, peakmom_eval_pw_moments
  public :: peakmom_eval_tested_pair_curved, peakmom_eval_point_curved
  public :: peakmom_eval_pw_curved

! Constant definitions
! Status codes, basis families, operator bits.
  integer(c_int), parameter, public :: peakmom_ok = 0, peakmom_null_argument = 1, &
       peakmom_invalid_argument = 2, peakmom_nonfinite = 3, peakmom_degenerate = 4
  integer(c_int), parameter, public :: peakmom_tables = 0, peakmom_rwg = 1, &
       peakmom_nxrwg = 2, peakmom_nxtables = 3
  integer(c_int), parameter, public :: peakmom_op_l = 1, peakmom_op_nl = 2, &
       peakmom_op_k = 4, peakmom_op_nk = 8
! order: fast preset; the other values: table in peakmom.h.
  integer(c_int), parameter, public :: peakmom_fast = -1

! Interface definitions
  interface
    integer(c_int) function peakmom_version(major, minor, patch) bind(c)
      import :: c_int
      implicit none
      integer(c_int), intent(out) :: major, minor, patch
    end function peakmom_version

    integer(c_int) function peakmom_eval_tested_pair(vt, vs, kre, kim, fam_t, fam_s, p, &
         nbf_t, nbf_s, fkt, dft, dnxft, fks, dfs, dnxfs, ops, order, zl, znl, zk, znk, &
         i4k, i4nk) bind(c)
      import :: c_double, c_double_complex, c_int
      implicit none
      real(c_double), intent(in) :: vt(*), vs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops, order
      real(c_double), intent(in), optional :: fkt(*), dft(*), dnxft(*)
      real(c_double), intent(in), optional :: fks(*), dfs(*), dnxfs(*)
      complex(c_double_complex), intent(out), optional :: zl(*), znl(*), zk(*), znk(*)
      real(c_double), intent(out), optional :: i4k(*), i4nk(*)
    end function peakmom_eval_tested_pair

    ! Curved nodes: vertices, then mid nodes of the edges (2, 3), (3, 1), (1, 2).
    ! Curved entries, order 0 or -1: |k| d <= 16 (d: larger chord diameter), else
    ! status 2; near pair in contact (gap <= 1e-6 d): status 2 (handbook tab:cv-range).
    integer(c_int) function peakmom_eval_tested_pair_curved(xt, xs, kre, kim, fam_t, &
         fam_s, p, nbf_t, nbf_s, fht, dht, fhs, dhs, ops, order, zl, znl, zk, znk, i4k, &
         i4nk) bind(c)
      import :: c_double, c_double_complex, c_int
      implicit none
      real(c_double), intent(in) :: xt(*), xs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: fam_t, fam_s, p, nbf_t, nbf_s, ops, order
      real(c_double), intent(in), optional :: fht(*), dht(*), fhs(*), dhs(*)
      complex(c_double_complex), intent(out), optional :: zl(*), znl(*), zk(*), znk(*)
      real(c_double), intent(out), optional :: i4k(*), i4nk(*)
    end function peakmom_eval_tested_pair_curved

    integer(c_int) function peakmom_eval_point_curved(xs, kre, kim, fam, p, nbf, fh, dh, &
         npts, pts, order, a, phi, gphi, c) bind(c)
      import :: c_double, c_double_complex, c_int
      implicit none
      real(c_double), intent(in) :: xs(*), pts(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: fam, p, nbf, npts, order
      real(c_double), intent(in), optional :: fh(*), dh(*)
      complex(c_double_complex), intent(out) :: a(*), phi(*), gphi(*), c(*)
    end function peakmom_eval_point_curved

    integer(c_int) function peakmom_eval_pw_curved(x, kre, kim, fam, p, nbf, fh, dh, &
         rot, ndir, dirs, order, pmom) bind(c)
      import :: c_double, c_double_complex, c_int
      implicit none
      real(c_double), intent(in) :: x(*), dirs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: fam, p, nbf, rot, ndir, order
      real(c_double), intent(in), optional :: fh(*), dh(*)
      complex(c_double_complex), intent(out) :: pmom(*)
    end function peakmom_eval_pw_curved

    integer(c_int) function peakmom_eval_point_moments(vs, kre, kim, p, npts, pts, &
         order, s, sp, gs) bind(c)
      import :: c_double, c_double_complex, c_int
      implicit none
      real(c_double), intent(in) :: vs(*), pts(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: p, npts, order
      complex(c_double_complex), intent(out) :: s(*), sp(*), gs(*)
    end function peakmom_eval_point_moments

    integer(c_int) function peakmom_eval_pw_moments(vs, kre, kim, p, ndir, dirs, order, &
         pmom) bind(c)
      import :: c_double, c_double_complex, c_int
      implicit none
      real(c_double), intent(in) :: vs(*), dirs(*)
      real(c_double), value :: kre, kim
      integer(c_int), value :: p, ndir, order
      complex(c_double_complex), intent(out) :: pmom(*)
    end function peakmom_eval_pw_moments
  end interface

end module peakmom
