! Curved entry (handbook ch:curved): blocks, classes, frozen orders and status of curved
! pairs.  Flat 6-node input against the planar entry; curved input against the prototype
! benchmark/curved/ (literals: test_curved_data.f90).  Runs the checks named on the
! command line.
!   routine                            cases
! far pairs
!   pm_ctested_pair, pm_cfar_degree    flat prototype orders bind rows far_corpus
!                                      far_distorted
! touching pairs
!   pm_ctested_pair, pm_ctouch_order   flat prototype skew_* thin_* identity touch_*
!                                      orders bind rows snap
! near pairs
!   pm_cnear*, pm_cnear_order          flat prototype orders rows near_static newton_point
!                                      status
! every class
!   pm_cclassify, fast presets         classes one_operator scale reciprocity fast_preset
!                                      rows arguments searched
! entry
!   status codes                       status nonfinite

program test_curved
! Constants
  use, intrinsic :: iso_c_binding, only: c_loc, c_null_ptr, c_ptr, c_double, &
       c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use pm_kinds, only: dp
! Interfaces
  use pm_geom, only: cross3
  use pm_cnear, only: pm_cnear_nd
  use pm_api, only: peakmom_eval_tested_pair, peakmom_eval_tested_pair_curved
  use pm_curved, only: pm_ctested_pair, pm_cpotentials
  use pm_quadrature, only: pm_gauss_1d
  use pm_cmap, only: pm_cfamily, pm_cfamily_set, pm_cfamily_rotate
  use pm_corders, only: pm_cclassify, pm_cfar_degree, pm_cfar_pair, &
       pm_ctouch_order, pm_ckind_far, pm_ckind_vertex, pm_ckind_edge, pm_ckind_self, &
       pm_ckind_near, pm_cnear_order, pm_cfast_far, pm_cfast_touch, pm_cpoint_order
  use test_common, only: check, check_lt, check_eq, vt, vs, unit, k, kc, cls, partner, &
       fa, fb, fc, near_shift, near_bulge, rel, blocks, cblocks, run_checks, cnodes, &
       blocks_close, moment_errors, shape_tables, diameter
  use test_curved_data, only: corpus_x, corpus_k, fbind_x, fbind_k, fbind_p, fbind_rot, &
       far_ref, touch_ref, near_ref, touch_x, path_sum, tbind_x, tbind_k, tbind_rot, &
       tbind_sum, srch_x, srch_k, srch_f

  implicit none

! Constant definitions
! Mid-node shift along the chord normal: test, source triangle.
  real(dp), parameter :: bulge(2) = [0.08_dp, -0.06_dp]
! Flat checks: curved order, planar order, limit.
  integer, parameter :: cord(2) = [0, 14], pord(2) = [0, 32]
  real(dp), parameter :: flat_tol(2) = [1.0e-6_dp, 1.0e-11_dp]
! Unit-size touching families (tri_family): origin org, ex, apex ce of the equilateral
! triangle; s1, s2 span an out-of-plane sector of 23 deg at org.
  real(dp), parameter :: org(3) = 0, ex(3) = [1.0_dp, 0.0_dp, 0.0_dp]
  real(dp), parameter :: hgt = sqrt(3.0_dp)/2, ce(3) = [0.5_dp, hgt, 0.0_dp]
  real(dp), parameter :: s1(3) = [0.65089522_dp, 0.65089522_dp, 0.39073113_dp]
  real(dp), parameter :: s2(3) = [-0.2_dp, -0.2_dp, 0.96_dp]/0.99979998_dp
! kd bands of the frozen rows (touch_rows, near_rows).
  real(dp), parameter :: kds5(5) = [1.0_dp, 3.0_dp, 6.0_dp, 10.0_dp, 14.0_dp]
! Flat touching triangle fa (test_common) with permuted vertices.
  real(dp), parameter :: fp(9) = [0.3_dp, 0.9_dp, 0.05_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
       1.0_dp, 0.0_dp, 0.1_dp]

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    integer :: p, i

    p = ichar(name(len(name):)) - ichar('0')  ! last digit of the name: cases _1, _2, _3
    select case (name)
    case ('flat')
      call flat_rwg()
      do i = 1, 3
        call flat_tables(i)
      end do
      do i = 1, 4
        call flat_touch(i)
      end do
      call near_flat()
    case ('prototype')
      call prototype(1)
      call prototype(2)
      do i = 1, 3
        call prototype_touch(i)
      end do
      call near_prototype()
    case ('skew_flat')
      do i = 1, 3
        call skew(i, .false., 15.0_dp, 33.0_dp)
      end do
    case ('skew_curved')
      do i = 1, 3
        call skew(i, .true., 15.0_dp, 33.0_dp)
      end do
    case ('thin_1', 'thin_2', 'thin_3')
      call skew(p, .true., 8.2_dp, 8.2_dp)
    case ('touch_kd16_1', 'touch_kd16_2', 'touch_kd16_3')
      call touch_kd16(p)
    case ('touch_paths')
      do i = 1, 3
        call touch_paths(i)
      end do
    case ('near_static')
      do i = 1, 3
        call near_static(i)
      end do
    case ('orders')
      call touch_orders()
      call near_orders()
      call far_orders()
    case ('bind')
      call touch_bind()
      do i = 1, size(fbind_k)
        call far_bind(i)
      end do
    case ('one_operator')
      call one_operator('near')
      call one_operator('self')
    case ('scale')
      do i = 1, size(cls)
        call scale(trim(cls(i)))
      end do
    case ('reciprocity')
      call reciprocity(.false.)
      call reciprocity(.true.)
    case ('classes')
      call classes()
    case ('fast_preset')
      call fast_preset()
    case ('far_corpus')
      do i = 1, size(corpus_k)
        call far_corpus(i)
      end do
    case ('status')
      call status()
      call entry_status()
      call near_curvature()
      call kd_limit()
      call near_contact()
    case ('rows')
      call touch_rows()
      call open_rows()
      call hard_rows()
      call near_rows()
      call far_rows()
      call point_rows()
    case ('newton_point')
      call newton_point()
    case ('identity')
      call identity_value(1, 1)
      call identity_value(2, 1)
      call identity_value(1, 2)
    case ('snap')
      call snap()
    case ('searched')
      call searched()
    case ('far_distorted')
      call far_distorted()
    case ('nonfinite')
      call nonfinite()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


! ---- Far pairs ----

!=========================================================================================
! Flat nodes: the four RWG blocks equal the planar entry within 1e-6 at the frozen orders
! and within 1e-11 at orders 14 (curved), 32 (planar); identity terms 0.

  subroutine flat_rwg()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zp(3, 3, 4)
    real(dp) :: r(3, 3, 2), rp(3, 3, 2)
    integer :: st, sp, io

    r = 1
    do io = 1, 2
      sp = blocks(vt, vs, cmplx(k, 0.0_dp, dp), 1, 1, 15, pord(io), zp, rp)
      st = cblocks(cnodes(vt, 0.0_dp), cnodes(vs, 0.0_dp), cmplx(k, 0.0_dp, dp), 15, &
           cord(io), z, r)
      call blocks_close(st + sp, z, zp, flat_tol(io), 0.0_dp, &
           'flat RWG pair equals the planar entry')
    end do
    call check(all(abs(r).le.0.0_dp), 'far pair: identity terms are zero')

! Finished
    return
  end subroutine flat_rwg


!=========================================================================================
! Flat nodes, caller tables of order p with nbf = 4: reference tables fh, dh against the
! planar tables fk = J fh / 2A, df = dh / 2A; bounds as flat_rwg.

  subroutine flat_tables(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    integer, parameter :: nb = 4
    real(dp), target :: fh(2, (p + 1)*(p + 2)/2, nb, 2), dh((p + 1)*(p + 2)/2, nb, 2)
    real(dp), target :: fk(3, (p + 1)*(p + 2)/2, nb, 2), df((p + 1)*(p + 2)/2, nb, 2)
    real(dp), target :: dn((p + 1)*(p + 2)/2, nb, 2), r(nb, nb, 2), rp(nb, nb, 2)
    complex(dp), target :: z(nb, nb, 4), zp(nb, nb, 4)
    real(dp) :: v(3, 3, 2), a2
    integer :: s, a, j, st, sp, io

    v(:, :, 1) = reshape(vt, [3, 3])
    v(:, :, 2) = reshape(vs, [3, 3])
    dn = 0
    do s = 1, 2
      call shape_tables(p, nb, real(s, dp), fh(:, :, :, s), dh(:, :, s))
      a2 = norm2(cross3(v(:, 2, s) - v(:, 1, s), v(:, 3, s) - v(:, 1, s)))
      do a = 1, nb
        do j = 1, size(dh, 1)
          fk(:, j, a, s) = (fh(1, j, a, s)*(v(:, 2, s) - v(:, 1, s)) + &
               fh(2, j, a, s)*(v(:, 3, s) - v(:, 1, s)))/a2
          df(j, a, s) = dh(j, a, s)/a2
        end do
      end do
    end do
    do io = 1, 2
      sp = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 0, 0, p, nb, nb, &
           c_loc(fk(1, 1, 1, 1)), c_loc(df(1, 1, 1)), c_loc(dn(1, 1, 1)), &
           c_loc(fk(1, 1, 1, 2)), c_loc(df(1, 1, 2)), c_loc(dn(1, 1, 2)), 15, pord(io), &
           c_loc(zp(1, 1, 1)), c_loc(zp(1, 1, 2)), c_loc(zp(1, 1, 3)), &
           c_loc(zp(1, 1, 4)), c_loc(rp(1, 1, 1)), c_loc(rp(1, 1, 2)))
      st = peakmom_eval_tested_pair_curved(cnodes(vt, 0.0_dp), cnodes(vs, 0.0_dp), k, &
           0.0_dp, 0, 0, p, nb, nb, c_loc(fh(1, 1, 1, 1)), c_loc(dh(1, 1, 1)), &
           c_loc(fh(1, 1, 1, 2)), c_loc(dh(1, 1, 2)), 15, cord(io), c_loc(z(1, 1, 1)), &
           c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
           c_loc(r(1, 1, 2)))
      call blocks_close(st + sp, z, zp, flat_tol(io), 0.0_dp, &
           'flat table pair equals planar')
    end do

! Finished
    return
  end subroutine flat_tables


!=========================================================================================
! Curved far pair at the frozen orders against the prototype within 1e-7: ik = 1 real k,
! 2 complex k.

  subroutine prototype(ik)
    implicit none

! Parameters
    integer, value :: ik

! Local variables
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st

    st = cblocks(cnodes(vt, bulge(1)), cnodes(vs, bulge(2)), &
         merge(cmplx(k, 0.0_dp, dp), kc, ik.eq.1), 15, 0, z, r)
    call blocks_close(st, z, far_ref(:, :, :, ik), 1.0e-7_dp, 0.0_dp, &
         'curved pair equals the prototype')

! Finished
    return
  end subroutine prototype


!=========================================================================================
! Far corpus pair ic (RWG test; source RWG or, ic = 4, NXRWG): the four blocks at the
! frozen rule within 1e-6 of the collapsed rule 30 x 30 (largest entry of the block, at
! least 1e-3 of L).

  subroutine far_corpus(ic)
    implicit none

! Parameters
    integer, value :: ic

! Local variables
    complex(c_double_complex), target :: z(3, 3, 4, 2)
    real(c_double), target :: r(3, 3, 2)
    integer :: st(2), io

    do io = 1, 2
      st(io) = peakmom_eval_tested_pair_curved(corpus_x(:, :, 1, ic), &
           corpus_x(:, :, 2, ic), real(corpus_k(ic)), aimag(corpus_k(ic)), 1, &
           merge(2, 1, ic.eq.4), 1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, &
           c_null_ptr, 15, 30*(io - 1), c_loc(z(1, 1, 1, io)), c_loc(z(1, 1, 2, io)), &
           c_loc(z(1, 1, 3, io)), c_loc(z(1, 1, 4, io)), c_loc(r(1, 1, 1)), &
           c_loc(r(1, 1, 2)))
    end do
    call blocks_close(sum(st), z(:, :, :, 1), z(:, :, :, 2), 1.0e-6_dp, 1.0e-3_dp, &
         'far corpus pair, frozen rule')

! Finished
    return
  end subroutine far_corpus


!=========================================================================================
! Binding far pairs of the held-out corpus (fbind_x, fbind_k; degree p fbind_p, rotated
! source fbind_rot; r 3 to 11): 1 to 6 at the frozen rule (p 2, kd 1, 2; p 3, kd 0.05, 1;
! rotated p 2, kd 12, 16) within 1e-6 of the collapsed rule 40 x 40, 7 and 8 at the fast
! rule (p 1, 3, kd 2) within 1e-3.  One rule degree lower: 1 to 3 and 5 to 7 fail.  Tables
! as touch_paths, four functions.

  subroutine far_bind(ic)
    implicit none

! Parameters
    integer, value :: ic

! Local variables
    integer, parameter :: nb = 4
    type(pm_cfamily) :: ft, fs
    real(dp), allocatable :: fh(:, :, :), dh(:, :)
    complex(dp) :: z(nb, nb, 4, 2)
    real(dp) :: r(nb, nb, 2)
    integer :: p, m, st(4), io

    p = fbind_p(ic)
    m = (p + 1)*(p + 2)/2
    allocate (fh(2, m, nb), dh(m, nb))
    call shape_tables(p, nb, 1.0_dp, fh, dh)
    call pm_cfamily_set(fbind_x(:, :, 1, ic), p, nb, .false., fh, dh, ft, st(1))
    call pm_cfamily_set(fbind_x(:, :, 2, ic), p, nb, .false., fh, dh, fs, st(2))
    if (fbind_rot(ic)) call pm_cfamily_rotate(fs)
    do io = 1, 2
      call pm_ctested_pair(ft, fs, fbind_k(ic), 15, merge(merge(0, -1, ic.le.6), 40, &
           io.eq.1), z(:, :, 1, io), z(:, :, 2, io), z(:, :, 3, io), z(:, :, 4, io), &
           r(:, :, 1), r(:, :, 2), st(2 + io))
    end do
    call blocks_close(sum(st), z(:, :, :, 1), z(:, :, :, 2), &
         merge(1.0e-6_dp, 1.0e-3_dp, ic.le.6), 1.0e-3_dp, 'binding far pair')

! Finished
    return
  end subroutine far_bind


!=========================================================================================
! Far pair of distorted triangles (mid nodes moved in the plane and off it, Jacobian ratio
! 0.6), k d 0.6: frozen rule within 1e-6 of order 30; far_up = 2 gives 4e-6.

  subroutine far_distorted()
    implicit none

! Local variables
    real(dp), parameter :: xt(3, 6) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.9_dp, &
         -0.04_dp, 0.17_dp, -0.12_dp, 1.19_dp, -0.17_dp, 0.52_dp, 0.59_dp, -0.06_dp, &
         0.1_dp, 0.71_dp, 0.07_dp, 0.41_dp, -0.01_dp, 0.09_dp], [3, 6])
    real(dp), parameter :: xs(3, 6) = reshape([0.58_dp, 3.3_dp, -1.3_dp, 1.38_dp, &
         3.18_dp, -1.47_dp, 0.46_dp, 4.4_dp, -1.09_dp, 0.98_dp, 3.82_dp, -1.17_dp, &
         0.45_dp, 3.86_dp, -1.28_dp, 1.11_dp, 3.09_dp, -1.25_dp], [3, 6])
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st, sr

    st = cblocks(xt, xs, (0.5_dp, 0.0_dp), 15, 0, z, r)
    sr = cblocks(xt, xs, (0.5_dp, 0.0_dp), 15, 30, zr, r)
    call blocks_close(st + sr, z, zr, 1.0e-6_dp, 1.0e-3_dp, 'distorted far pair')

! Finished
    return
  end subroutine far_distorted


!=========================================================================================
! Frozen far rule degrees at the band edges of handbook tab:cv-ffar (cells are in
! far_rows): r bands 0.3, 0.35, 0.5, 1, 1.5, kd bands 1, 2, 4, 8, 12, p; last: rotated
! source; fast rule: r 0.3, kd 1, 4.

  subroutine far_orders()
    implicit none

! Local variables
    integer, parameter :: n = 13
    real(dp), parameter :: r(n) = [0.349_dp, 0.35_dp, 0.999_dp, 1.0_dp, 1.5_dp, 5.0_dp, &
         5.0_dp, 5.0_dp, 5.0_dp, 0.29_dp, 0.3_dp, 0.5_dp, 5.0_dp]
    real(dp), parameter :: kd(n) = [1.0_dp, 1.0_dp, 0.5_dp, 0.5_dp, 0.5_dp, 2.0_dp, &
         2.01_dp, 4.01_dp, 8.01_dp, 0.5_dp, 0.5_dp, 2.0_dp, 12.01_dp]
    integer, parameter :: p(n) = [1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 3, 3, 2]
    integer, parameter :: want(n) = [24, 22, 17, 12, 10, 10, 12, 14, 18, 32, 28, 22, 22]
    character(len=40) :: what
    integer :: i

    do i = 1, n
      write (what, '(a,f6.3,a,f6.2,a,i1,l2)') 'far degree, r ', r(i), ', kd ', kd(i), &
           ', p ', p(i), i.eq.n
      call check_eq(pm_cfar_degree(r(i), kd(i), p(i), i.eq.n), want(i), what)
    end do
    call check_eq(pm_cfast_far(0.7_dp, 1.0_dp, 1), 8, 'fast far, r 0.7, kd 1')
    call check_eq(pm_cfast_far(0.7_dp, 3.9_dp, 2), 10, 'fast far, r 0.7, kd 3.9, p 2')
    call check_eq(pm_cfast_far(0.29_dp, 0.5_dp, 3), 20, 'fast far, r 0.29, p 3')

! Finished
    return
  end subroutine far_orders


!=========================================================================================
! Frozen far rows (tab:cv-ffar, tab:cv-fast), each cell: pm_cfar_degree and
! pm_cfast_far equal fd, fsd (copies of the tables).

  subroutine far_rows()
    implicit none

! Local variables
    real(dp), parameter :: rs(7) = [0.27_dp, 0.32_dp, 0.4_dp, 0.7_dp, 1.2_dp, 2.0_dp, &
         5.0_dp]
    real(dp), parameter :: kds(6) = [0.5_dp, 1.5_dp, 3.0_dp, 6.0_dp, 10.0_dp, 14.0_dp]
    integer, parameter :: fd(6, 7, 3, 0:1) = reshape([ &
         26, 26, 26, 26, 26, 26, 24, 24, 22, 22, 22, 24, 22, 22, 20, 20, 20, 24, 17, 17, &
         17, 17, 18, 22, 12, 12, 14, 17, 18, 22, 10, 12, 12, 14, 18, 22, 10, 10, 12, 14, &
         18, 22, &
         26, 26, 26, 26, 26, 26, 24, 24, 24, 24, 24, 24, 24, 24, 22, 22, 22, 24, 18, 17, &
         17, 18, 20, 24, 14, 14, 14, 17, 20, 24, 12, 12, 13, 17, 20, 24, 12, 12, 13, 17, &
         20, 24, &
         32, 32, 32, 32, 32, 32, 28, 28, 28, 26, 26, 26, 28, 28, 28, 24, 24, 24, 22, 22, &
         20, 20, 22, 24, 17, 17, 17, 18, 22, 24, 14, 14, 14, 18, 22, 24, 12, 14, 14, 18, &
         22, 24, &
         26, 24, 24, 24, 26, 26, 24, 22, 22, 22, 22, 24, 20, 20, 20, 18, 20, 22, 14, 14, &
         14, 17, 20, 22, 14, 14, 13, 17, 20, 22, 14, 14, 13, 17, 20, 22, 14, 14, 12, 17, &
         18, 22, &
         26, 26, 24, 24, 24, 26, 24, 24, 22, 22, 24, 24, 20, 20, 20, 20, 20, 24, 17, 14, &
         14, 17, 20, 24, 14, 14, 14, 17, 20, 24, 14, 14, 14, 17, 20, 24, 14, 14, 14, 17, &
         18, 22, &
         32, 32, 30, 28, 26, 26, 26, 26, 26, 26, 26, 26, 26, 26, 26, 24, 22, 24, 20, 18, &
         18, 18, 22, 24, 14, 14, 17, 17, 22, 24, 14, 14, 17, 17, 22, 24, 14, 14, 14, 17, &
         20, 22], [6, 7, 3, 2])
    integer, parameter :: fsd(3, 7, 3) = reshape([ &
         14, 14, 14, 14, 12, 12, 10, 10, 10, 8, 8, 8, 8, 8, 8, 8, 6, 8, 8, 6, 6, &
         17, 14, 14, 17, 14, 12, 17, 14, 12, 10, 10, 10, 8, 8, 8, 8, 8, 8, 8, 8, 8, &
         20, 20, 20, 18, 18, 17, 18, 18, 17, 14, 14, 12, 10, 10, 10, 9, 10, 10, 8, 8, &
         10], [3, 7, 3])
    type(pm_cfamily) :: ft, fs
    real(dp) :: x(3, 6), e3(1, 1, 1), e2(1, 1)
    integer :: ik, ir, p, rot, bad, st

    e3 = 0
    e2 = 0
    bad = 0
    do rot = 0, 1
      do p = 1, 3
        do ir = 1, 7
          do ik = 1, 6
            if (pm_cfar_degree(rs(ir), kds(ik), p, rot.eq.1).ne.fd(ik, ir, p, rot)) &
                 bad = bad + 1
            if (rot.eq.0 .and. ik.le.3) then
              if (pm_cfast_far(rs(ir), kds(ik), p).ne.fsd(ik, ir, p)) bad = bad + 1
            end if
          end do
        end do
      end do
    end do
    call check_eq(bad, 0, 'far rows: 252 frozen and 63 fast cells equal the tables')
    ! Degree of the pair: row 17; thin, unlike size, skewed 2 steps up; bent 3 steps.
    call tri_family(org, ex, ce, ft)
    call check_eq(pm_cfar_pair(ft, ft, 0.7_dp, 0.5_dp, .false.), 17, 'far pair: row')
    call tri_family(org, ex, 0.3_dp*ce, fs)
    call check_eq(pm_cfar_pair(ft, fs, 0.7_dp, 0.5_dp, .false.), 20, 'far pair: thin')
    call tri_family(org, 0.35_dp*ex, 0.35_dp*ce, fs)
    call check_eq(pm_cfar_pair(fs, ft, 0.7_dp, 0.5_dp, .false.), 20, 'far pair: small')
    x = cnodes([org, ex, ce], 0.0_dp)
    x(2, 6) = x(2, 6) - 0.03_dp
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fs, st)
    call check_eq(pm_cfar_pair(ft, fs, 0.7_dp, 0.5_dp, .false.), 20, 'far pair: skewed')
    call tri_family(org, ex, ce, fs, 0.12_dp)
    call check_eq(pm_cfar_pair(ft, fs, 0.7_dp, 0.5_dp, .false.), 22, 'far pair: bent')

! Finished
    return
  end subroutine far_rows


! ---- Touching pairs ----

!=========================================================================================
! Flat touching pair ic = 1 self, 2 edge, 3 vertex, 4 self with permuted source vertices:
! RWG blocks and identity terms equal the planar entry within 1e-8 of the largest L
! entry; reciprocity of L.

  subroutine flat_touch(ic)
    implicit none

! Parameters
    integer, value :: ic

! Local variables
    complex(dp) :: z(3, 3, 4), zp(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), rp(3, 3, 2), v(9)
    integer :: st

    v = fa
    if (ic.eq.2) v = fb
    if (ic.eq.3) v = fc
    if (ic.eq.4) v = fp
    st = blocks(fa, v, kc, 1, 1, 15, 0, zp, rp)
    st = st + cblocks(cnodes(fa, 0.0_dp), cnodes(v, 0.0_dp), kc, 15, 0, z, r)
    call blocks_close(st, z, zp, 1.0e-8_dp, 1.0_dp, 'flat touching equals planar', .true.)
    call check_lt([abs(r - rp)], 1.0e-12_dp, 'identity terms equal the planar entry')
    st = cblocks(cnodes(v, 0.0_dp), cnodes(fa, 0.0_dp), kc, 1, 0, zr, r)
    call check_lt(rel([z(:, :, 1)], [transpose(zr(:, :, 1))]), 1.0e-9_dp, &
         'flat touching pair: L is symmetric', st)

! Finished
    return
  end subroutine flat_touch


!=========================================================================================
! Curved touching pair (1, is): is = 1 self, 2 edge, 3 vertex, at the frozen orders
! against the prototype at higher orders within 1e-7; the self pair has identity terms,
! the others zero.

  subroutine prototype_touch(is)
    implicit none

! Parameters
    integer, value :: is

! Local variables
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st, op

    st = cblocks(touch_x(:, :, 1), touch_x(:, :, is), kc, 15, 0, z, r)
    call blocks_close(st, z, touch_ref(:, :, :, is), 1.0e-7_dp, 0.0_dp, &
         'curved touching pair equals the prototype')
    if (is.eq.1) then
      call check_lt([abs(r(:, :, 2) - transpose(r(:, :, 2))), &
           abs(r(:, :, 1) + transpose(r(:, :, 1)))], 1.0e-13_dp, &
           'self pair: i4nK is a Gram matrix, i4K is antisymmetric', &
           also=minval([(r(op, op, 2), op = 1, 3)]).gt.0.0_dp)
    else
      call check(all(abs(r).le.0.0_dp), 'edge, vertex pair: identity terms are zero')
    end if

! Finished
    return
  end subroutine prototype_touch


!=========================================================================================
! Pair ic of triangles with base angles al, be (degrees) at the frozen orders, four
! blocks within 1e-6 of the largest L entry:
! flat nodes against the planar entry at order 32; curved nodes against order 26.

  subroutine skew(ic, curved, al, be)
    implicit none

! Parameters
    integer, value :: ic
    logical, value :: curved
    real(dp), value :: al, be

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), rr(3, 3, 2), vp(9, 2), xt(3, 6), xs(3, 6)
    integer :: st, sr

    call skew_pair(ic, merge(al/1250, 0.0_dp, curved), al, be, vp, xt, xs)
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    if (curved) then
      sr = cblocks(xt, xs, kc, 15, 26, zr, rr)
    else
      sr = blocks(vp(:, 1), vp(:, 2), kc, 1, 1, 15, 32, zr, rr)
    end if
    call blocks_close(st + sr, z, zr, 1.0e-6_dp, 1.0_dp, 'skew pair, frozen orders')

! Finished
    return
  end subroutine skew


!=========================================================================================
! Triangle with base angles al, be (degrees) against itself (ic = 1), its mirror image
! folded to a wedge of 20 deg about the longest edge (2), its image through the vertex
! of the widest angle, turned by 40 deg (3).  Mid nodes moved by b along the normals.

  subroutine skew_pair(ic, b, al, be, vp, xt, xs)
    implicit none

! Parameters
    integer, value :: ic
    real(dp), value :: b, al, be
    real(dp), intent(out) :: vp(9, 2), xt(3, 6), xs(3, 6)

! Local variables
    real(dp), parameter :: deg = acos(-1.0_dp)/180
    real(dp) :: ta, tb, h, c(3), a(3), bb(3), cw, sw, d1(3), d2(3)

    ta = tan(al*deg)
    tb = tan(be*deg)
    h = ta*tb/(ta + tb)
    a = [0.0_dp, 0.0_dp, 0.0_dp]
    bb = [1.0_dp, 0.0_dp, 0.0_dp]
    c = [h/ta, h, 0.0_dp]
    vp(:, 1) = [a, bb, c]
    if (ic.eq.1) then
      vp(:, 2) = vp(:, 1)
    else if (ic.eq.2) then
      cw = cos(20*deg)
      sw = sin(20*deg)
      vp(:, 2) = [bb, a, c(1), h*cw, h*sw]
    else
      cw = cos(40*deg)
      sw = sin(40*deg)
      vp(:, 1) = [c, a, bb]
      d1 = a - c
      d2 = bb - c
      vp(:, 2) = [c, c - [d1(1), cw*d1(2) - sw*d1(3), sw*d1(2) + cw*d1(3)], &
           c - [d2(1), cw*d2(2) - sw*d2(3), sw*d2(2) + cw*d2(3)]]
    end if
    xt = cnodes(vp(:, 1), b)
    xs = cnodes(vp(:, 2), merge(-b, b, ic.eq.2))
    if (ic.eq.2) xs(:, 6) = xt(:, 6)

! Finished
    return
  end subroutine skew_pair


!=========================================================================================
! Curved touching pair (1, is) at |k| diameter 16: frozen orders against order 26 within
! 1e-6.

  subroutine touch_kd16(is)
    implicit none

! Parameters
    integer, value :: is

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4), kk
    real(dp) :: r(3, 3, 2), rr(3, 3, 2)
    integer :: st, sr

    kk = cmplx(16/diameter(touch_x(:, :, 1), touch_x(:, :, is)), 0.0_dp, dp)
    st = cblocks(touch_x(:, :, 1), touch_x(:, :, is), kk, 15, 0, z, r)
    sr = cblocks(touch_x(:, :, 1), touch_x(:, :, is), kk, 15, 26, zr, rr)
    call blocks_close(st + sr, z, zr, 1.0e-6_dp, 1.0_dp, &
         'touching pair, kd 16, frozen orders')

! Finished
    return
  end subroutine touch_kd16


!=========================================================================================
! Touching routes of degree p at order 9, tables as flat_tables on both sides: runs of
! path_sum.  Four block checksums equal path_sum within 1e-12; each operator alone equals
! its block of ops 15 within 1e-13.

  subroutine touch_paths(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    integer, parameter :: nb = 4
    integer, parameter :: run_c(7) = [1, 2, 3, 4, 1, 3, 4]
    integer, parameter :: run_r(7) = [0, 0, 0, 0, 1, 1, 1]
    type(pm_cfamily) :: ft, fs
    real(dp) :: fh(2, (p + 1)*(p + 2)/2, nb), dh((p + 1)*(p + 2)/2, nb), xs(3, 6)
    real(dp) :: r(nb, nb, 2), w(nb, nb)
    complex(dp) :: z(nb, nb, 4), zo(nb, nb, 4)
    integer :: a, j, ir, st, so, op

    call shape_tables(p, nb, 1.0_dp, fh, dh)
    do a = 1, nb
      w(a, :) = [(a + 0.37_dp*j, j = 1, nb)]
    end do
    do ir = 1, 7
      xs = touch_x(:, :, max(1, run_c(ir) - 1))
      if (run_c(ir).eq.2) xs = touch_x(:, [2, 3, 1, 5, 6, 4], 1)
      call pm_cfamily_set(touch_x(:, :, 1), p, nb, .false., fh, dh, ft, st)
      call pm_cfamily_set(xs, p, nb, .false., fh, dh, fs, so)
      if (run_r(ir).eq.1) call pm_cfamily_rotate(fs)
      so = so + st
      call pm_ctested_pair(ft, fs, kc, 15, 9, z(:, :, 1), z(:, :, 2), z(:, :, 3), &
           z(:, :, 4), r(:, :, 1), r(:, :, 2), st)
      do op = 1, 4
        call check_lt(abs(sum(z(:, :, op)*w) - path_sum(op, ir, p)), &
             1.0e-12_dp*sum(abs(z(:, :, op))*w), &
             'touching routes equal the literals: '//'L nLK nK'(2*op - 1:2*op), st + so)
        call pm_ctested_pair(ft, fs, kc, 2**(op - 1), 9, zo(:, :, 1), zo(:, :, 2), &
             zo(:, :, 3), zo(:, :, 4), r(:, :, 1), r(:, :, 2), st)
        call check_lt([abs(zo(:, :, op) - z(:, :, op))], &
             1.0e-13_dp*maxval(abs(z(:, :, op))), &
             'touching routes, one operator equals ops 15: '//'L nLK nK'(2*op - 1:2*op), &
             st)
      end do
    end do

! Finished
    return
  end subroutine touch_paths


!=========================================================================================
! Binding touching pairs (tbind_x): frozen orders against the literals of order 44 within
! 1e-7 of sum_ab |z (a, b)| (a + 0.37 b) per block.

  subroutine touch_bind()
    implicit none

! Local variables
    complex(c_double_complex), target :: z(3, 3, 4)
    real(c_double), target :: r(3, 3, 2)
    real(dp) :: w(3, 3), sc
    integer :: st, i, a, b, op

    do b = 1, 3
      do a = 1, 3
        w(a, b) = a + 0.37_dp*b
      end do
    end do
    do i = 1, size(tbind_k)
      st = peakmom_eval_tested_pair_curved(tbind_x(:, :, 1, i), tbind_x(:, :, 2, i), &
           real(tbind_k(i)), aimag(tbind_k(i)), 1, merge(2, 1, tbind_rot(i)), 1, 3, 3, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, 0, c_loc(z(1, 1, 1)), &
           c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
           c_loc(r(1, 1, 2)))
      do op = 1, 4
        sc = sum(abs(z(:, :, op))*w)
        call check_lt(abs(sum(z(:, :, op)*w) - tbind_sum(op, i)), 1.0e-7_dp*sc, &
             'binding pair, frozen orders: '//'L nLK nK'(2*op - 1:2*op), st)
      end do
    end do

! Finished
    return
  end subroutine touch_bind


!=========================================================================================
! Frozen touching orders (tab:cv-ftouch) beyond the cells of touch_rows: kd band edges,
! the thin shape, the rotated and curved source, p 2 and 3; fast thin cells.  The
! out-of-plane vertex pair: sector angle 23 deg.

  subroutine touch_orders()
    implicit none

! Local variables
    real(dp), parameter :: thin(3) = [0.5_dp, 0.1_dp, 0.0_dp]
    real(dp), parameter :: w20 = 20*acos(-1.0_dp)/180
    type(pm_cfamily) :: ft, fs
    real(dp) :: e3(1, 1, 1), e2(1, 1)
    integer :: st

    call tri_family(org, ex, ce, ft)
    call touch_is(ft, ft, pm_ckind_self, 2.0_dp, [8, 7, 6, 10], 'self, kd 2')
    call touch_is(ft, ft, pm_ckind_self, 2.01_dp, [8, 7, 7, 10], 'self, kd 2.01')
    ft%p = 3
    call touch_is(ft, ft, pm_ckind_self, 13.0_dp, [19, 15, 15, 15], 'self, kd 13, p 3')
    call tri_family(org, ex, thin, ft)
    call touch_is(ft, ft, pm_ckind_self, 1.0_dp, [9, 8, 7, 27], 'self, thin')
    call check_eq(pm_cfast_touch(ft, ft, pm_ckind_self), [6, 5, 4, 17], &
         'fast, self, thin')
    call tri_family(org, ex, ce, ft)
    call tri_family(org, [-0.5_dp, hgt, 0.0_dp], -ex, fs)
    call touch_is(ft, fs, pm_ckind_vertex, 4.0_dp, [9, 7, 9, 7], 'vertex, sector 60')
    call touch_is(ft, fs, pm_ckind_vertex, 13.0_dp, [19, 12, 13, 12], &
         'vertex, sector 60, kd 13')
    call tri_family(org, ex, [0.0_dp, 1.0_dp, 0.0_dp], ft)
    call tri_family(org, s1, s2, fs)
    call touch_is(ft, fs, pm_ckind_vertex, 4.0_dp, [9, 13, 17, 12], 'vertex, sector 23')
    call touch_is(ft, fs, pm_ckind_vertex, 13.0_dp, [16, 14, 19, 13], &
         'vertex, sector 23, kd 13')
    call tri_family(org, ex, thin, ft)
    call tri_family(org, [-0.5_dp, -0.1_dp, 0.0_dp], -ex, fs)
    call touch_is(ft, fs, pm_ckind_vertex, 1.0_dp, [8, 21, 19, 18], 'vertex, thin')
    call tri_family(org, ex, ce, ft)
    ! Sagitta / chord above open_s: no open pair.
    call tri_family(ex, org, [0.5_dp, -hgt, 0.0_dp], fs, 0.06_dp)
    call touch_is(ft, fs, pm_ckind_edge, 2.4_dp, [8, 8, 8, 9], 'edge, 180, kd 2.4')
    call touch_is(ft, fs, pm_ckind_edge, 8.0_dp, [12, 12, 12, 12], 'edge, 180, kd 8')
    call touch_is(ft, fs, pm_ckind_edge, 13.9_dp, [16, 16, 12, 15], &
         'edge, 180, kd 13.9')
    call tri_family(org, ex, ce, ft, 0.05_dp)
    call tri_family(ex, org, [0.5_dp, hgt*cos(w20), hgt*sin(w20)], fs, 0.05_dp)
    ft%p = 2
    call touch_is(ft, fs, pm_ckind_edge, 12.01_dp, [13, 13, 33, 25], &
         'edge, chord wedge 20, less at the surfaces, kd 12.01, p 2')
    e3 = 0
    e2 = 0
    call pm_cfamily_set(cnodes([ex, org, [0.5_dp, -hgt, 0.0_dp]], 0.3_dp), 1, 3, .true., &
         e3, e2, fs, st)
    call tri_family(org, ex, ce, ft)
    call check_eq(st, 0, 'edge, curved source: family')
    call touch_is(ft, fs, pm_ckind_edge, 1.0_dp, [12, 11, 16, 19], &
         'edge, curved source: hard')
    call check_eq(pm_cfast_touch(ft, fs, pm_ckind_edge), [5, 5, 5, 5], 'fast, edge')
    call pm_cfamily_rotate(fs)
    call touch_is(ft, fs, pm_ckind_edge, 1.0_dp, [18, 17, 16, 19], &
         'edge, curved rotated source: plus 6, hard')

! Finished
    return
  end subroutine touch_orders


!=========================================================================================
! Checks that pm_ctouch_order of the pair at kd gives the orders want.

  subroutine touch_is(ft, fs, kind, kd, want, what)
    implicit none

! Parameters
    type(pm_cfamily), intent(in) :: ft, fs
    integer, value :: kind
    real(dp), value :: kd
    integer, intent(in) :: want(4)
    character(len=*), intent(in) :: what

! Local variables
    integer :: n(4)

    call pm_ctouch_order(ft, fs, kind, kd, n)
    call check_eq(n, want, what)

! Finished
    return
  end subroutine touch_is


!=========================================================================================
! Frozen touching rows (tab:cv-ftouch, tab:cv-fast), each cell: the orders of
! pm_ctouch_order (p 1, kd 1, 3, 6, 10, 14) and pm_cfast_touch for one pair per class
! and shape band and for the vertex angle rows equal tn, tna, ftc, fna (copies of the
! tables).

  subroutine touch_rows()
    implicit none

! Local variables
    real(dp), parameter :: qy(3) = [hgt, 0.4_dp, 0.2_dp], wd(3) = [180.0_dp, 60.0_dp, &
         20.0_dp]
    integer, parameter :: tn(4, 5, 3, 3) = reshape([ &
         8, 7, 9, 7, 9, 7, 9, 7, 13, 9, 10, 9, 16, 11, 11, 10, 19, 12, 13, 12, &
         8, 10, 12, 8, 9, 10, 12, 8, 12, 11, 14, 10, 16, 13, 14, 12, 19, 14, 14, 13, &
         8, 15, 13, 12, 9, 15, 12, 12, 12, 15, 13, 12, 15, 16, 14, 15, 18, 18, 16, 17, &
         8, 8, 8, 8, 8, 8, 8, 9, 12, 12, 12, 12, 14, 14, 12, 13, 16, 16, 12, 15, &
         8, 8, 20, 15, 8, 8, 20, 15, 11, 11, 20, 15, 13, 13, 20, 17, 15, 15, 20, 20, &
         12, 12, 28, 24, 12, 12, 28, 24, 12, 12, 28, 24, 14, 14, 28, 24, 16, 16, 28, 24, &
         8, 7, 6, 10, 8, 7, 7, 10, 9, 9, 9, 10, 11, 11, 11, 11, 13, 13, 13, 13, &
         8, 7, 6, 14, 8, 7, 6, 14, 9, 9, 9, 14, 11, 11, 11, 14, 13, 13, 13, 15, &
         9, 8, 7, 21, 8, 7, 6, 21, 9, 9, 8, 21, 10, 10, 10, 21, 12, 12, 11, 21], &
         [4, 5, 3, 3])
    integer, parameter :: tna(4, 5, 2) = reshape([ &
         7, 13, 18, 12, 9, 13, 17, 12, 11, 13, 18, 12, 13, 13, 18, 12, 16, 14, 19, 13, &
         10, 27, 21, 22, 10, 27, 21, 22, 13, 27, 22, 22, 14, 27, 21, 22, 17, 27, 21, &
         22], &
         [4, 5, 2])
    integer, parameter :: ftc(4, 2, 3) = reshape([5, 4, 5, 4, 5, 8, 9, 6, 5, 5, 5, 5, &
         5, 5, 5, 5, 5, 4, 4, 6, 6, 5, 4, 11], [4, 2, 3])
    integer, parameter :: fna(4) = [5, 10, 14, 9]
    character(*), parameter :: cn(3) = ['vertex', 'edge  ', 'self  ']
    real(dp), parameter :: w50 = 50*acos(-1.0_dp)/180
    type(pm_cfamily) :: ft, fs
    real(dp) :: w, kd, b, e3(1, 1, 1), e2(1, 1)
    integer :: n(4), ic, ib, kb, st

    e3 = 0
    e2 = 0
    do ic = 1, 3
      do ib = 1, 3
        if (ic.eq.pm_ckind_vertex) then
          call tri_family(org, ex, [0.5_dp, qy(ib), 0.0_dp], ft)
          call tri_family(org, [-0.5_dp, -qy(ib), 0.0_dp], -ex, fs)
        else if (ic.eq.pm_ckind_edge) then
          w = wd(ib)*acos(-1.0_dp)/180
          ! Band 1: sagitta above open_s, no open pair.
          b = merge(0.06_dp, 0.0_dp, ib.eq.1)
          call pm_cfamily_set(cnodes([org, ex, ce], b), 1, 3, .true., e3, e2, ft, st)
          call pm_cfamily_set(cnodes([ex, org, [0.5_dp, hgt*cos(w), hgt*sin(w)]], &
               b), 1, 3, .true., e3, e2, fs, st)
        else
          call tri_family(org, ex, [0.5_dp, qy(ib), 0.0_dp], ft)
          fs = ft
        end if
        do kb = 1, 5
          ! Edge: kd band of half the longest distance, wedge 180: 2 hgt.
          kd = kds5(kb)
          if (ic.eq.pm_ckind_edge) kd = 2*kd/max(1.0_dp, 2*hgt*sin(w/2))
          call pm_ctouch_order(ft, fs, ic, kd, n)
          call check_eq(n, tn(:, kb, ib, ic), 'touching row: '//trim(cn(ic))// &
               ', band '//achar(48 + ib)//', kd band '//achar(48 + kb))
        end do
        if (ib.le.2) call check_eq(pm_cfast_touch(ft, fs, ic), ftc(:, ib, ic), &
             'fast touching row: '//trim(cn(ic))//', band '//achar(48 + ib))
      end do
    end do
    call tri_family(org, ex, [0.0_dp, 1.0_dp, 0.0_dp], ft)
    call tri_family(org, s1, s2, fs)
    do kb = 1, 5
      call pm_ctouch_order(ft, fs, pm_ckind_vertex, kds5(kb), n)
      call check_eq(n, tna(:, kb, 1), 'vertex angle row, kd band '//achar(48 + kb))
    end do
    call check_eq(pm_cfast_touch(ft, fs, pm_ckind_vertex), fna, 'fast vertex angle row')
    ! Thin first triangle (q 0.2), sectors 50 deg apart.
    call tri_family(org, ex, [0.5_dp, 0.2_dp, 0.0_dp], ft)
    call tri_family(org, [cos(w50), -sin(w50), 0.0_dp], [0.0_dp, -1.0_dp, &
         0.0_dp], fs)
    do kb = 1, 5
      call pm_ctouch_order(ft, fs, pm_ckind_vertex, kds5(kb), n)
      call check_eq(n, tna(:, kb, 2), 'vertex angle row, thin, kd band '//achar(48 + kb))
    end do

! Finished
    return
  end subroutine touch_rows


!=========================================================================================
! Raised orders (tab:cv-fhard) at kd band 1, each limit from both sides: vertex pairs in a
! plane, T' = T turned to the angle a from T and scaled; self and edge pairs with bent or
! skewed sides.

  subroutine hard_rows()
    implicit none

! Local variables
    integer, parameter :: sv(4) = [8, 7, 9, 7], sr(4) = [8, 7, 6, 10]
    real(dp), parameter :: v6 = 46*hgt*1.0e-3_dp, v4 = 44*hgt*1.0e-3_dp, &
         v24 = 24*hgt*1.0e-3_dp, v26 = 26*hgt*1.0e-3_dp

    ! Regular vertex pairs.
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.0_dp, 0.0_dp, sv, &
         'angle 61')
    call vertex_is(hgt, 1.0_dp, 59.0_dp, 0.0_dp, 0.0_dp, [8, 9, 9, 8], &
         'angle 59')
    call vertex_is(hgt, 1.0_dp, 54.0_dp, 0.0_dp, 0.0_dp, [8, 9, 9, 8], &
         'angle 54')
    call vertex_is(hgt, 1.0_dp, 52.0_dp, 0.0_dp, 0.0_dp, [8, 12, 9, 12], &
         'angle 52')
    call vertex_is(hgt, 1.0_dp, 46.0_dp, 0.0_dp, 0.0_dp, [8, 12, 9, 12], &
         'angle 46')
    call vertex_is(hgt, 1.0_dp, 44.0_dp, 0.0_dp, 0.0_dp, [7, 13, 18, 12], &
         'angle 44')
    call vertex_is(hgt, 0.76_dp, 69.0_dp, 0.0_dp, 0.0_dp, sv, &
         'h 1.32')
    call vertex_is(hgt, 0.74_dp, 69.0_dp, 0.0_dp, 0.0_dp, [8, 10, 13, 8], &
         'h 1.28')
    call vertex_is(hgt, 0.47_dp, 69.0_dp, 0.0_dp, 0.0_dp, [8, 10, 13, 8], &
         'h 0.81')
    call vertex_is(hgt, 0.45_dp, 69.0_dp, 0.0_dp, 0.0_dp, [8, 14, 20, 12], &
         'h 0.78')
    call vertex_is(hgt, 0.6_dp, 69.0_dp, 0.0_dp, v24, [8, 10, 13, 8], &
         'h 1.04, shift 0.024')
    call vertex_is(hgt, 0.6_dp, 69.0_dp, 0.0_dp, v26, sv, &
         'h 1.04, shift 0.026')
    call vertex_is(hgt, 0.74_dp, 71.0_dp, 0.0_dp, 0.0_dp, sv, &
         'h 1.28, angle 71')
    call vertex_is(hgt, 0.74_dp, 61.0_dp, 0.0_dp, 0.0_dp, [8, 10, 13, 8], &
         'h 1.28, angle 61')
    call vertex_is(hgt, 0.74_dp, 59.0_dp, 0.0_dp, 0.0_dp, [8, 10, 13, 12], &
         'h 1.28, angle 59')
    ! Others.
    call vertex_is(0.46_dp, 1.0_dp, 79.0_dp, 0.0_dp, 0.0_dp, [8, 10, 12, 8], &
         'q 0.46')
    call vertex_is(0.44_dp, 1.0_dp, 79.0_dp, 0.0_dp, 0.0_dp, [8, 18, 12, 16], &
         'q 0.44')
    call vertex_is(0.44_dp, 1.0_dp, 81.0_dp, 0.0_dp, 0.0_dp, [8, 10, 12, 8], &
         'q 0.44, angle 81')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.0_dp, v26, sv, &
         'shift 0.026, angle 61')
    call vertex_is(hgt, 1.0_dp, 59.0_dp, 0.0_dp, v26, [8, 12, 13, 11], &
         'shift 0.026, angle 59')
    call vertex_is(hgt, 1.0_dp, 44.0_dp, 0.0_dp, v26, [9, 15, 18, 12], &
         'shift 0.026, angle 44')
    call vertex_is(hgt, 0.59_dp, 79.0_dp, 0.0_dp, v26, sv, &
         'h 1.02')
    call vertex_is(hgt, 0.57_dp, 79.0_dp, 0.0_dp, v26, [8, 14, 20, 12], &
         'h 0.99')
    call vertex_is(hgt, 0.57_dp, 81.0_dp, 0.0_dp, v26, [8, 7, 16, 7], &
         'h 0.99, angle 81')
    call vertex_is(hgt, 0.34_dp, 81.0_dp, 0.0_dp, 0.0_dp, [8, 7, 20, 7], &
         'h 0.59, angle 81')
    call vertex_is(hgt, 0.34_dp, 79.0_dp, 0.0_dp, 0.0_dp, [8, 18, 20, 16], &
         'h 0.59')
    call vertex_is(hgt, 0.34_dp, 56.0_dp, 0.0_dp, 0.0_dp, [8, 18, 20, 16], &
         'h 0.59, angle 56')
    call vertex_is(hgt, 0.34_dp, 54.0_dp, 0.0_dp, 0.0_dp, [8, 18, 30, 16], &
         'h 0.59, angle 54')
    call vertex_is(hgt, 0.34_dp, 44.0_dp, 0.0_dp, 0.0_dp, [9, 18, 30, 16], &
         'h 0.59, angle 44')
    call vertex_is(hgt, 0.36_dp, 44.0_dp, 0.0_dp, 0.0_dp, [9, 15, 20, 12], &
         'h 0.62, angle 44')
    call vertex_is(hgt, 0.17_dp, 81.0_dp, 0.0_dp, 0.0_dp, [8, 7, 30, 7], &
         'h 0.29, angle 81')
    call vertex_is(hgt, 0.17_dp, 79.0_dp, 0.0_dp, 0.0_dp, [8, 18, 30, 22], &
         'h 0.29')
    call vertex_is(hgt, 0.18_dp, 79.0_dp, 0.0_dp, 0.0_dp, [8, 18, 20, 16], &
         'h 0.31')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.043_dp, v26, sv, &
         'sagitta 0.049')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.046_dp, v26, [11, 9, 9, 8], &
         'sagitta 0.051')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.084_dp, 0.0_dp, sv, &
         'regular, sagitta 0.084')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.086_dp, 0.0_dp, [11, 9, 9, 8], &
         'sagitta 0.086')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.089_dp, 0.0_dp, [11, 9, 9, 8], &
         'sagitta 0.089')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.091_dp, 0.0_dp, [16, 14, 13, 16], &
         'sagitta 0.091')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.0_dp, v4, sv, &
         'shift 0.044')
    call vertex_is(hgt, 1.0_dp, 61.0_dp, 0.0_dp, v6, [13, 12, 13, 16], &
         'shift 0.046')
    call self_is(hgt, 0.084_dp, 0.0_dp, sr, 'sagitta 0.084')
    call self_is(hgt, 0.086_dp, 0.0_dp, [12, 11, 10, 16], 'sagitta 0.086')
    call self_is(hgt, 0.06_dp, v24, sr, 'sagitta 0.06, shift 0.024')
    call self_is(hgt, 0.06_dp, v26, [12, 11, 10, 16], 'sagitta 0.06, shift 0.026')
    call self_is(0.46_dp, 0.05_dp, 0.0_dp, [8, 7, 6, 14], 'sagitta 0.074, q 0.46')
    call self_is(0.44_dp, 0.05_dp, 0.0_dp, [12, 11, 10, 20], 'sagitta 0.075, q 0.44')
    call self_is(hgt, 0.043_dp, v26, sr, 'sagitta 0.049, shift 0.026')
    call self_is(hgt, 0.046_dp, v26, [12, 11, 10, 16], 'sagitta 0.051, shift 0.026')
    call self_is(hgt, 0.0_dp, v4, sr, 'shift 0.044')
    call self_is(hgt, 0.0_dp, v6, [12, 11, 10, 16], 'shift 0.046')
    call self_is(0.2_dp, 0.0_dp, 0.0092_dp, [16, 13, 12, 32], 'q 0.2, shift 0.046')
    call open_is(0.5_dp, hgt, 0.099_dp, 0.0_dp, 180.0_dp, 1.0_dp, [8, 8, 8, 8], &
         'sagitta 0.099')
    call open_is(0.5_dp, hgt, 0.101_dp, 0.0_dp, 180.0_dp, 1.0_dp, [12, 11, 16, 19], &
         'sagitta 0.101')
    call open_is(0.5_dp, hgt, 0.0_dp, v4, 180.0_dp, 1.0_dp, [8, 8, 8, 8], 'shift 0.044')
    call open_is(0.5_dp, hgt, 0.0_dp, v6, 180.0_dp, 1.0_dp, [12, 11, 16, 19], &
         'shift 0.046')
    call open_is(0.5_dp, 0.2_dp, 0.0_dp, 0.0092_dp, 180.0_dp, 1.0_dp, &
         [16, 15, 26, 27], 'q 0.2, shift 0.046')
    call open_is(0.5_dp, hgt, 0.0_dp, 0.0_dp, 46.0_dp, 1.0_dp, [8, 8, 20, 15], 'wedge 46')
    call open_is(0.5_dp, hgt, 0.0_dp, 0.0_dp, 44.0_dp, 1.0_dp, [8, 8, 28, 24], 'wedge 44')

! Finished
    return
  end subroutine hard_rows


!=========================================================================================
! Checks the orders want at kd 1 of the self pair of T = org, ex, (0.5, cy), mid nodes
! moved by b along the normal, one by t along its edge.

  subroutine self_is(cy, b, t, want, what)
    implicit none

! Parameters
    real(dp), value :: cy, b, t
    integer, intent(in) :: want(4)
    character(len=*), intent(in) :: what

! Local variables
    type(pm_cfamily) :: ft

    call skewed([org, ex, [0.5_dp, cy, 0.0_dp]], b, t, ft)
    call touch_is(ft, ft, pm_ckind_self, 1.0_dp, want, 'self, '//what)

! Finished
    return
  end subroutine self_is


!=========================================================================================
! As self_is, vertex pair of T and T scaled by f, its sector a deg from the sector of T.

  subroutine vertex_is(cy, f, a, b, t, want, what)
    implicit none

! Parameters
    real(dp), value :: cy, f, a, b, t
    integer, intent(in) :: want(4)
    character(len=*), intent(in) :: what

! Local variables
    type(pm_cfamily) :: ft, fs
    real(dp) :: v, w, l

    v = atan2(cy, 0.5_dp)
    w = v + a*acos(-1.0_dp)/180
    l = f*hypot(0.5_dp, cy)
    call skewed([org, ex, [0.5_dp, cy, 0.0_dp]], b, t, ft)
    call skewed([org, [f*cos(w), f*sin(w), 0.0_dp], [l*cos(w + v), l*sin(w + v), &
         0.0_dp]], b*f, 0.0_dp, fs)
    call touch_is(ft, fs, pm_ckind_vertex, 1.0_dp, want, 'vertex, '//what)

! Finished
    return
  end subroutine vertex_is


!=========================================================================================
! RWG family fam on the vertices v, mid nodes moved by b along the normal, the one of edge
! 1 2 also by t along x.

  subroutine skewed(v, b, t, fam)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp), value :: b, t
    type(pm_cfamily), intent(out) :: fam

! Local variables
    real(dp) :: x(3, 6), e3(1, 1, 1), e2(1, 1)
    integer :: st

    e3 = 0
    e2 = 0
    x = cnodes(v, b)
    x(1, 6) = x(1, 6) + t
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
    call check_eq(st, 0, 'skewed triangle')

! Finished
    return
  end subroutine skewed


!=========================================================================================
! Rows of the open edge pair (tab:cv-ftouch, open_n): right (q 0.5) and equilateral (q
! 0.87) triangles folded by 90 deg; each limit (q 0.45, sagitta / chord 0.05, shift
! in the plane / chord 0.02, wedge 80 deg) from both sides.

  subroutine open_rows()
    implicit none

! Local variables
    integer, parameter :: on(4, 5, 2) = reshape([ &
         7, 7, 8, 10, 8, 8, 9, 10, 11, 11, 12, 13, 14, 14, 12, 15, 15, 15, 12, 18, &
         7, 7, 8, 8, 8, 8, 8, 8, 11, 11, 10, 12, 14, 14, 11, 14, 16, 16, 11, 16], &
         [4, 5, 2])
    integer :: kb

    do kb = 1, 5
      call open_is(0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 90.0_dp, kds5(kb), on(:, kb, 1), &
           'q 0.5')
      call open_is(0.5_dp, hgt, 0.0_dp, 0.0_dp, 90.0_dp, kds5(kb), on(:, kb, 2), 'q 0.87')
    end do
    call open_is(0.0_dp, 1.0_dp, 0.049_dp, 0.0_dp, 130.0_dp, 1.0_dp, on(:, 1, 1), &
         'sagitta 0.049')
    call open_is(0.0_dp, 1.0_dp, 0.051_dp, 0.0_dp, 130.0_dp, 1.0_dp, [8, 8, 20, 15], &
         'sagitta 0.051')
    call open_is(0.0_dp, 1.0_dp, 0.0_dp, 0.019_dp, 90.0_dp, 1.0_dp, on(:, 1, 1), &
         'shift 0.019')
    call open_is(0.0_dp, 1.0_dp, 0.0_dp, 0.021_dp, 90.0_dp, 1.0_dp, [8, 8, 20, 15], &
         'shift 0.021')
    call open_is(0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 81.0_dp, 1.0_dp, on(:, 1, 1), 'wedge 81')
    call open_is(0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 79.0_dp, 1.0_dp, [8, 8, 20, 15], &
         'wedge 79')
    call open_is(0.5_dp, 0.46_dp, 0.0_dp, 0.0_dp, 90.0_dp, 1.0_dp, on(:, 1, 1), 'q 0.46')
    call open_is(0.5_dp, 0.44_dp, 0.0_dp, 0.0_dp, 90.0_dp, 1.0_dp, [8, 8, 20, 15], &
         'q 0.44')

! Finished
    return
  end subroutine open_rows


!=========================================================================================
! Checks the orders want of the edge pair of the triangles org, ex, (cx, cy) and its
! image folded to the wedge deg, at half the longest distance x k: mid nodes moved by b
! along the normal, the common one by t along its edge.

  subroutine open_is(cx, cy, b, t, deg, x, want, what)
    implicit none

! Parameters
    real(dp), value :: cx, cy, b, t, deg, x
    integer, intent(in) :: want(4)
    character(len=*), intent(in) :: what

! Local variables
    type(pm_cfamily) :: ft, fs
    real(dp) :: w, d, xn(3, 6), e3(1, 1, 1), e2(1, 1)
    integer :: st

    e3 = 0
    e2 = 0
    w = deg*acos(-1.0_dp)/180
    xn = cnodes([org, ex, [cx, cy, 0.0_dp]], b)
    xn(1, 6) = xn(1, 6) + t
    call pm_cfamily_set(xn, 1, 3, .true., e3, e2, ft, st)
    call check_eq(st, 0, 'open edge pair, test: '//what)
    xn = cnodes([ex, org, [cx, cy*cos(w), cy*sin(w)]], b)
    xn(1, 6) = xn(1, 6) + t
    call pm_cfamily_set(xn, 1, 3, .true., e3, e2, fs, st)
    call check_eq(st, 0, 'open edge pair, source: '//what)
    ! kd: |k| (larger diameter); band variable: half the longest vertex distance.
    d = max(1.0_dp, hypot(cx, cy), hypot(1 - cx, cy))
    call touch_is(ft, fs, pm_ckind_edge, 2*x/max(1.0_dp, 2*cy*sin(w/2)/d), want, &
         'open edge pair, '//what)

! Finished
    return
  end subroutine open_is


!=========================================================================================
! Family of the unit-size triangle with vertices a, b, c, mid nodes moved along the
! normal by bend, else 0.05.

  subroutine tri_family(a, b, c, fam, bend)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3), c(3)
    type(pm_cfamily), intent(out) :: fam
    real(dp), intent(in), optional :: bend

! Local variables
    real(dp) :: d, e3(1, 1, 1), e2(1, 1)
    integer :: st

    e3 = 0
    e2 = 0
    d = 0.02_dp
    if (present(bend)) d = bend
    call pm_cfamily_set(cnodes([a, b, c], d), 1, 3, .true., e3, e2, fam, st)

! Finished
    return
  end subroutine tri_family


!=========================================================================================
! Values of the self-pair identity terms on a triangle with unequal edge curvature (edge
! sagittas 0.12, -0.05, 0.02), families ft, fs (1 f = RWG, 2 n x f): i4k = int a.(n x b)
! dS, i4nk = int (n x a).(n x b) dS by a 20 x 20 rule of the definition, within 1e-12.

  subroutine identity_value(ft, fs)
    implicit none

! Parameters
    integer, value :: ft, fs

! Local variables
    integer, parameter :: n = 20
    real(dp), parameter :: sag(3) = [0.12_dp, -0.05_dp, 0.02_dp]
    real(dp), parameter :: uv(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp], [2, 3])
    complex(dp) :: z(3, 3, 4)
    real(dp) :: x(3, 6), x0(3, 6), r(3, 3, 2), rr(3, 3, 2), g(n), w(n), u, v, t, j1(3)
    real(dp) :: j2(3), nn(3), f(3, 3, 2), b(3, 3), du(6), dv(6), jd, l
    integer :: st, sg, i, j, a, c

    x0 = cnodes(vt, 0.0_dp)
    x = cnodes(vt, 1.0_dp)
    do a = 1, 3
      l = norm2(x0(:, mod(a, 3) + 1) - x0(:, mod(a + 1, 3) + 1))
      x(:, 3 + a) = x0(:, 3 + a) + sag(a)*l*(x(:, 3 + a) - x0(:, 3 + a))
    end do
    call pm_gauss_1d(n, g, w, sg)
    rr = 0
    do i = 1, n
      do j = 1, n
        u = g(i)
        v = g(j)*(1 - u)
        t = 1 - u - v
        ! Derivatives of the six Lagrange shapes; f dS = j1 (u - u_a) + j2 (v - v_a).
        du = [1 - 4*t, 4*u - 1, 0.0_dp, 4*v, -4*v, 4*(t - u)]
        dv = [1 - 4*t, 0.0_dp, 4*v - 1, 4*u, 4*(t - v), -4*u]
        j1 = matmul(x, du)
        j2 = matmul(x, dv)
        nn = cross3(j1, j2)
        jd = norm2(nn)
        nn = nn/jd
        do a = 1, 3
          l = norm2(x(:, mod(a, 3) + 1) - x(:, mod(a + 1, 3) + 1))
          f(:, a, 1) = l*((u - uv(1, a))*j1 + (v - uv(2, a))*j2)
          f(:, a, 2) = cross3(nn, f(:, a, 1))
          b(:, a) = cross3(nn, f(:, a, fs))
        end do
        do c = 1, 3
          do a = 1, 3
            rr(a, c, 1) = rr(a, c, 1) + w(i)*w(j)*(1 - u)/jd* &
                 dot_product(f(:, a, ft), b(:, c))
            rr(a, c, 2) = rr(a, c, 2) + w(i)*w(j)*(1 - u)/jd* &
                 dot_product(cross3(nn, f(:, a, ft)), b(:, c))
          end do
        end do
      end do
    end do
    st = cblocks(x, x, kc, 12, 0, z, r, fs, ft)
    call check_lt([abs(r - rr)], 1.0e-12_dp*maxval(abs(rr)), &
         'curved self pair: i4K, i4nK equal the quadrature of the definition', st + sg)

! Finished
    return
  end subroutine identity_value


!=========================================================================================
! Self, edge and vertex pair with one or all shared source vertices moved: by one unit in
! the last place or 5e-11, blocks equal those of the exact pair; by 1e-8, status 2.

  subroutine snap()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), x(3, 6)
    integer :: st, sr, is, ia, im, nm, i, j

    do is = 1, 3
      sr = cblocks(touch_x(:, :, 1), touch_x(:, :, is), kc, 15, 0, zr, r)
      do ia = 0, 1
        do im = 1, 3
          x = touch_x(:, :, is)
          nm = 0
          do i = 1, 3
            do j = 1, 3
              if (norm2(touch_x(:, i, is) - touch_x(:, j, 1)).gt.0.0_dp) cycle
              nm = nm + 1
              if (nm.gt.1 .and. ia.eq.0) cycle
              if (im.eq.1) x(:, i) = nearest(x(:, i), 1.0_dp)
              if (im.gt.1) x(1, i) = x(1, i) + merge(5.0e-11_dp, 1.0e-8_dp, im.eq.2)
            end do
          end do
          st = cblocks(touch_x(:, :, 1), x, kc, 15, 0, z, r)
          if (im.lt.3) then
            call check_lt(rel([z], [zr]), 1.0e-13_dp, &
                 'shared vertex within rounding: blocks of the exact pair', sr + st)
          else
            call check_eq(st, 2, 'shared vertex 1e-8 off: status 2')
          end if
        end do
      end do
    end do

! Finished
    return
  end subroutine snap


! ---- Near pairs ----

!=========================================================================================
! Nodes of the curved near pair.

  subroutine near_pair(xt, xs)
    implicit none

! Parameters
    real(dp), intent(out) :: xt(3, 6), xs(3, 6)

    xt = cnodes(vt, near_bulge(1))
    xs = cnodes(vt + [near_shift, near_shift, near_shift], near_bulge(2))

! Finished
    return
  end subroutine near_pair


!=========================================================================================
! Curved near pair at the frozen orders: the four blocks equal the prototype at the same
! orders within 1e-9; identity terms 0.

  subroutine near_prototype()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st

    call near_pair(xt, xs)
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    call blocks_close(st, z, near_ref, 1.0e-9_dp, 0.0_dp, &
         'curved near pair equals the prototype')
    call check(all(abs(r).le.0.0_dp), 'near pair: identity terms are zero')

! Finished
    return
  end subroutine near_prototype


!=========================================================================================
! Flat near pair: the four RWG blocks equal the planar entry within 1e-6 of the largest L
! entry at the frozen orders and within 1e-9 at order 16 (curved), 32 (planar).

  subroutine near_flat()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zp(3, 3, 4)
    real(dp) :: r(3, 3, 2), rp(3, 3, 2), vn(9)
    integer :: st, io

    vn = vt + [near_shift, near_shift, near_shift]
    do io = 1, 2
      st = blocks(vt, vn, kc, 1, 1, 15, merge(0, 32, io.eq.1), zp, rp)
      st = st + cblocks(cnodes(vt, 0.0_dp), cnodes(vn, 0.0_dp), kc, 15, &
           merge(0, 16, io.eq.1), z, r)
      call blocks_close(st, z, zp, merge(1.0e-6_dp, 1.0e-9_dp, io.eq.1), 1.0_dp, &
           'flat near pair equals the planar entry', .true.)
    end do

! Finished
    return
  end subroutine near_flat


!=========================================================================================
! Frozen near orders at the kd band edge 4; L alone (no gradient kernel) equals L of the
! full call.  Frozen against order 16: near_prototype; order -1: fast_preset.

  subroutine near_orders()
    implicit none

! Local variables
    type(pm_cfamily) :: ft, fs
    complex(dp) :: z(3, 3, 4), zf(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6), e3(1, 1, 1), e2(1, 1)
    integer :: st, n, nrem

    ! Sagitta / chord 0.070 (T), 0.053 (T'): below 0.08.
    call near_pair(xt, xs)
    call pm_cfamily_set(xt, 1, 3, .true., e3, e2, ft, st)
    call pm_cfamily_set(xs, 1, 3, .true., e3, e2, fs, st)
    call pm_cnear_order(ft, fs, 0.2_dp, 4.0_dp, .false., n, nrem)
    call check_eq([n, nrem], [10, 8], 'near, p 1, kd 4: outer 10, remainder 8')
    call pm_cnear_order(ft, fs, 0.2_dp, 4.1_dp, .false., n, nrem)
    call check_eq([n, nrem], [10, 10], 'near, p 1, kd 4.1: outer 10, remainder 10')
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    st = st + cblocks(xt, xs, kc, 1, 0, zf, r)
    call check_lt(rel([zf(:, :, 1)], [z(:, :, 1)]), 1.0e-12_dp, &
         'near: L alone equals L of the full call', st)

! Finished
    return
  end subroutine near_orders


!=========================================================================================
! Frozen near rows (tab:cv-nord, tab:cv-fast), each cell: outer order and remainder
! points of pm_cnear_order for sagitta / chord 0.07 and 0.13 of T and T', p 1 to 3,
! kd 1, 3, 6, 10, 14; fast preset.

  subroutine near_rows()
    implicit none

! Local variables
    real(dp), parameter :: bq(2) = [0.08_dp, 0.15_dp]
    integer, parameter :: nrm(2, 2, 5) = reshape([8, 12, 10, 12, 8, 10, 10, 12, 10, 12, &
         14, 16, 14, 16, 16, 20, 24, 24, 20, 24], [2, 2, 5])
    integer, parameter :: nout(3) = [10, 12, 14], fno(3) = [6, 8, 8]
    real(dp), parameter :: slim(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         0.5_dp, 0.25_dp, 0.0_dp]
    type(pm_cfamily) :: ft, fs
    real(dp) :: e3(1, 1, 1), e2(1, 1), x(3, 6)
    integer :: st, n, nrem, iq, ip, kb, it

    e3 = 0
    e2 = 0
    do it = 1, 2
      call pm_cfamily_set(cnodes(vt, bq(it)), 1, 3, .true., e3, e2, ft, st)
      do iq = 1, 2
        call pm_cfamily_set(cnodes(vt, bq(iq)), 1, 3, .true., e3, e2, fs, st)
        do ip = 1, 3
          ft%p = ip
          fs%p = ip
          do kb = 1, 5
            call pm_cnear_order(ft, fs, 0.2_dp, kds5(kb), .false., n, nrem)
            call check_eq([n, nrem], [nout(ip) + 2*(it - 1), nrm(iq, min(ip, 2), kb)], &
                 'near row: sagitta band '//achar(48 + iq)//', p '//achar(48 + ip)// &
                 ', kd band '//achar(48 + kb))
          end do
          call pm_cnear_order(ft, fs, 0.2_dp, 1.0_dp, .true., n, nrem)
          call check_eq([n, nrem], [fno(ip), 6], 'fast near row, p '//achar(48 + ip))
        end do
      end do
    end do

    ! Test triangle 1/3 of the source; slim source: more remainder points at small gaps.
    call pm_cfamily_set(cnodes(vt/3, 0.0_dp), 1, 3, .true., e3, e2, ft, st)
    call pm_cfamily_set(cnodes(vt, 0.0_dp), 1, 3, .true., e3, e2, fs, st)
    call pm_cnear_order(ft, fs, 0.05_dp, 1.0_dp, .false., n, nrem)
    call check_eq([n, nrem], [10, 32], 'near, small test triangle, gap 0.05')
    call pm_cnear_order(ft, fs, 0.15_dp, 1.0_dp, .false., n, nrem)
    call check_eq([n, nrem], [10, 20], 'near, small test triangle, gap 0.15')
    call pm_cnear_order(fs, ft, 0.05_dp, 1.0_dp, .false., n, nrem)
    call check_eq([n, nrem], [10, 8], 'near, small source, gap 0.05')
    call pm_cfamily_set(cnodes(slim, 0.0_dp), 1, 3, .true., e3, e2, fs, st)
    call pm_cnear_order(fs, fs, 0.05_dp, 1.0_dp, .false., n, nrem)
    call check_eq([n, nrem], [12, 20], 'near, slim pair, gap 0.05')
    call pm_cnear_order(fs, fs, 0.05_dp, 14.0_dp, .false., n, nrem)
    call check_eq([n, nrem], [12, 28], 'near, slim pair, gap 0.05, kd 14')
    call pm_cnear_order(fs, fs, 0.15_dp, 1.0_dp, .false., n, nrem)
    call check_eq([n, nrem], [10, 20], 'near, slim pair, gap 0.15')
    ! One mid node of the source moved along its edge by 0.01, 0.004 of the chord.
    call pm_cfamily_set(cnodes(vt, 0.0_dp), 1, 3, .true., e3, e2, ft, st)
    do it = 1, 2
      x = cnodes(vt, 0.0_dp)
      x(:, 4) = x(:, 4) + merge(0.01_dp, 0.004_dp, it.eq.1)*(x(:, 3) - x(:, 2))
      call pm_cfamily_set(x, 1, 3, .true., e3, e2, fs, st)
      call pm_cnear_order(ft, fs, 0.2_dp, 6.0_dp, .false., n, nrem)
      call check_eq([n, nrem], [10, merge(20, 10, it.eq.1)], 'near, mid node moved')
      call pm_cnear_order(ft, fs, 0.2_dp, 10.0_dp, .false., n, nrem)
      call check_eq([n, nrem], [10, merge(24, 14, it.eq.1)], 'mid node moved, kd 10')
    end do

! Finished
    return
  end subroutine near_rows


!=========================================================================================
! Static moments M^d_ab, d = -9 to 1, against a composite Gauss rule within 1e-9 of the
! largest moment of each d.  ic = 1: point in the plane (w = 0) on the line of an edge
! (edge series); 2: point above the triangle; 3: point off the triangle, w = 1e-7.

  subroutine near_static(ic)
    implicit none

! Parameters
    integer, value :: ic

! Local variables
    integer, parameter :: lo(0:pm_cnear_nd) = [19, 9, 6, 3, 0, 0, 0, 19, 19, 19, 19, &
         19, 19]
    integer, parameter :: hi(0:pm_cnear_nd) = [-1, 11, 9, 7, 5, 3, 1, -1, -1, -1, -1, &
         -1, -1]
    real(dp), parameter :: tri(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.2_dp, &
         0.9_dp], [2, 3])
    real(dp), parameter :: org(2, 3) = reshape([1.4_dp, 0.0_dp, 0.4_dp, 0.3_dp, -0.3_dp, &
         0.2_dp], [2, 3])
    real(dp), parameter :: hw(3) = [0.0_dp, 0.3_dp, 1.0e-7_dp]
    real(dp) :: e(0:pm_cnear_nd)
    integer :: id

    e = moment_errors(tri - spread(org(:, ic), 2, 3), hw(ic), lo, hi, 8, 16)
    do id = 1, 6
      call check_lt(e(id), 1.0e-9_dp, 'static moments against a composite rule: d = '// &
           '-9-7-5-3-1 1'(2*id - 1:2*id))
    end do

! Finished
    return
  end subroutine near_static


!=========================================================================================
! Near pair with test points beyond the centre of curvature of the source triangle: the
! metric with the curvature term is not positive definite; graded rule, equal to order 32.

  subroutine near_curvature()
    implicit none

! Local variables
    real(dp), parameter :: vn(9) = [0.3_dp, 0.3_dp, -0.1_dp, 0.5_dp, 0.3_dp, 1.6_dp, &
         0.3_dp, 0.5_dp, 1.6_dp]
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st

    st = cblocks(cnodes(vn, 0.0_dp), cnodes(unit, -0.3_dp), kc, 1, 0, z, r)
    call check_eq(st, 0, 'near pair beyond the centre of curvature: status 0')
    st = cblocks(cnodes(vn, 0.0_dp), cnodes(unit, -0.3_dp), kc, 1, 32, zr, r)
    call check_lt([abs(z(:, :, 1) - zr(:, :, 1))], 1.0e-6_dp*maxval(abs(zr(:, :, 1))), &
         'near pair beyond the centre of curvature: L')

! Finished
    return
  end subroutine near_curvature


!=========================================================================================
! Near pairs in contact without shared nodes: a flat triangle and its copy at gap 1e-7
! diameter, a triangle with an edge on the face: status 2.  Gap 2e-5: status 0, blocks
! finite.

  subroutine near_contact()
    implicit none

! Local variables
    real(dp), parameter :: fold(9) = [0.3_dp, 0.2_dp, 0.0_dp, 0.6_dp, 0.2_dp, 0.0_dp, &
         0.45_dp, 0.2_dp, 0.5_dp]
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2), up(9)
    integer :: st

    up = [0.0_dp, 0.0_dp, 1.0e-7_dp, 0.0_dp, 0.0_dp, 1.0e-7_dp, 0.0_dp, 0.0_dp, 1.0e-7_dp]
    z = 7
    r = 7
    st = cblocks(cnodes(unit, 0.0_dp), cnodes(unit + up, 0.0_dp), kc, 15, 0, z, r)
    call check_eq(st, 2, 'flat copy at gap 1e-7: status 2')
    st = cblocks(cnodes(unit, 0.0_dp), cnodes(fold, 0.0_dp), kc, 15, 0, z, r)
    call check_eq(st, 2, 'edge on the face: status 2')
    call check(all(abs(z - 7).le.0) .and. all(abs(r - 7).le.0), &
         'contact: no block written')
    st = cblocks(cnodes(unit, 0.0_dp), cnodes(unit + 200*up, 0.0_dp), kc, 15, 0, z, r)
    call check(st.eq.0 .and. all(abs(z).lt.huge(1.0_dp)), &
         'flat copy at gap 2e-5: status 0, finite')

! Finished
    return
  end subroutine near_contact


!=========================================================================================
! Near point of a thin curved source (q 0.14; RWG, k 0.5) at height 0.03: A, Phi, grad
! Phi, C at order 0 equal the literals nwq (checksums as touch_paths) within 2e-9 of
! sum |q| w.  Three Newton steps of the foot change them by 1.4e-8 to 2.2e-8.

  subroutine newton_point()
    implicit none

! Local variables
    real(dp), parameter :: xn(3, 6, 2) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
         0.0_dp, 0.0_dp, 0.55_dp, 0.14_dp, 0.0_dp, 0.775_dp, 0.07_dp, 0.06_dp, 0.275_dp, &
         0.07_dp, 0.05_dp, 0.5_dp, 0.0_dp, -0.04_dp, &
         0.0_dp, 0.0_dp, 0.0_dp, -0.57_dp, 0.82_dp, 0.0_dp, -0.71_dp, -0.11_dp, 0.0_dp, &
         -0.59_dp, 0.32_dp, 0.0_dp, -0.28_dp, -0.06_dp, 0.0_dp, -0.27_dp, 0.49_dp, &
         0.0_dp], [3, 6, 2])
    real(dp), parameter :: xp(3, 2) = reshape([0.25917255_dp, 0.029430355_dp, &
         0.029569286_dp, 0.095_dp, 0.303_dp, 0.04_dp], [3, 2])
    real(dp), parameter :: kn(2) = [0.5_dp, 2.0_dp]
    complex(dp), parameter :: nwq(4, 2) = reshape([ &
         (-5.182554766331e-01_dp, -2.007920285859e-02_dp), &
         (2.589476111198e+00_dp, 1.824424081419e-01_dp), &
         (9.144444759140e+00_dp, 4.762215144715e-03_dp), &
         (6.351586649013e+00_dp, 5.298790647250e-05_dp), &
         (6.453863318483e-02_dp, 7.078913908795e-02_dp), &
         (4.907023763235e-01_dp, 6.968743878701e-01_dp), &
         (-3.990053600302e+00_dp, -6.951744977613e-01_dp), &
         (-4.381529967701e-02_dp, -2.765378036910e-02_dp)], [4, 2])
    type(pm_cfamily) :: fs
    complex(dp) :: a(3, 3, 1), phi(3, 1), dphi(3, 3, 1), c(3, 3, 1), q(3, 3, 4)
    real(dp) :: e3(1, 1, 1), e2(1, 1), w(3, 3)
    integer :: st, i, b, iq, ic

    e3 = 0
    e2 = 0
    do b = 1, 3
      do i = 1, 3
        w(i, b) = b + 0.37_dp*i
      end do
    end do
    do ic = 1, 2
      call pm_cfamily_set(xn(:, :, ic), 1, 3, .true., e3, e2, fs, st)
      call pm_cpotentials(fs, cmplx(kn(ic), 0.0_dp, dp), 1, xp(:, ic:ic), 0, a, phi, &
           dphi, c, st)
      q(:, :, 1) = a(:, :, 1)
      q(:, :, 2) = 0
      q(1, :, 2) = phi(:, 1)*[1, 2, 3]/w(1, :)
      q(:, :, 3) = dphi(:, :, 1)
      q(:, :, 4) = c(:, :, 1)
      do iq = 1, 4
        call check_lt(abs(sum(q(:, :, iq)*w) - nwq(iq, ic)), &
             1.0e-8_dp*sum(abs(q(:, :, iq))*w), &
             merge('Newton point: ', 'moved nodes:  ', ic.eq.1)// &
             'A   Phi gPhiC   '(4*iq - 3:4*iq), st)
      end do
    end do

! Finished
    return
  end subroutine newton_point


! ---- Every class, points ----

!=========================================================================================
! Worst pairs and point of a search (srch_x): default order against order 32 within 1e-6;
! pairs in the norm of the accuracy gate, the point per quantity.

  subroutine searched()
    implicit none

! Local variables
    character(len=9), parameter :: what(5) = ['near     ', 'vertex 1 ', 'vertex 2 ', &
         'far      ', 'thin near']
    type(pm_cfamily) :: fs
    complex(dp) :: z(3, 3, 4), z32(3, 3, 4), q(3, 3, 4, 2), phi(3, 1)
    real(dp) :: r4(3, 3, 2), e3(1, 1, 1), e2(1, 1), e(4)
    integer :: i, st, s

    do i = 1, 5
      st = cblocks(srch_x(:, :, 1, i), srch_x(:, :, 2, i), srch_k(i), 15, 32, z32, r4, &
           srch_f(2, i), srch_f(1, i))
      st = st + cblocks(srch_x(:, :, 1, i), srch_x(:, :, 2, i), srch_k(i), 15, 0, z, r4, &
           srch_f(2, i), srch_f(1, i))
      call check_lt(maxval(abs(z - z32))/maxval(abs(z32)), 1.0e-6_dp, &
           'searched '//trim(what(i))//' pair: default against order 32', st)
    end do
    e3 = 0
    e2 = 0
    call pm_cfamily_set(srch_x(:, :, 1, 6), 1, 3, .true., e3, e2, fs, st)
    if (srch_f(2, 6).eq.2) call pm_cfamily_rotate(fs)
    do i = 1, 2
      call pm_cpotentials(fs, srch_k(6), 1, srch_x(:, 1:1, 2, 6), 32*(i - 1), &
           q(:, :, 1:1, i), phi, q(:, :, 3:3, i), q(:, :, 4:4, i), s)
      st = st + s
      q(:, :, 2, i) = spread(phi(:, 1), 1, 3)
    end do
    do i = 1, 4
      e(i) = maxval(abs(q(:, :, i, 1) - q(:, :, i, 2)))/maxval(abs(q(:, :, i, 2)))
    end do
    call check_lt(e, 1.0e-6_dp, 'searched near point: default against order 32', st)

! Finished
    return
  end subroutine searched


!=========================================================================================
! Classes of pairs with 3, 2, 1 shared vertices, at gap 0.1 and 0.4 diameter, and far by
! the sphere test; r of the gap pairs; the blocks of a near pair: status 0.

  subroutine classes()
    implicit none

! Local variables
    real(dp), parameter :: a(3) = [0.0_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter :: b(3) = [1.0_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter :: c(3) = [0.0_dp, 1.0_dp, 0.0_dp]
    real(dp), parameter :: d(3) = [1.0_dp, 1.0_dp, 0.0_dp]
    real(dp), parameter :: e(3) = [-1.0_dp, -1.0_dp, 0.0_dp]
    real(dp), parameter :: f(3) = [0.0_dp, -1.0_dp, 0.0_dp]
    type(pm_cfamily) :: ft, fs
    complex(dp) :: z(3, 3)
    real(dp) :: r, r4(3, 3), dm, up(3), s3(3), e3(1, 1, 1), e2(1, 1)
    integer :: kind, st

    e3 = 0
    e2 = 0
    dm = sqrt(2.0_dp)
    call tri_family(a, b, c, ft, 0.05_dp)
    call pm_cclassify(ft, ft, kind, r)
    call check_eq(kind, pm_ckind_self, 'three shared vertices: self')
    call tri_family(c, b, d, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check_eq(kind, pm_ckind_edge, 'two shared vertices: edge')
    call tri_family(a, e, f, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check_eq(kind, pm_ckind_vertex, 'one shared vertex: vertex')
    up = [0.0_dp, 0.0_dp, 0.1_dp*dm]
    call tri_family(a + up, b + up, c + up, fs, 0.05_dp)
    call pm_cclassify(ft, fs, kind, r)
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check_lt(abs(r - 0.0964873_dp), 1.0e-6_dp, &
         'bulged sheets 0.1 diameter apart: near, r 0.0965, status 0', st, &
         kind.eq.pm_ckind_near)
    ! Shifted copy: the samples give 0.253; two rounds leave 3e-4 at worst.
    s3 = [0.5_dp, 0.75_dp**0.5_dp, 0.0_dp]
    up = [0.125_dp, 0.125_dp/0.75_dp**0.5_dp/2, 0.208_dp]
    call pm_cfamily_set(cnodes([a, b, s3], 0.0_dp), 1, 3, .true., e3, e2, ft, st)
    call pm_cfamily_set(cnodes([a + up, b + up, s3 + up], 0.0_dp), 1, 3, .true., e3, e2, &
         fs, st)
    call pm_cclassify(ft, fs, kind, r)
    call check_lt(abs(r - 0.208_dp), 1.0e-3_dp, &
         'gap 0.208 between samples: near, r = 0.208', also=kind.eq.pm_ckind_near)
    call tri_family(a, b, c, ft)
    up = [0.0_dp, 0.0_dp, 0.4_dp*dm]
    call tri_family(a + up, b + up, c + up, fs, 0.05_dp)
    call pm_cclassify(ft, fs, kind, r)
    call check_lt(abs(r - 0.4_dp), 1.0e-12_dp, 'gap 0.4 diameter: far, r = 0.4', &
         also=kind.eq.pm_ckind_far)
    up = [0.0_dp, 0.0_dp, 20.0_dp]
    call tri_family(a + up, b + up, c + up, fs, 0.05_dp)
    call pm_cclassify(ft, fs, kind, r)
    call check_lt(r, 20.0_dp/dm, 'sphere gap above 4 diameters: far without samples', &
         also=kind.eq.pm_ckind_far .and. r.gt.4.0_dp)

! Finished
    return
  end subroutine classes


!=========================================================================================
! Each operator alone on the curved pair c of vt, k = kc: its block and the identity
! terms of the call for all four, a call for another pair between.

  subroutine one_operator(c)
    implicit none

! Parameters
    character(len=*), intent(in) :: c

! Local variables
    complex(dp) :: z(3, 3, 4), z1(3, 3, 4)
    real(dp) :: r(3, 3, 2), r1(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st, op

    call pair_nodes(c, xt, xs)
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    do op = 1, 4
      st = st + cblocks(xs, cnodes(vs, bulge(2)), kc, 15, 0, z1, r1)
      z1 = 7
      r1 = 7
      st = st + cblocks(xt, xs, kc, 2**(op - 1), 0, z1, r1)
      if (op.gt.2) r1(:, :, op - 2) = r1(:, :, op - 2) - r(:, :, op - 2) + 7
      call check_lt([rel([z1(:, :, op)], [z(:, :, op)]), abs(r1 - 7)], 1.0e-13_dp, c// &
           ' pair, one operator alone: '//'L nLK nK'(2*op - 1:2*op), st)
    end do

! Finished
    return
  end subroutine one_operator


!=========================================================================================
! The curved pair c of vt with lengths times 1/8 and 8 at the same kd, orders 0 and -1:
! the same orders, so the blocks scale by the area to rounding.

  subroutine scale(c)
    implicit none

! Parameters
    character(len=*), intent(in) :: c

! Local variables
    complex(dp) :: z(3, 3, 4), z1(3, 3, 4)
    real(dp) :: r(3, 3, 2), r1(3, 3, 2), xt(3, 6), xs(3, 6), s, e
    integer :: st, io, i

    call pair_nodes(c, xt, xs)
    e = 0
    st = 0
    do io = -1, 0
      st = st + cblocks(xt, xs, kc, 15, io, z, r)
      do i = -3, 3, 6
        s = 2.0_dp**i
        st = st + cblocks(s*xt, s*xs, kc/s, 15, io, z1, r1)
        e = max(e, maxval(abs(z1/s**2 - z))/maxval(abs(z)), maxval(abs(r1/s**2 - r)))
      end do
    end do
    call check_lt(e, 1.0e-12_dp, c//' pair: blocks scale with the area at equal kd', st)

! Finished
    return
  end subroutine scale


!=========================================================================================
! Nodes of the curved pair c of vt; near: both bulge the same way.

  subroutine pair_nodes(c, xt, xs)
    implicit none

! Parameters
    character(len=*), intent(in) :: c
    real(dp), intent(out) :: xt(3, 6), xs(3, 6)

    xt = cnodes(vt, bulge(1))
    xs = cnodes(partner(c), merge(bulge(1), bulge(2), c.eq.'self'))
    if (c.eq.'near') xs = cnodes(vt + [near_shift, near_shift, near_shift], near_bulge(2))

! Finished
    return
  end subroutine pair_nodes


!=========================================================================================
! L and K of (T, S) equal the transposes of L and K of (S, T): far pair within 1e-7, near
! pair (outer rule and extraction change sides) within 1e-6.

  subroutine reciprocity(near)
    implicit none

! Parameters
    logical, value :: near

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6), tol
    integer :: st

    if (near) then
      call near_pair(xt, xs)
    else
      xt = cnodes(vt, bulge(1))
      xs = cnodes(vs, bulge(2))
    end if
    tol = merge(1.0e-6_dp, 1.0e-7_dp, near)
    st = cblocks(xt, xs, kc, 5, 0, z, r) + cblocks(xs, xt, kc, 5, 0, zr, r)
    call check_lt(rel([z(:, :, 1)], [transpose(zr(:, :, 1))]), tol, 'L is symmetric', st)
    call check_lt(rel([z(:, :, 3)], [transpose(zr(:, :, 3))]), tol, 'K is symmetric')

! Finished
    return
  end subroutine reciprocity


!=========================================================================================
! Fast preset (order -1): orders of the table; blocks of a self, edge, vertex, far and
! near pair within 1e-3 of the frozen blocks and not equal to them; kd >= 4: frozen.

  subroutine fast_preset()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), rr(3, 3, 2), xt(3, 6), xs(3, 6), e
    integer :: st, sr, ic, op

    do ic = 1, 5
      xt = touch_x(:, :, 1)
      xs = touch_x(:, :, min(ic, 3))
      if (ic.eq.4) xs = xs + spread([3.0_dp, 0.5_dp, 0.4_dp], 2, 6)
      if (ic.eq.5) call near_pair(xt, xs)
      st = cblocks(xt, xs, kc, 15, -1, z, r)
      sr = cblocks(xt, xs, kc, 15, 0, zr, rr)
      do op = 1, 4
        e = maxval(abs(z(:, :, op) - zr(:, :, op)))/ &
             max(maxval(abs(zr(:, :, 1))), maxval(abs(zr(:, :, op))))
        call check_lt(e, 1.0e-3_dp, 'fast preset, pair '//achar(48 + ic)//': '// &
             'L nLK nK'(2*op - 1:2*op), st + sr, e.gt.1.0e-12_dp)
      end do
    end do
    st = cblocks(touch_x(:, :, 1), touch_x(:, :, 2), (4.0_dp, 0.0_dp), 15, -1, z, r)
    sr = cblocks(touch_x(:, :, 1), touch_x(:, :, 2), (4.0_dp, 0.0_dp), 15, 0, zr, rr)
    call check(st.eq.0 .and. sr.eq.0 .and. all(z.eq.zr), 'kd above 4: frozen orders')

! Finished
    return
  end subroutine fast_preset


!=========================================================================================
! Point orders (pm_cpoint_order, tab:cv-nord, tab:cv-ffar) on the flat unit triangle
! (diameter 1.41): near below sampled r 0.3, far from 0.3; remainder points per true
! height 0.01, 0.05, 0.2) and kd band (3, 7, 10); far floors 36, 32, 18 and, for
! a rotated source at r 0.7, 20, 22, 24 by kd; above the floor, the far rule.

  subroutine point_rows()
    implicit none

! Local variables
    real(dp), parameter :: hs(3) = [0.01_dp, 0.05_dp, 0.25_dp]
    real(dp), parameter :: kds(3) = [3.0_dp, 7.0_dp, 10.0_dp]
    real(dp), parameter :: kr(3) = [0.5_dp, 10.0_dp, 14.0_dp]
    integer, parameter :: prem(3, 3) = reshape([28, 28, 24, 32, 28, 24, 32, 32, 28], &
         [3, 3])
    type(pm_cfamily) :: fs
    real(dp) :: e3(1, 1, 1), e2(1, 1)
    integer :: st, ir, nrem, d, ih, kb

    e3 = 0
    e2 = 0
    call pm_cfamily_set(cnodes(unit, 0.0_dp), 1, 3, .true., e3, e2, fs, st)
    do ih = 1, 3
      do kb = 1, 3
        call pm_cpoint_order(fs, [0.3_dp, 0.3_dp, hs(ih)], kds(kb), 0.29_dp, ir, nrem, d)
        call check_eq([ir, nrem, d], [ih, prem(ih, kb), 0], &
             'near point row: distance band '//achar(48 + ih)//', kd band '// &
             achar(48 + kb))
      end do
    end do
    call pm_cpoint_order(fs, [0.3_dp, 0.3_dp, 0.3_dp], 0.5_dp, 0.3_dp, ir, nrem, d)
    call check_eq([ir, d], [0, 36], 'far point, r 0.3: floor 36')
    call pm_cpoint_order(fs, [0.3_dp, 0.3_dp, 0.5_dp], 0.5_dp, 0.45_dp, ir, nrem, d)
    call check_eq([ir, d], [0, 32], 'far point, r 0.45: floor 32')
    call pm_cpoint_order(fs, [0.3_dp, 0.3_dp, 0.7_dp], 0.5_dp, 0.6_dp, ir, nrem, d)
    call check_eq(d, 18, 'far point, r 0.6: floor 18')
    call pm_cpoint_order(fs, [0.3_dp, 0.3_dp, 5.0_dp], 14.0_dp, 5.0_dp, ir, nrem, d)
    call check_eq(d, 22, 'far point, r 5, kd 14: far rule 22')
    call pm_cfamily_rotate(fs)
    call pm_cpoint_order(fs, [0.3_dp, 0.3_dp, 0.5_dp], 0.5_dp, 0.5_dp, ir, nrem, d)
    call check_eq(d, 32, 'far point, rotated source, r 0.5: floor 32')
    do kb = 1, 3
      call pm_cpoint_order(fs, [0.3_dp, 0.3_dp, 0.8_dp], kr(kb), 0.7_dp, ir, nrem, d)
      call check_eq(d, 18 + 2*kb + kb/3*2, 'far point, rotated, r 0.7: floor by kd')
    end do

! Finished
    return
  end subroutine point_rows


! ---- Arguments and status ----

!=========================================================================================
! Status codes of pm_cfamily_set and pm_ctested_pair.

  subroutine status()
    implicit none

! Local variables
    type(pm_cfamily) :: ft, fs, f2
    complex(dp) :: z(3, 3)
    real(dp) :: x(3, 6), fh(2, 6, 3), dh(6, 3), r4(3, 3), nan
    integer :: st

    nan = ieee_value(nan, ieee_quiet_nan)
    fh = 1
    dh = 1
    x = cnodes(vt, bulge(1))
    call pm_cfamily_set(x, 0, 3, .false., fh, dh, ft, st)
    call check_eq(st, 2, 'family: p = 0 is invalid')
    call pm_cfamily_set(x, 1, 21, .false., fh, dh, ft, st)
    call check_eq(st, 2, 'family: nbf = 21 is invalid')
    call pm_cfamily_set(x, 2, 3, .true., fh, dh, ft, st)
    call check_eq(st, 2, 'family: RWG with p = 2 is invalid')
    x(2, 5) = nan
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call check_eq(st, 3, 'family: NaN node')
    x = cnodes(vt, bulge(1))
    x(:, 3) = x(:, 2)
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call check_eq(st, 4, 'family: degenerate vertices')
    x = cnodes(vt, bulge(1))
    dh(2, 1) = nan
    call pm_cfamily_set(x, 1, 3, .false., fh, dh, ft, st)
    call check_eq(st, 3, 'family: NaN table')
    dh = 1
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call pm_cfamily_set(cnodes(vs, bulge(2)), 1, 3, .true., fh, dh, fs, st)
    call pm_cfamily_set(cnodes(vs, bulge(2)), 2, 3, .false., fh, dh, f2, st)
    call check_eq(st, 0, 'family: tables of order 2')
    call pm_ctested_pair(ft, f2, cmplx(k, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check_eq(st, 2, 'pair: orders differ')
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 16, 0, z, z, z, z, r4, r4, st)
    call check_eq(st, 2, 'pair: ops = 16')
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 1, 99, z, z, z, z, r4, r4, st)
    call check_eq(st, 2, 'pair: order 99')
    call pm_ctested_pair(ft, fs, cmplx(nan, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check_eq(st, 3, 'pair: NaN k')
    call pm_ctested_pair(ft, fs, (0.0_dp, 0.0_dp), 1, 0, z, z, z, z, r4, r4, st)
    call check_eq(st, 2, 'pair: L at k = 0')
    call pm_ctested_pair(ft, fs, (0.0_dp, 0.0_dp), 4, 0, z, z, z, z, r4, r4, st)
    call check_eq(st, 0, 'pair: K at k = 0')

! Finished
    return
  end subroutine status


!=========================================================================================
! Status codes of the C entry: bad arguments 2, null outputs or tables 1.

  subroutine entry_status()
    implicit none

! Local variables
    complex(dp), target :: z(3, 3)
    real(dp), target :: r(3, 3)
    real(dp) :: xt(3, 6), xs(3, 6), xd(3, 6)
    type(c_ptr) :: pz, pr, nul

    xt = cnodes(vt, bulge(1))
    xs = cnodes(vs, bulge(2))
    z = 7
    r = 7
    pz = c_loc(z(1, 1))
    pr = c_loc(r(1, 1))
    nul = c_null_ptr
    call check_eq(ent(xt, xs, 1, 1, 4, 1, pz, nul, nul), 2, 'entry: p = 4')
    call check_eq(ent(xt, xs, 4, 1, 1, 1, pz, nul, nul), 2, 'entry: family 4')
    call check_eq(ent(xt, xs, 1, 1, 1, 1, pz, nul, nul, 33), 2, 'entry: order 33')
    call check_eq(ent(xt, xs, 1, 1, 1, 1, nul, nul, nul), 1, 'entry: null L block')
    call check_eq(ent(xt, xs, 1, 1, 1, 4, nul, pz, nul), 1, 'entry: null identity term')
    call check_eq(ent(xt, xs, 0, 1, 1, 1, pz, nul, nul), 1, 'entry: null test tables')
    call check_eq(ent(xt, xs, 1, 0, 1, 1, pz, nul, nul), 1, 'entry: null source tables')
    xd = xs
    xd(:, 2) = xd(:, 1)
    call check_eq(ent(xt, xd, 1, 1, 1, 4, nul, pz, pr), 4, 'entry: degenerate source')
    call check(all(abs(z - 7).le.0) .and. all(abs(r - 7).le.0), &
         'entry: no block written on an error')
    call check_eq(ent(xt, xs, 1, 1, 1, 1, pz, nul, nul, 32), 0, 'entry: order 32')

! Finished
    return
  end subroutine entry_status


!=========================================================================================
! Entry status for nodes xt, xs, families ft, fs, order p, ops, blocks zl, zk, identity
! term r4 and quadrature order (default 0).

  integer function ent(xt, xs, ft, fs, p, ops, zl, zk, r4, order)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    integer, value :: ft, fs, p, ops
    type(c_ptr), value :: zl, zk, r4
    integer, intent(in), optional :: order

! Local variables
    integer :: n

    n = 0
    if (present(order)) n = order
    ent = peakmom_eval_tested_pair_curved(xt, xs, k, 0.0_dp, ft, fs, p, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, n, zl, c_null_ptr, zk, &
         c_null_ptr, r4, c_null_ptr)

! Finished
    return
  end function ent


!=========================================================================================
! Frozen range kd <= 16 (order 0, -1): pair and point potentials at kd 16.5 status 2;
! at kd 16 and at order 12 status 0.

  subroutine kd_limit()
    implicit none

! Local variables
    real(dp), parameter :: up(3) = [0.0_dp, 0.0_dp, 2.0_dp]
    type(pm_cfamily) :: ft, fs
    complex(dp) :: z(3, 3), a(3, 3, 1), phi(3, 1), dphi(3, 3, 1), c(3, 3, 1)
    real(dp) :: r4(3, 3)
    integer :: st, io

    call tri_family(org, ex, ce, ft)
    call tri_family(org + up, ex + up, ce + up, fs)
    do io = -1, 0
      call pm_ctested_pair(ft, fs, (16.5_dp, 0.0_dp)/ft%dm, 1, io, z, z, z, z, r4, &
           r4, st)
      call check_eq(st, 2, 'pair, kd 16.5, order 0 or -1: status 2')
      call pm_cpotentials(ft, (16.5_dp, 0.0_dp)/ft%dm, 1, up, io, a, phi, dphi, c, st)
      call check_eq(st, 2, 'points, kd 16.5, order 0 or -1: status 2')
    end do
    call pm_ctested_pair(ft, fs, (16.0_dp, 0.0_dp)/ft%dm, 1, 0, z, z, z, z, r4, r4, st)
    call check_eq(st, 0, 'pair, kd 16: status 0')
    call pm_ctested_pair(ft, fs, (16.5_dp, 0.0_dp)/ft%dm, 1, 12, z, z, z, z, r4, r4, st)
    call check_eq(st, 0, 'pair, kd 16.5, order 12: status 0')
    call pm_cpotentials(ft, (16.5_dp, 0.0_dp)/ft%dm, 1, up, 12, a, phi, dphi, c, st)
    call check_eq(st, 0, 'points, kd 16.5, order 12: status 0')

! Finished
    return
  end subroutine kd_limit


!=========================================================================================
! Overflow gives status 3 and leaves the caller arrays as they were: growing wave far from
! the pair and on the self pair, |k| = 1e-160.  Decaying wave, k = 16/d: status 0.

  subroutine nonfinite()
    implicit none

! Local variables
    complex(dp), parameter :: mark = (7.0_dp, -7.0_dp)
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2), x(3, 6), y(3, 6), d
    integer :: st

    x = cnodes(vt, bulge(1))
    y = x
    y(1, :) = y(1, :) + 100
    z = mark
    r = 7
    st = cblocks(x, y, (0.0_dp, -8.0_dp), 15, 0, z, r)
    call check_eq(st, 3, 'growing wave, far pair: status 3')
    st = cblocks(x, x, (3.0_dp, -2000.0_dp), 15, 8, z, r)
    call check_eq(st, 3, 'growing wave, self pair: status 3')
    st = cblocks(x, x, (1.0e-160_dp, 0.0_dp), 15, 0, z, r)
    call check_eq(st, 3, 'k 1e-160: status 3')
    call check(all(abs(z - mark).le.0.0_dp) .and. all(abs(r - 7).le.0.0_dp), &
         'status 3: no output written')
    st = cblocks(x, x, (3.0_dp, 2000.0_dp), 15, 8, z, r)
    call check(st.eq.0 .and. all(abs(z).lt.huge(1.0_dp)), 'decaying wave: finite')
    ! d of the caller two units in the last place smaller than the kernel value.
    d = diameter(x, x)*(1 - 2*epsilon(d))
    st = cblocks(x, x, cmplx(16/d, 0.0_dp, dp), 1, 0, z, r)
    call check_eq(st, 0, 'k = 16/d, d by another rounding: status 0')

! Finished
    return
  end subroutine nonfinite

end program test_curved
