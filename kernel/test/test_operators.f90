! The tested operator blocks against direct integration, the fixed order 32, the near and
! far paths of one pair, and caller tables of order 1 to 3.  Runs the checks named on the
! command line, each from the default options.

program test_operators
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_int, c_loc, &
       c_null_ptr
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_quadrature, only: pm_gauss_1d
  use pm_geom, only: cross3
  use pm_shapes, only: pm_shape_nodes
  use test_shim, only: peakmom_opts, peakmom_basis_builtin, peakmom_eval_tested_pair
  use test_common, only: vt, vs, k, check, run_checks

  implicit none

  call run_checks(one)

contains

!=========================================================================================
! The check called name, from the options o.

  subroutine one(name, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: name
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(c_double), target :: fk(3, 3, 3), df(3, 3), dn(3, 3), r4(3, 3), r4b(3, 3)
    real(c_double) :: vc(9), vj1(9), est, eb
    complex(c_double_complex), target :: zl(3, 3), znl(3, 3), zk(3, 3), znk(3, 3), a(3, 3)
    integer(c_int) :: p, nbf
    integer :: st, st2, i

    ! The outputs a check compares are filled apart, so that one never written fails it.
    zl = 1
    znl = 2
    zk = 3
    znk = 4
    a = 5
    select case (name)
    case ('far_direct', 'tables_rwg')
      ! All four blocks of a far RWG pair; the RWG functions of vs as caller tables.
      o%tol = 1.0e-12_dp
      st = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, o, c_loc(zl), &
           c_loc(znl), c_loc(zk), c_loc(znk), c_loc(r4), c_loc(r4b), est)
      if (name.eq.'far_direct') then
        call check(st.eq.0, 'far tested pair ok')
        call direct(vt, vs, k, zl, znl, zk, znk)
      else
        st = peakmom_basis_builtin(1, vs, p, nbf, fk, df, dn)
        st = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 0, 1, 3, 3, c_null_ptr, &
             c_null_ptr, c_null_ptr, c_loc(fk), c_loc(df), c_loc(dn), 1, o, c_loc(a), &
             c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
        call check(st.eq.0 .and. maxval(abs(a - zl)).le.1.0e-15_dp*maxval(abs(zl)), &
             'tables path equals built-in RWG')
      end if
    case ('far_ratio_paths')
      ! far_ratio carries the same pair down the far and the near path.
      vc = vt + reshape(spread([2.0_dp, 0.3_dp, -0.2_dp], 2, 3), [9])
      o%tol = 1.0e-11_dp
      o%far_ratio = 1.0e-3_dp
      st = peakmom_eval_tested_pair(vt, vc, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
      o%far_ratio = 100.0_dp
      st2 = peakmom_eval_tested_pair(vt, vc, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(znl), &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. eb.le.o%tol .and. &
           maxval(abs(a - znl)).le.1.0e-10_dp*maxval(abs(znl)), &
           'far_ratio switches the path and both agree')
    case ('edge_nl_nk_order32', 'near_nl_nk_order32')
      ! nL and nK of a common-edge pair and of a near pair, composed from the edge moments
      ! of their ladders, against order 32.
      vc = merge([vt(4:6), vt(1:3), 0.9_dp, -0.6_dp, -0.4_dp], &
           vt + [([0.1_dp, 0.05_dp, 0.12_dp], i = 1, 3)], name.eq.'edge_nl_nk_order32')
      r4 = 1
      r4b = 1
      st = peakmom_eval_tested_pair(vt, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 10, o, &
           c_null_ptr, c_loc(znl), c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4b), est)
      o%fixed_order = 32
      st2 = peakmom_eval_tested_pair(vt, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 10, o, &
           c_null_ptr, c_loc(zl), c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4), eb)
      call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. &
           maxval(abs(znl - zl)).le.10*o%tol*maxval(abs(zl)) .and. &
           maxval(abs(znk - zk)).le.10*o%tol*maxval(abs(zk)) .and. all(r4b.eq.0) .and. &
           all(r4.eq.0), trim(merge('common edge', 'near pair  ', &
           name(1:4).eq.'edge'))//': nL and nK of the ladder agree with order 32')
    case ('k_cap_source')
      ! K tested on a well-shaped triangle with a cap of height 3e-5 as the source: the
      ! edge terms of the composed block cancel by the aspect ratio, so the block must be
      ! judged and refined as a whole (against the evaluation at tol 1e-10, at the scale
      ! of L).
      vj1 = [-0.11605569908313484_dp, -0.16060956986004546_dp, 0.06723305025837302_dp, &
           -0.73990639514798984_dp, 0.54637138824012887_dp, 0.40038201679309804_dp, &
           -0.41230051260906381_dp, 0.17515981870050432_dp, 0.22543367220350644_dp]
      vc = [-0.55864608880044186_dp, -0.15974053446548975_dp, -0.42519592065180378_dp, &
           -0.85266460954874346_dp, 0.22632861705636426_dp, -0.52906002915663908_dp, &
           -0.20595924310860561_dp, 0.43378889876909971_dp, 0.20492389473352335_dp]
      st = peakmom_eval_tested_pair(vc, vj1, 6.0_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 5, o, c_loc(zl), &
           c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4), c_null_ptr, est)
      o%tol = 1.0e-10_dp
      st2 = peakmom_eval_tested_pair(vc, vj1, 6.0_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, o, c_null_ptr, &
           c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4b), c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(zk - znk)).le.1.0e-7_dp*maxval(abs(zl)), &
           'K of a near pair with a cap source: the composed block within 10 tol of L')
    case ('k_tjunction_needle')
      ! K tested on a thin triangle with a needle (aspect 4e5) whose vertex lies on its
      ! edge: the blocks of the pieces cancel by the aspect ratio, so the composed block
      ! must be judged and refined as a whole also for a pair in contact (against order
      ! 32 at tol 1e-15, at the scale of L as a K that nearly vanishes is judged; 1.1.0
      ! returned it 120 % off with status 0).
      vj1 = [-0.07017906946001223_dp, 0.18649629898579917_dp, 0.3918926648310342_dp, &
           -0.5723183439905075_dp, 0.6763859503279284_dp, -0.3207533051160883_dp, &
           -0.27229238130573596_dp, 0.383815178013271_dp, 0.1048598447488868_dp]
      vc = [-0.2690782655107621_dp, 0.3805433746634339_dp, 0.10961099980130301_dp, &
           0.48189684596364163_dp, -0.2665853986841725_dp, 0.24099110732001827_dp, &
           0.058104000111837195_dp, 0.09860703528621131_dp, 0.16684863350275164_dp]
      o%tol = 1.0e-6_dp
      st = peakmom_eval_tested_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 5, o, c_loc(zl), &
           c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4), c_null_ptr, est)
      o%tol = 1.0e-15_dp
      o%fixed_order = 32
      st2 = peakmom_eval_tested_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, o, c_null_ptr, &
           c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4b), c_null_ptr, eb)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(zk - znk)).le.1.0e-6_dp*maxval(abs(zl)), &
           'K of a T-junction with a needle source: the composed block within tol of L')
    case ('self_identity_permuted')
      ! Identity terms of the self pair with the source vertices rotated.
      st = peakmom_eval_tested_pair(vt, vt, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 8, o, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4), est)
      st2 = peakmom_eval_tested_pair(vt, [vt(4:9), vt(1:3)], k, 0.0_dp, 1, 1, 1, 3, 3, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 8, o, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4b), est)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(r4b - r4(:, [2, 3, 1]))).le.1.0e-14_dp*maxval(abs(r4)), &
           'permuted self pair: identity term consistent')
    case ('tables_order2', 'tables_order3')
      ! The RWG functions carried as order 2 and 3 tables give the blocks of order 1: the
      ! m = 6 and 10 compose kernels of every operator on a touching, a near and a far
      ! pair.
      p = merge(2, 3, name.eq.'tables_order2')
      call prefine(vt, [vt(4:6), vt(1:3), 2*vt(7:9) - vt(1:3)], 2.4_dp, p, &
           'common edge', o)
      call prefine(vt, vt + 0.1_dp, 2.4_dp, p, 'near', o)
      call prefine(vt, vt + 3.0_dp, 2.4_dp, p, 'far', o)
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The four blocks of the RWG pair (vt, vs) at order 1 against the same functions carried
! as caller tables of order p (their values at the order-p nodes, constant divergences).

  subroutine prefine(vt, vs, k, p, what, o)
    implicit none

! Parameters
    real(dp), intent(in) :: vt(9), vs(9)
    real(dp), value :: k
    integer, value :: p
    character(*), intent(in) :: what
    type(peakmom_opts), intent(in) :: o

! Local variables
    real(dp), allocatable, target :: ft(:, :, :), dt(:, :), nt(:, :), fs(:, :, :)
    real(dp), allocatable, target :: ds(:, :), ns(:, :)
    real(dp), target :: i4a(3, 3), i4b(3, 3), i4c(3, 3), i4d(3, 3)
    complex(dp), target :: z1(3, 3, 4), z2(3, 3, 4)
    real(dp) :: fk(3, 3, 3), df(3, 3), dn(3, 3), e1, e2
    integer :: abc(3, 10), m, j, i, st, st1, st2, p1, nb

    z1 = 1
    z2 = 2
    m = (p + 1)*(p + 2)/2
    allocate (ft(3, m, 3), dt(m, 3), nt(m, 3), fs(3, m, 3), ds(m, 3), ns(m, 3))
    call pm_shape_nodes(p, abc, st)
    st = peakmom_basis_builtin(1, vt, p1, nb, fk, df, dn)
    do i = 1, 3
      do j = 1, m
        ft(:, j, i) = matmul(fk(:, :, i), abc(:, j))/p
      end do
      dt(:, i) = df(1, i)
      nt(:, i) = dn(1, i)
    end do
    st = peakmom_basis_builtin(1, vs, p1, nb, fk, df, dn)
    do i = 1, 3
      do j = 1, m
        fs(:, j, i) = matmul(fk(:, :, i), abc(:, j))/p
      end do
      ds(:, i) = df(1, i)
      ns(:, i) = dn(1, i)
    end do
    st1 = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 15, o, &
         c_loc(z1(:, :, 1)), c_loc(z1(:, :, 2)), c_loc(z1(:, :, 3)), c_loc(z1(:, :, 4)), &
         c_loc(i4a), c_loc(i4b), e1)
    st2 = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 0, 0, p, 3, 3, c_loc(ft), &
         c_loc(dt), c_loc(nt), c_loc(fs), c_loc(ds), c_loc(ns), 15, o, &
         c_loc(z2(:, :, 1)), c_loc(z2(:, :, 2)), c_loc(z2(:, :, 3)), c_loc(z2(:, :, 4)), &
         c_loc(i4c), c_loc(i4d), e2)
    call check(st1.eq.0 .and. st2.eq.0 .and. &
         maxval(abs(z2 - z1)).le.10*o%tol*maxval(abs(z1(:, :, 1))) .and. &
         maxval(abs(i4c - i4a)) + maxval(abs(i4d - i4b)).le.1.0e-14_dp*maxval(abs(z1)), &
         'order-'//achar(48 + p)//' tables of the RWG functions reproduce the '//what// &
         ' blocks')

! Finished
    return
  end subroutine prefine


!=========================================================================================
! Checks zl, znl, zk, znk of the RWG pair (vt, vs) against the operator definitions,
! integrated by a 24 x 24 collapsed Gauss rule on each triangle of the smooth far pair.

  subroutine direct(vt, vs, k, zl, znl, zk, znk)
    implicit none

! Parameters
    real(dp), intent(in) :: vt(9), vs(9)
    real(dp), value :: k
    complex(dp), intent(in) :: zl(3, 3), znl(3, 3), zk(3, 3), znk(3, 3)

! Local variables
    integer, parameter :: ng = 24
    real(dp) :: xg(ng), wg(ng), pt(3, 3), ps(3, 3), x(3), y(3), wx, wy, r(3), rr, nt(3)
    real(dp) :: fa(3), fb(3), ga(3), la(3), lb(3), lt(3), ls(3), at, as
    complex(dp) :: g, f, dl(3, 3), dnl(3, 3), dk(3, 3), dnk(3, 3)
    integer :: st, i1, i2, j1, j2, a, b

    call pm_gauss_1d(ng, xg, wg, st)
    pt = reshape(vt, [3, 3])
    ps = reshape(vs, [3, 3])
    nt = cross3(pt(:, 2) - pt(:, 1), pt(:, 3) - pt(:, 1))
    at = norm2(nt)/2
    nt = nt/(2*at)
    as = norm2(cross3(ps(:, 2) - ps(:, 1), ps(:, 3) - ps(:, 1)))/2
    lt = [norm2(pt(:, 3) - pt(:, 2)), norm2(pt(:, 1) - pt(:, 3)), &
         norm2(pt(:, 2) - pt(:, 1))]
    ls = [norm2(ps(:, 3) - ps(:, 2)), norm2(ps(:, 1) - ps(:, 3)), &
         norm2(ps(:, 2) - ps(:, 1))]
    dl = 0
    dnl = 0
    dk = 0
    dnk = 0
    do i1 = 1, ng
      do i2 = 1, ng
        la = [1 - xg(i1), xg(i1)*(1 - xg(i2)), xg(i1)*xg(i2)]
        x = matmul(pt, la)
        wx = 2*at*wg(i1)*wg(i2)*xg(i1)
        do j1 = 1, ng
          do j2 = 1, ng
            lb = [1 - xg(j1), xg(j1)*(1 - xg(j2)), xg(j1)*xg(j2)]
            y = matmul(ps, lb)
            wy = 2*as*wg(j1)*wg(j2)*xg(j1)
            r = x - y
            rr = norm2(r)
            g = exp((0.0_dp, 1.0_dp)*k*rr)/(pi4*rr)
            f = ((0.0_dp, 1.0_dp)*k*rr - 1)*g/rr**2
            do a = 1, 3
              fa = lt(a)/(2*at)*(x - pt(:, a))
              ga = cross3(nt, fa)
              do b = 1, 3
                fb = ls(b)/(2*as)*(y - ps(:, b))
                dl(a, b) = dl(a, b) - (0.0_dp, 1.0_dp)*k*wx*wy* &
                     (dot_product(fa, fb)*g - lt(a)/at*ls(b)/as*g/k**2)
                dnl(a, b) = dnl(a, b) - (0.0_dp, 1.0_dp)*k*wx*wy* &
                     (dot_product(ga, fb)*g + dot_product(ga, r)*f*ls(b)/as/k**2)
                dk(a, b) = dk(a, b) + wx*wy*f*dot_product(fa, cross3(r, fb))
                dnk(a, b) = dnk(a, b) + wx*wy*f*dot_product(ga, cross3(r, fb))
              end do
            end do
          end do
        end do
      end do
    end do
    call check(maxval(abs(zl - dl)).le.1.0e-11_dp*maxval(abs(dl)), &
         'L  vs direct integration')
    call check(maxval(abs(znl - dnl)).le.1.0e-11_dp*maxval(abs(dnl)), &
         'nL vs direct integration')
    call check(maxval(abs(zk - dk)).le.1.0e-11_dp*maxval(abs(dk)), &
         'K  vs direct integration')
    call check(maxval(abs(znk - dnk)).le.1.0e-11_dp*maxval(abs(dnk)), &
         'nK vs direct integration')

! Finished
    return
  end subroutine direct

end program test_operators
