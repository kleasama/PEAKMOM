! The tested operator blocks against direct integration, the fixed order 32, the two sides
! of the near/far threshold, and caller tables of order 1 to 3.  Runs the checks named on
! the command line.

program test_operators
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_quadrature, only: pm_gauss_1d
  use pm_geom, only: cross3, tri_diam, tri_dist, tri_normal
  use pm_shapes, only: pm_shape_nodes
  use pm_api, only: peakmom_eval_tested_pair
  use pm_compose, only: pm_family, pm_family_rwg
  use test_common, only: vt, vs, k, check, blocks, tri, run_checks

  implicit none

! Constant definitions
! Target of the default orders.
  real(dp), parameter :: bound = 1.0e-6_dp

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    real(c_double), target :: r4(3, 3, 2), r4b(3, 3, 2), fk(3, 3, 3), df(3, 3), dn(3, 3)
    real(dp) :: vc(9), vj1(9), t, d
    complex(c_double_complex), target :: z(3, 3, 4), z2(3, 3, 4), a(3, 3)
    type(pm_family) :: fam
    integer :: st, st2, i

    ! The outputs a check compares are filled apart, so that one never written fails it.
    z = 1
    z2 = 2
    a = 5
    select case (name)
    case ('far_direct', 'far_direct32', 'tables_rwg')
      ! All four blocks of a far RWG pair at the default orders (1e-6) and at order 32
      ! (1e-9); the RWG functions of vs as caller tables.
      i = merge(32, 0, name.eq.'far_direct32')
      st = blocks(vt, vs, (3.0_dp, 0.0_dp), 1, 1, 15, i, z, r4)
      if (name(1:3).eq.'far') then
        call check(st.eq.0, 'far tested pair ok')
        call direct(vt, vs, k, z(:, :, 1), z(:, :, 2), z(:, :, 3), z(:, :, 4), &
             merge(1.0e-9_dp, bound, i.eq.32))
      else
        call pm_family_rwg(tri(vs), .false., fam)
        fk = fam%fk(:, 1:3, 1:3)
        df = fam%df(1:3, 1:3)
        dn = fam%dnxf(1:3, 1:3)
        st = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 1, 0, 1, 3, 3, c_null_ptr, &
             c_null_ptr, c_null_ptr, c_loc(fk), c_loc(df), c_loc(dn), 1, 0, c_loc(a), &
             c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr)
        call check(st.eq.0 .and. maxval(abs(a - z(:, :, 1))).le. &
             1.0e-15_dp*maxval(abs(z(:, :, 1))), 'tables path equals built-in RWG')
      end if
    case ('threshold_below', 'threshold_above')
      ! A copy of vt at a normal offset 1e-4 below or above the far ratio (the distance is
      ! the offset): the near and the far route each within 1e-6 of order 32, all blocks.
      t = merge(1.0_dp + 1.0e-4_dp, 1.0_dp - 1.0e-4_dp, name.eq.'threshold_above')
      d = 0.25_dp*t*tri_diam(tri(vt))
      vc = vt + reshape(spread(d*tri_normal(tri(vt)), 2, 3), [9])
      t = tri_dist(tri(vt), tri(vc))
      st = blocks(vt, vc, (3.0_dp, 0.0_dp), 1, 1, 15, 0, z, r4)
      st2 = blocks(vt, vc, (3.0_dp, 0.0_dp), 1, 1, 15, 32, z2, r4b)
      call check(st.eq.0 .and. st2.eq.0 .and. abs(t - d).le.1.0e-12_dp .and. &
           maxval(abs(z - z2)).le.bound*maxval(abs(z2(:, :, 1))), &
           'pair at the far ratio '//name(11:)//': both routes agree with order 32')
    case ('edge_nl_nk_order32', 'near_nl_nk_order32')
      ! nL and nK of a common-edge pair and of a near pair, composed from the edge moments
      ! of the default orders, against order 32.
      vc = merge([vt(4:6), vt(1:3), 0.9_dp, -0.6_dp, -0.4_dp], &
           vt + [([0.1_dp, 0.05_dp, 0.12_dp], i = 1, 3)], name.eq.'edge_nl_nk_order32')
      r4 = 1
      r4b = 1
      st = blocks(vt, vc, (2.4_dp, 0.0_dp), 1, 1, 10, 0, z, r4)
      st2 = blocks(vt, vc, (2.4_dp, 0.0_dp), 1, 1, 10, 32, z2, r4b)
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(z(:, :, 2) - z2(:, :, 2))).le.bound*maxval(abs(z2(:, :, 2))) .and. &
           maxval(abs(z(:, :, 4) - z2(:, :, 4))).le.bound*maxval(abs(z2(:, :, 4))) .and. &
           all(r4(:, :, 2).eq.0) .and. all(r4b(:, :, 2).eq.0), &
           trim(merge('common edge', 'near pair  ', name(1:4).eq.'edge'))// &
           ': nL and nK of the default orders agree with order 32')
    case ('k_cap_source')
      ! K tested on a well-shaped triangle with a cap of height 3e-5 as the source: the
      ! edge terms of the composed block cancel by the aspect ratio, so the block is
      ! judged at the scale of L, against order 32.
      vj1 = [-0.11605569908313484_dp, -0.16060956986004546_dp, 0.06723305025837302_dp, &
           -0.73990639514798984_dp, 0.54637138824012887_dp, 0.40038201679309804_dp, &
           -0.41230051260906381_dp, 0.17515981870050432_dp, 0.22543367220350644_dp]
      vc = [-0.55864608880044186_dp, -0.15974053446548975_dp, -0.42519592065180378_dp, &
           -0.85266460954874346_dp, 0.22632861705636426_dp, -0.52906002915663908_dp, &
           -0.20595924310860561_dp, 0.43378889876909971_dp, 0.20492389473352335_dp]
      st = blocks(vc, vj1, (6.0_dp, 0.0_dp), 1, 1, 5, 0, z, r4)
      st2 = blocks(vc, vj1, (6.0_dp, 0.0_dp), 1, 1, 5, 32, z2, r4b)
      call check(st.eq.0 .and. st2.eq.0 .and. maxval(abs(z(:, :, 3) - z2(:, :, 3))).le. &
           bound*maxval(abs(z2(:, :, 1))), &
           'K of a near pair with a cap source: the default orders within 1e-6 of L')
    case ('k_tjunction_needle')
      ! K tested on a thin triangle with a needle (aspect 4e5) whose vertex lies on its
      ! edge: the blocks of the pieces cancel by the aspect ratio, so K is judged at the
      ! scale of L, against order 32.
      vj1 = [-0.07017906946001223_dp, 0.18649629898579917_dp, 0.3918926648310342_dp, &
           -0.5723183439905075_dp, 0.6763859503279284_dp, -0.3207533051160883_dp, &
           -0.27229238130573596_dp, 0.383815178013271_dp, 0.1048598447488868_dp]
      vc = [-0.2690782655107621_dp, 0.3805433746634339_dp, 0.10961099980130301_dp, &
           0.48189684596364163_dp, -0.2665853986841725_dp, 0.24099110732001827_dp, &
           0.058104000111837195_dp, 0.09860703528621131_dp, 0.16684863350275164_dp]
      st = blocks(vj1, vc, (2.4_dp, 0.0_dp), 1, 1, 5, 0, z, r4)
      st2 = blocks(vj1, vc, (2.4_dp, 0.0_dp), 1, 1, 5, 32, z2, r4b)
      call check(st.eq.0 .and. st2.eq.0 .and. maxval(abs(z(:, :, 3) - z2(:, :, 3))).le. &
           bound*maxval(abs(z2(:, :, 1))), &
           'K of a T-junction with a needle source: the default orders within 1e-6 of L')
    case ('self_identity_permuted')
      ! Identity terms of the self pair with the source vertices rotated.
      st = blocks(vt, vt, (3.0_dp, 0.0_dp), 1, 1, 8, 0, z, r4)
      st2 = blocks(vt, [vt(4:9), vt(1:3)], (3.0_dp, 0.0_dp), 1, 1, 8, 0, z2, r4b)
      call check(st.eq.0 .and. st2.eq.0 .and. all(r4(:, :, 2).ne.0) .and. &
           maxval(abs(r4b(:, :, 2) - r4(:, [2, 3, 1], 2))).le. &
           1.0e-14_dp*maxval(abs(r4(:, :, 2))), &
           'permuted self pair: identity term consistent')
    case ('tables_order2', 'tables_order3')
      ! The RWG functions carried as order 2 and 3 tables give the blocks of order 1: the
      ! m = 6 and 10 compose kernels of every operator on a touching, a near and a far
      ! pair.
      i = merge(2, 3, name.eq.'tables_order2')
      call prefine(vt, [vt(4:6), vt(1:3), 2*vt(7:9) - vt(1:3)], i, 'common edge')
      call prefine(vt, vt + 0.1_dp, i, 'near')
      call prefine(vt, vt + 3.0_dp, i, 'far')
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The four blocks of the RWG pair (vt, vs) at order 1 against the same functions carried
! as caller tables of order p (their values at the order-p nodes, constant divergences),
! within 1e-6.

  subroutine prefine(vt, vs, p, what)
    implicit none

! Parameters
    real(dp), intent(in) :: vt(9), vs(9)
    integer, value :: p
    character(*), intent(in) :: what

! Local variables
    real(dp), allocatable, target :: ft(:, :, :), dt(:, :), nt(:, :), fs(:, :, :)
    real(dp), allocatable, target :: ds(:, :), ns(:, :)
    real(dp), target :: i4a(3, 3, 2), i4b(3, 3, 2)
    complex(c_double_complex), target :: z1(3, 3, 4), z2(3, 3, 4)
    type(pm_family) :: fam
    integer :: abc(3, 10), m, j, i, st, st1, st2

    z1 = 1
    z2 = 2
    m = (p + 1)*(p + 2)/2
    allocate (ft(3, m, 3), dt(m, 3), nt(m, 3), fs(3, m, 3), ds(m, 3), ns(m, 3))
    call pm_shape_nodes(p, abc, st)
    call pm_family_rwg(tri(vt), .false., fam)
    do i = 1, 3
      do j = 1, m
        ft(:, j, i) = matmul(fam%fk(:, 1:3, i), abc(:, j))/p
      end do
      dt(:, i) = fam%df(1, i)
      nt(:, i) = fam%dnxf(1, i)
    end do
    call pm_family_rwg(tri(vs), .false., fam)
    do i = 1, 3
      do j = 1, m
        fs(:, j, i) = matmul(fam%fk(:, 1:3, i), abc(:, j))/p
      end do
      ds(:, i) = fam%df(1, i)
      ns(:, i) = fam%dnxf(1, i)
    end do
    st1 = blocks(vt, vs, (3.0_dp, 0.0_dp), 1, 1, 15, 0, z1, i4a)
    st2 = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 0, 0, p, 3, 3, c_loc(ft), &
         c_loc(dt), c_loc(nt), c_loc(fs), c_loc(ds), c_loc(ns), 15, 0, &
         c_loc(z2(:, :, 1)), c_loc(z2(:, :, 2)), c_loc(z2(:, :, 3)), c_loc(z2(:, :, 4)), &
         c_loc(i4b(:, :, 1)), c_loc(i4b(:, :, 2)))
    call check(st1.eq.0 .and. st2.eq.0 .and. &
         maxval(abs(z2 - z1)).le.bound*maxval(abs(z1(:, :, 1))) .and. &
         maxval(abs(i4a - i4b)).le.1.0e-14_dp*maxval(abs(z1)), &
         'order-'//achar(48 + p)//' tables of the RWG functions reproduce the '//what// &
         ' blocks')

! Finished
    return
  end subroutine prefine


!=========================================================================================
! Checks zl, znl, zk, znk of the RWG pair (vt, vs) against the operator definitions,
! integrated by a 24 x 24 collapsed Gauss rule on each triangle of the smooth far pair,
! within tol.

  subroutine direct(vt, vs, k, zl, znl, zk, znk, tol)
    implicit none

! Parameters
    real(dp), intent(in) :: vt(9), vs(9)
    real(dp), value :: k
    complex(dp), intent(in) :: zl(3, 3), znl(3, 3), zk(3, 3), znk(3, 3)
    real(dp), value :: tol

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
    call check(maxval(abs(zl - dl)).le.tol*maxval(abs(dl)), &
         'L  vs direct integration')
    call check(maxval(abs(znl - dnl)).le.tol*maxval(abs(dnl)), &
         'nL vs direct integration')
    call check(maxval(abs(zk - dk)).le.tol*maxval(abs(dk)), &
         'K  vs direct integration')
    call check(maxval(abs(znk - dnk)).le.tol*maxval(abs(dnk)), &
         'nK vs direct integration')

! Finished
    return
  end subroutine direct

end program test_operators
