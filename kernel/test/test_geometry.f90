! Touching, contact, overlapping and thin pairs: snapping, the pieces of a split pair,
! swap symmetry, fixed high orders and the rounding floors of thin triangles.  Runs the
! checks named on the command line, each from the default options.

program test_geometry
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use pm_kinds, only: dp
! Interfaces
  use pm_api, only: peakmom_opts, peakmom_eval_moments_pair, peakmom_eval_tested_pair
  use test_common, only: vt, k, check, run_checks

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
    real(c_double), parameter :: vj(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.2_dp, 0.0_dp, &
         0.0_dp, 0.3_dp, 1.0_dp, 0.0_dp]
    real(c_double), target :: r4(3, 3), r4b(3, 3)
    real(c_double) :: vc(9), vj1(9), m1(3, 3), m2(3, 3), est, eb(2)
    complex(c_double_complex), target :: a(3, 3), b(3, 3, 3), c(3, 3), d(3, 3, 3)
    complex(c_double_complex), target :: a1(3, 3), a2(3, 3), b2(3, 3, 3), c2(3, 3)
    complex(c_double_complex), target :: d2(3, 3, 3), zl(3, 3), zk(3, 3), znk(3, 3)
    complex(c_double_complex), target :: aq(10, 10), bq(10, 10, 3), cq(10, 10)
    complex(c_double_complex), target :: dq(10, 10, 3), aq2(10, 10)
    integer :: st, st2, i

    select case (name)
    case ('snap_near')
      ! A vertex shared to 1e-7 diam is the same vertex with snap 1e-6.
      vc = [vt(4:9), vt(1:3)]
      vc(1) = vc(1) + 1.0e-7_dp
      st = peakmom_eval_tested_pair(vt, vc, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
      o%snap = 1.0e-6_dp
      st2 = peakmom_eval_tested_pair(vt, vc, k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 1, o, c_loc(zl), &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, est)
      call check((st.eq.0 .or. st.eq.5) .and. st2.eq.0 .and. &
           maxval(abs(a - zl)).le.1.0e-5_dp*maxval(abs(zl)), &
           'snapped pair agrees with the near evaluation')
    case ('vertex_on_edge')
      ! A vertex of T' at the midpoint of an edge of T gives the two pieces of T mapped by
      ! their barycentrics.
      vc = [0.6_dp, 0.0_dp, 0.0_dp, 0.8_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.9_dp]
      st = peakmom_eval_moments_pair(vj, vc, 2.0_dp, -0.4_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      vj1 = [vj(1:3), vc(1:3), vj(7:9)]
      st2 = peakmom_eval_moments_pair(vj1, vc, 2.0_dp, -0.4_dp, 1, 1, o, c_loc(a1), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
      vj1 = [vc(1:3), vj(4:6), vj(7:9)]
      st2 = max(st2, peakmom_eval_moments_pair(vj1, vc, 2.0_dp, -0.4_dp, 1, 1, o, &
           c_loc(a2), c_null_ptr, c_null_ptr, c_null_ptr, eb(2)))
      m1 = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
           1.0_dp], [3, 3])
      m2 = reshape([0.5_dp, 0.5_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
           1.0_dp], [3, 3])
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(a - matmul(m1, a1) - matmul(m2, a2))).le.10*o%tol*maxval(abs(a)), &
           'vertex on an edge: the pieces of T mapped by the shapes')
    case ('vertex_on_face')
      vc = [0.5_dp, 1.0_dp/3, 0.0_dp, 0.8_dp, 0.4_dp, 0.8_dp, 0.1_dp, 0.5_dp, 0.7_dp]
      st = peakmom_eval_moments_pair(vj, vc, 2.0_dp, -0.4_dp, 1, 15, o, c_loc(a), &
           c_loc(b), c_loc(c), c_loc(d), est)
      call check(st.eq.0 .and. est.le.o%tol, 'vertex on the face: all four moments met')
    case ('coplanar_overlap')
      ! Coplanar overlap: all moments met, C = 0 written, A symmetric under the swap.
      vj1 = vj + [0.5_dp, 0.2_dp, 0.0_dp, 0.5_dp, 0.2_dp, 0.0_dp, 0.5_dp, 0.2_dp, 0.0_dp]
      cq = 1
      st = peakmom_eval_moments_pair(vj, vj1, 2.0_dp, 0.0_dp, 3, 15, o, c_loc(aq), &
           c_loc(bq), c_loc(cq), c_loc(dq), est)
      st2 = peakmom_eval_moments_pair(vj1, vj, 2.0_dp, 0.0_dp, 3, 1, o, c_loc(aq2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
      call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. maxval(abs(cq)).le.0 &
           .and. maxval(abs(aq - transpose(aq2))).le.10*o%tol*maxval(abs(aq)), &
           'coplanar overlap: moments met, C = 0, A symmetric')
    case ('coincident_overlap')
      ! A nearly coincident pair has the identity term of the self pair.
      znk = 1
      r4 = 2
      r4b = 3
      vj1 = vj + 1.0e-7_dp*[1.0_dp, 0.5_dp, 0.0_dp, 1.0_dp, 0.5_dp, 0.0_dp, 1.0_dp, &
           0.5_dp, 0.0_dp]
      st = peakmom_eval_tested_pair(vj, vj1, 2.0_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 8, o, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_loc(znk), c_null_ptr, c_loc(r4), est)
      st2 = peakmom_eval_tested_pair(vj, vj, 2.0_dp, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 8, o, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_loc(zk), c_null_ptr, c_loc(r4b), est)
      call check((st.eq.0 .or. st.eq.5) .and. st2.eq.0 .and. &
           maxval(abs(r4 - r4b)).le.1.0e-5_dp*maxval(abs(r4b)) .and. &
           maxval(abs(znk)).le.1.0e-5_dp*maxval(abs(r4b)), &
           'nearly coincident overlap: the identity term of the self pair')
    case ('crossing_faces')
      vc = [0.0_dp, 0.0_dp, 0.0_dp, 0.9_dp, 0.6_dp, -0.5_dp, 0.9_dp, 0.6_dp, 0.5_dp]
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
      st = peakmom_eval_moments_pair(vj1, vc, 2.0_dp, -0.4_dp, 1, 15, o, c_loc(a), &
           c_loc(b), c_loc(c), c_loc(d), est)
      o%fixed_order = 40
      st2 = peakmom_eval_moments_pair(vj1, vc, 2.0_dp, -0.4_dp, 1, 15, o, c_loc(a2), &
           c_loc(b2), c_loc(c2), c_loc(d2), eb(1))
      call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. &
           maxval(abs(a - a2)).le.10*o%tol*maxval(abs(a2)) .and. &
           maxval(abs(b - b2)).le.10*o%tol*maxval(abs(b2)), &
           'shared vertex with crossing faces: split pieces agree with a '// &
           'fixed high order')
    case ('piercing_stack')
      ! An edge piercing the face (split into pieces), A alone: the estimate must not
      ! depend on what an earlier call left on the stack (here the moments of a 1e4 times
      ! larger pair, then of a pair of unit size), and it must be an estimate.
      vc = [0.3_dp, 0.3_dp, -0.5_dp, 0.4_dp, 0.2_dp, 0.5_dp, 0.2_dp, 0.4_dp, 0.6_dp]
      st2 = peakmom_eval_moments_pair(1.0e4_dp*vj, 1.0e4_dp*vc, 2.0e-4_dp, 0.0_dp, 1, &
           15, o, c_loc(a2), c_loc(b2), c_loc(c2), c_loc(d2), eb(2))
      st = peakmom_eval_moments_pair(vj, vc, 2.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      st2 = max(st2, peakmom_eval_moments_pair(vj, vc, 2.0_dp, 0.0_dp, 1, 15, o, &
           c_loc(a2), c_loc(b2), c_loc(c2), c_loc(d2), eb(2)))
      st2 = max(st2, peakmom_eval_moments_pair(vj, vc, 2.0_dp, 0.0_dp, 1, 1, o, &
           c_loc(a1), c_null_ptr, c_null_ptr, c_null_ptr, eb(1)))
      call check(st.eq.0 .and. st2.eq.0 .and. est.eq.eb(1) .and. est.ge.0 .and. &
           est.le.o%tol .and. est.le.eb(2) .and. all(abs(a - a1).le.0), &
           'piercing contact, A alone: estimate independent of the stack and within tol')
    case ('needle_subsnap_tip')
      ! A needle whose tip edge is below the snapping distance, touching a triangle at the
      ! tip: no vertex may be snapped onto another vertex of its own triangle.
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0e-11_dp, 0.0_dp]
      vc = [1.0_dp, 1.0e-11_dp, 0.0_dp, 1.3_dp, 0.5_dp, 0.4_dp, 0.9_dp, 0.6_dp, -0.3_dp]
      st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 15, o, c_loc(a), &
           c_loc(b), c_loc(c), c_loc(d), est)
      st2 = peakmom_eval_moments_pair(vc, vj1, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
      call check((st.eq.0 .or. st.eq.5) .and. (st2.eq.0 .or. st2.eq.5) .and. &
           all(abs(a).lt.huge(1.0_dp)) .and. &
           maxval(abs(a - transpose(a2))).le.1.0e-6_dp*maxval(abs(a)), &
           'needle with a sub-snap tip edge touching at the tip: evaluated, '// &
           'swap-symmetric')
    case ('sliver_base_piercing')
      ! The base edge of a sliver (height 1e-4) pierces the face of a triangle that shares
      ! its apex: the contact point must be found on the sliver too, in either role.
      vc = [0.48700258936898466_dp, 0.39606913349082196_dp, 2.3655598481633211_dp, &
           -0.12085327682170521_dp, -0.39792269889464116_dp, 2.3561675085857221_dp, &
           0.30466388010130124_dp, 0.15785661485333333_dp, 2.3628393579539324_dp]
      vj1 = [0.30466388010130124_dp, 0.15785661485333333_dp, 2.3628393579539324_dp, &
           0.35019904441515237_dp, 0.53785739276371525_dp, 1.4388824413843802_dp, &
           0.3632704015869479_dp, 0.51526528731118848_dp, 1.9826857895497769_dp]
      st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      st2 = peakmom_eval_moments_pair(vc, vj1, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(a - transpose(a2))).le.10*o%tol*maxval(abs(a)), &
           'sliver base piercing a face at the shared apex: both roles agree')
    case ('sliver_1e9_floor')
      ! A sliver of height 1e-9 sharing a vertex: two kinks of a middle rule coincide and
      ! leave an empty piece, which must not divide by its length; its area is known to
      ! 4e-7 (eps d^2/2A), which the estimate reports.
      vj1 = [1.1855918323995009_dp, -0.9405229420960558_dp, 2.2955642584208813_dp, &
           1.5273149701414526_dp, -0.86545229680022218_dp, 1.3587666840502692_dp, &
           1.2881087727866103_dp, -0.91800174838461868_dp, 2.0145249857782881_dp]
      vc = [vj1(7:9), 1.196845530906139_dp, -1.2944675656368523_dp, &
           2.6045551657501727_dp, 0.6110376690058914_dp, -0.70657749807312709_dp, &
           2.04668921644355_dp]
      st = peakmom_eval_moments_pair(vj1, vc, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      st2 = peakmom_eval_moments_pair(vc, vj1, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(a2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
      call check(st.eq.5 .and. st2.eq.5 .and. est.ge.1.0e-7_dp .and. est.le.1.0e-6_dp &
           .and. maxval(abs(a - transpose(a2))).le.1.0e-12_dp*maxval(abs(a)), &
           'sliver of height 1e-9 sharing a vertex: evaluated in both roles, at its '// &
           'floor')
    case ('sliver_source_near')
      ! A near pair whose source is a sliver (height 1e-5): the collapsed source route
      ! against the closed forms of the swapped roles.
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
      vc = [0.1_dp, 0.2_dp, 0.05_dp, 0.9_dp, 0.3_dp, 0.05_dp, 0.5_dp, 0.25001_dp, 0.05_dp]
      st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      st2 = peakmom_eval_moments_pair(vc, vj1, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
      call check(st.eq.0 .and. st2.eq.0 .and. &
           maxval(abs(a - transpose(a2))).le.10*o%tol*maxval(abs(a)), &
           'near pair with a sliver source: both routes agree')
    case ('sphere_facets')
      vj1 = [0.16100639750493273_dp, 0.9048389750750361_dp, 0.39413623171137374_dp, &
           0.11975548783487416_dp, 0.8793445108320882_dp, 0.4608816056243803_dp, &
           0.19822722205588694_dp, 0.8685344953217569_dp, 0.4542618175371855_dp]
      vc = [0.08232358003196016_dp, 0.912982492932299_dp, 0.3996070517018512_dp, &
           vj1(4:6), vj1(1:3)]
      st = peakmom_eval_moments_pair(vj1, vc, 4.493_dp, 0.0_dp, 1, 15, o, c_loc(a), &
           c_loc(b), c_loc(c), c_loc(d), est)
      call check(st.eq.0 .and. est.le.o%tol, &
           'adjacent sphere facets: no spurious contact')
    case ('cap_self_floor')
      ! The self pair of a cap of height 1e-6: its area is known to 4e-10 (eps d^2/2A), so
      ! tol 1e-13 cannot be met and tol 1e-9 can.
      vj1 = [0.1_dp, 0.2_dp, 0.3_dp, 1.1_dp, 0.2_dp, 0.3_dp, 0.6_dp, 0.2_dp, 0.3000011_dp]
      o%tol = 1.0e-13_dp
      st = peakmom_eval_moments_pair(vj1, vj1, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      o%tol = 1.0e-9_dp
      st2 = peakmom_eval_moments_pair(vj1, vj1, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(a2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
      call check(st.eq.5 .and. est.ge.1.0e-10_dp .and. est.le.1.0e-9_dp .and. st2.eq.0, &
           'self pair of a cap of height 1e-6: estimate at the rounding floor of its '// &
           'area')
    case ('sliver_edge_not_coincident')
      r4 = 1
      st = peakmom_eval_tested_pair([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
           0.3_dp, 0.4_dp, 0.5_dp], [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0e-11_dp, 0.0_dp, &
           1.0_dp, 0.0_dp, 0.0_dp], k, 0.0_dp, 1, 1, 1, 3, 3, c_null_ptr, c_null_ptr, &
           c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 4, o, c_null_ptr, c_null_ptr, &
           c_loc(zk), c_null_ptr, c_loc(r4), c_null_ptr, est)
      call check((st.eq.0 .or. st.eq.5) .and. maxval(abs(zk)).gt.0 .and. &
           maxval(abs(r4)).le.0, 'sliver sharing one edge is not a coincident pair')
    case ('tip_fan_slivers')
      ! Two slivers of a tip fan sharing a vertex, long edges 7 degrees apart (the fine
      ! EMCC almond): the near ridge crosses the far end of the inner rays, which the
      ! middle level must map; 1.1 reached order 32 with est 3e-6 and status 5 for an
      ! error of 5e-10.
      vj1 = [0.13837496696427407_dp, 0.00579085096912687_dp, 0.0_dp, &
           0.14341349567015643_dp, 0.0024151555279357012_dp, 0.00026157720016403084_dp, &
           0.14341349567015643_dp, 0.002539444803284619_dp, 0.0_dp]
      vc = [0.13837496696427407_dp, 0.005507426549082215_dp, -0.0005964904537842794_dp, &
           0.14341349567015643_dp, 0.002539444803284619_dp, 0.0_dp, &
           0.14341349567015643_dp, 0.0024151555279357012_dp, -0.00026157720016403105_dp]
      st = peakmom_eval_moments_pair(vj1, vc, 24.94_dp, 0.0_dp, 1, 15, o, c_loc(a), &
           c_loc(b), c_loc(c), c_loc(d), est)
      o%fixed_order = 32
      st2 = peakmom_eval_moments_pair(vj1, vc, 24.94_dp, 0.0_dp, 1, 1, o, c_loc(a2), &
           c_null_ptr, c_null_ptr, c_null_ptr, eb(1))
      call check(st.eq.0 .and. st2.eq.0 .and. est.le.o%tol .and. &
           maxval(abs(a - a2)).le.o%tol*maxval(abs(a2)), &
           'slivers of a tip fan side by side: met at tol 1e-8, A within tol of order 32')
    case ('folded_cap', 'folded_cap_swapped')
      ! A cap folded onto itself about half of its base (common edge, aspect 860): the
      ! edge from the apex runs beside the other triangle's edge, the near ridge of the
      ! outer level enters a piece at one end and leaves at the other; 1.1 stalled at 3e-6
      ! with status 5.  B(3, 3) of edge 2 against the independent integrator (quad over
      ! point potentials agrees to 1e-13).  Swapped, the outer level runs the other way,
      ! the halved piece has its nearest feature at the far end, and D of the swap is B
      ! transposed edge by edge.
      vj1 = [0.36494046268266944_dp, -0.8643975977554427_dp, -0.2748580356612034_dp, &
           -0.51623805308211_dp, -0.41139126811790666_dp, -0.410171333835878_dp, &
           -0.07512281542642939_dp, -0.6368559213686844_dp, -0.34246317290273787_dp]
      vc = [-0.07512281542642939_dp, -0.6368559213686844_dp, -0.34246317290273787_dp, &
           -0.51623805308211_dp, -0.41139126811790666_dp, -0.410171333835878_dp, &
           0.3657189649345318_dp, -0.8621503950570155_dp, -0.272446870314377_dp]
      st = peakmom_eval_moments_pair(vj1, vc, 10.0_dp, 0.0_dp, 1, 2, o, c_null_ptr, &
           c_loc(b), c_null_ptr, c_null_ptr, est)
      if (name.eq.'folded_cap') then
        call check(st.eq.0 .and. est.le.o%tol .and. abs(b(3, 3, 2) - &
             (6.161432142297085e-05_dp, 2.0973926490111275e-05_dp)).le. &
             1.0e-7_dp*1.02e-4_dp, 'folded cap sharing half its base: edge block met '// &
             'at tol 1e-8 and within 1e-7')
      else
        st2 = peakmom_eval_moments_pair(vc, vj1, 10.0_dp, 0.0_dp, 1, 8, o, c_null_ptr, &
             c_null_ptr, c_null_ptr, c_loc(d), eb(1))
        do i = 1, 3
          d(:, :, i) = d(:, :, i) - transpose(b(:, :, i))
        end do
        call check(st.eq.0 .and. st2.eq.0 .and. eb(1).le.o%tol .and. &
             maxval(abs(d)).le.o%tol*maxval(abs(b)), &
             'folded cap swapped: D of the swap is B transposed, met at tol 1e-8')
      end if
    case ('piercing_snapped')
      ! Research Note 9: the equilateral triangle and its point reflection in its
      ! centroid turned by 1e-9 about the line through the centroid along x, a copy at
      ! 0.3 its size moved by (0.1, 0.05, 0); its vertices 0.87 snap below and 1.7 above
      ! the plane, snapping moves one into it and C gets one sign over the overlap.
      ! Against the pair as given (snap 1e-15): C 2.6 off at status 0 in 1.2 (B21).
      vc = [0.75_dp, 0.4252776749732567_dp, 8.660254037844386e-11_dp, 0.45_dp, &
           0.4252776749732567_dp, 8.660254037844386e-11_dp, 0.6_dp, &
           0.16547005383792518_dp, -1.7320508075688773e-10_dp]
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, sqrt(0.75_dp), &
           0.0_dp]
      o%tol = 1.0e-6_dp
      st = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 5, o, c_loc(a), &
           c_null_ptr, c_loc(c), c_null_ptr, est)
      o%snap = 1.0e-15_dp
      st2 = peakmom_eval_moments_pair(vj1, vc, 2.4_dp, 0.0_dp, 1, 5, o, c_loc(a2), &
           c_null_ptr, c_loc(c2), c_null_ptr, eb(1))
      call check(st.eq.5 .and. any(st2.eq.[0, 5]) .and. sum(abs(c - c2)).le.10*est* &
           max(sum(abs(c)), 1.0e-3_dp*sum(abs(a))), 'piercing pair moved within snap '// &
           'of the plane: status 5, C within 10 est of the pair as given')
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one

end program test_geometry
