! Touching and thin pairs: distances and closest points, classification and snapping, swap
! symmetry and fixed high orders, thin triangles.  Runs the checks named on the command
! line.

program test_geometry
! Constants
  use pm_kinds, only: dp
! Interfaces
  use pm_geom, only: tri_diam, tri_radius, tri_normal, tri_dist, seg_tri_at
  use pm_moments, only: pm_opts, pm_pair, pm_classify, pm_snap, pm_kind_far, &
       pm_kind_near, pm_kind_touch
  use test_common, only: bound, vt, partner, tri, rel, check, blocks, moments, run_checks

  implicit none

! Constant definitions
  complex(dp), parameter :: kc = (3.0_dp, 0.0_dp)

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    real(dp) :: vc(9), vj1(9), r4(3, 3, 2), d
    complex(dp) :: x(10, 10, 8), y(10, 10, 8), x1(10, 10, 8)
    complex(dp) :: z(3, 3, 4)
    integer :: st, st2, st3, i

    x = 1
    y = 2
    select case (name)
    case ('classify')
      ! Each pair class of vt lands in its kind; shared vertices of the touching pairs.
      call check(kind_of(vt, partner('self')).eq.pm_kind_touch .and. &
           nshared(vt, partner('self')).eq.3 .and. &
           nshared(vt, partner('edge')).eq.2 .and. &
           nshared(vt, partner('vertex')).eq.1 .and. &
           kind_of(vt, partner('near')).eq.pm_kind_near .and. &
           kind_of(vt, partner('far')).eq.pm_kind_far, &
           'pair classes: kind, shared vertices')
    case ('distances')
      call distances()
    case ('snap_vertex')
      ! A vertex within the snap distance of one of the partner is that vertex: the pair
      ! is the touching pair to rounding (three shared vertices); at 1e3 times that
      ! distance only two are shared, and A is that of the touching pair to 1e-5 but not
      ! to rounding.
      vc = [vt(4:9), vt(1:3)]
      call moments(vt, vc, 1, kc, 1, 0, x, st)
      d = tri_diam(tri(vt))
      vc(1) = vc(1) + 0.1_dp*pm_snap*d
      call moments(vt, vc, 1, kc, 1, 0, y, st2)
      i = nshared(vt, vc)
      vc(1) = vc(1) + 1.0e3_dp*pm_snap*d
      call moments(vt, vc, 1, kc, 1, 0, x1, st3)
      call check(st.eq.0 .and. st2.eq.0 .and. st3.eq.0 .and. adif(y, x).le.1.0e-10_dp &
           .and. i.eq.3 .and. nshared(vt, vc).eq.2 .and. adif(x1, x).le.1.0e-5_dp .and. &
           adif(x1, x).gt.1.0e-9_dp, &
           'snapped pair is the touching pair, a vertex 1e3 snaps off is a near pair')
    case ('needle_subsnap_tip')
      ! A needle whose tip edge is below the snapping distance, touching a triangle at the
      ! tip: no vertex may be snapped onto another vertex of its own triangle.
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0e-11_dp, 0.0_dp]
      vc = [1.0_dp, 1.0e-11_dp, 0.0_dp, 1.3_dp, 0.5_dp, 0.4_dp, 0.9_dp, 0.6_dp, -0.3_dp]
      call moments(vj1, vc, 1, (2.4_dp, 0.0_dp), 15, 0, x, st)
      call moments(vc, vj1, 1, (2.4_dp, 0.0_dp), 1, 0, y, st2)
      call check(st.eq.0 .and. st2.eq.0 .and. all(abs(x(1:3, 1:3, 1)).lt.huge(1.0_dp)) &
           .and. swapdif(x, y).le.bound, &
           'needle with a sub-snap tip edge touching at the tip: evaluated, '// &
           'swap-symmetric')
    case ('sliver_1e9')
      ! A sliver of height 1e-9 sharing a vertex at k = 0: two kinks of a middle rule
      ! coincide and leave an empty piece, which must not divide by its length.  The area
      ! is known to 4e-7 (eps d^2/2A), so both roles agree to 1e-5 only.
      vj1 = [1.1855918323995009_dp, -0.9405229420960558_dp, 2.2955642584208813_dp, &
           1.5273149701414526_dp, -0.86545229680022218_dp, 1.3587666840502692_dp, &
           1.2881087727866103_dp, -0.91800174838461868_dp, 2.0145249857782881_dp]
      vc = [vj1(7:9), 1.196845530906139_dp, -1.2944675656368523_dp, &
           2.6045551657501727_dp, 0.6110376690058914_dp, -0.70657749807312709_dp, &
           2.04668921644355_dp]
      call moments(vj1, vc, 1, (0.0_dp, 0.0_dp), 1, 0, x, st)
      call moments(vc, vj1, 1, (0.0_dp, 0.0_dp), 1, 0, y, st2)
      call check(st.eq.0 .and. st2.eq.0 .and. swapdif(x, y).le.1.0e-5_dp, &
           'sliver of height 1e-9 sharing a vertex: evaluated in both roles')
    case ('sliver_source_near')
      ! A near pair whose source is a sliver (height 1e-5): both roles agree.
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
      vc = [0.1_dp, 0.2_dp, 0.05_dp, 0.9_dp, 0.3_dp, 0.05_dp, 0.5_dp, 0.25001_dp, 0.05_dp]
      call moments(vj1, vc, 1, (2.4_dp, 0.0_dp), 1, 0, x, st)
      call moments(vc, vj1, 1, (2.4_dp, 0.0_dp), 1, 0, y, st2)
      call check(st.eq.0 .and. st2.eq.0 .and. kind_of(vj1, vc).eq.pm_kind_near .and. &
           swapdif(x, y).le.bound, &
           'near pair with a sliver source: both roles agree')
    case ('sphere_facets')
      ! Two adjacent facets of a sphere mesh with rounded coordinates: they share an edge.
      vj1 = [0.16100639750493273_dp, 0.9048389750750361_dp, 0.39413623171137374_dp, &
           0.11975548783487416_dp, 0.8793445108320882_dp, 0.4608816056243803_dp, &
           0.19822722205588694_dp, 0.8685344953217569_dp, 0.4542618175371855_dp]
      vc = [0.08232358003196016_dp, 0.912982492932299_dp, 0.3996070517018512_dp, &
           vj1(4:6), vj1(1:3)]
      call moments(vj1, vc, 1, (4.493_dp, 0.0_dp), 15, 0, x, st)
      call check(st.eq.0 .and. nshared(vj1, vc).eq.2 .and. &
           kind_of(vj1, vc).eq.pm_kind_touch, 'adjacent sphere facets: a common edge')
    case ('sliver_edge_not_coincident')
      ! A sliver (height 1e-11) on one edge of a triangle: an edge pair, so K is not zero
      ! and no identity term.
      vj1 = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.3_dp, 0.4_dp, 0.5_dp]
      vc = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0e-11_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp]
      r4 = 1
      st = blocks(vj1, vc, kc, 1, 1, 4, 0, z, r4)
      call check(st.eq.0 .and. maxval(abs(z(:, :, 3))).gt.0 .and. &
           maxval(abs(r4(:, :, 1))).le.0, &
           'sliver sharing one edge is not a coincident pair')
    case ('tip_fan_slivers')
      ! Two slivers of a tip fan sharing a vertex, long edges 7 degrees apart (the fine
      ! EMCC almond): the near ridge crosses the far end of the inner rays.  A against
      ! order 32.
      vj1 = [0.13837496696427407_dp, 0.00579085096912687_dp, 0.0_dp, &
           0.14341349567015643_dp, 0.0024151555279357012_dp, 0.00026157720016403084_dp, &
           0.14341349567015643_dp, 0.002539444803284619_dp, 0.0_dp]
      vc = [0.13837496696427407_dp, 0.005507426549082215_dp, -0.0005964904537842794_dp, &
           0.14341349567015643_dp, 0.002539444803284619_dp, 0.0_dp, &
           0.14341349567015643_dp, 0.0024151555279357012_dp, -0.00026157720016403105_dp]
      call moments(vj1, vc, 1, (24.94_dp, 0.0_dp), 15, 0, x, st)
      call moments(vj1, vc, 1, (24.94_dp, 0.0_dp), 1, 32, y, st2)
      call check(st.eq.0 .and. st2.eq.0 .and. adif(x, y).le.bound, &
           'slivers of a tip fan side by side: A within 1e-6 of order 32')
    case ('folded_cap')
      ! A cap folded onto itself about half of its base (common edge, aspect 860): the
      ! edge from the apex runs beside the other triangle's edge.  B(3, 3) of edge 2
      ! against the independent integrator (quad over point potentials agrees to 1e-13).
      ! Swapped, D of the swap is B transposed edge by edge.
      vj1 = [0.36494046268266944_dp, -0.8643975977554427_dp, -0.2748580356612034_dp, &
           -0.51623805308211_dp, -0.41139126811790666_dp, -0.410171333835878_dp, &
           -0.07512281542642939_dp, -0.6368559213686844_dp, -0.34246317290273787_dp]
      vc = [-0.07512281542642939_dp, -0.6368559213686844_dp, -0.34246317290273787_dp, &
           -0.51623805308211_dp, -0.41139126811790666_dp, -0.410171333835878_dp, &
           0.3657189649345318_dp, -0.8621503950570155_dp, -0.272446870314377_dp]
      call moments(vj1, vc, 1, (10.0_dp, 0.0_dp), 2, 0, x, st)
      call check(st.eq.0 .and. abs(x(3, 3, 3) - &
           (6.161432142297085e-05_dp, 2.0973926490111275e-05_dp)).le. &
           bound*1.02e-4_dp, 'folded cap sharing half its base: edge block within 1e-6')
      call moments(vc, vj1, 1, (10.0_dp, 0.0_dp), 8, 0, y, st2)
      d = 0
      do i = 1, 3
        d = max(d, rel([x(1:3, 1:3, 1 + i)], [transpose(y(1:3, 1:3, 5 + i))]))
      end do
      call check(st2.eq.0 .and. d.le.1.0e-12_dp .and. &
           maxval(abs(x(1:3, 1:3, 2:4))).gt.0, &
           'folded cap swapped: D of the swap is B transposed')
    case ('near_edge')
      do i = 1, 4
        call near_edge(i, '0134'(i:i))
      end do
    case ('parallel_tie')
      call parallel_tie()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one

!=========================================================================================
! A segment 0.1 above the triangle vt and parallel to it: every point is closest.  Under
! x -> s (R x + t), s = 1e-6, 1, 10, 1e6, seg_tri_at keeps the point below the first end
! within 1e-12 diam (rounding must not move the near-rule centre).

  subroutine parallel_tie()
    implicit none

! Local variables
    real(dp), parameter :: rot(3, 3) = reshape([1, 8, -4, -4, 4, 7, 8, 1, 4]/9.0_dp, &
         [3, 3])
    real(dp), parameter :: tr(3) = [5.0_dp, -3.0_dp, 2.0_dp]
    real(dp), parameter :: sc(4) = [1.0e-6_dp, 1.0_dp, 10.0_dp, 1.0e6_dp]
    real(dp) :: t(3, 3), ts(3, 3), a(3), b(3), xc(3), y(3), n(3), d, e
    integer :: i

    t = tri(vt)
    n = tri_normal(t)
    a = (2*t(:, 1) + t(:, 2) + t(:, 3))/4 + 0.1_dp*n
    b = a + 0.3_dp*(t(:, 3) - t(:, 2))
    e = 0
    do i = 1, 4
      ts = sc(i)*(matmul(rot, t) + spread(tr, 2, 3))
      call seg_tri_at(sc(i)*(matmul(rot, a) + tr), sc(i)*(matmul(rot, b) + tr), ts, &
           xc, d)
      y = sc(i)*(matmul(rot, a - 0.1_dp*n) + tr)
      e = max(e, norm2(xc - y)/(sc(i)*tri_diam(t)), abs(d/sc(i) - 0.1_dp))
    end do
    call check(e.le.1.0e-12_dp, 'segment parallel to the triangle: closest point '// &
         'below the first end at every scale')

! Finished
    return
  end subroutine parallel_tie


!=========================================================================================
! The pair near_edge_<c> (cases 0, 1, 3, 4 of a random search for the worst near pairs):
! a thin triangle, diam^2/2A 150 to 2.7e5, within 0.25 diam of an edge of its partner at
! k d 7.2, order 1: A, B, C and D of the default orders within 1e-6 of order 32.

  subroutine near_edge(c, label)
    implicit none

! Parameters
    integer, value :: c
    character(len=1), intent(in) :: label

! Local variables
    real(dp), parameter :: g(19, 4) = reshape([-0.10399058992591187_dp, &
         -0.36640895080078195_dp, 0.0436028807338496_dp, 0.5579816360671477_dp, &
         0.3479248602490237_dp, -0.18337724704136826_dp, 0.2269927276815264_dp, &
         -0.009239718846677718_dp, -0.069888014164402_dp, 1.1673412910384038_dp, &
         0.10331485061945067_dp, -0.17867102009215177_dp, 0.7910033525894902_dp, &
         0.5408392022482839_dp, 0.25798024977766454_dp, 0.7940199654162143_dp, &
         0.3074019763853365_dp, -0.7143869450764527_dp, 7.2_dp, -0.40256931151308417_dp, &
         -0.10621239109927136_dp, 0.326913148007466_dp, 0.4645029063826913_dp, &
         0.3824196885698309_dp, 0.2298334916857166_dp, 0.030922097797245807_dp, &
         0.13816374157857245_dp, 0.2782765485636988_dp, -0.873310286596202_dp, &
         0.44598712415183783_dp, -0.1291210802241804_dp, -0.6462679972938971_dp, &
         -0.3904804694971211_dp, 0.36965117606468795_dp, -0.6291436386939188_dp, &
         0.48344478889036524_dp, 0.21046786584592214_dp, 7.2_dp, 0.21090855591943308_dp, &
         0.5794574740494314_dp, 0.054895438126961675_dp, 0.15807539872255133_dp, &
         -0.20481658284459003_dp, 0.6730563081143807_dp, 0.1562512107423826_dp, &
         -0.20858916481890652_dp, 0.6681140415805291_dp, -0.6002563657167421_dp, &
         0.16630155963318424_dp, -0.5765873999357752_dp, -0.6258945001823178_dp, &
         0.1140306512716984_dp, -0.1769322616764536_dp, 0.13689414688751766_dp, &
         0.596708064036334_dp, -0.055665752531159685_dp, 7.199848855033355_dp, &
         0.29173479737683555_dp, 0.2455258871315517_dp, 0.15752957868688783_dp, &
         0.1014832882212845_dp, -0.49496830910776407_dp, 0.8021013036329367_dp, &
         0.09746294385508833_dp, -0.4945427804217047_dp, 0.8014035146309895_dp, &
         0.08941353645124284_dp, -0.7476688172798808_dp, 1.0991673270674058_dp, &
         -0.10958723055461139_dp, -0.3133224755528595_dp, 0.22067888083749948_dp, &
         -0.10685913173429429_dp, -0.31037551122399376_dp, 0.22151794641758232_dp, &
         7.199939408614149_dp], [19, 4])
    complex(dp) :: x(10, 10, 8), y(10, 10, 8)
    integer :: st, st2

    call moments(g(1:9, c), g(10:18, c), 1, cmplx(g(19, c), 0.0_dp, dp), 15, 0, x, st)
    call moments(g(1:9, c), g(10:18, c), 1, cmplx(g(19, c), 0.0_dp, dp), 15, 32, y, st2)
    call check(st.eq.0 .and. st2.eq.0 .and. rel([x(1:3, 1:3, :)], [y(1:3, 1:3, :)]).le. &
         bound, 'thin triangle by an edge, case '//label//': default orders '// &
         'within 1e-6 of order 32')

! Finished
    return
  end subroutine near_edge


!=========================================================================================
! The classified pair (u, v) at |k| = 2.4.

  function pair_of(u, v) result(pc)
    implicit none

! Parameters
    real(dp), intent(in) :: u(9), v(9)
    type(pm_pair) :: pc

! Local variables
    real(dp) :: q(3, 3), p(3, 3)
    integer :: st

    q = tri(u)
    p = tri(v)
    call pm_classify(q, p, max(tri_diam(q), tri_diam(p)), 2.4_dp, pm_opts(), &
         sum(q, 2), sum(p, 2), tri_radius(q), tri_radius(p), pc, st, 1, .false.)

! Finished
    return
  end function pair_of


!=========================================================================================
! The kind and shared vertices of the pair (u, v).

  integer function kind_of(u, v)
    implicit none

! Parameters
    real(dp), intent(in) :: u(9), v(9)

! Local variables
    type(pm_pair) :: pc

    pc = pair_of(u, v)
    kind_of = pc%kind

! Finished
    return
  end function kind_of


!=========================================================================================
! The number of vertices the pair (u, v) shares.

  integer function nshared(u, v)
    implicit none

! Parameters
    real(dp), intent(in) :: u(9), v(9)

! Local variables
    type(pm_pair) :: pc

    pc = pair_of(u, v)
    nshared = pc%nsh

! Finished
    return
  end function nshared



!=========================================================================================
! The relative difference of A (3 x 3) of x from that of y.

  pure real(dp) function adif(x, y)
    implicit none

! Parameters
    complex(dp), intent(in) :: x(10, 10, 8), y(10, 10, 8)

    adif = rel([x(1:3, 1:3, 1)], [y(1:3, 1:3, 1)])

! Finished
    return
  end function adif


!=========================================================================================
! The relative difference of A (3 x 3) of x from the transpose of that of y.

  pure real(dp) function swapdif(x, y)
    implicit none

! Parameters
    complex(dp), intent(in) :: x(10, 10, 8), y(10, 10, 8)

    swapdif = rel([x(1:3, 1:3, 1)], [transpose(y(1:3, 1:3, 1))])

! Finished
    return
  end function swapdif


!=========================================================================================
! Closed forms on the 3-4-5 triangle a in the plane z = 0: diameter and radius for each
! first vertex, distance to a triangle with one vertex over the face or below it, closest
! point of a to a segment (over an edge, over the face, beside a vertex).

  subroutine distances()
    implicit none

! Local variables
    real(dp), parameter :: a(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 3.0_dp, 0.0_dp, &
         0.0_dp, 0.0_dp, 4.0_dp, 0.0_dp], [3, 3])
    real(dp), parameter :: b(3, 3) = reshape([0.7_dp, 0.8_dp, 0.3_dp, 0.9_dp, 1.1_dp, &
         2.0_dp, 1.6_dp, 0.7_dp, 1.9_dp], [3, 3])
! Segment ends, closest point, distance.
    real(dp), parameter :: s(10, 4) = reshape([ &
         1.0_dp, -2.0_dp, -1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         sqrt(1.8_dp), &
         -1.0_dp, 0.5_dp, -1.0_dp, -1.0_dp, 1.5_dp, 1.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         1.0_dp, &
         2.0_dp, 5.0_dp, 3.0_dp, 0.5_dp, 0.6_dp, 0.2_dp, 0.5_dp, 0.6_dp, 0.0_dp, 0.2_dp, &
         4.0_dp, -1.0_dp, 0.0_dp, 5.0_dp, 0.0_dp, 0.0_dp, 3.0_dp, 0.0_dp, 0.0_dp, &
         sqrt(2.0_dp)], [10, 4])
    real(dp), parameter :: flip(3) = [1.0_dp, 1.0_dp, -1.0_dp]
    real(dp) :: q(3, 3), c(3, 3), xc(3), d, e, ed
    integer :: i, j, n

    e = 0
    ed = 0
    do i = 0, 2
      q = cshift(a, i, 2)
      e = max(e, abs(tri_diam(q) - 5), abs(tri_radius(q) - sqrt(73.0_dp)/3))
      do j = 0, 2
        c = cshift(b, j, 2)
        ed = max(ed, abs(tri_dist(q, c) - 0.3_dp), abs(tri_dist(c, q) - 0.3_dp))
        c = c*spread(flip, 2, 3)
        ed = max(ed, abs(tri_dist(q, c) - 0.3_dp), abs(tri_dist(c, q) - 0.3_dp))
      end do
    end do
    call check(e.le.1.0e-14_dp, 'diameter and radius of a 3-4-5 triangle')
    call check(ed.le.1.0e-14_dp, 'distance of a triangle with a vertex over the face')
    do n = 1, size(s, 2)
      e = 0
      do i = 0, 2
        q = cshift(a, i, 2)
        call seg_tri_at(s(1:3, n), s(4:6, n), q, xc, d)
        e = max(e, abs(d - s(10, n)), maxval(abs(xc - s(7:9, n))))
        call seg_tri_at(s(4:6, n), s(1:3, n), q, xc, d)
        e = max(e, abs(d - s(10, n)), maxval(abs(xc - s(7:9, n))))
      end do
      call check(e.le.1.0e-14_dp, 'closest point of a triangle to segment '// &
           achar(48 + n))
    end do

! Finished
    return
  end subroutine distances

end program test_geometry
