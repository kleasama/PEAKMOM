! Point potentials: lossy decay far away, the principal value on the surface, grad S on
! the surface against edge integrals, a point on an edge that two triangles share, the
! default order against order 32, |k| r above 1e8.  Runs the checks named on the command
! line.

program test_points
! Constants
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: cross3
  use pm_quadrature, only: pm_gauss_1d
  use pm_moments, only: pm_opts, pm_mom_point, pm_mom_pw
  use test_common, only: vt, unit, check, rel, tri, run_checks

  implicit none

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    real(dp) :: x(3, 1), y(3, 5), e
    complex(dp) :: s1(10, 1), sp1(10, 1), gs1(3, 10, 1)
    complex(dp) :: s2(10, 5), sp2(10, 5), gs2(3, 10, 5)
    complex(dp) :: s3(10, 5), sp3(10, 5), gs3(3, 10, 5)
    complex(dp), parameter :: k = (2.0_dp, -0.4_dp)
    complex(dp) :: g(3)
    real(dp), parameter :: q(3, 4) = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, 0.8_dp, &
         0.4_dp, -1.0_dp, 0.2_dp, 0.1_dp, -0.2_dp, -1.0_dp, -0.5_dp], [3, 4])
    integer, parameter :: cuts(3, 4) = reshape([1, 2, 3, 1, 3, 4, 1, 2, 4, 2, &
         3, 4], [3, 4])
    integer :: st, st2, p, m, i

    select case (name)
    case ('lossy_far_vanish')
      x(:, 1) = [1.0_dp/3, 1.0_dp/3, 720.0_dp]
      s1 = 1
      call pm_mom_point(tri(unit), 1, (1.0_dp, 1.0_dp), x, pm_opts(), s1, sp1, gs1, st)
      call check(st.eq.0 .and. maxval(abs(s1(1:3, 1))).le.1.0e-300_dp, &
           'lossy potentials far away vanish instead of overflowing')
    case ('centroid_principal_value')
      ! The centroid of a tilted triangle of 1e-6 at a 3 m offset is on it to the rounding
      ! of its own coordinates: the principal value (S' = 0), not a one-sided limit of
      ! random sign.
      x(:, 1) = (vt(1:3) + vt(4:6) + vt(7:9))/3*1.0e-6_dp + 3.0_dp
      sp1 = 1
      call pm_mom_point(tri(1.0e-6_dp*vt + 3.0_dp), 1, (1.0e6_dp, 0.0_dp), x, &
           pm_opts(), s1, sp1, gs1, st)
      call check(st.eq.0 .and. maxval(abs(sp1(1:3, 1))).le.0 .and. &
           all(abs(gs1(:, 1:3, 1)).lt.huge(1.0_dp)), &
           'centroid of a 1e-6 triangle at a 3 m offset: principal value')
    case ('default_vs_order32')
      ! Points 2e-3 to 3 from the triangle, orders 1 to 3, k = 2 - 0.4i: the default order
      ! within 1e-6 of order 32 for S, S' and grad S.
      y = reshape([0.3_dp, 0.2_dp, 0.002_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.5_dp, -0.4_dp, &
           0.05_dp, 1.5_dp, 0.3_dp, 0.2_dp, 2.3559_dp, -2.4087_dp, 0.6742_dp], [3, 5])
      e = 0
      st = 0
      do p = 1, 3
        call pm_mom_point(tri(vt), p, k, y, pm_opts(), s2, sp2, gs2, st2)
        st = st + st2
        call pm_mom_point(tri(vt), p, k, y, pm_opts(32), s3, sp3, gs3, st2)
        st = st + st2
        m = (p + 1)*(p + 2)/2
        e = max(e, rel([s2(1:m, :)], [s3(1:m, :)]), rel([sp2(1:m, :)], [sp3(1:m, :)]), &
             rel([gs2(:, 1:m, :)], [gs3(:, 1:m, :)]))
      end do
      call check(st.eq.0 .and. e.gt.0 .and. e.le.1.0e-6_dp, &
           'default order against order 32: S, S'' and grad S within 1e-6')
    case ('inner_edge')
      ! Unit density on the plane quadrilateral q(1:4), x on its diagonal q1 q3: grad S
      ! does not depend on the diagonal that cuts q into two triangles.
      x(:, 1) = 0.6_dp*q(:, 1) + 0.4_dp*q(:, 3)
      g = 0
      st = 0
      do i = 1, 4
        call pm_mom_point(q(:, cuts(:, i)), 1, k, x, pm_opts(), s1, sp1, gs1, st2)
        st = st + st2
        g = g + merge(1, -1, i.le.2)*sum(gs1(:, 1:3, 1), 2)
      end do
      call check(st.eq.0 .and. maxval(abs(g)).le.1.0e-10_dp, &
           'grad S on an inner edge does not depend on the cut of the quadrilateral')
    case ('on_face')
      call on_face((1.5_dp, 0.0_dp), 'k = 1.5')
      call on_face(k, 'k = 2 - 0.4i')
    case ('large_phase')
      call large_phase()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The shapes add to 1: at a point on the triangle unit, sum grad S_j = -(integral of
! g nu ds over the edges), nu the outward normal in the plane.  Three points, orders 1 to
! 3, edges by 60 Gauss points.

  subroutine on_face(k, what)
    implicit none

! Parameters
    complex(dp), value :: k
    character(len=*), intent(in) :: what

! Local variables
    integer, parameter :: ng = 60
    real(dp), parameter :: xf(3, 3) = reshape([1/3.0_dp, 1/3.0_dp, 0.0_dp, 0.5_dp, &
         0.1_dp, 0.0_dp, 0.2_dp, 0.3_dp, 0.0_dp], [3, 3])
    complex(dp) :: s(10, 3), sp(10, 3), gs(3, 10, 3), w(3, 3)
    real(dp) :: g(ng), gw(ng), q(3, 3), t(3), r, e
    integer :: st, sg, p, m, ip, l, i

    q = tri(unit)
    call pm_gauss_1d(ng, g, gw, sg)
    w = 0
    do ip = 1, 3
      do l = 1, 3
        t = q(:, mod(l, 3) + 1) - q(:, l)
        do i = 1, ng
          r = norm2(q(:, l) + g(i)*t - xf(:, ip))
          w(:, ip) = w(:, ip) - gw(i)*exp((0.0_dp, 1.0_dp)*k*r)/(pi4*r)* &
               cross3(t, [0.0_dp, 0.0_dp, 1.0_dp])
        end do
      end do
    end do
    do p = 1, 3
      m = (p + 1)*(p + 2)/2
      call pm_mom_point(q, p, k, xf, pm_opts(), s, sp, gs, st)
      e = maxval(abs(sum(gs(:, 1:m, :), 2) - w))/maxval(abs(w))
      call check(st + sg.eq.0 .and. e.le.1.0e-7_dp, 'grad S on the triangle, order '// &
           achar(48 + p)//', '//what//': edge integrals')
    end do

! Finished
    return
  end subroutine on_face


!=========================================================================================
! At x = R d, R = 3e8, k = 1: S = exp(ikR)/(4 pi R) P(-d), P the plane-wave moments, and
! grad S = ik d S; the next term is 1/R smaller, the rounding of the phase is 6e-8.

  subroutine large_phase()
    implicit none

! Local variables
    real(dp), parameter :: d(3) = [0.0_dp, 0.6_dp, 0.8_dp], r = 3.0e8_dp
    complex(dp) :: s(10, 1), sp(10, 1), gs(3, 10, 1), pw(10, 1), f(3)
    integer :: st, st2

    call pm_mom_point(tri(vt), 1, (1.0_dp, 0.0_dp), reshape(r*d, [3, 1]), pm_opts(), s, &
         sp, gs, st)
    call pm_mom_pw(tri(vt), 1, (1.0_dp, 0.0_dp), reshape(-d, [3, 1]), pm_opts(), pw, st2)
    f = cmplx(cos(r), sin(r), dp)/(pi4*r)*pw(1:3, 1)
    call check(st + st2.eq.0 .and. rel(s(1:3, 1), f).le.1.0e-6_dp .and. &
         rel(gs(2, 1:3, 1), (0.0_dp, 0.6_dp)*f).le.1.0e-6_dp .and. &
         rel(gs(3, 1:3, 1), (0.0_dp, 0.8_dp)*f).le.1.0e-6_dp, &
         'k r = 3e8: S and grad S equal the far field of the plane-wave moments')

! Finished
    return
  end subroutine large_phase

end program test_points
