! Closed forms and identities: at k = 0, Gauss's law and Green's representation of
! harmonic polynomials on the closed octahedron |x|_1 = 1 through the point potentials and
! the pair moments, the self pair against the closed forms of Arcioni, Bressan and
! Perregrini and the plane-wave moments against the integrals of the shapes; the identity
! terms of the self pair, independent of k, against the RWG Gram matrix at k = 2.4 and
! 1 - i, its K blocks zero; the plane-wave moments at k > 0 against a product rule.  Each
! at the default orders within 1e-6 and at order 32 within 1e-9.  Runs the checks named on
! the command line.

program test_identity
! Constants
    use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: cross3, tri_normal
  use pm_moments, only: pm_mom_point, pm_mom_pw
  use pm_quadrature, only: pm_gauss_1d
  use test_common, only: check, check_lt, vt, nodes, tri, blocks, moments, opts, area, &
       run_checks

  implicit none

! Constant definitions
! The gradient of the harmonic u = c.x of order 1.
  real(dp), parameter :: cu(3) = [0.3_dp, -0.7_dp, 0.5_dp]
! Orders and their bounds: the default table and order 32.
  integer, parameter :: ords(2) = [0, 32]
  real(dp), parameter :: bounds(2) = [1.0e-6_dp, 1.0e-9_dp]

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

! Local variables
    integer :: p

    select case (name)
    case ('gauss')
      do p = 1, 3
        call gauss_points(p)
        call gauss_pairs(p)
      end do
    case ('arcioni_self')
      call arcioni_self()
    case ('gram_self')
      call gram_self()
    case ('pw_static')
      call pw_static()
    case ('pw_gauss')
      call pw_gauss()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! At points inside and outside the octahedron, 1e-3 from a face on either side and near an
! edge, the potentials of order p summed over its faces: sum S' = -1 inside and 0 outside,
! sum (n.grad u) S - u S' = u inside and 0 outside for a harmonic u of degree p, within
! the bound of the sum of the magnitudes of the terms.

  subroutine gauss_points(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    real(dp), parameter :: x(3, 5) = reshape([0.1_dp, 0.2_dp, -0.15_dp, 1.5_dp, 0.3_dp, &
         0.2_dp, 0.3_dp, 0.3_dp, 0.399_dp, 0.3_dp, 0.3_dp, 0.401_dp, 0.499_dp, 0.499_dp, &
         0.0_dp], [3, 5])
    complex(dp) :: s(10, 1), sp(10, 1), gs(3, 10, 1), g(2)
    real(dp) :: f(9, 8), y(3, 10), h(4), sc(2), e
    integer :: i, j, l, m, st, io
    logical :: ok

    m = (p + 1)*(p + 2)/2
    f = octahedron()
    do io = 1, 2
      ok = .true.
      e = 0
      do i = 1, 5
        g = 0
        sc = 0
        do l = 1, 8
          sp = 1
          call pm_mom_point(tri(f(:, l)), p, (0.0_dp, 0.0_dp), x(:, i:i), &
               opts(ords(io)), s, sp, gs, st)
          ok = ok .and. st.eq.0
          y(:, 1:m) = nodes(f(:, l), p)
          do j = 1, m
            h = harmonic(p, y(:, j))
            h(2) = dot_product(tri_normal(tri(f(:, l))), h(2:4))
            g = g + [sp(j, 1), h(2)*s(j, 1) - h(1)*sp(j, 1)]
            sc = sc + [abs(sp(j, 1)), abs(h(2)*s(j, 1)) + abs(h(1)*sp(j, 1))]
          end do
        end do
        h = harmonic(p, x(:, i))
        e = max(e, maxval(abs(g - merge([-1.0_dp, h(1)], [0.0_dp, 0.0_dp], &
             sum(abs(x(:, i))).lt.1))/sc))
      end do
      call check_lt(e, bounds(io), 'octahedron, order '//achar(48 + p)// &
           ': sum of S'' and the representation of a harmonic u inside and outside, '// &
           'order '//trim(merge('default', '32     ', io.eq.1)), also=ok)
    end do

! Finished
    return
  end subroutine gauss_points


!=========================================================================================
! Over each face T of the octahedron and node i of order p, the pair moments summed over
! the faces T': sum C_ij = -1/2 int N_i, and at order 1 sum (n'.c) A_ij - (c.p'_j) C_ij =
! 1/2 int N_i c.x, within the bound of the sum of the magnitudes of the terms.

  subroutine gauss_pairs(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    complex(dp) :: a(10, 10), c(10, 10), x(10, 10, 8), g(10, 2)
    real(dp) :: f(9, 8), y(3, 3), sc(10, 2), e
    integer :: l, u, m, st, io
    logical :: ok

    m = (p + 1)*(p + 2)/2
    f = octahedron()
    do io = 1, 2
      ok = .true.
      e = 0
      do l = 1, 8
        g = 0
        sc = 0
        do u = 1, 8
          x = 1
          call moments(f(:, l), f(:, u), p, (0.0_dp, 0.0_dp), 5, ords(io), x, st)
          a = x(:, :, 1)
          c = x(:, :, 5)
          ok = ok .and. st.eq.0
          g(1:m, 1) = g(1:m, 1) + sum(c(1:m, 1:m), 2)
          sc(1:m, 1) = sc(1:m, 1) + sum(abs(c(1:m, 1:m)), 2)
          if (p.gt.1) cycle
          y = tri(f(:, u))
          g(1:3, 2) = g(1:3, 2) + dot_product(tri_normal(y), cu)*sum(a(1:3, 1:3), 2) - &
               matmul(c(1:3, 1:3), matmul(cu, y))
          sc(1:3, 2) = sc(1:3, 2) + abs(dot_product(tri_normal(y), cu))* &
               sum(abs(a(1:3, 1:3)), 2) + matmul(abs(c(1:3, 1:3)), abs(matmul(cu, y)))
        end do
        y = tri(f(:, l))
        e = max(e, maxval(abs(g(1:m, 1) + area(f(:, l))/2*shape_integrals(p))/sc(1:m, 1)))
        if (p.eq.1) e = max(e, maxval(abs(g(1:3, 2) - area(f(:, l))/24* &
             (sum(matmul(cu, y)) + matmul(cu, y)))/sc(1:3, 2)))
      end do
      call check_lt(e, bounds(io), 'octahedron, order '//achar(48 + p)// &
           ': the double-layer moments of each face over the closed surface, order '// &
           trim(merge('default', '32     ', io.eq.1)), also=ok)
    end do

! Finished
    return
  end subroutine gauss_pairs


!=========================================================================================
! The static self pair at order 1 of an equilateral, a right, an obtuse, a thin triangle
! and vt: 4 pi sum A = int int 1/R and 4 pi sum (p_a - p_i).(p_b - p_j) A_ab =
! int int (x - p_i).(y - p_j)/R in closed form, within the bound.

  subroutine arcioni_self()
    implicit none

! Local variables
    real(dp), parameter :: w(9, 4) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.5_dp, 0.8660254037844386_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
         0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, -0.5_dp, 0.8660254037844386_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
         0.0_dp, 0.0_dp, 0.4_dp, 0.05_dp, 0.0_dp], [9, 4])
    complex(dp) :: a(10, 10, 8)
    real(dp) :: v(9), q(3, 3), r(10), z(10), e
    integer :: l, i, j, st, io
    logical :: ok

    do io = 1, 2
      ok = .true.
      e = 0
      do l = 1, 5
        v = vt
        if (l.le.4) v = w(:, l)
        a = 1
        call moments(v, v, 1, (0.0_dp, 0.0_dp), 1, ords(io), a, st)
        ok = ok .and. st.eq.0
        q = tri(v)
        z(1) = pi4*sum(real(a(1:3, 1:3, 1)))
        do j = 1, 3
          do i = 1, 3
            z(1 + i + 3*(j - 1)) = pi4*sum(matmul(transpose(q - spread(q(:, i), 2, 3)), &
                 q - spread(q(:, j), 2, 3))*real(a(1:3, 1:3, 1)))
          end do
        end do
        r = arcioni(v)
        e = max(e, abs(z(1) - r(1))/r(1), maxval(abs(z(2:) - r(2:)))/maxval(abs(r(2:))))
      end do
      call check_lt(e, bounds(io), 'static self pairs against the closed forms of '// &
           'Arcioni, Bressan and Perregrini, order '// &
           trim(merge('default', '32     ', io.eq.1)), also=ok)
    end do

! Finished
    return
  end subroutine arcioni_self


!=========================================================================================
! The self pair of vt and the pair with the source vertices 2 and 3 swapped (its normal
! and RWG functions reversed), RWG on both sides, at k = 2.4 and 1 - i: i4 of nK is the
! Gram matrix <f_a, f_b> and i4 of K is int f_a.(n x f_b), each with the sign and order of
! the source vertices, and the K and nK blocks vanish, to rounding (the identity terms are
! closed forms).

  subroutine gram_self()
    implicit none

! Local variables
    complex(dp), parameter :: kc(2) = [(2.4_dp, 0.0_dp), (1.0_dp, -1.0_dp)]
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2), q(3, 3), ce(3), n(3), l(3), gm(3, 3, 2), ar, sg, e
    integer :: ia, ib, ik, is, perm(3), st
    logical :: ok

    q = tri(vt)
    ce = sum(q, 2)/3
    n = tri_normal(q)
    ar = area(vt)
    l = norm2(q(:, [3, 1, 2]) - q(:, [2, 3, 1]), dim=1)
    do ib = 1, 3
      do ia = 1, 3
        gm(ia, ib, :) = l(ia)*l(ib)/(4*ar)*[dot_product(ce - q(:, ia), &
             ce - q(:, ib)) + sum((q - spread(ce, 2, 3))**2)/12, &
             dot_product(n, cross3(q(:, ib) - ce, q(:, ia) - ce))]
      end do
    end do
    ok = .true.
    e = 0
    do is = 1, 2
      perm = merge([1, 2, 3], [1, 3, 2], is.eq.1)
      sg = merge(1.0_dp, -1.0_dp, is.eq.1)
      do ik = 1, 2
        z = 1
        r = 2
        st = blocks(vt, reshape(q(:, perm), [9]), kc(ik), 1, 1, 12, 0, z, r)
        ok = ok .and. st.eq.0
        e = max(e, maxval(abs(r(:, :, 2) - sg*gm(:, perm, 1))), &
             maxval(abs(r(:, :, 1) - sg*gm(:, perm, 2))), maxval(abs(z(:, :, 3:4))))
      end do
    end do
    call check_lt(e, 1.0e-12_dp*maxval(abs(gm(:, :, 1))), &
         'self pair: identity terms the RWG Gram matrix, K and nK zero', also=ok)

! Finished
    return
  end subroutine gram_self


!=========================================================================================
! The plane-wave moments of vt at k = 0 for two directions, orders 1 to 3: the integrals
! of the shapes, |T|/3 at order 1, 0 and |T|/3 at order 2, |T|/30, 3|T|/40 and 9|T|/20 at
! order 3, within the bound.

  subroutine pw_static()
    implicit none

! Local variables
    complex(dp) :: pw(10, 2)
    real(dp) :: q(3, 3), u(3, 2), e
    integer :: p, m, st, io
    logical :: ok

    q = tri(vt)
    u = reshape([0.36_dp, 0.48_dp, 0.8_dp, 0.6_dp, 0.0_dp, -0.8_dp], [3, 2])
    do io = 1, 2
      ok = .true.
      e = 0
      do p = 1, 3
        m = (p + 1)*(p + 2)/2
        pw = 1
        call pm_mom_pw(q, p, (0.0_dp, 0.0_dp), u, opts(ords(io)), pw, st)
        ok = ok .and. st.eq.0
        e = max(e, maxval(abs(pw(1:m, :) - spread(area(vt)*shape_integrals(p), 2, 2))))
      end do
      call check_lt(e, bounds(io)*area(vt), 'plane-wave moments at k = 0: the '// &
           'integrals of the shapes of orders 1 to 3, order '// &
           trim(merge('default', '32     ', io.eq.1)), also=ok)
    end do

! Finished
    return
  end subroutine pw_static


!=========================================================================================
! The plane-wave moments of vt for two directions, orders 1 to 3, k = 0.5, 3 and 6 - i,
! against a 24 x 24 collapsed Gauss rule of the Lagrange shapes, within the bound.

  subroutine pw_gauss()
    implicit none

! Local variables
    integer, parameter :: ng = 24
    complex(dp), parameter :: kp(3) = [(0.5_dp, 0.0_dp), (3.0_dp, 0.0_dp), &
         (6.0_dp, -1.0_dp)]
    complex(dp) :: pw(10, 2), w(10, 2)
    real(dp) :: g(ng), gw(ng), q(3, 3), u(3, 2), b(3), e
    integer :: p, m, st, sg, io, ik, i, j
    logical :: ok

    q = tri(vt)
    u = reshape([0.36_dp, 0.48_dp, 0.8_dp, 0.6_dp, 0.0_dp, -0.8_dp], [3, 2])
    call pm_gauss_1d(ng, g, gw, sg)
    do io = 1, 2
      ok = sg.eq.0
      e = 0
      do p = 1, 3
        m = (p + 1)*(p + 2)/2
        do ik = 1, 3
          w = 0
          do i = 1, ng
            do j = 1, ng
              b = [1 - g(i), g(i)*(1 - g(j)), g(i)*g(j)]
              w(1:m, :) = w(1:m, :) + 2*area(vt)*gw(i)*gw(j)*g(i)* &
                   spread(shapes(p, b), 2, 2)*spread(exp((0.0_dp, 1.0_dp)*kp(ik)* &
                   matmul(matmul(q, b), u)), 1, m)
            end do
          end do
          call pm_mom_pw(q, p, kp(ik), u, opts(ords(io)), pw, st)
          ok = ok .and. st.eq.0
          e = max(e, maxval(abs(pw(1:m, :) - w(1:m, :)))/maxval(abs(w(1:m, :))))
        end do
      end do
      call check_lt(e, bounds(io), 'plane-wave moments of orders 1 to 3 against a '// &
           'product rule, order '//trim(merge('default', '32     ', io.eq.1)), also=ok)
    end do

! Finished
    return
  end subroutine pw_gauss


!=========================================================================================
! Lagrange shapes of order p at the barycentric point b, in the order of nodes.

  pure function shapes(p, b) result(f)
    implicit none

! Parameters
    integer, value :: p
    real(dp), intent(in) :: b(3)
    real(dp) :: f((p + 1)*(p + 2)/2)

! Local variables
    integer :: l, i, j

    if (p.eq.1) f = b
    if (p.eq.2) f(1:3) = b*(2*b - 1)
    if (p.eq.3) then
      f(1:3) = b*(3*b - 1)*(3*b - 2)/2
      f(10) = 27*product(b)
    end if
    do l = 1, 3
      i = mod(l, 3) + 1
      j = mod(l + 1, 3) + 1
      if (p.eq.2) f(3 + l) = 4*b(i)*b(j)
      if (p.eq.3) f(2*l + 2:2*l + 3) = 4.5_dp*b(i)*b(j)*[3*b(i) - 1, 3*b(j) - 1]
    end do

! Finished
    return
  end function shapes


!=========================================================================================
! The faces of the octahedron |x|_1 = 1, three vertices each, anticlockwise seen from
! outside.

  pure function octahedron() result(f)
    implicit none

! Parameters
    real(dp) :: f(9, 8)

! Local variables
    real(dp) :: s(3)
    integer :: i

    do i = 1, 8
      s = 1 - 2*[mod(i - 1, 2), mod((i - 1)/2, 2), (i - 1)/4]
      f(:, i) = [s(1), 0.0_dp, 0.0_dp, 0.0_dp, s(2), 0.0_dp, 0.0_dp, 0.0_dp, s(3)]
      if (product(s).lt.0) f(:, i) = [f(1:3, i), f(7:9, i), f(4:6, i)]
    end do

! Finished
    return
  end function octahedron


!=========================================================================================
! u and grad u of a harmonic polynomial of degree p at x: c.x, x^2 - y^2 + 2yz and
! x^3 - 3xy^2 + z.

  pure function harmonic(p, x) result(h)
    implicit none

! Parameters
    integer, value :: p
    real(dp), intent(in) :: x(3)
    real(dp) :: h(4)

    if (p.eq.1) then
      h = [dot_product(cu, x), cu]
    else if (p.eq.2) then
      h = [x(1)**2 - x(2)**2 + 2*x(2)*x(3), 2*x(1), 2*(x(3) - x(2)), 2*x(2)]
    else
      h = [x(1)**3 - 3*x(1)*x(2)**2 + x(3), 3*(x(1)**2 - x(2)**2), -6*x(1)*x(2), 1.0_dp]
    end if

! Finished
    return
  end function harmonic


!=========================================================================================
! The integrals of the shapes of order p over a triangle of unit area.

  pure function shape_integrals(p) result(w)
    implicit none

! Parameters
    integer, value :: p
    real(dp) :: w((p + 1)*(p + 2)/2)

    if (p.eq.1) w = 1/3.0_dp
    if (p.eq.2) w = [0, 0, 0, 1, 1, 1]/3.0_dp
    if (p.eq.3) w = [4, 4, 4, 9, 9, 9, 9, 9, 9, 54]/120.0_dp

! Finished
    return
  end function shape_integrals


!=========================================================================================
! The closed forms of Arcioni, Bressan and Perregrini for the triangle v: int int 1/R,
! then int int (x - p_i).(y - p_j)/R by columns, from the edge lengths a, b, c (a opposite
! the vertex m of the pair) and the area.

  pure function arcioni(v) result(r)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp) :: r(10)

! Local variables
    real(dp) :: q(3, 3), l(3), lg(3), s2, a, b, c, la, lb, lc
    integer :: i, j, m, ib, ic

    q = reshape(v, [3, 3])
    l = norm2(q(:, [3, 1, 2]) - q(:, [2, 3, 1]), dim=1)
    s2 = area(v)**2
    lg = log(1 - 2*l/sum(l))
    r(1) = -4*s2/3*sum(lg/l)
    do j = 1, 3
      do i = 1, 3
        m = merge(i, 6 - i - j, i.eq.j)
        ib = merge(2, 1, m.eq.1)
        ic = merge(2, 3, m.eq.3)
        a = l(m)
        b = l(ib)
        c = l(ic)
        la = lg(m)
        lb = lg(ib)
        lc = lg(ic)
        if (i.eq.j) then
          r(1 + i + 3*(j - 1)) = s2/30*((10 + 3*(c*c - a*a)/(b*b) - &
               3*(a*a - b*b)/(c*c))*a &
               - (5 - 3*(a*a - b*b)/(c*c) - 2*(b*b - c*c)/(a*a))*b &
               - (5 + 3*(c*c - a*a)/(b*b) + 2*(b*b - c*c)/(a*a))*c &
               + (a*a - 3*b*b - 3*c*c - 8*s2/(a*a))*2/a*la &
               + (a*a - 2*b*b - 4*c*c + 6*s2/(b*b))*4/b*lb &
               + (a*a - 4*b*b - 2*c*c + 6*s2/(c*c))*4/c*lc)
        else
          r(1 + i + 3*(j - 1)) = s2/60*((-10 + (c*c - a*a)/(b*b) - (a*a - b*b)/(c*c))*a &
               + (5 + (a*a - b*b)/(c*c) - 6*(b*b - c*c)/(a*a))*b &
               + (5 - (c*c - a*a)/(b*b) + 6*(b*b - c*c)/(a*a))*c &
               + (2*a*a - b*b - c*c + 4*s2/(a*a))*12/a*la &
               + (9*a*a - 3*b*b - c*c + 4*s2/(b*b))*2/b*lb &
               + (9*a*a - b*b - 3*c*c + 4*s2/(c*c))*2/c*lc)
        end if
      end do
    end do

! Finished
    return
  end function arcioni

end program test_identity
