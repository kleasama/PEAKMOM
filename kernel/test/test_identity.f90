! Closed forms and identities: at k = 0, Gauss's law and Green's representation of
! harmonic polynomials on the closed octahedron |x|_1 = 1 through the point potentials and
! the pair moments, the self pair against the closed forms of Arcioni, Bressan and
! Perregrini and the plane-wave moments against the integrals of the shapes; the identity
! terms of the self pair, independent of k, against the RWG Gram matrix at k = 2.4 and
! 1 - i, its K blocks zero.  Runs the checks named on the command line, each from the
! default options.

program test_identity
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: cross3, tri_normal
  use pm_api, only: peakmom_opts, peakmom_eval_moments_pair, peakmom_eval_tested_pair, &
       peakmom_eval_point_moments, peakmom_eval_pw_moments
  use test_common, only: vt, check, run_checks

  implicit none

! Constant definitions
! The gradient of the harmonic u = c.x of order 1.
  real(dp), parameter :: cu(3) = [0.3_dp, -0.7_dp, 0.5_dp]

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
    integer :: p

    o%tol = 1.0e-12_dp
    p = ichar(name(len(name):)) - ichar('0')
    select case (name)
    case ('gauss_points_1', 'gauss_points_2', 'gauss_points_3')
      call gauss_points(p, o)
    case ('gauss_pairs_1', 'gauss_pairs_2', 'gauss_pairs_3')
      call gauss_pairs(p, o)
    case ('arcioni_self')
      call arcioni_self(o)
    case ('gram_self')
      call gram_self(o)
    case ('pw_static')
      call pw_static(o)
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
! 10 tol of the sum of the magnitudes of the terms.

  subroutine gauss_points(p, o)
    implicit none

! Parameters
    integer, value :: p
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: x(3, 5) = reshape([0.1_dp, 0.2_dp, -0.15_dp, 1.5_dp, 0.3_dp, &
         0.2_dp, 0.3_dp, 0.3_dp, 0.399_dp, 0.3_dp, 0.3_dp, 0.401_dp, 0.499_dp, 0.499_dp, &
         0.0_dp], [3, 5])
    complex(c_double_complex) :: s(10, 1), sp(10, 1), gs(3, 10, 1), g(2)
    real(dp) :: f(9, 8), y(3, 10), h(4), sc(2), e, est
    integer :: i, j, l, m, st
    logical :: ok

    m = (p + 1)*(p + 2)/2
    f = octahedron()
    ok = .true.
    e = 0
    do i = 1, 5
      g = 0
      sc = 0
      do l = 1, 8
        sp = 1
        st = peakmom_eval_point_moments(f(:, l), 0.0_dp, 0.0_dp, p, 1, x(:, i), o, s, &
             sp, gs, est)
        ok = ok .and. st.eq.0
        y(:, 1:m) = nodes(f(:, l), p)
        do j = 1, m
          h = harmonic(p, y(:, j))
          h(2) = dot_product(tri_normal(reshape(f(:, l), [3, 3])), h(2:4))
          g = g + [sp(j, 1), h(2)*s(j, 1) - h(1)*sp(j, 1)]
          sc = sc + [abs(sp(j, 1)), abs(h(2)*s(j, 1)) + abs(h(1)*sp(j, 1))]
        end do
      end do
      h = harmonic(p, x(:, i))
      e = max(e, maxval(abs(g - merge([-1.0_dp, h(1)], [0.0_dp, 0.0_dp], &
           sum(abs(x(:, i))).lt.1))/sc))
    end do
    call check(ok .and. e.le.10*o%tol, 'octahedron, order '//achar(48 + p)// &
         ': sum of S'' and the representation of a harmonic u inside and outside')

! Finished
    return
  end subroutine gauss_points


!=========================================================================================
! Over each face T of the octahedron and node i of order p, the pair moments summed over
! the faces T': sum C_ij = -1/2 int N_i, and at order 1 sum (n'.c) A_ij - (c.p'_j) C_ij =
! 1/2 int N_i c.x, within 10 tol of the sum of the magnitudes of the terms.

  subroutine gauss_pairs(p, o)
    implicit none

! Parameters
    integer, value :: p
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex), target :: a((p + 1)*(p + 2)/2, (p + 1)*(p + 2)/2)
    complex(c_double_complex), target :: c((p + 1)*(p + 2)/2, (p + 1)*(p + 2)/2)
    complex(dp) :: g(10, 2)
    real(dp) :: f(9, 8), y(3, 3), sc(10, 2), area, e, est
    integer :: l, u, m, st
    logical :: ok

    m = (p + 1)*(p + 2)/2
    f = octahedron()
    ok = .true.
    e = 0
    do l = 1, 8
      area = norm2(cross3(f(4:6, l) - f(1:3, l), f(7:9, l) - f(1:3, l)))/2
      g = 0
      sc = 0
      do u = 1, 8
        a = 1
        c = 2
        st = peakmom_eval_moments_pair(f(:, l), f(:, u), 0.0_dp, 0.0_dp, p, 5, o, &
             c_loc(a), c_null_ptr, c_loc(c), c_null_ptr, est)
        ok = ok .and. st.eq.0
        g(1:m, 1) = g(1:m, 1) + sum(c, 2)
        sc(1:m, 1) = sc(1:m, 1) + sum(abs(c), 2)
        if (p.gt.1) cycle
        y = reshape(f(:, u), [3, 3])
        g(1:3, 2) = g(1:3, 2) + dot_product(tri_normal(y), cu)*sum(a, 2) - &
             matmul(c, matmul(cu, y))
        sc(1:3, 2) = sc(1:3, 2) + abs(dot_product(tri_normal(y), cu))*sum(abs(a), 2) + &
             matmul(abs(c), abs(matmul(cu, y)))
      end do
      y = reshape(f(:, l), [3, 3])
      e = max(e, maxval(abs(g(1:m, 1) + area/2*shape_integrals(p))/sc(1:m, 1)))
      if (p.eq.1) e = max(e, maxval(abs(g(1:3, 2) - area/24*(sum(matmul(cu, y)) + &
           matmul(cu, y)))/sc(1:3, 2)))
    end do
    call check(ok .and. e.le.10*o%tol, 'octahedron, order '//achar(48 + p)// &
         ': the double-layer moments of each face over the closed surface')

! Finished
    return
  end subroutine gauss_pairs


!=========================================================================================
! The static self pair at order 1 of an equilateral, a right, an obtuse, a thin triangle
! and vt: 4 pi sum A = int int 1/R and 4 pi sum (p_a - p_i).(p_b - p_j) A_ab =
! int int (x - p_i).(y - p_j)/R in closed form, within 10 tol.

  subroutine arcioni_self(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: w(9, 4) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.5_dp, 0.8660254037844386_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
         0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, -0.5_dp, 0.8660254037844386_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, &
         0.0_dp, 0.0_dp, 0.4_dp, 0.05_dp, 0.0_dp], [9, 4])
    complex(c_double_complex), target :: a(3, 3)
    real(dp) :: v(9), q(3, 3), r(10), z(10), e, est
    integer :: l, i, j, st
    logical :: ok

    ok = .true.
    e = 0
    do l = 1, 5
      v = vt
      if (l.le.4) v = w(:, l)
      a = 1
      st = peakmom_eval_moments_pair(v, v, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      ok = ok .and. st.eq.0
      q = reshape(v, [3, 3])
      z(1) = pi4*sum(real(a))
      do j = 1, 3
        do i = 1, 3
          z(1 + i + 3*(j - 1)) = pi4*sum(matmul(transpose(q - spread(q(:, i), 2, 3)), &
               q - spread(q(:, j), 2, 3))*real(a))
        end do
      end do
      r = arcioni(v)
      e = max(e, abs(z(1) - r(1))/r(1), maxval(abs(z(2:) - r(2:)))/maxval(abs(r(2:))))
    end do
    call check(ok .and. e.le.10*o%tol, &
         'static self pairs against the closed forms of Arcioni, Bressan and Perregrini')

! Finished
    return
  end subroutine arcioni_self


!=========================================================================================
! The self pair of vt and the pair with the source vertices 2 and 3 swapped (its normal
! and RWG functions reversed), RWG on both sides, at k = 2.4 and 1 - i: i4 of nK is the
! Gram matrix <f_a, f_b> and i4 of K is int f_a.(n x f_b), each with the sign and order of
! the source vertices, and the K and nK blocks vanish, within 10 tol.

  subroutine gram_self(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: kc(2, 2) = reshape([2.4_dp, 0.0_dp, 1.0_dp, -1.0_dp], [2, 2])
    complex(c_double_complex), target :: z(3, 3, 2)
    real(c_double), target :: r(3, 3, 2)
    real(dp) :: q(3, 3), ce(3), n(3), l(3), gm(3, 3, 2), area, sg, e, est
    integer :: ia, ib, ik, is, perm(3), st
    logical :: ok

    q = reshape(vt, [3, 3])
    ce = sum(q, 2)/3
    n = cross3(q(:, 2) - q(:, 1), q(:, 3) - q(:, 1))
    area = norm2(n)/2
    n = n/(2*area)
    l = norm2(q(:, [3, 1, 2]) - q(:, [2, 3, 1]), dim=1)
    do ib = 1, 3
      do ia = 1, 3
        gm(ia, ib, :) = l(ia)*l(ib)/(4*area)*[dot_product(ce - q(:, ia), &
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
        st = peakmom_eval_tested_pair(vt, reshape(q(:, perm), [9]), kc(1, ik), &
             kc(2, ik), 1, 1, 1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, &
             c_null_ptr, c_null_ptr, 12, o, c_null_ptr, c_null_ptr, c_loc(z(1, 1, 1)), &
             c_loc(z(1, 1, 2)), c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)), est)
        ok = ok .and. st.eq.0
        e = max(e, maxval(abs(r(:, :, 2) - sg*gm(:, perm, 1))), &
             maxval(abs(r(:, :, 1) - sg*gm(:, perm, 2))), maxval(abs(z)))
      end do
    end do
    call check(ok .and. e.le.10*o%tol*maxval(abs(gm(:, :, 1))), &
         'self pair: identity terms the RWG Gram matrix, K and nK zero')

! Finished
    return
  end subroutine gram_self


!=========================================================================================
! The plane-wave moments of vt at k = 0 for two directions, orders 1 to 3: the integrals
! of the shapes, |T|/3 at order 1, 0 and |T|/3 at order 2, |T|/30, 3|T|/40 and 9|T|/20 at
! order 3, within 10 tol.

  subroutine pw_static(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex) :: pw(20)
    real(dp) :: q(3, 3), u(3, 2), area, e, est
    integer :: p, m, st
    logical :: ok

    q = reshape(vt, [3, 3])
    area = norm2(cross3(q(:, 2) - q(:, 1), q(:, 3) - q(:, 1)))/2
    u = reshape([0.36_dp, 0.48_dp, 0.8_dp, 0.6_dp, 0.0_dp, -0.8_dp], [3, 2])
    ok = .true.
    e = 0
    do p = 1, 3
      m = (p + 1)*(p + 2)/2
      pw = 1
      st = peakmom_eval_pw_moments(vt, 0.0_dp, 0.0_dp, p, 2, u, o, pw, est)
      ok = ok .and. st.eq.0
      e = max(e, maxval(abs(reshape(pw(1:2*m), [m, 2]) - &
           spread(area*shape_integrals(p), 2, 2))))
    end do
    call check(ok .and. e.le.10*o%tol*area, &
         'plane-wave moments at k = 0: the integrals of the shapes of orders 1 to 3')

! Finished
    return
  end subroutine pw_static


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
! The nodes of the shapes of order p on the triangle v: the vertices, the interior nodes
! of edge l = 1, 2, 3 from p_(l+1) to p_(l+2), the centroid at order 3.

  pure function nodes(v, p) result(y)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    integer, value :: p
    real(dp) :: y(3, (p + 1)*(p + 2)/2)

! Local variables
    real(dp) :: q(3, 3)
    integer :: l, j, i

    q = reshape(v, [3, 3])
    y(:, 1:3) = q
    i = 3
    do l = 1, 3
      do j = 1, p - 1
        i = i + 1
        y(:, i) = ((p - j)*q(:, mod(l, 3) + 1) + j*q(:, mod(l + 1, 3) + 1))/p
      end do
    end do
    if (p.eq.3) y(:, 10) = sum(q, 2)/3

! Finished
    return
  end function nodes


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
    s2 = (norm2(cross3(q(:, 2) - q(:, 1), q(:, 3) - q(:, 1)))/2)**2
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
