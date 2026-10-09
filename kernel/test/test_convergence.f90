! Convergence and limits: the moments of order p - 1 as contractions of those of order p
! for every pair class, the point potentials and the plane-wave moments; the tolerance met
! or reported by every pair class at real k, loss and gain; the static limit k -> 0 of A
! and C against its closed forms; M(-conj k) = conj M(k) at strong loss and gain; caller
! tables of order 2 and 3 with 20 and 13 functions; touching ladders at tol 1e-3.  Runs the
! checks named on the command line, each from the default options.

program test_convergence
! Constants
  use, intrinsic :: iso_c_binding, only: c_double_complex, c_ptr, c_loc, c_null_ptr, &
       c_associated
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: cross3, tri_normal
  use pm_api, only: peakmom_opts, peakmom_eval_moments_pair, peakmom_eval_point_moments, &
       peakmom_eval_pw_moments, peakmom_eval_tested_pair, peakmom_basis_builtin
  use test_common, only: vt, partner, nodes, check, run_checks

  implicit none

! Constant definitions
! The pair classes of partner.
  character(len=14), parameter :: cls(9) = [character(len=14) :: 'self', 'edge', &
       'vertex', 'vertex_on_edge', 'vertex_on_face', 'piercing', 'overlap', 'near', 'far']
! The triangle whose shape nodes are their barycentric coordinates.
  real(dp), parameter :: eye(9) = [1, 0, 0, 0, 1, 0, 0, 0, 1]
! The first and last slices of the families A, B, C and D in an array of moments.
  integer, parameter :: fam(2, 4) = reshape([1, 1, 2, 4, 5, 5, 6, 8], [2, 4])
! No caller tables: the built-in RWG functions.
  type(c_ptr) :: rwg(6) = c_null_ptr

  call run_checks(one)

contains

!=========================================================================================
! The check called name, from the options o.

  subroutine one(name, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: name
    type(peakmom_opts), intent(inout) :: o

    select case (name)
    case ('orders_self', 'orders_edge', 'orders_vertex', 'orders_near', 'orders_far')
      call orders(name(8:), o)
    case ('orders_vertex_on_edge', 'orders_vertex_on_face', 'orders_piercing')
      call orders(name(8:), o)
    case ('orders_overlap')
      call orders(name(8:), o)
    case ('orders_points')
      call orders_points(o)
    case ('ladder_real')
      call ladder((2.4_dp, 0.0_dp), 'k = 2.4', o)
    case ('ladder_loss')
      call ladder((2.0_dp, 4.0_dp), 'k = 2 + 4i', o)
    case ('ladder_gain')
      call ladder((2.0_dp, -4.0_dp), 'k = 2 - 4i', o)
    case ('ladder_loose')
      call ladder_loose(o)
    case ('static_a')
      call static_a(o)
    case ('static_c')
      call static_c(o)
    case ('conjugate_pairs')
      call conjugate_pairs(o)
    case ('conjugate_points')
      call conjugate_points(o)
    case ('tables_order2_nbf20', 'tables_order3_nbf20')
      call tables(merge(2, 3, name.eq.'tables_order2_nbf20'), o)
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! A, B, C and D of vt and its partner in the class c at orders 1 to 3, k = 2.4: those of
! order p - 1 contract from those of order p within 10 tol of each family.

  subroutine orders(c, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: c
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex), target :: m1(3, 3, 8), m2(6, 6, 8), m3(10, 10, 8)
    real(dp) :: est
    integer :: st(3)

    o%tol = 1.0e-10_dp
    call moments(partner(c), (2.4_dp, 0.0_dp), 1, o, m1, est, st(1), 1.0_dp)
    call moments(partner(c), (2.4_dp, 0.0_dp), 2, o, m2, est, st(2), 2.0_dp)
    call moments(partner(c), (2.4_dp, 0.0_dp), 3, o, m3, est, st(3), 3.0_dp)
    call check(all(st.eq.0) .and. max(change(contract(3, m3), m2), &
         change(contract(2, m2), m1)).le.10*o%tol, c//' pair, k = 2.4: A, B, C and D '// &
         'of orders 1 and 2 contracted from orders 2 and 3')

! Finished
    return
  end subroutine orders


!=========================================================================================
! The potentials S, S' and grad S at five points about vt and the plane-wave moments in
! three directions, k = 2.4: those of order p - 1 contract from those of order p within
! 10 tol.

  subroutine orders_points(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(dp) :: y1(3, 5, 6), y2(6, 5, 6), y3(10, 5, 6)
    real(dp) :: e
    integer :: st(3), f

    o%tol = 1.0e-10_dp
    call potentials(1, (2.4_dp, 0.0_dp), o, y1, st(1), 1.0_dp)
    call potentials(2, (2.4_dp, 0.0_dp), o, y2, st(2), 2.0_dp)
    call potentials(3, (2.4_dp, 0.0_dp), o, y3, st(3), 3.0_dp)
    e = 0
    do f = 1, 6
      e = max(e, maxval(abs(matmul(shrink(3), y3(:, :, f)) - y2(:, :, f))) / &
           maxval(abs(y2(:, :, f))), maxval(abs(matmul(shrink(2), y2(:, :, f)) - &
           y1(:, :, f)))/maxval(abs(y1(:, :, f))))
    end do
    call check(all(st.eq.0) .and. e.le.10*o%tol, 'S, S'', grad S and the plane-wave '// &
         'moments of orders 1 and 2 contracted from orders 2 and 3')

! Finished
    return
  end subroutine orders_points


!=========================================================================================
! Every pair class at order 1 and k against tol 1e-4 to 1e-10: status 0 with est and the
! change of each family from tol 1e-12 (met, or reported within 1e-11: the piercing pair
! at 2 + 4i, est 10 times its error since B14, K13) within tol, or status 5 with est
! above tol and the change within est.

  subroutine ladder(k, what, o)
    implicit none

! Parameters
    complex(dp), value :: k
    character(len=*), intent(in) :: what
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex), target :: r(3, 3, 8), x(3, 3, 8)
    real(dp) :: est, e
    integer :: i, j, st
    logical :: ok

    do i = 1, size(cls)
      o%tol = 1.0e-12_dp
      call moments(partner(trim(cls(i))), k, 1, o, r, est, st, -1.0_dp)
      ok = st.eq.0 .or. st.eq.5 .and. est.le.1.0e-11_dp
      do j = 2, 5
        o%tol = 10.0_dp**(-2*j)
        call moments(partner(trim(cls(i))), k, 1, o, x, est, st, real(j, dp))
        e = change(x, r)
        ok = ok .and. (st.eq.0 .and. max(e, est).le.o%tol .or. &
             st.eq.5 .and. est.gt.o%tol .and. e.le.est)
      end do
      call check(ok, trim(cls(i))//' pair, '//what//': tol 1e-4 to 1e-10 met or '// &
           'reported')
    end do

! Finished
    return
  end subroutine ladder


!=========================================================================================
! A common-edge pair at k d 6 and a common-vertex pair at k d 0.6 (random pairs of research
! Note 2, Table 2.5) at tol 1e-3: status 0 and A, B, C, D within tol of tol 1e-12.  Their
! ladders started at order 3, whose change to order 4 left the middle levels at order 2:
! status 0 at 4.2 and 2.1 tol (B20).

  subroutine ladder_loose(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: t(9, 2) = reshape([-0.008799231978441702_dp, &
         -0.1373796397968455_dp, -0.5966951778663988_dp, 0.20096044046720374_dp, &
         -0.10504291143948061_dp, 0.3805229225669883_dp, 0.07686388917314817_dp, &
         -0.1484009267097638_dp, -0.19293342427738272_dp, 0.8829068957844365_dp, &
         -0.26326538741075084_dp, -0.4926807976710853_dp, 0.42144775202549206_dp, &
         0.10362776955370488_dp, -0.280007289115186_dp, 0.1302571412566216_dp, &
         0.31845406408738275_dp, -0.18426415292257228_dp], [9, 2])
    real(dp), parameter :: s(3, 2) = reshape([-0.064354906760788_dp, &
         -0.5454425884627582_dp, -1.3979348206049504_dp, 0.5643967190458963_dp, &
         -0.42580094620720793_dp, -0.4458746605644919_dp], [3, 2])
    real(dp), parameter :: kd(2) = [6.0_dp, 0.6_dp]
    complex(c_double_complex), target :: x(3, 3, 8, 2)
    real(dp) :: v(9), est
    integer :: i, j, st(2)
    logical :: ok

    ok = .true.
    do i = 1, 2
      ! The edge pair shares the first two vertices, the vertex pair the first.
      v = [t(1:3, i), merge(t(4:6, i), [1.473291562958703_dp, -0.014084241355187016_dp, &
           -0.5122035204560139_dp], i.eq.1), s(:, i)]
      do j = 1, 2
        o%tol = merge(1.0e-12_dp, 1.0e-3_dp, j.eq.1)
        x(:, :, :, j) = j
        st(j) = peakmom_eval_moments_pair(t(:, i), v, kd(i), 0.0_dp, 1, 15, o, &
             c_loc(x(:, :, 1, j)), c_loc(x(:, :, 2, j)), c_loc(x(:, :, 5, j)), &
             c_loc(x(:, :, 6, j)), est)
      end do
      ok = ok .and. all(st.eq.0) .and. change(x(:, :, :, 2), x(:, :, :, 1)).le.o%tol
    end do
    call check(ok, 'common-edge and common-vertex pairs at tol 1e-3: status 0 within tol')

! Finished
    return
  end subroutine ladder_loose


!=========================================================================================
! The static limit of A at order 1 and k = 0.01 for every pair class: with w = int N_i
! int N_j/(4 pi), Im A/k = int int sin(kR)/(kR) N_i N_j/(4 pi R) R lies within
! [1 - (kd)^2/6, 1] w and Re A - A(0) within [-k^2 d/2, 0] w, d the largest distance of
! the two triangles, both to 10 tol of A.

  subroutine static_a(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: k = 0.01_dp
    complex(c_double_complex), target :: a(3, 3), a0(3, 3)
    real(dp) :: v(9), w(3, 3), d, s, est
    integer :: i, st, st0

    o%tol = 1.0e-12_dp
    do i = 1, size(cls)
      v = partner(trim(cls(i)))
      a = 1
      a0 = 2
      st = peakmom_eval_moments_pair(vt, v, k, 0.0_dp, 1, 1, o, c_loc(a), c_null_ptr, &
           c_null_ptr, c_null_ptr, est)
      st0 = peakmom_eval_moments_pair(vt, v, 0.0_dp, 0.0_dp, 1, 1, o, c_loc(a0), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      w = area(vt)*area(v)/(9*pi4)
      d = reach(v)
      s = 10*o%tol*maxval(abs(a))
      call check(st.eq.0 .and. st0.eq.0 .and. &
           all(a%im.le.k*w + s .and. a%im.ge.(1 - (k*d)**2/6)*k*w - s) .and. &
           all(a%re - a0%re.le.s .and. a%re - a0%re.ge.-k**2*d/2*w - s), &
           trim(cls(i))//' pair, k = 0.01: Im A/k and Re A - A(0) within their '// &
           'static-limit bounds')
    end do

! Finished
    return
  end subroutine static_a


!=========================================================================================
! The static limit of C at order 1 and k = 0.1 for the pair classes off the plane of vt:
! Im C/k^3 = int int N_i N_j h/(12 pi) (1 + O((kR)^2)), h = n'.(x - p'_1), in closed form
! int N_j area (sum h_l + h_i)/(144 pi), within (kd)^2/10 of the same with |h| and 10 tol
! of C.

  subroutine static_c(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: k = 0.1_dp
    integer, parameter :: off(7) = [2, 3, 4, 5, 6, 8, 9]
    complex(c_double_complex), target :: c(3, 3)
    real(dp) :: v(9), h(3), c0(3, 3), b(3, 3), d, est
    integer :: i, j, st

    o%tol = 1.0e-12_dp
    do i = 1, size(off)
      v = partner(trim(cls(off(i))))
      c = 1
      st = peakmom_eval_moments_pair(vt, v, k, 0.0_dp, 1, 4, o, c_null_ptr, c_null_ptr, &
           c_loc(c), c_null_ptr, est)
      h = matmul(tri_normal(reshape(v, [3, 3])), &
           reshape(vt, [3, 3]) - spread(v(1:3), 2, 3))
      do j = 1, 3
        c0(j, :) = area(v)/3*area(vt)*(sum(h) + h(j))/(36*pi4)
        b(j, :) = area(v)/3*area(vt)*(sum(abs(h)) + abs(h(j)))/(36*pi4)
      end do
      d = reach(v)
      call check(st.eq.0 .and. all(abs(c%im/k**3 - c0).le.(k*d)**2/10*b + &
           10*o%tol*maxval(abs(c))/k**3), trim(cls(off(i)))//' pair, k = 0.1: '// &
           'Im C/k^3 within its static-limit bound')
    end do

! Finished
    return
  end subroutine static_c


!=========================================================================================
! Every pair class at order 2 and the RWG blocks at k = 2 + 20i and 2 - 20i, tol 1e-4: the
! moments and blocks at -conj k are the conjugates of those at k, to 1e-13.

  subroutine conjugate_pairs(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(dp), parameter :: ks(2) = [(2.0_dp, 20.0_dp), (2.0_dp, -20.0_dp)]
    complex(c_double_complex), target :: x(6, 6, 8), y(6, 6, 8), z(3, 3, 4), u(3, 3, 4)
    real(dp) :: est, e
    integer :: i, j, l, st, st2
    logical :: ok

    o%tol = 1.0e-4_dp
    do j = 1, size(ks)
      ok = .true.
      e = 0
      do i = 1, size(cls)
        call moments(partner(trim(cls(i))), ks(j), 2, o, x, est, st, 1.0_dp)
        call moments(partner(trim(cls(i))), -conjg(ks(j)), 2, o, y, est, st2, 2.0_dp)
        ok = ok .and. any(st.eq.[0, 5]) .and. st.eq.st2
        e = max(e, change(x, conjg(y)))
        z = 1
        u = 2
        st = blocks(vt, partner(trim(cls(i))), ks(j), 1, rwg, o, z, est)
        st2 = blocks(vt, partner(trim(cls(i))), -conjg(ks(j)), 1, rwg, o, u, est)
        ok = ok .and. any(st.eq.[0, 5]) .and. st.eq.st2
        do l = 1, 4
          e = max(e, maxval(abs(z(:, :, l) - conjg(u(:, :, l))))/ &
               max(maxval(abs(z(:, :, l))), maxval(abs(z(:, :, 1)))))
        end do
      end do
      call check(ok .and. e.le.1.0e-13_dp, 'every pair class, k = 2 '// &
           merge('+', '-', ks(j)%im.gt.0)//' 20i: A, B, C, D and the RWG blocks at '// &
           '-conj k conjugate')
    end do

! Finished
    return
  end subroutine conjugate_pairs


!=========================================================================================
! The potentials and plane-wave moments of orders_points at k = 2 + 20i and 2 - 20i: those
! at -conj k are the conjugates of those at k, to 1e-13.

  subroutine conjugate_points(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(dp), parameter :: ks(2) = [(2.0_dp, 20.0_dp), (2.0_dp, -20.0_dp)]
    complex(dp) :: y(6, 5, 6), u(6, 5, 6)
    integer :: j, f, st, st2
    real(dp) :: e, s

    do j = 1, size(ks)
      call potentials(2, ks(j), o, y, st, 1.0_dp)
      call potentials(2, -conjg(ks(j)), o, u, st2, 2.0_dp)
      e = 0
      s = huge(s)
      do f = 1, 6
        s = min(s, maxval(abs(y(:, :, f))))
        e = max(e, maxval(abs(y(:, :, f) - conjg(u(:, :, f))))/maxval(abs(y(:, :, f))))
      end do
      call check(st.eq.0 .and. st2.eq.0 .and. s.gt.0 .and. e.le.1.0e-13_dp, 'k = 2 '// &
           merge('+', '-', ks(j)%im.gt.0)//' 20i: S, S'', grad S and the plane-wave '// &
           'moments at -conj k conjugate')
    end do

! Finished
    return
  end subroutine conjugate_points


!=========================================================================================
! The blocks of 20 test and 13 source functions of degree up to p, carried as caller
! tables of order p, for the self, common-edge, common-vertex, near and far pairs at
! k = 2.4: L and K reciprocal under the swap of the triangles and their tables, and the
! RWG functions placed in three columns of each table give the built-in RWG blocks there,
! within 10 tol.

  subroutine tables(p, o)
    implicit none

! Parameters
    integer, value :: p
    type(peakmom_opts), intent(inout) :: o

! Local variables
    integer, parameter :: ct(3) = [4, 11, 17], cs(3) = [2, 8, 13], pc(5) = [1, 2, 3, 8, 9]
    real(dp), target :: ft(3, (p + 1)*(p + 2)/2, 20), dt((p + 1)*(p + 2)/2, 20)
    real(dp), target :: nt((p + 1)*(p + 2)/2, 20), fs(3, (p + 1)*(p + 2)/2, 13)
    real(dp), target :: ds((p + 1)*(p + 2)/2, 13), ns((p + 1)*(p + 2)/2, 13)
    complex(c_double_complex), target :: z(20, 13, 4), zr(13, 20, 4), zb(3, 3, 4)
    real(dp) :: v(9), e, est
    integer :: i, l, st(5)

    o%tol = 1.0e-10_dp
    call fields(vt, p, ct, ft, dt, nt, st(4))
    do i = 1, size(pc)
      v = partner(trim(cls(pc(i))))
      call fields(v, p, cs, fs, ds, ns, st(5))
      z = 1
      zr = 2
      zb = 3
      st(1) = blocks(vt, v, (2.4_dp, 0.0_dp), p, [c_loc(ft), c_loc(dt), c_loc(nt), &
           c_loc(fs), c_loc(ds), c_loc(ns)], o, z, est)
      st(2) = blocks(v, vt, (2.4_dp, 0.0_dp), p, [c_loc(fs), c_loc(ds), c_loc(ns), &
           c_loc(ft), c_loc(dt), c_loc(nt)], o, zr, est)
      st(3) = blocks(vt, v, (2.4_dp, 0.0_dp), 1, rwg, o, zb, est)
      e = 0
      do l = 1, 3, 2
        e = max(e, maxval(abs(z(:, :, l) - transpose(zr(:, :, l))))/ &
             max(maxval(abs(z(:, :, l))), maxval(abs(z(:, :, 1)))))
      end do
      do l = 1, 4
        e = max(e, maxval(abs(z(ct, cs, l) - zb(:, :, l)))/ &
             max(maxval(abs(zb(:, :, l))), maxval(abs(zb(:, :, 1)))))
      end do
      call check(all(st.eq.0) .and. e.le.10*o%tol, trim(cls(pc(i)))//' pair, order-'// &
           achar(48 + p)//' tables of 20 and 13 functions: L and K reciprocal, the '// &
           'RWG columns equal the built-in blocks')
    end do

! Finished
    return
  end subroutine tables


!=========================================================================================
! The moments of order p of vt and v at k with est and the status st: A, B, C and D as
! the slices 1, 2 to 4, 5 and 6 to 8 of x, filled with f beforehand.

  subroutine moments(v, k, p, o, x, est, st, f)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    complex(dp), value :: k
    integer, value :: p
    type(peakmom_opts), intent(in) :: o
    complex(c_double_complex), contiguous, intent(out), target :: x(:, :, :)
    real(dp), intent(out) :: est
    integer, intent(out) :: st
    real(dp), value :: f

    x = f
    st = peakmom_eval_moments_pair(vt, v, k%re, k%im, p, 15, o, c_loc(x(:, :, 1)), &
         c_loc(x(:, :, 2)), c_loc(x(:, :, 5)), c_loc(x(:, :, 6)), est)

! Finished
    return
  end subroutine moments

!=========================================================================================
! The blocks L, nL, K and nK of the triangles a and b at k as the slices of z with est, of
! the caller tables t of order p (fk, df and dnxf of a, then of b) or of RWG where t is
! null.

  integer function blocks(a, b, k, p, t, o, z, est)
    implicit none

! Parameters
    real(dp), intent(in) :: a(9), b(9)
    complex(dp), value :: k
    integer, value :: p
    type(c_ptr), intent(in) :: t(6)
    type(peakmom_opts), intent(in) :: o
    complex(c_double_complex), contiguous, intent(inout), target :: z(:, :, :)
    real(dp), intent(out) :: est

! Local variables
    real(dp), target :: i4(size(z, 1), size(z, 2), 2)
    integer :: f

    f = merge(0, 1, c_associated(t(1)))
    blocks = peakmom_eval_tested_pair(a, b, k%re, k%im, f, f, p, size(z, 1), size(z, 2), &
         t(1), t(2), t(3), t(4), t(5), t(6), 15, o, c_loc(z(:, :, 1)), &
         c_loc(z(:, :, 2)), c_loc(z(:, :, 3)), c_loc(z(:, :, 4)), c_loc(i4(:, :, 1)), &
         c_loc(i4(:, :, 2)), est)

! Finished
    return
  end function blocks


!=========================================================================================
! The potentials of order p of vt at k and five points (above the centroid at 0.1 and
! 0.002, above the middle of edge 3 at 0.01, beyond vertex 3 in the plane, 3 above the
! centroid) as the slices S, S' and grad S of y, the plane-wave moments in three
! directions in the first columns of slice 6, with the status st; y filled with f.

  subroutine potentials(p, k, o, y, st, f)
    implicit none

! Parameters
    integer, value :: p
    complex(dp), value :: k
    type(peakmom_opts), intent(in) :: o
    complex(dp), intent(out) :: y(:, :, :)
    integer, intent(out) :: st
    real(dp), value :: f

! Local variables
    real(dp), parameter :: d(3, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.36_dp, 0.48_dp, &
         0.8_dp, 1.0_dp, 0.0_dp, 0.0_dp], [3, 3])
    complex(dp) :: g(3, size(y, 1), 5)
    real(dp) :: q(3, 3), x(3, 5), n(3), c(3), est
    integer :: i

    q = reshape(vt, [3, 3])
    n = tri_normal(reshape(vt, [3, 3]))
    c = sum(q, 2)/3
    x = reshape([c + 0.1_dp*n, c + 0.002_dp*n, (q(:, 1) + q(:, 2))/2 + 0.01_dp*n, &
         1.2_dp*q(:, 3) - 0.2_dp*c, c + 3*n], [3, 5])
    y = f
    g = f
    st = peakmom_eval_point_moments(vt, k%re, k%im, p, 5, x, o, y(:, :, 1), y(:, :, 2), &
         g, est)
    do i = 1, 3
      y(:, :, 2 + i) = g(i, :, :)
    end do
    y(:, 4:5, 6) = 0
    st = max(st, peakmom_eval_pw_moments(vt, k%re, k%im, p, 3, d, o, y(:, 1:3, 6), est))

! Finished
    return
  end subroutine potentials


!=========================================================================================
! Caller tables of order p on the triangle v: function b is the sum over m = 0 to p of
! c (a.x)^m with c tangential, the RWG functions of v in the columns rc; st the status of
! the built-in RWG functions.

  subroutine fields(v, p, rc, f, df, dn, st)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    integer, value :: p
    integer, intent(in) :: rc(3)
    real(dp), intent(out) :: f(:, :, :), df(:, :), dn(:, :)
    integer, intent(out) :: st

! Local variables
    real(dp) :: y(3, size(f, 2)), l(3, size(f, 2)), n(3), a(3), c(3), s(size(f, 2))
    real(dp) :: fk(3, 3, 3), d1(3, 3), d2(3, 3)
    integer :: b, m, j, p1, nb

    y = nodes(v, p)
    l = nodes(eye, p)
    n = tri_normal(reshape(v, [3, 3]))
    f = 0
    df = 0
    dn = 0
    do b = 1, size(f, 3)
      do m = 0, p
        c = [sin(1.3_dp*b + 0.7_dp*m), cos(2.1_dp*b - m), sin(0.5_dp*b*m + 1)]
        c = c - dot_product(c, n)*n
        a = [cos(0.9_dp*b + m), sin(1.7_dp*m - b), cos(real(b*m, dp))]
        s = matmul(a, y)
        do j = 1, size(s)
          f(:, j, b) = f(:, j, b) + c*s(j)**m
        end do
        if (m.eq.0) cycle
        df(:, b) = df(:, b) + m*s**(m - 1)*dot_product(c, a)
        dn(:, b) = dn(:, b) + m*s**(m - 1)*dot_product(cross3(n, c), a)
      end do
    end do
    st = peakmom_basis_builtin(1, v, p1, nb, fk, d1, d2)
    do b = 1, 3
      f(:, :, rc(b)) = matmul(fk(:, :, b), l)
      df(:, rc(b)) = d1(1, b)
      dn(:, rc(b)) = d2(1, b)
    end do

! Finished
    return
  end subroutine fields


!=========================================================================================
! The moments of order p - 1 contracted from x of order p, slice by slice.

  pure function contract(p, x) result(y)
    implicit none

! Parameters
    integer, value :: p
    complex(dp), intent(in) :: x(:, :, :)
    complex(dp) :: y(p*(p + 1)/2, p*(p + 1)/2, size(x, 3))

! Local variables
    real(dp) :: t(p*(p + 1)/2, (p + 1)*(p + 2)/2)
    integer :: f

    t = shrink(p)
    do f = 1, size(x, 3)
      y(:, :, f) = matmul(t, matmul(x(:, :, f), transpose(t)))
    end do

! Finished
    return
  end function contract


!=========================================================================================
! The shapes of order p - 1 at the nodes of order p: N_i = sum_j t(i, j) N'_j, the
! equispaced Lagrange shape of the multi-index a at the barycentric node x being the
! product over m of prod_(s < a_m) ((p - 1) x_m - s)/(s + 1).

  pure function shrink(p) result(t)
    implicit none

! Parameters
    integer, value :: p
    real(dp) :: t(p*(p + 1)/2, (p + 1)*(p + 2)/2)

! Local variables
    real(dp) :: a(3, p*(p + 1)/2), x(3, (p + 1)*(p + 2)/2)
    integer :: i, j, m, s

    a = (p - 1)*nodes(eye, p - 1)
    x = (p - 1)*nodes(eye, p)
    do j = 1, size(x, 2)
      do i = 1, size(a, 2)
        t(i, j) = 1
        do m = 1, 3
          do s = 0, nint(a(m, i)) - 1
            t(i, j) = t(i, j)*(x(m, j) - s)/(s + 1)
          end do
        end do
      end do
    end do

! Finished
    return
  end function shrink


!=========================================================================================
! The largest change of x from y over the families A, B, C and D, each in the 1-norm over
! its own, a null family (C of a coplanar pair) over that of A.

  pure function change(x, y) result(e)
    implicit none

! Parameters
    complex(dp), intent(in) :: x(:, :, :), y(:, :, :)
    real(dp) :: e

! Local variables
    real(dp) :: s
    integer :: f

    e = 0
    do f = 1, 4
      s = sum(abs(y(:, :, fam(1, f):fam(2, f))))
      if (s.eq.0) s = sum(abs(y(:, :, 1)))
      e = max(e, sum(abs(x(:, :, fam(1, f):fam(2, f)) - y(:, :, fam(1, f):fam(2, f))))/s)
    end do

! Finished
    return
  end function change


!=========================================================================================
! The area of the triangle v.

  pure function area(v) result(s)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp) :: s

    s = norm2(cross3(v(4:6) - v(1:3), v(7:9) - v(1:3)))/2

! Finished
    return
  end function area


!=========================================================================================
! The largest distance between vt and v, that of two of their vertices.

  pure function reach(v) result(d)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp) :: d

! Local variables
    integer :: i, j

    d = 0
    do i = 0, 6, 3
      do j = 0, 6, 3
        d = max(d, norm2(vt(i + 1:i + 3) - v(j + 1:j + 3)))
      end do
    end do

! Finished
    return
  end function reach

end program test_convergence
