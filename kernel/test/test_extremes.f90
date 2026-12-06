! Geometric and electrical extremes: thin triangles (cap, needle and sliver of height 1e-3
! to 1e-9 over a unit base) in far, near, common-vertex and common-edge pairs against the
! point potentials integrated over them, the degeneracy limit 2A = 1e-12 d^2, coplanar
! overlaps by split additivity, a copy 1e-9 diam off against the self pair and the jump of
! the double layer, the self pair at |k| diam 1e6 and 9.9e7 against its high-frequency
! expansion, overlaps lifted by 1e-6 to 1e-9 and a near pair 1.9e-5 diam apart against
! graded references, a copy 0.3 the size lifted by 1e-9 against the coplanar copy, a
! common-vertex pair lifted by 3.1e-9 against a graded reference, a source touching a
! thin triangle 1e-13 and 1e-12 inside its base against the touch at the base, and a
! source with an edge across a triangle in its plane by reciprocity.  Runs the checks
! named on the command line, each from the default options.

program test_extremes
! Constants
  use, intrinsic :: iso_c_binding, only: c_double, c_double_complex, c_loc, c_null_ptr
  use pm_kinds, only: dp, pi4
! Interfaces
  use pm_geom, only: cross3, tri_normal
  use pm_quadrature, only: pm_gauss_1d
  use pm_api, only: peakmom_opts, peakmom_opts_default, peakmom_eval_moments_pair, &
       peakmom_eval_point_moments
  use test_common, only: vt, check, run_checks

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

    select case (name)
    case ('thin_cap', 'thin_needle', 'thin_sliver')
      call thin(name(6:), o)
    case ('degenerate_limit')
      call degenerate(o)
    case ('overlap_hexagram', 'overlap_nested')
      call overlap(name(9:), o)
    case ('parallel_copy')
      call parallel(o)
    case ('self_hf_1e6', 'self_hf_1e8')
      call self_hf(merge(1.0e6_dp, 9.9e7_dp, name.eq.'self_hf_1e6'), o)
    case ('lifted_part', 'lifted_tilt')
      call lifted(name(8:), o)
    case ('lifted_copy')
      call lifted_copy(o)
    case ('near_cap')
      call near_cap(o)
    case ('lifted_vertex')
      call lifted_vertex(o)
    case ('thin_touch')
      call thin_touch(o)
    case ('flat_piece')
      call flat_piece(o)
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! The triangle over the unit base with its apex at height 1e-3, 1e-6 and 1e-9 above the
! middle (cap), the end (needle) or 0.3 (sliver) of the base, with a far, near,
! common-vertex and common-edge partner at k = 2.4: A of the pair and of the swapped pair,
! transposed, within 10 tol at status 0 and 10 est at status 5 of the truth.

  subroutine thin(kind, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: kind
    type(peakmom_opts), intent(inout) :: o

! Local variables
    character(len=*), parameter :: cls(4) = ['far   ', 'near  ', 'vertex', 'edge  ']
    real(dp), parameter :: sv(9, 4) = reshape([0.2_dp, 0.1_dp, 3.0_dp, 1.1_dp, -0.2_dp, &
         3.2_dp, 0.4_dp, 0.8_dp, 3.4_dp, 0.1_dp, -0.3_dp, 0.2_dp, 0.9_dp, -0.2_dp, &
         0.25_dp, 0.5_dp, 0.5_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, -0.6_dp, 0.3_dp, &
         0.5_dp, -0.2_dp, -0.7_dp, 0.4_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.4_dp, -0.2_dp, 0.8_dp], [9, 4])
    complex(c_double_complex), target :: a(3, 3, 2)
    complex(dp) :: r(3, 3)
    real(dp) :: t(9), x, e, est(2)
    integer :: i, j, l, st(2), st0
    logical :: ok

    x = merge(0.5_dp, merge(1.0_dp, 0.3_dp, kind.eq.'needle'), kind.eq.'cap')
    do i = 1, size(cls)
      ok = .true.
      do j = 1, 3
        t = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, x, 10.0_dp**(-3*j), 0.0_dp]
        a = 1
        st(1) = peakmom_eval_moments_pair(t, sv(:, i), 2.4_dp, 0.0_dp, 1, 1, o, &
             c_loc(a(:, :, 1)), c_null_ptr, c_null_ptr, c_null_ptr, est(1))
        st(2) = peakmom_eval_moments_pair(sv(:, i), t, 2.4_dp, 0.0_dp, 1, 1, o, &
             c_loc(a(:, :, 2)), c_null_ptr, c_null_ptr, c_null_ptr, est(2))
        a(:, :, 2) = transpose(a(:, :, 2))
        call truth(t, sv(:, i), r, st0)
        ok = ok .and. st0.eq.0
        do l = 1, 2
          e = maxval(abs(a(:, :, l) - r))/maxval(abs(r))
          ok = ok .and. (st(l).eq.0 .and. e.le.10*o%tol .or. st(l).eq.5 .and. &
               e.le.10*est(l))
        end do
      end do
      call check(ok, kind//' of height 1e-3 to 1e-9, '//trim(cls(i))//' pair: A met '// &
           'or reported against the point potentials over the '//kind)
    end do

! Finished
    return
  end subroutine thin


!=========================================================================================
! r = int_t N_i S_j at k = 2.4, S_j the potentials of s by the point route at tol 1e-10
! with the status st: from vertex 1 of t, x = t1 + u ((1 - v) (t2 - t1) + v (t3 - t1)),
! Jacobian 2A u; u by Gauss-Legendre of 8 points on panels graded by 1/4 towards both
! ends, v of 6 points towards 0, the shared edge (within 1e-9 of a finer rule).

  subroutine truth(t, s, r, st)
    implicit none

! Parameters
    real(dp), intent(in) :: t(9), s(9)
    complex(dp), intent(out) :: r(3, 3)
    integer, intent(out) :: st

! Local variables
    real(dp), allocatable :: x(:, :), l(:, :), w(:), u(:), wu(:), v(:), wv(:)
    complex(c_double_complex), allocatable :: sj(:, :), sp(:, :), gs(:, :, :)
    real(dp) :: a2, est
    type(peakmom_opts) :: o
    integer :: iu, iv, n

    st = peakmom_opts_default(o)
    o%tol = 1.0e-10_dp
    call graded(8, .true., u, wu)
    call graded(6, .false., v, wv)
    n = size(u)*size(v)
    allocate (x(3, n), l(3, n), w(n), sj(3, n), sp(3, n), gs(3, 3, n))
    a2 = norm2(cross3(t(4:6) - t(1:3), t(7:9) - t(1:3)))
    n = 0
    do iv = 1, size(v)
      do iu = 1, size(u)
        n = n + 1
        l(:, n) = [1 - u(iu), u(iu)*(1 - v(iv)), u(iu)*v(iv)]
        x(:, n) = matmul(reshape(t, [3, 3]), l(:, n))
        w(n) = a2*u(iu)*wu(iu)*wv(iv)
      end do
    end do
    st = peakmom_eval_point_moments(s, 2.4_dp, 0.0_dp, 1, n, x, o, sj, sp, gs, est)
    r = matmul(l*spread(w, 1, 3), transpose(sj))

! Finished
    return
  end subroutine truth


!=========================================================================================
! Gauss-Legendre nodes g and weights w of n points on the panels of [0, 1] ending at 0,
! 0.5/4^l (l = 4 to 1 with n = 8, else 2 to 1) and 0.5, mirrored about 0.5 when both,
! else with [0.5, 1].

  subroutine graded(n, both, g, w)
    implicit none

! Parameters
    integer, value :: n
    logical, value :: both
    real(dp), allocatable, intent(out) :: g(:), w(:)

! Local variables
    real(dp) :: x(n), wx(n)
    real(dp), allocatable :: e(:)
    integer :: i, st

    call pm_gauss_1d(n, x, wx, st)
    e = [0.0_dp, (0.5_dp*0.25_dp**i, i = merge(4, 2, n.eq.8), 0, -1)]
    if (both) e = [e, 1 - e(size(e) - 1:1:-1)]
    if (.not. both) e = [e, 1.0_dp]
    g = [(e(i) + (e(i + 1) - e(i))*x, i = 1, size(e) - 1)]
    w = [((e(i + 1) - e(i))*wx, i = 1, size(e) - 1)]

! Finished
    return
  end subroutine graded


!=========================================================================================
! The cap over the unit base at height h, 2A = h d^2: h = 1.01e-12 evaluated in a self and
! a far pair (status 5, the estimate at its rounding floor eps d^2/2A of 2e-4 or above,
! A finite), h = 0.99e-12 degenerate in both (status 4).

  subroutine degenerate(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex), target :: a(3, 3, 2)
    real(dp) :: t(9), est(2)
    integer :: st(2, 2), i, j
    logical :: ok

    ok = .true.
    do i = 1, 2
      t = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, &
           merge(1.01e-12_dp, 0.99e-12_dp, i.eq.1), 0.0_dp]
      do j = 1, 2
        st(j, i) = peakmom_eval_moments_pair(t, merge(t, t + 3, j.eq.1), 2.4_dp, 0.0_dp, &
             1, 1, o, c_loc(a(:, :, j)), c_null_ptr, c_null_ptr, c_null_ptr, est(j))
      end do
      if (i.eq.1) ok = all(st(:, 1).eq.5) .and. all(est.ge.1.0e-4_dp) .and. &
           all(abs(a).lt.huge(1.0_dp))
    end do
    call check(ok .and. all(st(:, 2).eq.4), 'cap of 2A = 1.01e-12 d^2 evaluated at '// &
         'its rounding floor, of 0.99e-12 d^2 degenerate')

! Finished
    return
  end subroutine degenerate


!=========================================================================================
! Coplanar overlaps of the unit equilateral triangle e: the hexagram (e and its point
! reflection in the centroid, six edge crossings, the most two triangles have) and a copy
! 0.1 its size turned by 90 degrees inside it.  A, B and C with the source split at its
! centroid, mapped through its shapes and summed, against those of the whole at tol 1e-6
! to 1e-10: within 10 times the largest of tol and the estimates.

  subroutine overlap(kind, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: kind
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: e(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.5_dp, sqrt(0.75_dp), 0.0_dp], [3, 3])
    complex(c_double_complex), target :: x(3, 3, 5), y(3, 3, 5), z(3, 3, 5)
    real(dp) :: t(3, 3), s(3, 3), c(3), p(3, 3), est, er
    integer :: i, j, m, st
    logical :: ok

    c = sum(e, dim=2)/3
    t = e
    s = 2*spread(c, 2, 3) - e
    if (kind.eq.'nested') then
      s = e
      t = spread(c, 2, 3) + 0.1_dp*matmul(reshape([0.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, &
           0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3]), e - spread(c, 2, 3))
    end if
    c = sum(s, dim=2)/3
    ok = .true.
    do i = 3, 5
      o%tol = 10.0_dp**(-2*i)
      x = 1
      st = peakmom_eval_moments_pair(t, s, 2.4_dp, 0.0_dp, 1, 7, o, c_loc(x(:, :, 1)), &
           c_loc(x(:, :, 2)), c_loc(x(:, :, 5)), c_null_ptr, est)
      ok = ok .and. any(st.eq.[0, 5])
      er = max(o%tol, est)
      y = 0
      do m = 1, 3
        p = 0
        p(1, m) = 1
        p(2, mod(m, 3) + 1) = 1
        p(3, :) = 1/3.0_dp
        z = 2
        st = peakmom_eval_moments_pair(t, [s(:, m), s(:, mod(m, 3) + 1), c], 2.4_dp, &
             0.0_dp, 1, 7, o, c_loc(z(:, :, 1)), c_loc(z(:, :, 2)), c_loc(z(:, :, 5)), &
             c_null_ptr, est)
        ok = ok .and. any(st.eq.[0, 5])
        er = max(er, est)
        do j = 1, 5
          y(:, :, j) = y(:, :, j) + matmul(z(:, :, j), p)
        end do
      end do
      ok = ok .and. maxval(abs(y - x))/maxval(abs(x(:, :, 1:4))).le.10*er
    end do
    call check(ok, kind//' overlap: A, B and C of the source split at its centroid '// &
         'against the whole')

! Finished
    return
  end subroutine overlap


!=========================================================================================
! vt and its copy 1e-9 diam above and below it (the snap is 1e-10) at tol 1e-6 and 1e-8:
! A, B and D of the copy against those of the self pair, C against -M/2 and M/2, the jump
! of the double layer (M_ij = int N_i N_j): within 10 times the largest of tol and the
! estimates, each family at its own scale.

  subroutine parallel(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    integer, parameter :: lo(3) = [1, 2, 6], hi(3) = [1, 4, 8]
    complex(c_double_complex), target :: x(3, 3, 8, -1:1)
    real(dp) :: v(3, 3), n(3), m(3, 3), est(-1:1), e
    integer :: i, j, f, st(-1:1)
    logical :: ok

    v = reshape(vt, [3, 3])
    n = 1.0e-9_dp*maxval(norm2(v - cshift(v, 1, 2), dim=1))*tri_normal(v)
    m = norm2(cross3(v(:, 2) - v(:, 1), v(:, 3) - v(:, 1)))/24* &
         reshape([2, 1, 1, 1, 2, 1, 1, 1, 2], [3, 3])
    ok = .true.
    do i = 3, 4
      o%tol = 10.0_dp**(-2*i)
      do j = -1, 1
        x(:, :, :, j) = j + 2
        st(j) = peakmom_eval_moments_pair(vt, vt + j*[n, n, n], 2.4_dp, 0.0_dp, 1, 15, &
             o, c_loc(x(:, :, 1, j)), c_loc(x(:, :, 2, j)), c_loc(x(:, :, 5, j)), &
             c_loc(x(:, :, 6, j)), est(j))
      end do
      do j = -1, 1, 2
        e = maxval(abs(x(:, :, 5, j) + j*m/2))/maxval(m/2)
        do f = 1, 3
          e = max(e, maxval(abs(x(:, :, lo(f):hi(f), j) - x(:, :, lo(f):hi(f), 0)))/ &
               maxval(abs(x(:, :, lo(f):hi(f), 0))))
        end do
        ok = ok .and. e.le.10*max(o%tol, maxval(est))
      end do
      ok = ok .and. all(st.eq.0 .or. st.eq.5)
    end do
    call check(ok, 'copy 1e-9 diam above and below: A, B and D of the self pair, C '// &
         'of the jump -M/2 and M/2')

! Finished
    return
  end subroutine parallel


!=========================================================================================
! The self pair of vt at |k| diam = kd, tol 1e-12, against i M/(2k) + E/(2 pi k^2), M_ij =
! int N_i N_j and E_ij its boundary integral, the terms of the radial integrals of e^(ikR)
! at R = 0: within 10 tol or 10 est and 10/(k diam)^2 (the remainder is 5.7/(k diam)^2).

  subroutine self_hf(kd, o)
    implicit none

! Parameters
    real(dp), value :: kd
    type(peakmom_opts), intent(inout) :: o

! Local variables
    complex(c_double_complex), target :: a(3, 3)
    real(dp) :: v(3, 3), m(3, 3), b(3, 3), k, est, e
    integer :: i, j, st

    o%tol = 1.0e-12_dp
    v = reshape(vt, [3, 3])
    k = kd/maxval(norm2(v - cshift(v, 1, 2), dim=1))
    m = norm2(cross3(v(:, 2) - v(:, 1), v(:, 3) - v(:, 1)))/24* &
         reshape([2, 1, 1, 1, 2, 1, 1, 1, 2], [3, 3])
    b = 0
    do i = 1, 3
      j = mod(i, 3) + 1
      b([i, j], [i, j]) = b([i, j], [i, j]) + norm2(v(:, j) - v(:, i))/6* &
           reshape([2, 1, 1, 2], [2, 2])
    end do
    a = 1
    st = peakmom_eval_moments_pair(vt, vt, k, 0.0_dp, 1, 1, o, c_loc(a), c_null_ptr, &
         c_null_ptr, c_null_ptr, est)
    e = maxval(abs(a - ((0, 1)*m/(2*k) + b/(pi4/2*k**2))))/maxval(abs(a))
    call check((st.eq.0 .and. e.le.10*o%tol + 10/kd**2 .or. st.eq.5 .and. &
         e.le.10*est + 10/kd**2), 'self pair at |k| diam '//trim(merge('1e6  ', '9.9e7', &
         kd.lt.1.0e7_dp))//': A against i M/(2k) + E/(2 pi k^2)')

! Finished
    return
  end subroutine self_hf


!=========================================================================================
! The unit equilateral triangle e under a triangle whose projection overlaps it, at height
! h (part) or at h, 0.3h and 0.6h above its vertices (tilt), h = 1e-6 to 1e-9, at k = 2.4
! and tol 1e-12: A within 10 tol at status 0 and 10 est at status 5 of references by the
! point potentials of the upper triangle integrated on rules over e graded towards its
! projected edges.

  subroutine lifted(kind, o)
    implicit none

! Parameters
    character(len=*), intent(in) :: kind
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: xy(2, 3) = reshape([ &
         1.6236176840070926e-1_dp, 8.52017790727547e-1_dp, 4.7307090659503165e-1_dp, &
         2.7301300198018347e-1_dp, 6.652002301608091e-1_dp, &
         7.24171926240764e-1_dp], [2, 3])
    real(dp), parameter :: ref(2, 3, 3, 4, 2) = reshape([ &
         7.026893038787863e-4_dp, 8.656730108571479e-4_dp, 4.665716169514434e-4_dp, &
         8.089583880938451e-4_dp, 1.7262483061441815e-3_dp, 9.92917807041655e-4_dp, &
         1.3435672348423276e-3_dp, 9.657839069096951e-4_dp, 1.1243865029947227e-3_dp, &
         9.3988986438765e-4_dp, 2.4659020169744634e-3_dp, 1.0553527589476283e-3_dp, &
         7.801071588876855e-4_dp, 8.810805356773938e-4_dp, 7.90834222221409e-4_dp, &
         8.778605117004129e-4_dp, 2.320382201655459e-3_dp, 1.0264914302013236e-3_dp, &
         7.026910161315942e-4_dp, 8.656730108580753e-4_dp, 4.665724598597899e-4_dp, &
         8.089583880947367e-4_dp, 1.7262539185874345e-3_dp, 9.92917807042658e-4_dp, &
         1.3435711393658123e-3_dp, 9.657839069106824e-4_dp, 1.1243892922698096e-3_dp, &
         9.398898643886215e-4_dp, 2.465911242621218e-3_dp, 1.0553527589486679e-3_dp, &
         7.801090834999459e-4_dp, 8.810805356783305e-4_dp, 7.908363655355277e-4_dp, &
         8.778605117013476e-4_dp, 2.320392077057362e-3_dp, 1.0264914302023462e-3_dp, &
         7.026911873569575e-4_dp, 8.656730108580846e-4_dp, 4.665725441504186e-4_dp, &
         8.089583880947454e-4_dp, 1.7262544798327345e-3_dp, 9.929178070426682e-4_dp, &
         1.3435715298187045e-3_dp, 9.657839069106925e-4_dp, 1.1243895711974502e-3_dp, &
         9.398898643886308e-4_dp, 2.4659121651879647e-3_dp, 1.0553527589486791e-3_dp, &
         7.801092759612572e-4_dp, 8.810805356783398e-4_dp, 7.908365798672179e-4_dp, &
         8.778605117013564e-4_dp, 2.320393064600663e-3_dp, 1.0264914302023573e-3_dp, &
         7.026912044794942e-4_dp, 8.656730108580841e-4_dp, 4.6657255257947914e-4_dp, &
         8.089583880947456e-4_dp, 1.7262545359572723e-3_dp, 9.929178070426667e-4_dp, &
         1.343571568863999e-3_dp, 9.657839069106925e-4_dp, 1.1243895990902134e-3_dp, &
         9.398898643886315e-4_dp, 2.4659122574446617e-3_dp, 1.0553527589486776e-3_dp, &
         7.801092952073886e-4_dp, 8.810805356783396e-4_dp, 7.908366013003887e-4_dp, &
         8.778605117013566e-4_dp, 2.320393163355024e-3_dp, 1.0264914302023553e-3_dp, &
         7.026900897598401e-4_dp, 8.656730108580783e-4_dp, 4.665720298007929e-4_dp, &
         8.0895838809473e-4_dp, 1.7262506779389519e-3_dp, 9.92917807042691e-4_dp, &
         1.3435694153734025e-3_dp, 9.657839069109306e-4_dp, 1.1243881392285927e-3_dp, &
         9.398898643888621e-4_dp, 2.465906834687476e-3_dp, 1.0553527589489476e-3_dp, &
         7.801080847101628e-4_dp, 8.810805356784655e-4_dp, 7.908352951591511e-4_dp, &
         8.778605117014838e-4_dp, 2.3203865767077534e-3_dp, 1.0264914302025284e-3_dp, &
         7.026910947198021e-4_dp, 8.656730108580843e-4_dp, 4.665725011446265e-4_dp, &
         8.089583880947459e-4_dp, 1.7262541557676262e-3_dp, 9.929178070426682e-4_dp, &
         1.3435713574192648e-3_dp, 9.657839069106946e-4_dp, 1.1243894558932745e-3_dp, &
         9.398898643886335e-4_dp, 2.465911724393885e-3_dp, 1.0553527589486813e-3_dp, &
         7.801091760822262e-4_dp, 8.810805356783407e-4_dp, 7.908364728294818e-4_dp, &
         8.778605117013582e-4_dp, 2.3203925145644467e-3_dp, 1.0264914302023573e-3_dp, &
         7.026911952157795e-4_dp, 8.656730108580848e-4_dp, 4.6657254827890145e-4_dp, &
         8.089583880947466e-4_dp, 1.7262545035507616e-3_dp, 9.92917807042668e-4_dp, &
         1.3435715516240533e-3_dp, 9.657839069106925e-4_dp, 1.1243895875597955e-3_dp, &
         9.398898643886317e-4_dp, 2.4659122133652463e-3_dp, 1.0553527589486791e-3_dp, &
         7.801092852194855e-4_dp, 8.810805356783401e-4_dp, 7.908365905966153e-4_dp, &
         8.778605117013574e-4_dp, 2.3203931083513912e-3_dp, 1.0264914302023562e-3_dp, &
         7.026912052653762e-4_dp, 8.656730108580837e-4_dp, 4.6657255299232744e-4_dp, &
         8.089583880947455e-4_dp, 1.7262545383290749e-3_dp, 9.92917807042666e-4_dp, &
         1.3435715710445328e-3_dp, 9.657839069106921e-4_dp, 1.1243896007264505e-3_dp, &
         9.398898643886314e-4_dp, 2.465912262262386e-3_dp, 1.055352758948678e-3_dp, &
         7.801092961332111e-4_dp, 8.810805356783394e-4_dp, 7.908366023733284e-4_dp, &
         8.778605117013569e-4_dp, 2.3203931677300933e-3_dp, &
         1.0264914302023547e-3_dp], [2, 3, 3, 4, 2])
    complex(c_double_complex), target :: a(3, 3)
    complex(dp) :: r(3, 3)
    real(dp) :: s(3, 3), est, e
    integer :: i, l, st
    logical :: ok

    i = merge(1, 2, kind.eq.'part')
    s(1:2, :) = xy
    o%tol = 1.0e-12_dp
    ok = .true.
    do l = 1, 4
      s(3, :) = 10.0_dp**(-5 - l)*merge([1.0_dp, 1.0_dp, 1.0_dp], [1.0_dp, 0.3_dp, &
           0.6_dp], i.eq.1)
      a = 1
      st = peakmom_eval_moments_pair([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
           0.5_dp, sqrt(0.75_dp), 0.0_dp], s, 2.4_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      r = cmplx(ref(1, :, :, l, i), ref(2, :, :, l, i), dp)
      e = maxval(abs(a - r))/maxval(abs(r))
      ok = ok .and. (st.eq.0 .and. e.le.10*o%tol .or. st.eq.5 .and. e.le.10*est)
    end do
    call check(ok, kind//' overlap lifted by 1e-6 to 1e-9: A met or reported against '// &
         'the reference')

! Finished
    return
  end subroutine lifted


!=========================================================================================
! A copy of e at 0.3 its size, turned by 0.7 rad about the centroid c of e and lifted by
! 1e-9, at k = 16 and tol 1e-6 and 1e-8: A within 10 tol, at status 0 or 5, of A of the
! coplanar copy at tol 1e-12, from which it differs by O(1e-9).

  subroutine lifted_copy(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: e(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.5_dp, sqrt(0.75_dp), 0.0_dp], [3, 3])
    complex(c_double_complex), target :: a(3, 3), a0(3, 3)
    real(dp) :: c(3, 3), s(3, 3), est
    integer :: i, st
    logical :: ok

    c = spread(sum(e, dim=2)/3, 2, 3)
    s = c + 0.3_dp*matmul(reshape([cos(0.7_dp), sin(0.7_dp), 0.0_dp, -sin(0.7_dp), &
         cos(0.7_dp), 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3]), e - c)
    o%tol = 1.0e-12_dp
    st = peakmom_eval_moments_pair(e, s, 16.0_dp, 0.0_dp, 1, 1, o, c_loc(a0), &
         c_null_ptr, c_null_ptr, c_null_ptr, est)
    ok = st.eq.0
    s(3, :) = 1.0e-9_dp
    do i = 3, 4
      o%tol = 10.0_dp**(-2*i)
      a = 1
      st = peakmom_eval_moments_pair(e, s, 16.0_dp, 0.0_dp, 1, 1, o, c_loc(a), &
           c_null_ptr, c_null_ptr, c_null_ptr, est)
      ok = ok .and. any(st.eq.[0, 5]) .and. &
           maxval(abs(a - a0))/maxval(abs(a0)).le.10*o%tol
    end do
    call check(ok, 'copy 0.3 the size, turned and lifted by 1e-9: A met against the '// &
         'coplanar copy')

! Finished
    return
  end subroutine lifted_copy


!=========================================================================================
! A near pair at a gap of 1.9e-5 diam whose projections cross, at k = 0.897: D at tol 1e-6
! met within 10 tol, and C at tol 1e-10 within 10 tol at status 0 and 10 est at status 5,
! of references by the point potentials of the source on a rule over the test triangle
! graded towards the projected edges of the source.

  subroutine near_cap(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: t(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         -1.2499333128806689e-1_dp, -1.2516574643691417e-1_dp, 0.0_dp]
    real(dp), parameter :: s(9) = [ &
         8.115874027467508e-1_dp, 6.321043264469034e-2_dp, 1.884757582988162e-5_dp, &
         -1.0227205163201751e0_dp, -3.8810934915912443e-1_dp, 1.8839115539749362e-5_dp, &
         1.6535851532441277e0_dp, 2.6106318852744953e-1_dp, 1.885128471166727e-5_dp]
    real(dp), parameter :: ref(2, 3, 3, 3) = reshape([ &
         0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 6.397930004320539e-3_dp, &
         1.891362791540502e-3_dp, 6.409550080635641e-3_dp, 1.8292905490879413e-3_dp, &
         7.3478219952640015e-3_dp, 1.8977868372367934e-3_dp, 5.971887891583438e-3_dp, &
         1.8518371937409981e-3_dp, 7.790789839449921e-3_dp, 1.900245764693262e-3_dp, &
         6.410219852209957e-3_dp, 1.8411059152422858e-3_dp, 7.093937185304004e-4_dp, &
         5.720093942431869e-4_dp, 1.4140932251346923e-3_dp, 6.010287199287812e-4_dp, &
         6.573274611305714e-4_dp, 5.664906154490618e-4_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
         0.0_dp, 0.0_dp, 0.0_dp, 3.596087125329732e-4_dp, 5.258096374408244e-4_dp, &
         6.650554286721264e-4_dp, 5.645765913395598e-4_dp, 3.308489171494889e-4_dp, &
         5.18950809038739e-4_dp, 7.588625917738209e-3_dp, 1.3613396053962401e-3_dp, &
         8.843504889585052e-3_dp, 1.3462205775031633e-3_dp, 8.296556057174609e-3_dp, &
         1.3611504989069299e-3_dp, 3.8995353655844143e-3_dp, 1.2842544775966097e-3_dp, &
         3.166134446481886e-3_dp, 1.2177313600911764e-3_dp, 4.652444697024983e-3_dp, &
         1.2924376511245358e-3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
         0.0_dp], [2, 3, 3, 3])
    real(dp), parameter :: kc = 8.967585531404247e-1_dp
    real(dp), parameter :: rc(2, 3, 3) = reshape([ &
         -8.133273407268597e-5_dp, -2.0803939645777973e-11_dp, &
         -1.4925468491936323e-4_dp, -2.0961659822076633e-11_dp, &
         -1.1146330347560695e-4_dp, -2.075554699681463e-11_dp, -6.490955269159719e-5_dp, &
         -2.0829690890434296e-11_dp, -1.3230403426579392e-4_dp, &
         -2.0610318380381913e-11_dp, -1.1401511101344698e-4_dp, &
         -2.0840318184075893e-11_dp, -5.494581515202135e-5_dp, &
         -2.040192760908061e-11_dp, -1.0466549573408716e-4_dp, -2.07292545137509e-11_dp, &
         -7.579576687956295e-5_dp, -2.032831256167437e-11_dp], [2, 3, 3])
    complex(c_double_complex), target :: x(3, 3, 3), y(3, 3)
    complex(dp) :: r(3, 3, 3)
    real(dp) :: est, e
    integer :: st
    logical :: ok

    o%tol = 1.0e-6_dp
    x = 1
    st = peakmom_eval_moments_pair(t, s, kc, 0.0_dp, 1, 8, o, c_null_ptr, c_null_ptr, &
         c_null_ptr, c_loc(x), est)
    r = cmplx(ref(1, :, :, :), ref(2, :, :, :), dp)
    ok = st.eq.0 .and. maxval(abs(x - r))/maxval(abs(r)).le.10*o%tol
    o%tol = 1.0e-10_dp
    y = 1
    st = peakmom_eval_moments_pair(t, s, kc, 0.0_dp, 1, 4, o, c_null_ptr, c_null_ptr, &
         c_loc(y), c_null_ptr, est)
    r(:, :, 1) = cmplx(rc(1, :, :), rc(2, :, :), dp)
    e = maxval(abs(y - r(:, :, 1)))/maxval(abs(r(:, :, 1)))
    ok = ok .and. (st.eq.0 .and. e.le.10*o%tol .or. st.eq.5 .and. e.le.10*est)
    call check(ok, 'near pair 1.9e-5 diam apart: D met at tol 1e-6, C met or '// &
         'reported at 1e-10 against the references')

! Finished
    return
  end subroutine near_cap


!=========================================================================================
! A common-vertex pair whose source rises 2.7e-8 and 3.1e-9 at its other vertices over the
! plane of the test triangle, at k = 2.39 and tol 1e-10 and 1e-12: B within 10 tol at
! status 0 and 10 est at status 5 of a reference by the point potentials of the source on
! rules graded towards its projected edges.

  subroutine lifted_vertex(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: t(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         -5.180816766458207e-3_dp, 1.4039673707126565e-1_dp, 0.0_dp]
    real(dp), parameter :: s(9) = [0.0_dp, 0.0_dp, 0.0_dp, &
         6.795893817828762e-1_dp, 7.335927154545412e-1_dp, 2.7300791126503445e-8_dp, &
         5.633363769884089e-2_dp, 8.329418010347318e-2_dp, 3.0998086065362437e-9_dp]
    real(dp), parameter :: ref(2, 3, 3, 3) = reshape([ &
         0.0_dp, 0.0_dp, 1.3248651857080272e-4_dp, 1.749134568866453e-4_dp, &
         5.725639149311998e-4_dp, 2.1839718683647655e-4_dp, 0.0_dp, 0.0_dp, &
         9.68709519867783e-5_dp, 1.799288855999034e-4_dp, 2.756013023025752e-4_dp, &
         2.048758922399475e-4_dp, 0.0_dp, 0.0_dp, 1.3633414207921677e-4_dp, &
         1.7639908190685705e-4_dp, 5.869367525853311e-4_dp, 2.18597790956663e-4_dp, &
         1.0696693216544464e-4_dp, 3.1120848797635795e-5_dp, 0.0_dp, 0.0_dp, &
         9.525903944990876e-5_dp, 3.14620278660479e-5_dp, 2.266363935956617e-5_dp, &
         2.576613474606177e-5_dp, 0.0_dp, 0.0_dp, 2.6213877617024796e-5_dp, &
         2.650749717675887e-5_dp, 7.897247083391174e-5_dp, 3.082034000400215e-5_dp, &
         0.0_dp, 0.0_dp, 8.286097063005749e-5_dp, 3.121784071500553e-5_dp, &
         3.360625844700155e-4_dp, 2.0912761455866606e-4_dp, 8.051634452673002e-5_dp, &
         1.6892950786581465e-4_dp, 0.0_dp, 0.0_dp, 1.369686071130911e-4_dp, &
         1.8965155637672604e-4_dp, 5.561165924126359e-5_dp, 1.7071051219105373e-4_dp, &
         0.0_dp, 0.0_dp, 2.917206329423286e-4_dp, 2.0852003649231746e-4_dp, &
         7.860008083424414e-5_dp, 1.7000822847300698e-4_dp, 0.0_dp, 0.0_dp], [2, 3, 3, 3])
    complex(c_double_complex), target :: x(3, 3, 3)
    complex(dp) :: r(3, 3, 3)
    real(dp) :: est, e
    integer :: i, st
    logical :: ok

    r = cmplx(ref(1, :, :, :), ref(2, :, :, :), dp)
    ok = .true.
    do i = 5, 6
      o%tol = 10.0_dp**(-2*i)
      x = 1
      st = peakmom_eval_moments_pair(t, s, 2.387630125812092e0_dp, 0.0_dp, 1, 2, o, &
           c_null_ptr, c_loc(x), c_null_ptr, c_null_ptr, est)
      e = maxval(abs(x - r))/maxval(abs(r))
      ok = ok .and. (st.eq.0 .and. e.le.10*o%tol .or. st.eq.5 .and. e.le.10*est)
    end do
    call check(ok, 'common-vertex pair lifted by 3.1e-9 and 2.7e-8: B met or '// &
         'reported against the reference')

! Finished
    return
  end subroutine lifted_vertex


!=========================================================================================
! A source touching the base of t (height 1e-4 over the unit base) from above with a
! vertex 1e-13 and 1e-12 inside t, k = 2.4: the split there leaves a piece of no area to
! rounding (B39: status 4).  Both orders of the pair, A, B, C and D against the touch at
! the base (tol 1e-12): at tol 1e-6 status 0 within 10 tol, at 1e-10 that or status 5
! within 10 est.

  subroutine thin_touch(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: t(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         0.5_dp, 1.0e-4_dp, 0.0_dp]
    real(dp), parameter :: dl(0:4) = [0.0_dp, 1.0e-13_dp, 1.0e-12_dp, 1.0e-13_dp, &
         1.0e-12_dp]
    real(dp), parameter :: tl(0:4) = [1.0e-12_dp, 1.0e-6_dp, 1.0e-6_dp, 1.0e-10_dp, &
         1.0e-10_dp]
    integer, parameter :: lo(4) = [1, 2, 5, 6], hi(4) = [1, 4, 5, 8]
    complex(c_double_complex), target :: x(3, 3, 8, 0:4)
    real(dp) :: s(9), est(0:4), e(4)
    integer :: st(0:4), l, m, f
    logical :: ok

    s = [0.3_dp, 0.0_dp, 0.0_dp, 0.2_dp, 0.4_dp, 0.6_dp, 0.7_dp, -0.3_dp, 0.5_dp]
    ok = .true.
    do l = 1, 2
      do m = 0, 4
        s(2) = dl(m)
        o%tol = tl(m)
        st(m) = peakmom_eval_moments_pair(merge(t, s, l.eq.1), merge(s, t, l.eq.1), &
             2.4_dp, 0.0_dp, 1, 15, o, c_loc(x(1, 1, 1, m)), c_loc(x(1, 1, 2, m)), &
             c_loc(x(1, 1, 5, m)), c_loc(x(1, 1, 6, m)), est(m))
      end do
      ok = ok .and. est(0).le.1.0e-11_dp
      do m = 1, 4
        e = [(maxval(abs(x(:, :, lo(f):hi(f), m) - x(:, :, lo(f):hi(f), 0)))/ &
             maxval(abs(x(:, :, lo(f):hi(f), 0))), f = 1, 4)]
        ok = ok .and. (st(m).eq.0 .and. maxval(e).le.10*tl(m) .or. m.ge.3 .and. &
             st(m).eq.5 .and. maxval(e).le.10*est(m))
      end do
    end do
    call check(ok, 'source touching a thin triangle 1e-13 and 1e-12 inside its base: '// &
         'met at 1e-6, met or reported at 1e-10, against the touch at the base')

! Finished
    return
  end subroutine thin_touch


!=========================================================================================
! B22a's second pair with x and y swapped, s across t within 3.2e-11 of its plane, the
! first vertex of s raised 1e-4 and 1e-3; s with a vertex 2.2e-8 inside the edge of the
! unit triangle t opposite its first vertex, an edge across it, a vertex above; k = 2.4,
! tol 1e-6: the split of one triangle leaves pieces with all three vertices on its edge
! in the plane (B39: B or D alone counted that edge again, 2 to 3.8 off at status 0).  B
! and D of either role alone against D and B of the other transposed, within 10 tol at
! status 0 or 10 est at status 5 of each.

  subroutine flat_piece(o)
    implicit none

! Parameters
    type(peakmom_opts), intent(inout) :: o

! Local variables
    real(dp), parameter :: dz(2) = [1.0000021408542371e-4_dp, 1.0000002140854237e-3_dp]
    real(dp), parameter :: u(9) = [0.5_dp, sqrt(0.75_dp), 0.0_dp, 0.0_dp, 0.0_dp, &
         0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter :: v(9) = [0.7491849611691852_dp, 2.2466386898556785e-8_dp, &
         0.0_dp, 0.8649023005703191_dp, -0.12368374450392557_dp, 0.0_dp, &
         0.023888813978811707_dp, -0.4344368475815801_dp, 0.7751229381122502_dp]
    complex(c_double_complex), target :: x(3, 3, 3, 4)
    real(dp) :: t(9), s(9), est(4), e(4)
    integer :: st(4), m, i
    logical :: ok

    t = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, sqrt(0.75_dp), 0.5_dp, 0.0_dp]
    s = [6.90769465615918e-1_dp, 3.107395425335036e-1_dp, 0.0_dp, &
         7.253135626596068e-1_dp, 1.2187137372887422_dp, 6.78146590826614e-13_dp, &
         -6.438770889626591e-2_dp, 4.1730288303870505e-1_dp, -3.182263272753136e-11_dp]
    o%tol = 1.0e-6_dp
    ok = .true.
    do m = 1, 3
      if (m.le.2) then
        s(3) = dz(m)
      else
        t = u
        s = v
      end if
      do i = 1, 4
        st(i) = peakmom_eval_moments_pair(merge(s, t, i.le.2), merge(t, s, i.le.2), &
             2.4_dp, 0.0_dp, 1, merge(2, 8, mod(i, 2).eq.1), o, c_null_ptr, &
             merge(c_loc(x(1, 1, 1, i)), c_null_ptr, mod(i, 2).eq.1), c_null_ptr, &
             merge(c_null_ptr, c_loc(x(1, 1, 1, i)), mod(i, 2).eq.1), est(i))
        e(i) = merge(o%tol, est(i), st(i).eq.0)
        ok = ok .and. (st(i).eq.0 .or. st(i).eq.5)
      end do
      do i = 1, 2
        ok = ok .and. maxval(abs(x(:, :, :, i) - reshape(x(:, :, :, 5 - i), [3, 3, 3], &
             order=[2, 1, 3])))/maxval(abs(x(:, :, :, 5 - i))).le.10*(e(i) + e(5 - i))
      end do
    end do
    call check(ok, 'pairs whose splits leave pieces flat on an edge: B and D of '// &
         'either role against D and B of the other')

! Finished
    return
  end subroutine flat_piece

end program test_extremes
