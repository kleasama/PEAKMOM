! Rotated source n x f on curved triangles (handbook section 12.12): weights; flat nodes
! against the planar entry with the source n x RWG, all classes; near pair and point
! potentials against fine rules (literals from validation/curved_reference.py rot); frozen
! against forced orders for RWG and tables of order 2, 3; identity terms; static moments
! of high degree; series level of the mild band and its path; status.
! Runs the checks named on the command line.

program test_crot
! Constants
  use, intrinsic :: iso_c_binding, only: c_loc, c_null_ptr, c_ptr, c_double, &
       c_double_complex
  use pm_kinds, only: dp
! Interfaces
  use pm_geom, only: cross3
  use pm_quadrature, only: pm_gauss_1d
  use pm_cnear, only: pm_cnear_static, pm_cnear_nd, pm_cnear_gmax, pm_crot_weights, &
       pm_cnear_src, pm_cnear_setup, pm_cnear_potentials
  use pm_api, only: peakmom_eval_tested_pair_curved, peakmom_eval_point_curved, &
       peakmom_eval_pw_curved
  use pm_curved, only: pm_cfamily, pm_cfamily_set, pm_cfamily_rotate, pm_cpoint, &
       pm_ctested_pair
  use test_common, only: vt, vs, check, rel, blocks, run_checks

  implicit none

! Constant definitions
  complex(dp), parameter :: kc = (1.5_dp, 0.3_dp)
! Families of the entry.
  integer, parameter :: tables = 0, rwg = 1, nxrwg = 2, nxtables = 3
! Near pair: source = test triangle moved by near_shift; mid-node shifts near_bulge.
  real(dp), parameter :: near_shift(3) = [0.1_dp, 0.05_dp, 0.2_dp]
  real(dp), parameter :: near_bulge(2) = [0.08_dp, 0.06_dp]
! Field points: heights above the centroid of the source (near, far).
  real(dp), parameter :: hs(2) = [0.15_dp, 1.5_dp]
! Flat touching triangles: fa, edge neighbour fb, vertex neighbour fc.
  real(dp), parameter :: fa(9) = [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.1_dp, &
       0.3_dp, 0.9_dp, 0.05_dp]
  real(dp), parameter :: fb(9) = [1.0_dp, 0.0_dp, 0.1_dp, 1.2_dp, 0.9_dp, -0.2_dp, &
       0.3_dp, 0.9_dp, 0.05_dp]
  real(dp), parameter :: fc(9) = [0.0_dp, 0.0_dp, 0.0_dp, -0.7_dp, 0.6_dp, 0.2_dp, &
       -0.5_dp, -0.6_dp, 0.1_dp]
! Curved touching triangles on z = z0 + (x^2 + 0.7 y^2) / 4: points, triangles (1, 2
! share an edge; 1, 3 a vertex).
  real(dp), parameter :: pt(3, 6) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
       0.1_dp, 0.3_dp, 0.9_dp, 0.05_dp, 1.2_dp, 0.9_dp, -0.2_dp, -0.7_dp, 0.6_dp, &
       0.2_dp, -0.5_dp, -0.6_dp, 0.1_dp], [3, 6])
  integer, parameter :: tt(3, 3) = reshape([1, 2, 3, 2, 4, 3, 1, 5, 6], [3, 3])
! n x RWG on the test triangle of the near pair at k = kc, rule 96: A, Phi, grad Phi, C at
! the two points.
  complex(dp), parameter :: refa(3, 3, 2) = reshape([ &
       (-7.702594275545e-02_dp, -2.955462411144e-02_dp), &
       (6.896284159492e-02_dp, 2.643747424922e-02_dp), &
       (3.067431552638e-02_dp, 1.175705062576e-02_dp), &
       (-3.081498191417e-02_dp, -1.184522193565e-02_dp), &
       (-1.004354354603e-01_dp, -3.843189067179e-02_dp), &
       (-2.645971119780e-02_dp, -1.009663406134e-02_dp), &
       (1.029846065082e-01_dp, 3.936363517962e-02_dp), &
       (3.330907768336e-02_dp, 1.277474967775e-02_dp), &
       (-3.040332626648e-03_dp, -1.164857848328e-03_dp), &
       (5.782607573049e-03_dp, -8.176183592228e-03_dp), &
       (-5.167026256037e-03_dp, 7.313972344928e-03_dp), &
       (-2.297490603704e-03_dp, 3.252638416207e-03_dp), &
       (2.323729497381e-03_dp, -3.277015667513e-03_dp), &
       (7.500134915153e-03_dp, -1.063279170718e-02_dp), &
       (1.964717104050e-03_dp, -2.793541849722e-03_dp), &
       (-7.673933056439e-03_dp, 1.089102748443e-02_dp), &
       (-2.499533224706e-03_dp, 3.534390311461e-03_dp), &
       (2.273053988876e-04_dp, -3.222410048122e-04_dp)], [3, 3, 2])
  complex(dp), parameter :: refphi(3, 2) = reshape([ &
       (1.933858513779e-05_dp, 1.977747472247e-06_dp), &
       (-7.265341025689e-05_dp, -7.115507264437e-06_dp), &
       (5.304871603260e-05_dp, 5.110503841404e-06_dp), &
       (6.595036638255e-07_dp, 6.067037904487e-07_dp), &
       (-2.329728945745e-06_dp, -2.136323588233e-06_dp), &
       (1.660622138443e-06_dp, 1.520625855407e-06_dp)], [3, 2])
  complex(dp), parameter :: refg(3, 3, 2) = reshape([ &
       (1.730496302761e-02_dp, 1.020232818879e-03_dp), &
       (-1.497147024528e-02_dp, -9.183874281462e-04_dp), &
       (-6.752995834321e-03_dp, -4.083280458151e-04_dp), &
       (8.356183057258e-03_dp, 4.126081354841e-04_dp), &
       (2.355393460708e-02_dp, 1.395062400633e-03_dp), &
       (6.136610540853e-03_dp, 3.714819817965e-04_dp), &
       (-2.496917486193e-02_dp, -1.456253923823e-03_dp), &
       (-8.758958919654e-03_dp, -4.591566489706e-04_dp), &
       (4.750830331651e-04_dp, 4.513421965370e-05_dp), &
       (8.600053871566e-05_dp, 2.514329633771e-04_dp), &
       (-7.718125387530e-05_dp, -2.285581586318e-04_dp), &
       (-3.581541604739e-05_dp, -1.015242620310e-04_dp), &
       (3.532740276772e-05_dp, 9.645981869415e-05_dp), &
       (1.159054855544e-04_dp, 3.436897642754e-04_dp), &
       (3.591736066067e-05_dp, 9.292475276184e-05_dp), &
       (-1.227133104188e-04_dp, -3.574314094564e-04_dp), &
       (-3.758459772902e-05_dp, -1.090225338427e-04_dp), &
       (4.409012396474e-07_dp, 1.166772295061e-05_dp)], [3, 3, 2])
  complex(dp), parameter :: refc(3, 3, 2) = reshape([ &
       (2.281737943802e-01_dp, 3.874025542390e-03_dp), &
       (1.610428462906e-01_dp, -5.264736141542e-04_dp), &
       (2.102832018889e-01_dp, 1.093086045581e-02_dp), &
       (-2.620985541245e-01_dp, -2.154498405369e-03_dp), &
       (2.056455709036e-02_dp, -2.165139718833e-03_dp), &
       (2.253598624294e-01_dp, 1.081908977055e-02_dp), &
       (1.051214361425e-01_dp, 2.301460725333e-03_dp), &
       (-3.192077822504e-01_dp, -6.256320506193e-03_dp), &
       (7.330181138206e-02_dp, 8.822950163068e-03_dp), &
       (6.219232669985e-03_dp, 1.578891941487e-02_dp), &
       (6.055495239931e-03_dp, 1.523101236878e-02_dp), &
       (2.004034456798e-03_dp, 5.462097347153e-03_dp), &
       (-8.346732406842e-03_dp, -2.103832994716e-02_dp), &
       (1.884955628274e-03_dp, 4.699260561944e-03_dp), &
       (2.576040350194e-03_dp, 6.873919993378e-03_dp), &
       (2.633631223755e-03_dp, 6.719826260555e-03_dp), &
       (-8.310736644649e-03_dp, -2.107457252121e-02_dp), &
       (-1.917964644716e-03_dp, -4.507474352684e-03_dp)], [3, 3, 2])
! Near pair, source n x RWG, at k = kc by the rules 40 (test), 96 (source): L, nL, K, nK.
  complex(dp), parameter :: refb(3, 3, 4) = reshape([ &
       (2.089028456599e-04_dp, -4.679643909610e-04_dp), &
       (2.539034305726e-02_dp, -2.470692850313e-02_dp), &
       (-2.476177497851e-02_dp, 2.404661100670e-02_dp), &
       (-2.641210192244e-02_dp, 2.703585311309e-02_dp), &
       (-1.215560110979e-03_dp, 2.727419597236e-03_dp), &
       (2.443498103131e-02_dp, -2.565858093943e-02_dp), &
       (2.593958420849e-02_dp, -2.673073221053e-02_dp), &
       (-2.460909924335e-02_dp, 2.608749819191e-02_dp), &
       (9.781363615242e-04_dp, -2.180390289962e-03_dp), &
       (3.003460045143e-02_dp, -3.137961172446e-02_dp), &
       (-1.153633280460e-02_dp, 8.294143187272e-03_dp), &
       (-1.232192983630e-02_dp, 8.745118767259e-03_dp), &
       (-1.314907597484e-02_dp, 1.276731489265e-02_dp), &
       (3.037153416404e-02_dp, -3.199095351833e-02_dp), &
       (-1.490251896888e-02_dp, 1.229618948909e-02_dp), &
       (-1.431468852056e-02_dp, 1.415538336828e-02_dp), &
       (-1.530006429428e-02_dp, 1.329150087196e-02_dp), &
       (3.025534119626e-02_dp, -3.171564216698e-02_dp), &
       (-6.952195849383e-02_dp, -4.369325037474e-03_dp), &
       (1.385982113868e-02_dp, 1.085762950015e-03_dp), &
       (1.537254567774e-02_dp, 1.211270347012e-03_dp), &
       (2.503990936788e-02_dp, 1.511181781865e-03_dp), &
       (-7.090779753765e-02_dp, -4.114453507051e-03_dp), &
       (2.397118802420e-02_dp, 1.776277968948e-03_dp), &
       (2.883568601540e-02_dp, 1.728462751114e-03_dp), &
       (2.638805973561e-02_dp, 1.873060442590e-03_dp), &
       (-7.003567927568e-02_dp, -4.051400750725e-03_dp), &
       (1.104954380592e-03_dp, 3.093370153085e-05_dp), &
       (5.103910187094e-02_dp, 3.346337243960e-03_dp), &
       (-4.889861404365e-02_dp, -3.233334343666e-03_dp), &
       (-5.805097934925e-02_dp, -3.511121511965e-03_dp), &
       (-8.120803876604e-03_dp, -2.030687684397e-04_dp), &
       (5.182145910403e-02_dp, 3.108913875099e-03_dp), &
       (5.697794890081e-02_dp, 3.440373885624e-03_dp), &
       (-5.319991933326e-02_dp, -3.154870298552e-03_dp), &
       (6.743135671252e-03_dp, 1.684590213960e-04_dp)], [3, 3, 4])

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

    p = ichar(name(len(name):)) - ichar('0')
    select case (name)
    case ('weights')
      call weights()
    case ('flat_1', 'flat_2', 'flat_3', 'flat_4', 'flat_5')
      call flat(p)
    case ('near_reference')
      call near_reference()
    case ('near_orders')
      call near_orders()
    case ('point_reference')
      call point_reference()
    case ('touch_1', 'touch_2', 'touch_3')
      call touch(p)
    case ('tables_1', 'tables_2', 'tables_3')
      call table_orders(p)
    case ('static_high')
      call static_high()
    case ('mild_1', 'mild_2')
      call mild(p)
    case ('mild_path')
      call mild_path()
    case ('status')
      call status()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! Nodes (3, 6) of the triangle v: vertices, then the mid node of the edge opposite vertex
! l, moved by b along the unit normal.

  pure function cnodes(v, b) result(x)
    implicit none

! Parameters
    real(dp), intent(in) :: v(9)
    real(dp), value :: b
    real(dp) :: x(3, 6)

! Local variables
    real(dp) :: n(3)
    integer :: l

    x(:, 1:3) = reshape(v, [3, 3])
    n = cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1))
    n = n/norm2(n)
    do l = 1, 3
      x(:, 3 + l) = (x(:, mod(l, 3) + 1) + x(:, mod(l + 1, 3) + 1))/2 + b*n
    end do

! Finished
    return
  end function cnodes


!=========================================================================================
! Nodes (3, 6) of triangle it of the curved touching set.

  pure function snodes(it) result(x)
    implicit none

! Parameters
    integer, value :: it
    real(dp) :: x(3, 6)

! Local variables
    integer :: l

    do l = 1, 3
      x(:, l) = surf(pt(:, tt(l, it)))
    end do
    do l = 1, 3
      x(:, 3 + l) = surf((x(:, mod(l, 3) + 1) + x(:, mod(l + 1, 3) + 1))/2)
    end do

! Finished
    return
  end function snodes


!=========================================================================================
! Point y moved in z by (y1^2 + 0.7 y2^2) / 4.

  pure function surf(y) result(s)
    implicit none

! Parameters
    real(dp), intent(in) :: y(3)
    real(dp) :: s(3)

    s = [y(1), y(2), y(3) + 0.25_dp*(y(1)**2 + 0.7_dp*y(2)**2)]

! Finished
    return
  end function surf


!=========================================================================================
! Status of the blocks of the curved pair xt, xs with the source n x RWG.

  integer function rblocks(xt, xs, kk, ops, order, z, r)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    complex(dp), value :: kk
    integer, value :: ops, order
    complex(c_double_complex), intent(inout), target :: z(3, 3, 4)
    real(c_double), intent(inout), target :: r(3, 3, 2)

    rblocks = peakmom_eval_tested_pair_curved(xt, xs, kk%re, kk%im, rwg, nxrwg, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, order, c_loc(z(1, 1, 1)), &
         c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
         c_loc(r(1, 1, 2)))

! Finished
    return
  end function rblocks


!=========================================================================================
! Weights of n x RWG at a point: w (1:3) = n x J fh within 1e-12; the divergence equals
! -(d1 F2 - d2 F1), F_c = j_c . J fh / |j1 x j2|, by central differences within 1e-7;
! flat triangle: divergence zero.

  subroutine weights()
    implicit none

! Local variables
    real(dp), parameter :: u(2) = [0.3_dp, 0.25_dp], h = 1.0e-5_dp
    real(dp), parameter :: ua(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp], [2, 3])
    type(pm_cfamily) :: fam
    real(dp) :: e3(1, 1, 1), e2(1, 1), w(3, 4), y(3), j1(3), j2(3), n(3), b(3), l, fd
    real(dp) :: f(2, -1:1, 2), err(2)
    integer :: st, a, i, s

    call pm_cfamily_set(cnodes(vt, 0.08_dp), 1, 3, .true., e3, e2, fam, st)
    call pm_cfamily_rotate(fam)
    call check(st.eq.0 .and. fam%rot, 'rotated family: status')
    call pm_crot_weights(fam%c, 1, 3, fam%fm, u, w)
    err = 0
    do a = 1, 3
      l = norm2(fam%v(:, mod(a, 3) + 1) - fam%v(:, mod(a + 1, 3) + 1))
      ! Covariant components at u + s h e_i.
      do i = 1, 2
        do s = -1, 1
          call pm_cpoint(fam%c, u(1) + merge(s*h, 0.0_dp, i.eq.1), u(2) + &
               merge(s*h, 0.0_dp, i.eq.2), y, j1, j2)
          b = l*((u(1) + merge(s*h, 0.0_dp, i.eq.1) - ua(1, a))*j1 + &
               (u(2) + merge(s*h, 0.0_dp, i.eq.2) - ua(2, a))*j2)
          n = cross3(j1, j2)
          f(:, s, i) = [dot_product(j1, b), dot_product(j2, b)]/norm2(n)
          if (s.eq.0) err(1) = max(err(1), maxval(abs(w(a, 1:3) - cross3(n, b)/norm2(n))))
        end do
      end do
      fd = -((f(2, 1, 1) - f(2, -1, 1)) - (f(1, 1, 2) - f(1, -1, 2)))/(2*h)
      err(2) = max(err(2), abs(w(a, 4) - fd))
    end do
    call check(err(1).lt.1.0e-12_dp, 'rotated weights equal n x J fh')
    call check(err(2).lt.1.0e-7_dp .and. maxval(abs(w(:, 4))).gt.1.0e-2_dp, &
         'rotated divergence equals the differences of the covariant components')
    call pm_cfamily_set(cnodes(vt, 0.0_dp), 1, 3, .true., e3, e2, fam, st)
    call pm_cfamily_rotate(fam)
    call pm_crot_weights(fam%c, 1, 3, fam%fm, u, w)
    call check(maxval(abs(w(:, 4))).lt.1.0e-12_dp, 'flat triangle: divergence zero')

! Finished
    return
  end subroutine weights


!=========================================================================================
! Flat nodes, source n x RWG: the four blocks and the identity terms equal the planar
! entry.  ic = 1 self, 2 edge, 3 vertex (1e-8), 4 near, 5 far (1e-6).

  subroutine flat(ic)
    implicit none

! Parameters
    integer, value :: ic

! Local variables
    complex(dp) :: z(3, 3, 4), zp(3, 3, 4)
    real(dp) :: r(3, 3, 2), rp(3, 3, 2), t(9), s(9), big, tol
    integer :: st, op

    t = fa
    s = fa
    if (ic.eq.2) s = fb
    if (ic.eq.3) s = fc
    if (ic.ge.4) t = vt
    if (ic.eq.4) s = vt + [near_shift, near_shift, near_shift]
    if (ic.eq.5) s = vs
    tol = merge(1.0e-8_dp, 1.0e-6_dp, ic.le.3)
    st = blocks(t, s, kc, rwg, nxrwg, 15, 0, zp, rp)
    st = st + rblocks(cnodes(t, 0.0_dp), cnodes(s, 0.0_dp), kc, 15, 0, z, r)
    call check(st.eq.0, 'flat pair, rotated source: status')
    big = maxval(abs(zp(:, :, 1)))
    do op = 1, 4
      call check(maxval(abs(z(:, :, op) - zp(:, :, op))).lt.tol*big, &
           'flat pair, rotated source, equals the planar entry: '// &
           'L nLK nK'(2*op - 1:2*op))
    end do
    call check(maxval(abs(r - rp)).lt.1.0e-12_dp, 'identity terms equal the planar entry')
    call check(ic.ne.1 .or. maxval(abs(rp)).gt.1.0e-3_dp, 'self pair: identity terms set')

! Finished
    return
  end subroutine flat


!=========================================================================================
! Curved near pair, source n x RWG, frozen orders: the four blocks equal the fine rules
! within 1e-9.

  subroutine near_reference()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st, op

    st = rblocks(cnodes(vt, near_bulge(1)), cnodes(vt + [near_shift, near_shift, &
         near_shift], near_bulge(2)), kc, 15, 0, z, r)
    call check(st.eq.0, 'near pair, rotated source: status')
    do op = 1, 4
      call check(rel([z(:, :, op)], [refb(:, :, op)]).lt.1.0e-9_dp, &
           'near pair, rotated source, equals the fine rules: '// &
           'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine near_reference


!=========================================================================================
! Close curved pair (gap 0.03), source n x RWG, k = 6: the frozen orders equal order 28
! within 1e-7; the fast preset at k = kc within 1e-3.

  subroutine near_orders()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    complex(dp), parameter :: kh = (6.0_dp, 0.0_dp)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st, op

    xt = cnodes(vt, near_bulge(1))
    xs = cnodes(vt, near_bulge(1))
    xs(3, :) = xs(3, :) + 0.03_dp
    st = rblocks(xt, xs, kh, 15, 0, z, r) + rblocks(xt, xs, kh, 15, 28, zr, r)
    call check(st.eq.0, 'close pair, rotated source: status')
    do op = 1, 4
      call check(rel([z(:, :, op)], [zr(:, :, op)]).lt.1.0e-7_dp, &
           'close pair, rotated source: frozen orders equal order 28: '// &
           'L nLK nK'(2*op - 1:2*op))
    end do
    st = rblocks(xt, xs, kc, 15, -1, z, r) + rblocks(xt, xs, kc, 15, 28, zr, r)
    call check(st.eq.0 .and. rel([z], [zr]).lt.1.0e-3_dp .and. &
         rel([z], [zr]).gt.1.0e-12_dp, 'close pair, rotated source: fast preset')

! Finished
    return
  end subroutine near_orders


!=========================================================================================
! Potentials of n x RWG at a near and a far point equal the rule 96: near 2e-6, far 5e-7.

  subroutine point_reference()
    implicit none

! Local variables
    complex(dp) :: a(3, 3, 2), phi(3, 2), g(3, 3, 2), c(3, 3, 2)
    real(dp) :: x(3, 6), nn(3), pts(3, 2), tol, sa, sc
    integer :: st, i

    x = cnodes(vt, near_bulge(1))
    nn = cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1))
    do i = 1, 2
      pts(:, i) = sum(x(:, 1:3), 2)/3 + hs(i)*nn/norm2(nn)
    end do
    st = peakmom_eval_point_curved(x, kc%re, kc%im, nxrwg, 1, 3, c_null_ptr, c_null_ptr, &
         2, pts, 0, a, phi, g, c)
    call check(st.eq.0, 'rotated point potentials: status')
    ! Phi is small against A (zero on a flat triangle): bounds on the scale of A and C.
    do i = 1, 2
      tol = merge(2.0e-6_dp, 5.0e-7_dp, i.eq.1)
      sa = tol*maxval(abs(refa(:, :, i)))
      sc = tol*maxval(abs(refc(:, :, i)))
      call check(maxval(abs(a(:, :, i) - refa(:, :, i))).lt.sa, 'A equals the rule')
      call check(maxval(abs(phi(:, i) - refphi(:, i))).lt.sa, 'Phi equals the rule')
      call check(maxval(abs(g(:, :, i) - refg(:, :, i))).lt.sc, &
           'grad Phi equals the rule')
      call check(maxval(abs(c(:, :, i) - refc(:, :, i))).lt.sc, 'C equals the rule')
    end do
    call check(maxval(abs(refphi)).gt.1.0e-5_dp, 'Phi of the rotated source is not zero')

! Finished
    return
  end subroutine point_reference


!=========================================================================================
! Curved touching pair, source n x RWG (is = 1 self, 2 edge, 3 vertex): the frozen orders
! equal order 24 within 1e-7.  Self pair: i4K = -i4nK and i4nK = i4K of the plain source.

  subroutine touch(is)
    implicit none

! Parameters
    integer, value :: is

! Local variables
    complex(dp), target :: z(3, 3, 4), zr(3, 3, 4)
    real(dp), target :: r(3, 3, 2), rr(3, 3, 2)
    real(dp) :: big
    integer :: st, op

    st = rblocks(snodes(1), snodes(is), kc, 15, 0, z, r)
    st = st + rblocks(snodes(1), snodes(is), kc, 15, 24, zr, rr)
    call check(st.eq.0, 'curved touching pair, rotated source: status')
    big = maxval(abs(zr(:, :, 1)))
    do op = 1, 4
      call check(maxval(abs(z(:, :, op) - zr(:, :, op))).lt.1.0e-7_dp*big, &
           'curved touching pair, rotated source: frozen orders equal order 24: '// &
           'L nLK nK'(2*op - 1:2*op))
    end do
    if (is.eq.1) then
      st = peakmom_eval_tested_pair_curved(snodes(1), snodes(1), kc%re, kc%im, rwg, rwg, &
           1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, 12, 0, c_null_ptr, &
           c_null_ptr, c_loc(zr(1, 1, 3)), c_loc(zr(1, 1, 4)), c_loc(rr(1, 1, 1)), &
           c_loc(rr(1, 1, 2)))
      call check(st.eq.0 .and. maxval(abs(r(:, :, 1) + rr(:, :, 2))).lt.1.0e-12_dp .and. &
           maxval(abs(r(:, :, 2) - rr(:, :, 1))).lt.1.0e-12_dp .and. &
           maxval(abs(r)).gt.1.0e-3_dp, 'identity terms of the rotated source')
    else
      call check(all(abs(r).le.0.0_dp), 'identity terms are zero')
    end if

! Finished
    return
  end subroutine touch


!=========================================================================================
! Caller tables of f for the source n x f.  p = 1: the RWG tables give the blocks of
! NXRWG (1e-13), with no divergence table.  Tables of order p with nbf = 4: self, vertex
! and near pair at the frozen orders equal order 24 within 1e-6.

  subroutine table_orders(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    integer, parameter :: nb = 4
    real(dp), parameter :: ua(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         1.0_dp], [2, 3])
    real(dp), target :: fh(2, (p + 1)*(p + 2)/2, nb), dh((p + 1)*(p + 2)/2, nb)
    real(dp), target :: r(nb, nb, 2), f1(2, 3, 3)
    complex(dp), target :: z(nb, nb, 4), zr(nb, nb, 4), y(3, 3, 4)
    complex(dp) :: yr(3, 3, 4)
    real(dp) :: xt(3, 6), xs(3, 6), rr(3, 3, 2), l
    integer :: m, a, j, st, op, ic, io

    m = (p + 1)*(p + 2)/2
    if (p.eq.1) then
      xt = cnodes(vt, near_bulge(1))
      xs = cnodes(vt + [near_shift, near_shift, near_shift], near_bulge(2))
      do a = 1, 3
        l = norm2(xs(:, mod(a, 3) + 1) - xs(:, mod(a + 1, 3) + 1))
        do j = 1, 3
          f1(:, j, a) = l*(ua(:, j) - ua(:, a))
        end do
      end do
      st = peakmom_eval_tested_pair_curved(xt, xs, kc%re, kc%im, rwg, nxtables, 1, 3, 3, &
           c_null_ptr, c_null_ptr, c_loc(f1(1, 1, 1)), c_null_ptr, 15, 0, &
           c_loc(y(1, 1, 1)), c_loc(y(1, 1, 2)), c_loc(y(1, 1, 3)), c_loc(y(1, 1, 4)), &
           c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
      st = st + rblocks(xt, xs, kc, 15, 0, yr, rr)
      call check(st.eq.0 .and. rel([y], [yr]).lt.1.0e-13_dp, &
           'rotated RWG tables equal NXRWG')
    end if
    do a = 1, nb
      do j = 1, m
        fh(:, j, a) = [sin(1.3_dp*j + 0.7_dp*a), cos(0.9_dp*j - 1.1_dp*a)]
        dh(j, a) = sin(0.4_dp*j*a)
      end do
    end do
    do ic = 1, 3
      xt = snodes(1)
      xs = snodes(merge(1, 3, ic.eq.1))
      if (ic.eq.3) then
        xt = cnodes(vt, near_bulge(1))
        xs = cnodes(vt + [near_shift, near_shift, near_shift], near_bulge(2))
      end if
      do io = 1, 2
        st = peakmom_eval_tested_pair_curved(xt, xs, kc%re, kc%im, tables, nxtables, p, &
             nb, nb, c_loc(fh(1, 1, 1)), c_loc(dh(1, 1)), c_loc(fh(1, 1, 1)), &
             c_loc(dh(1, 1)), 15, merge(0, 24, io.eq.1), c_loc(zr(1, 1, 1)), &
             c_loc(zr(1, 1, 2)), c_loc(zr(1, 1, 3)), c_loc(zr(1, 1, 4)), &
             c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
        call check(st.eq.0, 'rotated tables: status')
        if (io.eq.1) z = zr
      end do
      do op = 1, 4
        call check(rel([z(:, :, op)], [zr(:, :, op)]).lt.1.0e-6_dp, &
             'rotated tables: frozen orders equal order 24: '//'L nLK nK'(2*op - 1:2*op))
      end do
    end do

! Finished
    return
  end subroutine table_orders


!=========================================================================================
! Static moments M^d_ab at the degrees of the rotated source (p = 1: a + b <= 21 at
! d = -11), d = -11 to 9, against a composite Gauss rule within 1e-9 of the largest
! moment of each d; point above the triangle.

  subroutine static_high()
    implicit none

! Local variables
    integer, parameter :: np = 12, ng = 24
    integer, parameter :: lo(0:pm_cnear_nd) = [12, 9, 6, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    integer, parameter :: hi(0:pm_cnear_nd) = [21, 19, 17, 15, 13, 11, 9, 7, 5, 3, 1, &
         -1, -1]
    real(dp), parameter :: tri(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.2_dp, &
         0.9_dp], [2, 3])
    real(dp), parameter :: org(2) = [0.3_dp, 0.25_dp], hw = 0.05_dp
    real(dp) :: md(0:pm_cnear_gmax, 0:pm_cnear_gmax, 0:pm_cnear_nd)
    real(dp) :: mq(0:pm_cnear_gmax, 0:pm_cnear_gmax, 0:pm_cnear_nd)
    real(dp) :: g(ng), gw(ng), pv(2, 3), u, v, s(2), wq, rr, err, big, p1(0:21), p2(0:21)
    integer :: iu, iv, i, j, id, a, b, st
    logical :: ok

    do i = 1, 3
      pv(:, i) = tri(:, i) - org
    end do
    call pm_cnear_static(pv, hw, lo, hi, md)
    call pm_gauss_1d(ng, g, gw, st)
    mq = 0
    p1(0) = 1
    p2(0) = 1
    do iu = 1, np
      do iv = 1, np
        do i = 1, ng
          do j = 1, ng
            u = (iu - 1 + g(i))/np
            v = (iv - 1 + g(j))/np
            s = pv(:, 1) + u*(1 - v)*(pv(:, 2) - pv(:, 1)) + u*v*(pv(:, 3) - pv(:, 1))
            wq = 0.9_dp*u*gw(i)*gw(j)/np**2
            rr = sqrt(hw**2 + s(1)**2 + s(2)**2)
            do a = 1, 21
              p1(a) = p1(a - 1)*s(1)
              p2(a) = p2(a - 1)*s(2)
            end do
            do id = 0, 10
              do a = 0, hi(id)
                do b = max(lo(id) - a, 0), hi(id) - a
                  mq(a, b, id) = mq(a, b, id) + wq*p1(a)*p2(b)*rr**(2*id - 11)
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    ok = .true.
    do id = 0, 10
      err = 0
      big = 0
      do a = 0, hi(id)
        do b = max(lo(id) - a, 0), hi(id) - a
          if (a + b.eq.0 .and. id.lt.4) cycle
          err = max(err, abs(md(a, b, id) - mq(a, b, id)))
          big = max(big, abs(mq(a, b, id)))
        end do
      end do
      ok = ok .and. err.lt.1.0e-9_dp*big
    end do
    call check(ok, 'static moments of high degree against a composite rule')

! Finished
    return
  end subroutine static_high


!=========================================================================================
! Series level by the sagitta / chord q of the source: 1 at q = 0.012, 0 at q = 0.018.
! Mild source (q = 0.012), family RWG (ifam 1) or n x RWG (ifam 2): point potentials of
! the frozen rule equal the remainder rule 32 x 32 within 1e-8, heights 1e-4 to 1e-2.

  subroutine mild(ifam)
    implicit none

! Parameters
    integer, value :: ifam

! Local variables
    real(dp), parameter :: hp(3) = [0.0001_dp, 0.001_dp, 0.01_dp]
    type(pm_cnear_src), allocatable :: src
    type(pm_cfamily) :: fam
    complex(dp) :: a(3, 3, 3, 2), phi(3, 3, 2), g(3, 3, 3, 2), c(3, 3, 3, 2)
    real(dp) :: x(3, 6), nn(3), pts(3, 3), e3(1, 1, 1), e2(1, 1), e, sc
    integer :: st, i, j

    allocate (src)
    e = minval([norm2(vt(4:6) - vt(1:3)), norm2(vt(7:9) - vt(4:6)), &
         norm2(vt(1:3) - vt(7:9))])
    do i = 1, 2
      x = cnodes(vt, 0.006_dp*(i + 1)*e)
      call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
      call pm_cnear_setup(fam%c, 1, 3, fam%fh, fam%dh, kc, 12, .true., ifam.eq.2, src)
      call check(src%lv.eq.2 - i, 'series level of the sagitta')
    end do
    x = cnodes(vt, 0.012_dp*e)
    nn = cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1))
    do i = 1, 3
      pts(:, i) = sum(x(:, 4:6), 2)/3 + hp(i)*nn/norm2(nn)
    end do
    do j = 1, 2
      st = peakmom_eval_point_curved(x, kc%re, kc%im, merge(rwg, nxrwg, ifam.eq.1), 1, &
           3, c_null_ptr, c_null_ptr, 3, pts, merge(0, 32, j.eq.1), a(:, :, :, j), &
           phi(:, :, j), g(:, :, :, j), c(:, :, :, j))
      call check(st.eq.0, 'mild band: status')
    end do
    do i = 1, 3
      sc = 1.0e-8_dp*maxval(abs(a(:, :, i, 2)))
      call check(maxval(abs(a(:, :, i, 1) - a(:, :, i, 2))).lt.sc, 'mild band: A')
      call check(maxval(abs(phi(:, i, 1) - phi(:, i, 2))).lt.sc, 'mild band: Phi')
      sc = 1.0e-8_dp*maxval(abs(c(:, :, i, 2)))
      call check(maxval(abs(g(:, :, i, 1) - g(:, :, i, 2))).lt.sc, 'mild band: grad Phi')
      call check(maxval(abs(c(:, :, i, 1) - c(:, :, i, 2))).lt.sc, 'mild band: C')
    end do

! Finished
    return
  end subroutine mild


!=========================================================================================
! Path of the mild series level (q = 0.012, 19 of 24 terms): checksums of A, Phi, grad
! Phi, C at three points (remainder 8 x 8; RWG and n x RWG; gradient kernel on and off)
! and of the blocks of a near pair (order 8; ops 1 and 15) equal the literals within
! 1e-11.  Literals: this path; remainder 32 differs by <= 9e-10, the pair at order 24 by
! <= 2e-8.  Forms c3^3, c3 c4 left out: 5e-8 to 1e-7 (review T1).

  subroutine mild_path()
    implicit none

! Local variables
    real(dp), parameter :: hp(3) = [0.001_dp, 0.01_dp, 0.05_dp]
    real(dp), parameter :: dx(3, 3) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.2_dp, -0.1_dp, &
         0.0_dp, -0.3_dp, 0.1_dp, 0.0_dp], [3, 3])
    ! Checksums (A, Phi, grad Phi, C) of plain g on, off; rotated g on, off.
    complex(dp), parameter :: refm(4, 4) = reshape([ &
         (-2.212964113092e+00_dp, -8.676554429392e-01_dp), &
         (1.060835632833e+01_dp, 4.202033752431e+00_dp), &
         (1.783735168676e+01_dp, 1.290080000070e-02_dp), &
         (-4.006425639243e+00_dp, -4.021441588975e-02_dp), &
         (-2.212964113092e+00_dp, -8.676554429392e-01_dp), &
         (1.060835632833e+01_dp, 4.202033752431e+00_dp), &
         (0.000000000000e+00_dp, 0.000000000000e+00_dp), &
         (0.000000000000e+00_dp, 0.000000000000e+00_dp), &
         (8.845767847006e-01_dp, 3.620509927915e-01_dp), &
         (5.148962210091e-05_dp, 1.303510052727e-05_dp), &
         (1.374316498896e-03_dp, -3.456791415750e-04_dp), &
         (8.237933024545e+00_dp, 3.721505537885e-01_dp), &
         (8.845767847006e-01_dp, 3.620509927915e-01_dp), &
         (5.148962210091e-05_dp, 1.303510052727e-05_dp), &
         (0.000000000000e+00_dp, 0.000000000000e+00_dp), &
         (0.000000000000e+00_dp, 0.000000000000e+00_dp)], [4, 4])
    ! Checksums of L (ops 1), then L, nL, K, nK (ops 15).
    complex(dp), parameter :: refp(5) = [ &
         (-2.395951871998e+00_dp, 7.029153200259e+00_dp), &
         (-2.395951871998e+00_dp, 7.029153200259e+00_dp), &
         (-8.102154322112e-03_dp, -4.011801762352e-02_dp), &
         (3.773698506807e-02_dp, 1.575518704085e-03_dp), &
         (3.652624769307e-01_dp, 2.850422248201e-03_dp)]
    type(pm_cnear_src), allocatable :: src
    type(pm_cfamily) :: fam
    complex(c_double_complex), target :: z(3, 3, 4)
    real(c_double), target :: r(3, 3, 2)
    complex(dp) :: a(3, 3), phi(3), g(3, 3), c(3, 3), s(4), sp(5)
    real(dp) :: x(3, 6), xs(3, 6), nn(3), pt3(3), e3(1, 1, 1), e2(1, 1), e, sc, wv(3, 3)
    integer :: st, i, j, ic, op
    logical :: ok, grad

    allocate (src)
    do j = 1, 3
      do i = 1, 3
        wv(i, j) = i + 3*j - 3
      end do
    end do
    e = minval([norm2(vt(4:6) - vt(1:3)), norm2(vt(7:9) - vt(4:6)), &
         norm2(vt(1:3) - vt(7:9))])
    x = cnodes(vt, 0.012_dp*e)
    nn = cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1))
    nn = nn/norm2(nn)
    call pm_cfamily_set(x, 1, 3, .true., e3, e2, fam, st)
    do ic = 1, 4
      grad = mod(ic, 2).eq.1
      call pm_cnear_setup(fam%c, 1, 3, fam%fh, fam%dh, kc, 8, grad, ic.gt.2, src)
      call check(src%lv.eq.1, 'mild path: series level 1')
      s = 0
      do i = 1, 3
        pt3 = sum(x(:, 4:6), 2)/3 + dx(:, i) + hp(i)*nn
        call pm_cnear_potentials(src, pt3, a, phi, g, c, ok)
        call check(ok, 'mild path: metric')
        s(1) = s(1) + sum(wv*a)
        s(2) = s(2) + sum(wv(1, :)*phi)
        if (grad) s(3) = s(3) + sum(wv*g)
        if (grad) s(4) = s(4) + sum(wv*c)
      end do
      ! Scale of a pair (A, Phi), (grad Phi, C): Phi of n x f is small against A.
      do j = 1, merge(4, 2, grad)
        sc = maxval(abs(refm(2*((j + 1)/2) - 1:2*((j + 1)/2), ic)))
        call check(abs(s(j) - refm(j, ic)).lt.1.0e-11_dp*sc, &
             'mild path: checksum '//'A   Phi gPhiC   '(4*j - 3:4*j))
      end do
    end do
    xs = x
    do i = 1, 6
      xs(:, i) = x(:, i) + near_shift
    end do
    do i = 1, 2
      op = merge(1, 15, i.eq.1)
      st = peakmom_eval_tested_pair_curved(cnodes(vt, near_bulge(1)), xs, kc%re, kc%im, &
           rwg, rwg, 1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, op, 8, &
           c_loc(z(1, 1, 1)), c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), &
           c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
      call check(st.eq.0, 'mild path: near pair status')
      do j = 1, merge(1, 4, i.eq.1)
        sp(j + i - 1) = sum(wv*z(:, :, j))
      end do
    end do
    do j = 1, 5
      call check(abs(sp(j) - refp(j)).lt.1.0e-11_dp*abs(refp(j)), &
           'mild path: near pair checksum')
    end do

! Finished
    return
  end subroutine mild_path


!=========================================================================================
! Status codes: n x f as test family 2; plane-wave entry with a rotated family 2 (use
! rot); rotated tables without fh 1; rotated family on the test side of the core 2.

  subroutine status()
    implicit none

! Local variables
    complex(c_double_complex), target :: z(3, 3, 4)
    complex(dp) :: pm(3, 3, 1)
    real(c_double), target :: r(3, 3, 2), f1(2, 3, 3)
    real(dp) :: xt(3, 6), xs(3, 6), e3(1, 1, 1), e2(1, 1)
    real(dp), parameter :: dir(3, 1) = reshape([0.0_dp, 0.0_dp, 1.0_dp], [3, 1])
    type(pm_cfamily) :: ft, fs
    type(c_ptr) :: nul, zl
    integer :: st, fam

    nul = c_null_ptr
    zl = c_loc(z(1, 1, 1))
    f1 = 1
    xt = cnodes(vt, 0.05_dp)
    xs = cnodes(vs, 0.05_dp)
    do fam = nxrwg, nxtables
      st = peakmom_eval_tested_pair_curved(xt, xs, kc%re, kc%im, fam, rwg, 1, 3, 3, &
           c_loc(f1(1, 1, 1)), nul, nul, nul, 1, 0, zl, nul, nul, nul, nul, nul)
      call check(st.eq.2, 'rotated test family')
      st = peakmom_eval_pw_curved(xt, kc%re, kc%im, fam, 1, 3, c_loc(f1(1, 1, 1)), nul, &
           0, 1, dir, 0, pm)
      call check(st.eq.2, 'plane wave: rotated family')
    end do
    st = peakmom_eval_tested_pair_curved(xt, xs, kc%re, kc%im, rwg, 4, 1, 3, 3, nul, &
         nul, nul, nul, 1, 0, zl, nul, nul, nul, nul, nul)
    call check(st.eq.2, 'family 4')
    st = peakmom_eval_tested_pair_curved(xt, xs, kc%re, kc%im, rwg, nxtables, 1, 3, 3, &
         nul, nul, nul, nul, 1, 0, zl, nul, nul, nul, nul, nul)
    call check(st.eq.1, 'rotated tables: null fh')
    st = peakmom_eval_point_curved(xs, kc%re, kc%im, nxtables, 1, 3, nul, nul, 1, &
         xt(:, 1:1), 0, z(:, :, 1:1), pm(:, 1, :), z(:, :, 2:2), z(:, :, 3:3))
    call check(st.eq.1, 'point: rotated tables, null fh')
    call pm_cfamily_set(xt, 1, 3, .true., e3, e2, ft, st)
    call pm_cfamily_set(xs, 1, 3, .true., e3, e2, fs, st)
    call pm_cfamily_rotate(ft)
    call pm_ctested_pair(ft, fs, kc, 1, 0, z(:, :, 1), z(:, :, 2), z(:, :, 3), &
         z(:, :, 4), r(:, :, 1), r(:, :, 2), st)
    call check(st.eq.2, 'core: rotated test family')

! Finished
    return
  end subroutine status

end program test_crot
