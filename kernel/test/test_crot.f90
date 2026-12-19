! Rotated families n x f on curved triangles (handbook sec:cv-rot): weights; family
! matrix {f, n x f} x {f, n x f}, p = 1 to 3, flat against the planar entry and curved
! identities; flat nodes against the planar entry, all classes; near pair and point
! potentials against fine rules (literals from test/gen/curved_reference.py rot); frozen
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
  use pm_shapes, only: node_abc
  use pm_cnear, only: pm_cnear_nd, pm_crot_weights, pm_cnear_src, pm_cnear_setup, &
       pm_cnear_potentials, pm_cnear_monomials
  use pm_api, only: peakmom_eval_tested_pair, peakmom_eval_tested_pair_curved, &
       peakmom_eval_point_curved, peakmom_eval_pw_curved
  use pm_curved, only: pm_cfamily, pm_cfamily_set, pm_cfamily_rotate, pm_cpoint, &
       pm_ctested_pair
  use test_common, only: vt, vs, kcr, kci, kc, fa, fb, fc, near_shift, near_bulge, &
       check, rel, blocks, cblocks, run_checks, cnodes, blocks_close, moment_errors, &
       shape_tables, cls

  implicit none

! Constant definitions
! Families of the entry.
  integer, parameter :: tables = 0, rwg = 1, nxrwg = 2, nxtables = 3
! Field points: heights above the centroid of the source (near, far).
  real(dp), parameter :: hs(2) = [0.15_dp, 1.5_dp]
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
    integer :: p, i

    p = ichar(name(len(name):)) - ichar('0')
    select case (name)
    case ('weights')
      call weights()
    case ('flat')
      do i = 1, 5
        call flat(i)
      end do
    case ('reference')
      call near_reference()
      call point_reference()
    case ('near_orders')
      call near_orders()
    case ('touch_1', 'touch_2', 'touch_3')
      call touch(p)
    case ('matrix_1', 'matrix_2', 'matrix_3')
      call matrix(p)
    case ('tables_1', 'tables_2', 'tables_3')
      call table_orders(p)
    case ('static_high')
      call static_high()
    case ('mild')
      call mild(1)
      call mild(2)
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
    real(dp) :: r(3, 3, 2), rp(3, 3, 2), t(9), s(9)
    integer :: st

    t = fa
    s = fa
    if (ic.eq.2) s = fb
    if (ic.eq.3) s = fc
    if (ic.ge.4) t = vt
    if (ic.eq.4) s = vt + [near_shift, near_shift, near_shift]
    if (ic.eq.5) s = vs
    st = blocks(t, s, kc, rwg, nxrwg, 15, 0, zp, rp)
    st = st + cblocks(cnodes(t, 0.0_dp), cnodes(s, 0.0_dp), kc, 15, 0, z, r, nxrwg)
    call blocks_close(st, z, zp, merge(1.0e-8_dp, 1.0e-6_dp, ic.le.3), 1.0_dp, &
         'flat pair, rotated source, equals planar', .true.)
    call check(maxval(abs(r - rp)).lt.1.0e-12_dp, 'identity terms equal the planar entry')
    if (ic.eq.1) call check(maxval(abs(rp)).gt.1.0e-3_dp, 'self pair: identity terms set')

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
    integer :: st

    st = cblocks(cnodes(vt, near_bulge(1)), cnodes(vt + [near_shift, near_shift, &
         near_shift], near_bulge(2)), kc, 15, 0, z, r, nxrwg)
    call blocks_close(st, z, refb, 1.0e-9_dp, 0.0_dp, &
         'near pair, rotated, equals fine rules')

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
    integer :: st

    xt = cnodes(vt, near_bulge(1))
    xs = cnodes(vt, near_bulge(1))
    xs(3, :) = xs(3, :) + 0.03_dp
    st = cblocks(xt, xs, kh, 15, 0, z, r, nxrwg) + &
         cblocks(xt, xs, kh, 15, 28, zr, r, nxrwg)
    call blocks_close(st, z, zr, 1.0e-7_dp, 0.0_dp, &
         'close pair, rotated: frozen equals 28')
    st = cblocks(xt, xs, kc, 15, -1, z, r, nxrwg) + &
         cblocks(xt, xs, kc, 15, 28, zr, r, nxrwg)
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
    st = peakmom_eval_point_curved(x, kcr, kci, nxrwg, 1, 3, c_null_ptr, c_null_ptr, &
         2, pts, 0, a, phi, g, c)
    ! Phi is small against A (zero on a flat triangle): bounds on the scale of A and C.
    do i = 1, 2
      tol = merge(2.0e-6_dp, 5.0e-7_dp, i.eq.1)
      sa = tol*maxval(abs(refa(:, :, i)))
      sc = tol*maxval(abs(refc(:, :, i)))
      call check(st.eq.0 .and. maxval(abs(a(:, :, i) - refa(:, :, i))).lt.sa, &
           'A equals the rule')
      call check(maxval(abs(phi(:, i) - refphi(:, i))).lt.sa, 'Phi equals the rule')
      call check(maxval(abs(g(:, :, i) - refg(:, :, i))).lt.sc, &
           'grad Phi equals the rule')
      call check(maxval(abs(c(:, :, i) - refc(:, :, i))).lt.sc, 'C equals the rule')
    end do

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
    integer :: st

    st = cblocks(snodes(1), snodes(is), kc, 15, 0, z, r, nxrwg)
    st = st + cblocks(snodes(1), snodes(is), kc, 15, 24, zr, rr, nxrwg)
    call blocks_close(st, z, zr, 1.0e-7_dp, 1.0_dp, &
         'touching, rotated: frozen equals 24', .true.)
    if (is.eq.1) then
      st = peakmom_eval_tested_pair_curved(snodes(1), snodes(1), kcr, kci, rwg, rwg, &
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
    integer :: a, j, st, so, ic, io

    if (p.eq.1) then
      xt = cnodes(vt, near_bulge(1))
      xs = cnodes(vt + [near_shift, near_shift, near_shift], near_bulge(2))
      do a = 1, 3
        l = norm2(xs(:, mod(a, 3) + 1) - xs(:, mod(a + 1, 3) + 1))
        do j = 1, 3
          f1(:, j, a) = l*(ua(:, j) - ua(:, a))
        end do
      end do
      st = peakmom_eval_tested_pair_curved(xt, xs, kcr, kci, rwg, nxtables, 1, 3, 3, &
           c_null_ptr, c_null_ptr, c_loc(f1(1, 1, 1)), c_null_ptr, 15, 0, &
           c_loc(y(1, 1, 1)), c_loc(y(1, 1, 2)), c_loc(y(1, 1, 3)), c_loc(y(1, 1, 4)), &
           c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
      st = st + cblocks(xt, xs, kc, 15, 0, yr, rr, nxrwg)
      call check(st.eq.0 .and. rel([y], [yr]).lt.1.0e-13_dp, &
           'rotated RWG tables equal NXRWG')
    end if
    call shape_tables(p, nb, 0.0_dp, fh, dh)
    do ic = 1, 3
      xt = snodes(1)
      xs = snodes(merge(1, 3, ic.eq.1))
      if (ic.eq.3) then
        xt = cnodes(vt, near_bulge(1))
        xs = cnodes(vt + [near_shift, near_shift, near_shift], near_bulge(2))
      end if
      do io = 1, 2
        st = peakmom_eval_tested_pair_curved(xt, xs, kcr, kci, tables, nxtables, p, &
             nb, nb, c_loc(fh(1, 1, 1)), c_loc(dh(1, 1)), c_loc(fh(1, 1, 1)), &
             c_loc(dh(1, 1)), 15, merge(0, 24, io.eq.1), c_loc(zr(1, 1, 1)), &
             c_loc(zr(1, 1, 2)), c_loc(zr(1, 1, 3)), c_loc(zr(1, 1, 4)), &
             c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
        if (io.eq.1) then
          z = zr
          so = st
        end if
      end do
      call blocks_close(so + st, z, zr, 1.0e-6_dp, 0.0_dp, &
           'rotated tables: frozen equals 24')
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
    integer, parameter :: lo(0:pm_cnear_nd) = [12, 9, 6, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    integer, parameter :: hi(0:pm_cnear_nd) = [21, 19, 17, 15, 13, 11, 9, 7, 5, 3, 1, &
         -1, -1]
    real(dp), parameter :: tri(2, 3) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.2_dp, &
         0.9_dp], [2, 3])
    real(dp), parameter :: org(2) = [0.3_dp, 0.25_dp]

    call check(all(moment_errors(tri - spread(org, 2, 3), 0.05_dp, lo, hi, 12, 24) &
         .lt.1.0e-9_dp), 'static moments of high degree against a composite rule')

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
    st = 0
    do j = 1, 2
      st = st + peakmom_eval_point_curved(x, kcr, kci, merge(rwg, nxrwg, ifam.eq.1), 1, &
           3, c_null_ptr, c_null_ptr, 3, pts, merge(0, 32, j.eq.1), a(:, :, :, j), &
           phi(:, :, j), g(:, :, :, j), c(:, :, :, j))
    end do
    do i = 1, 3
      sc = 1.0e-8_dp*maxval(abs(a(:, :, i, 2)))
      call check(st.eq.0 .and. maxval(abs(a(:, :, i, 1) - a(:, :, i, 2))).lt.sc, &
           'mild band: A')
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
! <= 2e-8.  Forms c3^3, c3 c4 left out: 5e-8 to 1e-7.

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
         (-2.395951869065e+00_dp, 7.029153195851e+00_dp), &
         (-2.395951869065e+00_dp, 7.029153195851e+00_dp), &
         (-8.102153676040e-03_dp, -4.011801805034e-02_dp), &
         (3.773698506123e-02_dp, 1.575518687277e-03_dp), &
         (3.652624769306e-01_dp, 2.850422248145e-03_dp)]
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
    st = 0
    do i = 1, 2
      op = merge(1, 15, i.eq.1)
      st = st + peakmom_eval_tested_pair_curved(cnodes(vt, near_bulge(1)), xs, kcr, kci, &
           rwg, rwg, 1, 3, 3, c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, op, 8, &
           c_loc(z(1, 1, 1)), c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), &
           c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))
      do j = 1, merge(1, 4, i.eq.1)
        sp(j + i - 1) = sum(wv*z(:, :, j))
      end do
    end do
    do j = 1, 5
      call check(st.eq.0 .and. abs(sp(j) - refp(j)).lt.1.0e-11_dp*abs(refp(j)), &
           'mild path: near pair checksum')
    end do

! Finished
    return
  end subroutine mild_path


!=========================================================================================
! Family matrix at order p, nb = 4 tables with the true divergence: test and source each
! f (TABLES) or n x f (NXTABLES); p = 1 also RWG, NXRWG.  Flat nodes, five classes: the
! curved entry equals the planar entry (1e-7; far 1e-6, the contract of both).  Curved
! pairs (touching set, near, far): n x f test K, nK equal f test nK, -K (1e-12); L, K
! equal the transposes with test and source swapped (1e-7); touching frozen equals order
! 24 (1e-7).  Plane wave of n x f.

  subroutine matrix(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    integer, parameter :: nb = 4
    integer, parameter :: ft(4) = [tables, tables, nxtables, nxtables]
    integer, parameter :: fs(4) = [tables, nxtables, tables, nxtables]
    real(dp), parameter :: dir(3, 1) = reshape([0.6_dp, 0.0_dp, 0.8_dp], [3, 1])
    real(dp), target :: fh(2, (p + 1)*(p + 2)/2, nb), dh((p + 1)*(p + 2)/2, nb)
    real(dp), target :: fk(3, (p + 1)*(p + 2)/2, nb, 2), df((p + 1)*(p + 2)/2, nb, 2)
    real(dp), target :: dn((p + 1)*(p + 2)/2, nb, 2)
    real(dp), target :: r(nb, nb, 2), rp(nb, nb, 2), rq(nb, nb, 2)
    real(dp) :: t(9), u(9), xt(3, 6), xs(3, 6)
    complex(dp), target :: z(nb, nb, 4), zp(nb, nb, 4), zq(nb, nb, 4)
    complex(dp), target :: w(3, 3, 4), wp(3, 3, 4)
    complex(dp) :: pw(3, nb, 1, 4)
    real(dp), target :: q(3, 3, 2), qp(3, 3, 2)
    integer :: ic, i, st, sp

    call true_tables(p, nb, fh, dh)
    ! Flat nodes against the planar entry.
    do ic = 1, 5
      t = fa
      u = fa
      if (ic.eq.2) u = fb
      if (ic.eq.3) u = fc
      if (ic.ge.4) t = vt
      if (ic.eq.4) u = vt + [near_shift, near_shift, near_shift]
      if (ic.eq.5) u = vs
      call planar_tables(p, nb, t, fh, dh, fk(:, :, :, 1), df(:, :, 1), dn(:, :, 1))
      call planar_tables(p, nb, u, fh, dh, fk(:, :, :, 2), df(:, :, 2), dn(:, :, 2))
      do i = 1, 4
        sp = peakmom_eval_tested_pair(t, u, kcr, kci, ft(i), fs(i), p, nb, nb, &
             c_loc(fk(1, 1, 1, 1)), c_loc(df(1, 1, 1)), c_loc(dn(1, 1, 1)), &
             c_loc(fk(1, 1, 1, 2)), c_loc(df(1, 1, 2)), c_loc(dn(1, 1, 2)), 15, 0, &
             c_loc(zp(1, 1, 1)), c_loc(zp(1, 1, 2)), c_loc(zp(1, 1, 3)), &
             c_loc(zp(1, 1, 4)), c_loc(rp(1, 1, 1)), c_loc(rp(1, 1, 2)))
        st = tpair(cnodes(t, 0.0_dp), cnodes(u, 0.0_dp), ft(i), fs(i), p, fh, dh, 0, z, &
             r)
        call blocks_close(st + sp, z, zp, merge(1.0e-6_dp, 1.0e-7_dp, ic.eq.5), 1.0_dp, &
             'matrix, flat: equals planar '//trim(cls(ic)))
        call check(maxval(abs(r - rp)).lt.1.0e-11_dp, 'matrix, flat: identity terms')
      end do
      if (p.gt.1) cycle
      do i = 1, 4
        st = blocks(t, u, kc, 1 + ft(i)/3, 1 + fs(i)/3, 15, 0, wp, qp)
        st = st + cblocks(cnodes(t, 0.0_dp), cnodes(u, 0.0_dp), kc, 15, 0, w, q, &
             1 + fs(i)/3, 1 + ft(i)/3)
        call blocks_close(st, w, wp, 1.0e-7_dp, 1.0_dp, 'matrix, flat RWG: equals planar')
      end do
    end do
    ! Curved pairs: touching set, near and far copies moved along z.
    do ic = 1, 5
      xt = snodes(1)
      xs = snodes(min(ic, 3))
      if (ic.eq.4) xs(3, :) = xt(3, :) + 0.15_dp
      if (ic.eq.5) xs(3, :) = xt(3, :) + 3.0_dp
      do i = 1, 2
        st = tpair(xt, xs, nxtables, fs(2*i), p, fh, dh, 0, z, r)
        st = st + tpair(xt, xs, tables, fs(2*i), p, fh, dh, 0, zp, rp)
        call check(st.eq.0 .and. maxval(abs(z(:, :, 3) - zp(:, :, 4))).le. &
             1.0e-12_dp*maxval(abs(zp(:, :, 4))) .and. maxval(abs(z(:, :, 4) + &
             zp(:, :, 3))).le.1.0e-12_dp*maxval(abs(zp(:, :, 3))), &
             'matrix, curved: K, nK of n x f equal nK, -K of f '//trim(cls(ic)))
        call check(maxval(abs(r(:, :, 1) - rp(:, :, 2))).lt.1.0e-12_dp .and. &
             maxval(abs(r(:, :, 2) + rp(:, :, 1))).lt.1.0e-12_dp, &
             'matrix, curved: identity terms of n x f')
      end do
      do i = 1, 4
        st = tpair(xt, xs, ft(i), fs(i), p, fh, dh, 0, z, r)
        st = st + tpair(xs, xt, fs(i), ft(i), p, fh, dh, 0, zq, rq)
        call check(st.eq.0 .and. rel([z(:, :, 1)], [transpose(zq(:, :, 1))]).lt. &
             1.0e-7_dp .and. rel([z(:, :, 3)], [transpose(zq(:, :, 3))]).lt.1.0e-7_dp, &
             'matrix, curved: L, K reciprocal '//trim(cls(ic)))
        if (ic.gt.3 .or. ft(i).ne.nxtables) cycle
        st = tpair(xt, xs, ft(i), fs(i), p, fh, dh, 24, zp, rp)
        call blocks_close(st, z, zp, 1.0e-7_dp, 1.0_dp, &
             'matrix, curved touching: frozen equals 24')
      end do
    end do
    ! Plane wave: n x f family, rot 0 and 1, against f with rot 1 and 0.
    do i = 1, 4
      st = peakmom_eval_pw_curved(snodes(1), kcr, kci, merge(tables, nxtables, &
           i.le.2), p, nb, c_loc(fh(1, 1, 1)), c_loc(dh(1, 1)), mod(i + 1, 2), 1, dir, &
           0, pw(:, :, :, i))
      call check(st.eq.0, 'matrix: plane wave status')
    end do
    call check(maxval(abs(pw(:, :, :, 3) - pw(:, :, :, 2))).lt.1.0e-14_dp .and. &
         maxval(abs(pw(:, :, :, 4) + pw(:, :, :, 1))).lt.1.0e-14_dp .and. &
         maxval(abs(pw(:, :, :, 1))).gt.1.0e-2_dp, 'matrix: plane wave of n x f')

! Finished
    return
  end subroutine matrix


!=========================================================================================
! Status and blocks z, identity terms r (nb, nb) of the curved pair xt, xs: families ftt,
! fss, order p, tables fh, dh on both sides, order.

  integer function tpair(xt, xs, ftt, fss, p, fh, dh, order, z, r)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    integer, value :: ftt, fss, p, order
    real(dp), intent(in), target :: fh(:, :, :), dh(:, :)
    complex(dp), intent(inout), target :: z(:, :, :)
    real(dp), intent(inout), target :: r(:, :, :)

! Local variables
    integer :: nb

    nb = size(dh, 2)
    tpair = peakmom_eval_tested_pair_curved(xt, xs, kcr, kci, ftt, fss, p, nb, nb, &
         c_loc(fh(1, 1, 1)), c_loc(dh(1, 1)), c_loc(fh(1, 1, 1)), c_loc(dh(1, 1)), 15, &
         order, c_loc(z(1, 1, 1)), c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), &
         c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), c_loc(r(1, 1, 2)))

! Finished
    return
  end function tpair


!=========================================================================================
! Reference tables fh (2, m, nb) of shape_tables, dh = d1 fh1 + d2 fh2 (true divergence)
! at the nodes of order p.

  subroutine true_tables(p, nb, fh, dh)
    implicit none

! Parameters
    integer, value :: p, nb
    real(dp), intent(out) :: fh(:, :, :), dh(:, :)

! Local variables
    real(dp) :: d(2, 2, size(dh, 1), nb)

    call shape_tables(p, nb, 0.3_dp, fh, dh)
    call node_derivatives(p, nb, fh, d)
    dh = d(1, 1, :, :) + d(2, 2, :, :)

! Finished
    return
  end subroutine true_tables


!=========================================================================================
! Derivatives d (c, i, j, a) = d_i fh_c at node j of function a, from the monomial
! coefficients of fh (2, m, nb) of order p.

  subroutine node_derivatives(p, nb, fh, d)
    implicit none

! Parameters
    integer, value :: p, nb
    real(dp), intent(in) :: fh(:, :, :)
    real(dp), intent(out) :: d(:, :, :, :)

! Local variables
    real(dp) :: fm(nb, size(fh, 2), 2), u(2), du(2)
    integer :: j, a, b, q, c

    call pm_cnear_monomials(p, nb, fh, fm)
    d = 0
    do j = 1, size(fh, 2)
      u = real(node_abc(2:3, j, p), dp)/p
      do a = 0, p
        do b = 0, p - a
          q = (a + b)*(a + b + 1)/2 + b + 1
          du = 0
          if (a.gt.0) du(1) = a*u(1)**(a - 1)*u(2)**b
          if (b.gt.0) du(2) = b*u(1)**a*u(2)**(b - 1)
          do c = 1, 2
            d(c, 1, j, :) = d(c, 1, j, :) + fm(:, q, c)*du(1)
            d(c, 2, j, :) = d(c, 2, j, :) + fm(:, q, c)*du(2)
          end do
        end do
      end do
    end do

! Finished
    return
  end subroutine node_derivatives


!=========================================================================================
! Planar tables of the Piola family of fh, dh on the flat triangle v: fk = J fh / 2A, df
! = dh / 2A, dn = div (n x f) = -(g12 d1 fh1 + g22 d1 fh2 - g11 d2 fh1 - g12 d2 fh2) /
! (2A)^2.

  subroutine planar_tables(p, nb, v, fh, dh, fk, df, dn)
    implicit none

! Parameters
    integer, value :: p, nb
    real(dp), intent(in) :: v(9), fh(:, :, :), dh(:, :)
    real(dp), intent(out) :: fk(:, :, :), df(:, :), dn(:, :)

! Local variables
    real(dp) :: d(2, 2, size(dh, 1), nb), j1(3), j2(3), a2, g11, g12, g22
    integer :: a, j

    j1 = v(4:6) - v(1:3)
    j2 = v(7:9) - v(1:3)
    a2 = norm2(cross3(j1, j2))
    g11 = dot_product(j1, j1)
    g12 = dot_product(j1, j2)
    g22 = dot_product(j2, j2)
    call node_derivatives(p, nb, fh, d)
    do a = 1, nb
      do j = 1, size(dh, 1)
        fk(:, j, a) = (fh(1, j, a)*j1 + fh(2, j, a)*j2)/a2
        df(j, a) = dh(j, a)/a2
        dn(j, a) = -(g12*d(1, 1, j, a) + g22*d(2, 1, j, a) - g11*d(1, 2, j, a) - &
             g12*d(2, 2, j, a))/a2**2
      end do
    end do

! Finished
    return
  end subroutine planar_tables


!=========================================================================================
! Status codes: family 4 2; rotated tables without fh 1 (test, source, point; planar
! NXTABLES without tables 1).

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
    integer :: st

    nul = c_null_ptr
    zl = c_loc(z(1, 1, 1))
    f1 = 1
    xt = cnodes(vt, 0.05_dp)
    xs = cnodes(vs, 0.05_dp)
    st = peakmom_eval_tested_pair_curved(xt, xs, kcr, kci, nxtables, rwg, 1, 3, 3, &
         nul, nul, nul, nul, 1, 0, zl, nul, nul, nul, nul, nul)
    call check(st.eq.1, 'rotated test tables: null fh')
    st = peakmom_eval_pw_curved(xt, kcr, kci, nxtables, 1, 3, nul, nul, 0, 1, dir, 0, &
         pm)
    call check(st.eq.1, 'plane wave: rotated tables, null fh')
    st = peakmom_eval_pw_curved(xt, kcr, kci, 4, 1, 3, nul, nul, 0, 1, dir, 0, pm)
    call check(st.eq.2, 'plane wave: family 4')
    st = peakmom_eval_tested_pair(vt, vs, kcr, kci, nxtables, rwg, 1, 3, 3, &
         c_loc(f1(1, 1, 1)), nul, nul, nul, nul, nul, 1, 0, zl, nul, nul, nul, nul, nul)
    call check(st.eq.1, 'planar: rotated tables, null tables')
    st = peakmom_eval_tested_pair(vt, vs, kcr, kci, rwg, 4, 1, 3, 3, nul, nul, nul, &
         nul, nul, nul, 1, 0, zl, nul, nul, nul, nul, nul)
    call check(st.eq.2, 'planar: family 4')
    st = peakmom_eval_tested_pair_curved(xt, xs, kcr, kci, rwg, 4, 1, 3, 3, nul, &
         nul, nul, nul, 1, 0, zl, nul, nul, nul, nul, nul)
    call check(st.eq.2, 'family 4')
    st = peakmom_eval_tested_pair_curved(xt, xs, kcr, kci, rwg, nxtables, 1, 3, 3, &
         nul, nul, nul, nul, 1, 0, zl, nul, nul, nul, nul, nul)
    call check(st.eq.1, 'rotated tables: null fh')
    st = peakmom_eval_point_curved(xs, kcr, kci, nxtables, 1, 3, nul, nul, 1, &
         xt(:, 1:1), 0, z(:, :, 1:1), pm(:, 1, :), z(:, :, 2:2), z(:, :, 3:3))
    call check(st.eq.1, 'point: rotated tables, null fh')
    call pm_cfamily_set(xt, 1, 3, .true., e3, e2, ft, st)
    call pm_cfamily_set(xs, 2, 3, .true., e3, e2, fs, st)
    call pm_ctested_pair(ft, fs, kc, 1, 0, z(:, :, 1), z(:, :, 2), z(:, :, 3), &
         z(:, :, 4), r(:, :, 1), r(:, :, 2), st)
    call check(st.eq.2, 'core: mixed p')

! Finished
    return
  end subroutine status

end program test_crot
