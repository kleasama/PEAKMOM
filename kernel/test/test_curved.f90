! Curved entry (handbook chapter 12): a flat 6-node pair against the planar entry, RWG and
! caller tables of order 1 to 3; a curved far pair against the prototype curved/ (literals
! from validation/curved_reference.py) at real and complex k; forced order against the
! frozen order; reciprocity; classes; frozen far orders; status codes.  Runs the checks
! named on the command line.

program test_curved
! Constants
  use, intrinsic :: iso_c_binding, only: c_loc, c_null_ptr, c_ptr, c_double, &
       c_double_complex
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use pm_kinds, only: dp
! Interfaces
  use pm_geom, only: cross3
  use pm_api, only: peakmom_eval_tested_pair, peakmom_eval_tested_pair_curved
  use pm_curved, only: pm_cfamily, pm_cfamily_set, pm_cclassify, pm_cfar_order, &
       pm_ctested_pair, pm_ckind_far, pm_ckind_vertex, pm_ckind_edge, pm_ckind_self, &
       pm_ckind_near
  use test_common, only: vt, vs, k, check, rel, blocks, run_checks

  implicit none

! Constant definitions
! Mid-node shift along the chord normal: test, source triangle.
  real(dp), parameter :: bulge(2) = [0.08_dp, -0.06_dp]
  complex(dp), parameter :: kc = (1.5_dp, 0.3_dp)
! Flat checks: curved order, planar order, bound.
  integer, parameter :: cord(2) = [0, 14], pord(2) = [0, 32]
  real(dp), parameter :: bound(2) = [1.0e-6_dp, 1.0e-11_dp]
! Prototype blocks L, nL, K, nK (3, 3) at k = 3 and k = kc.
  complex(dp), parameter :: ref(3, 3, 4, 2) = reshape([ &
       (-2.818497122458e-03_dp, -7.508133248407e-04_dp), &
       (-6.875004387151e-03_dp, -8.804575476193e-03_dp), &
       (-7.036576393711e-03_dp, -7.626375867088e-03_dp), &
       (-1.160379599244e-02_dp, -5.558032499955e-03_dp), &
       (-2.758315944610e-03_dp, -1.508004283141e-03_dp), &
       (-2.847127877116e-03_dp, -1.746742265249e-03_dp), &
       (-5.724073185256e-03_dp, -3.084747844995e-03_dp), &
       (-5.823277249644e-03_dp, -5.999234844564e-03_dp), &
       (-4.311359139545e-03_dp, -4.380301341203e-03_dp), &
       (-2.601471603182e-03_dp, 1.505802316971e-03_dp), &
       (-6.031709560462e-03_dp, -1.752962736523e-03_dp), &
       (8.311219995130e-03_dp, -1.484999787269e-03_dp), &
       (-2.127702255726e-03_dp, 3.101426597781e-03_dp), &
       (2.329314783106e-03_dp, 5.250511673231e-03_dp), &
       (-1.649705673564e-03_dp, -5.540693115537e-03_dp), &
       (-3.682431405212e-03_dp, 1.802703034628e-03_dp), &
       (-2.809905890861e-03_dp, 2.029400805103e-03_dp), &
       (4.964939810302e-03_dp, -3.391163347624e-03_dp), &
       (-1.301546696252e-03_dp, -1.248383851614e-03_dp), &
       (-2.311386311018e-03_dp, -3.019886665549e-03_dp), &
       (3.746930149809e-03_dp, 2.703312438524e-03_dp), &
       (-1.475498006490e-03_dp, -7.821836410451e-04_dp), &
       (-5.917286768905e-05_dp, 2.207847547890e-04_dp), &
       (1.358141366682e-03_dp, 1.052035166504e-03_dp), &
       (1.444556128305e-03_dp, 2.302189743410e-03_dp), &
       (2.195381131836e-03_dp, 2.948060424185e-03_dp), &
       (-3.551850905640e-03_dp, -3.863933948897e-03_dp), &
       (-4.142128046250e-03_dp, -2.502048607186e-03_dp), &
       (2.084046172251e-03_dp, 2.815390379110e-03_dp), &
       (-2.632056661147e-04_dp, 1.622393996671e-03_dp), &
       (-8.220619793521e-04_dp, 5.974546455050e-05_dp), &
       (1.597985402121e-03_dp, 1.564396958199e-03_dp), &
       (-9.383491615011e-04_dp, -1.361671025151e-04_dp), &
       (4.155983824188e-03_dp, 2.885287940816e-03_dp), &
       (-1.878187623664e-03_dp, -4.308338900447e-03_dp), &
       (5.973515659308e-04_dp, -1.115335857944e-03_dp), &
       (6.404431881173e-03_dp, -6.168625451733e-03_dp), &
       (8.849359784522e-03_dp, -6.126589131055e-03_dp), &
       (8.478414549508e-03_dp, -6.093552677758e-03_dp), &
       (7.508484314635e-03_dp, -5.465273215261e-03_dp), &
       (4.676727264281e-03_dp, -4.174276928288e-03_dp), &
       (4.698903975341e-03_dp, -4.107630330130e-03_dp), &
       (6.978514489437e-03_dp, -5.963176585003e-03_dp), &
       (7.533263977942e-03_dp, -5.633156855985e-03_dp), &
       (6.676619722455e-03_dp, -5.355154497553e-03_dp), &
       (-4.154889597768e-04_dp, -2.236800621155e-03_dp), &
       (8.876260877776e-04_dp, -2.986751388556e-03_dp), &
       (-1.427456092448e-04_dp, 5.291743382092e-03_dp), &
       (-5.195035394990e-04_dp, -1.768675927767e-03_dp), &
       (-1.953202516324e-03_dp, -1.492782744405e-03_dp), &
       (2.581551392698e-03_dp, 2.707846795078e-03_dp), &
       (-1.042218603350e-04_dp, -2.305634428945e-03_dp), &
       (-4.896765123779e-04_dp, -2.532819489876e-03_dp), &
       (8.943473510251e-04_dp, 4.522668464702e-03_dp), &
       (5.045625196418e-04_dp, -2.773286625633e-05_dp), &
       (1.177914577514e-03_dp, -1.979855297633e-06_dp), &
       (-1.531135829212e-03_dp, 2.277544599945e-04_dp), &
       (4.774705126237e-04_dp, -9.828243340505e-05_dp), &
       (-1.266211590124e-05_dp, -2.803697199064e-05_dp), &
       (-5.503773198316e-04_dp, 7.847807579326e-05_dp), &
       (-7.721100915630e-04_dp, -4.432254011978e-05_dp), &
       (-1.129645406974e-03_dp, -7.732743270051e-06_dp), &
       (1.800019335805e-03_dp, -9.844362858046e-05_dp), &
       (1.572902925079e-03_dp, -2.926518451963e-04_dp), &
       (-1.071376594944e-03_dp, -9.344713485754e-06_dp), &
       (-2.897853607473e-04_dp, -1.809854044151e-04_dp), &
       (2.436851123267e-04_dp, -1.194906911888e-04_dp), &
       (-6.475649684918e-04_dp, 4.380524137935e-05_dp), &
       (2.599098480184e-04_dp, -1.032825227556e-04_dp), &
       (-1.645631008461e-03_dp, 2.529789261518e-04_dp), &
       (1.431176786442e-03_dp, 1.616316086089e-04_dp), &
       (1.381418918448e-04_dp, 1.757938978673e-04_dp)], [3, 3, 4, 2])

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
    case ('flat_rwg')
      call flat_rwg()
    case ('flat_tables_1', 'flat_tables_2', 'flat_tables_3')
      call flat_tables(p)
    case ('prototype_1', 'prototype_2')
      call prototype(p)
    case ('forced_order')
      call forced_order()
    case ('reciprocity')
      call reciprocity()
    case ('classes')
      call classes()
    case ('far_orders')
      call far_orders()
    case ('status')
      call status()
    case ('entry_status')
      call entry_status()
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
! Status of the RWG blocks of the curved pair xt, xs through the C entry.

  integer function cblocks(xt, xs, kk, ops, order, z, r)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    complex(dp), value :: kk
    integer, value :: ops, order
    complex(c_double_complex), intent(inout), target :: z(3, 3, 4)
    real(c_double), intent(inout), target :: r(3, 3, 2)

    cblocks = peakmom_eval_tested_pair_curved(xt, xs, kk%re, kk%im, 1, 1, 1, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, order, c_loc(z(1, 1, 1)), &
         c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
         c_loc(r(1, 1, 2)))

! Finished
    return
  end function cblocks


!=========================================================================================
! Flat nodes: the four RWG blocks equal the planar entry within 1e-6 at the frozen orders
! and within 1e-11 at orders 14 (curved), 32 (planar); identity terms 0.

  subroutine flat_rwg()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zp(3, 3, 4)
    real(dp) :: r(3, 3, 2), rp(3, 3, 2)
    integer :: st, sp, op, io

    do io = 1, 2
      r = 1
      sp = blocks(vt, vs, cmplx(k, 0.0_dp, dp), 1, 1, 15, pord(io), zp, rp)
      st = cblocks(cnodes(vt, 0.0_dp), cnodes(vs, 0.0_dp), cmplx(k, 0.0_dp, dp), 15, &
           cord(io), z, r)
      call check(st.eq.0 .and. sp.eq.0, 'flat RWG pair: status')
      do op = 1, 4
        call check(rel([z(:, :, op)], [zp(:, :, op)]).lt.bound(io), &
             'flat RWG pair equals the planar entry: '//'L nLK nK'(2*op - 1:2*op))
      end do
      call check(all(abs(r).le.0.0_dp), 'far pair: identity terms are zero')
    end do

! Finished
    return
  end subroutine flat_rwg


!=========================================================================================
! Flat nodes, caller tables of order p with nbf = 4: reference tables fh, dh against the
! planar tables fk = J fh / 2A, df = dh / 2A; bounds as flat_rwg.

  subroutine flat_tables(p)
    implicit none

! Parameters
    integer, value :: p

! Local variables
    integer, parameter :: nb = 4
    real(dp), target :: fh(2, (p + 1)*(p + 2)/2, nb, 2), dh((p + 1)*(p + 2)/2, nb, 2)
    real(dp), target :: fk(3, (p + 1)*(p + 2)/2, nb, 2), df((p + 1)*(p + 2)/2, nb, 2)
    real(dp), target :: dn((p + 1)*(p + 2)/2, nb, 2), r(nb, nb, 2), rp(nb, nb, 2)
    complex(dp), target :: z(nb, nb, 4), zp(nb, nb, 4)
    real(dp) :: v(3, 3, 2), a2
    integer :: m, s, a, j, st, sp, op, io

    m = (p + 1)*(p + 2)/2
    v(:, :, 1) = reshape(vt, [3, 3])
    v(:, :, 2) = reshape(vs, [3, 3])
    dn = 0
    do s = 1, 2
      a2 = norm2(cross3(v(:, 2, s) - v(:, 1, s), v(:, 3, s) - v(:, 1, s)))
      do a = 1, nb
        do j = 1, m
          fh(:, j, a, s) = [sin(1.3_dp*j + 0.7_dp*a + s), cos(0.9_dp*j - 1.1_dp*a + s)]
          dh(j, a, s) = sin(0.4_dp*j*a + s)
          fk(:, j, a, s) = (fh(1, j, a, s)*(v(:, 2, s) - v(:, 1, s)) + &
               fh(2, j, a, s)*(v(:, 3, s) - v(:, 1, s)))/a2
          df(j, a, s) = dh(j, a, s)/a2
        end do
      end do
    end do
    do io = 1, 2
      sp = peakmom_eval_tested_pair(vt, vs, k, 0.0_dp, 0, 0, p, nb, nb, &
           c_loc(fk(1, 1, 1, 1)), c_loc(df(1, 1, 1)), c_loc(dn(1, 1, 1)), &
           c_loc(fk(1, 1, 1, 2)), c_loc(df(1, 1, 2)), c_loc(dn(1, 1, 2)), 15, pord(io), &
           c_loc(zp(1, 1, 1)), c_loc(zp(1, 1, 2)), c_loc(zp(1, 1, 3)), &
           c_loc(zp(1, 1, 4)), c_loc(rp(1, 1, 1)), c_loc(rp(1, 1, 2)))
      st = peakmom_eval_tested_pair_curved(cnodes(vt, 0.0_dp), cnodes(vs, 0.0_dp), k, &
           0.0_dp, 0, 0, p, nb, nb, c_loc(fh(1, 1, 1, 1)), c_loc(dh(1, 1, 1)), &
           c_loc(fh(1, 1, 1, 2)), c_loc(dh(1, 1, 2)), 15, cord(io), c_loc(z(1, 1, 1)), &
           c_loc(z(1, 1, 2)), c_loc(z(1, 1, 3)), c_loc(z(1, 1, 4)), c_loc(r(1, 1, 1)), &
           c_loc(r(1, 1, 2)))
      call check(st.eq.0 .and. sp.eq.0, 'flat table pair: status')
      do op = 1, 4
        call check(rel([z(:, :, op)], [zp(:, :, op)]).lt.bound(io), &
             'flat table pair equals the planar entry: '//'L nLK nK'(2*op - 1:2*op))
      end do
    end do

! Finished
    return
  end subroutine flat_tables


!=========================================================================================
! Curved far pair at the frozen orders against the prototype within 1e-7: ik = 1 real k,
! 2 complex k.

  subroutine prototype(ik)
    implicit none

! Parameters
    integer, value :: ik

! Local variables
    complex(dp) :: z(3, 3, 4)
    real(dp) :: r(3, 3, 2)
    integer :: st, op

    st = cblocks(cnodes(vt, bulge(1)), cnodes(vs, bulge(2)), &
         merge(cmplx(k, 0.0_dp, dp), kc, ik.eq.1), 15, 0, z, r)
    call check(st.eq.0, 'curved pair: status')
    do op = 1, 4
      call check(rel([z(:, :, op)], [ref(:, :, op, ik)]).lt.1.0e-7_dp, &
           'curved pair equals the prototype: '//'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine prototype


!=========================================================================================
! Frozen order against order 16 within 1e-7; order -1 equals order 0; one operator alone
! equals the same operator of the full call.

  subroutine forced_order()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zf(3, 3, 4), z1(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st, op

    xt = cnodes(vt, bulge(1))
    xs = cnodes(vs, bulge(2))
    st = cblocks(xt, xs, kc, 15, 0, z, r)
    st = st + cblocks(xt, xs, kc, 15, 16, zf, r)
    call check(st.eq.0 .and. rel([z], [zf]).lt.1.0e-7_dp, 'frozen order against order 16')
    st = cblocks(xt, xs, kc, 15, -1, zf, r)
    call check(st.eq.0 .and. all(abs(z - zf).le.0.0_dp), 'order -1 equals order 0')
    do op = 1, 4
      st = cblocks(xt, xs, kc, 2**(op - 1), 0, z1, r)
      call check(st.eq.0 .and. rel([z1(:, :, op)], [z(:, :, op)]).lt.1.0e-13_dp, &
           'one operator alone: '//'L nLK nK'(2*op - 1:2*op))
    end do

! Finished
    return
  end subroutine forced_order


!=========================================================================================
! L and K of (T, S) equal the transposes of L and K of (S, T) within 1e-7.

  subroutine reciprocity()
    implicit none

! Local variables
    complex(dp) :: z(3, 3, 4), zr(3, 3, 4)
    real(dp) :: r(3, 3, 2), xt(3, 6), xs(3, 6)
    integer :: st

    xt = cnodes(vt, bulge(1))
    xs = cnodes(vs, bulge(2))
    st = cblocks(xt, xs, kc, 5, 0, z, r) + cblocks(xs, xt, kc, 5, 0, zr, r)
    call check(st.eq.0, 'reciprocity: status')
    call check(rel([z(:, :, 1)], [transpose(zr(:, :, 1))]).lt.1.0e-7_dp, 'L is symmetric')
    call check(rel([z(:, :, 3)], [transpose(zr(:, :, 3))]).lt.1.0e-7_dp, 'K is symmetric')

! Finished
    return
  end subroutine reciprocity


!=========================================================================================
! Family of the unit-size triangle with vertices a, b, c, flat mid nodes.

  subroutine tri_family(a, b, c, fam)
    implicit none

! Parameters
    real(dp), intent(in) :: a(3), b(3), c(3)
    type(pm_cfamily), intent(out) :: fam

! Local variables
    real(dp) :: e3(1, 1, 1), e2(1, 1)
    integer :: st

    e3 = 0
    e2 = 0
    call pm_cfamily_set(cnodes([a, b, c], 0.05_dp), 1, 3, .true., e3, e2, fam, st)

! Finished
    return
  end subroutine tri_family


!=========================================================================================
! Classes of pairs with 3, 2, 1 shared vertices, at gap 0.1 and 0.4 diameter, and far by
! the sphere test; r of the gap pairs; the blocks of a class that is not far: status 5.

  subroutine classes()
    implicit none

! Local variables
    real(dp), parameter :: a(3) = [0.0_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter :: b(3) = [1.0_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter :: c(3) = [0.0_dp, 1.0_dp, 0.0_dp]
    real(dp), parameter :: d(3) = [1.0_dp, 1.0_dp, 0.0_dp]
    real(dp), parameter :: e(3) = [-1.0_dp, -1.0_dp, 0.0_dp]
    real(dp), parameter :: f(3) = [0.0_dp, -1.0_dp, 0.0_dp]
    type(pm_cfamily) :: ft, fs
    complex(dp) :: z(3, 3)
    real(dp) :: r, r4(3, 3), dm, up(3)
    integer :: kind, st

    dm = sqrt(2.0_dp)
    call tri_family(a, b, c, ft)
    call pm_cclassify(ft, ft, kind, r)
    call check(kind.eq.pm_ckind_self, 'three shared vertices: self')
    call tri_family(c, b, d, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_edge, 'two shared vertices: edge')
    call tri_family(a, e, f, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_vertex, 'one shared vertex: vertex')
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.5, 'vertex pair: status 5')
    up = [0.0_dp, 0.0_dp, 0.1_dp*dm]
    call tri_family(a + up, b + up, c + up, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_near .and. abs(r - 0.1_dp).lt.1.0e-12_dp, &
         'gap 0.1 diameter: near, r = 0.1')
    up = [0.0_dp, 0.0_dp, 0.4_dp*dm]
    call tri_family(a + up, b + up, c + up, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_far .and. abs(r - 0.4_dp).lt.1.0e-12_dp, &
         'gap 0.4 diameter: far, r = 0.4')
    up = [0.0_dp, 0.0_dp, 20.0_dp]
    call tri_family(a + up, b + up, c + up, fs)
    call pm_cclassify(ft, fs, kind, r)
    call check(kind.eq.pm_ckind_far .and. r.gt.4.0_dp .and. r.lt.20.0_dp/dm, &
         'sphere gap above 4 diameters: far without samples')

! Finished
    return
  end subroutine classes


!=========================================================================================
! Frozen far orders at the corners and band edges of Table 12.3.

  subroutine far_orders()
    implicit none

    call check(pm_cfar_order(0.25_dp, 0.5_dp, 1).eq.12, 'r 0.25, kd 0.5: 12')
    call check(pm_cfar_order(0.35_dp, 0.5_dp, 1).eq.10, 'r 0.35, kd 0.5: 10')
    call check(pm_cfar_order(0.7_dp, 1.0_dp, 1).eq.8, 'r 0.7, kd 1: 8')
    call check(pm_cfar_order(0.7_dp, 4.0_dp, 1).eq.10, 'r 0.7, kd 4: 10')
    call check(pm_cfar_order(1.2_dp, 2.0_dp, 2).eq.7, 'r 1.2, kd 2, p 2: 7')
    call check(pm_cfar_order(5.0_dp, 0.5_dp, 1).eq.4, 'r 5, kd 0.5: 4')
    call check(pm_cfar_order(5.0_dp, 16.0_dp, 3).eq.12, 'r 5, kd 16, p 3: 12')

! Finished
    return
  end subroutine far_orders


!=========================================================================================
! Status codes of pm_cfamily_set and pm_ctested_pair.

  subroutine status()
    implicit none

! Local variables
    type(pm_cfamily) :: ft, fs, f2
    complex(dp) :: z(3, 3)
    real(dp) :: x(3, 6), fh(2, 6, 3), dh(6, 3), r4(3, 3), nan
    integer :: st

    nan = ieee_value(nan, ieee_quiet_nan)
    fh = 1
    dh = 1
    x = cnodes(vt, bulge(1))
    call pm_cfamily_set(x, 0, 3, .false., fh, dh, ft, st)
    call check(st.eq.2, 'family: p = 0 is invalid')
    call pm_cfamily_set(x, 1, 21, .false., fh, dh, ft, st)
    call check(st.eq.2, 'family: nbf = 21 is invalid')
    call pm_cfamily_set(x, 2, 3, .true., fh, dh, ft, st)
    call check(st.eq.2, 'family: RWG with p = 2 is invalid')
    x(2, 5) = nan
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call check(st.eq.3, 'family: NaN node')
    x = cnodes(vt, bulge(1))
    x(:, 3) = x(:, 2)
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call check(st.eq.4, 'family: degenerate vertices')
    x = cnodes(vt, bulge(1))
    dh(2, 1) = nan
    call pm_cfamily_set(x, 1, 3, .false., fh, dh, ft, st)
    call check(st.eq.3, 'family: NaN table')
    dh = 1
    call pm_cfamily_set(x, 1, 3, .true., fh, dh, ft, st)
    call pm_cfamily_set(cnodes(vs, bulge(2)), 1, 3, .true., fh, dh, fs, st)
    call pm_cfamily_set(cnodes(vs, bulge(2)), 2, 3, .false., fh, dh, f2, st)
    call check(st.eq.0, 'family: tables of order 2')
    call pm_ctested_pair(ft, f2, cmplx(k, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.2, 'pair: orders differ')
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 16, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.2, 'pair: ops = 16')
    call pm_ctested_pair(ft, fs, cmplx(k, 0.0_dp, dp), 1, 99, z, z, z, z, r4, r4, st)
    call check(st.eq.2, 'pair: order 99')
    call pm_ctested_pair(ft, fs, cmplx(nan, 0.0_dp, dp), 1, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.3, 'pair: NaN k')
    call pm_ctested_pair(ft, fs, (0.0_dp, 0.0_dp), 1, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.2, 'pair: L at k = 0')
    call pm_ctested_pair(ft, fs, (0.0_dp, 0.0_dp), 4, 0, z, z, z, z, r4, r4, st)
    call check(st.eq.0, 'pair: K at k = 0')

! Finished
    return
  end subroutine status


!=========================================================================================
! Status codes of the C entry: bad arguments 2, null outputs or tables 1.

  subroutine entry_status()
    implicit none

! Local variables
    complex(dp), target :: z(3, 3)
    real(dp), target :: r(3, 3)
    real(dp) :: xt(3, 6), xs(3, 6)
    type(c_ptr) :: pz, pr, nul

    xt = cnodes(vt, bulge(1))
    xs = cnodes(vs, bulge(2))
    pz = c_loc(z(1, 1))
    pr = c_loc(r(1, 1))
    nul = c_null_ptr
    call check(ent(xt, xs, 1, 1, 4, 1, pz, nul, nul).eq.2, 'entry: p = 4')
    call check(ent(xt, xs, 2, 1, 1, 1, pz, nul, nul).eq.2, 'entry: n x RWG family')
    call check(ent(xt, xs, 1, 1, 1, 1, nul, nul, nul).eq.1, 'entry: null L block')
    call check(ent(xt, xs, 1, 1, 1, 4, nul, pz, nul).eq.1, 'entry: null identity term')
    call check(ent(xt, xs, 0, 1, 1, 1, pz, nul, nul).eq.1, 'entry: null test tables')
    call check(ent(xt, xs, 1, 0, 1, 1, pz, nul, nul).eq.1, 'entry: null source tables')
    xs(:, 2) = xs(:, 1)
    call check(ent(xt, xs, 1, 1, 1, 4, nul, pz, pr).eq.4, 'entry: degenerate source')

! Finished
    return
  end subroutine entry_status


!=========================================================================================
! Entry status for nodes xt, xs, families fa, fb, order p, ops, blocks zl, zk and identity
! term r4.

  integer function ent(xt, xs, fa, fb, p, ops, zl, zk, r4)
    implicit none

! Parameters
    real(dp), intent(in) :: xt(3, 6), xs(3, 6)
    integer, value :: fa, fb, p, ops
    type(c_ptr), value :: zl, zk, r4

    ent = peakmom_eval_tested_pair_curved(xt, xs, k, 0.0_dp, fa, fb, p, 3, 3, &
         c_null_ptr, c_null_ptr, c_null_ptr, c_null_ptr, ops, 0, zl, c_null_ptr, zk, &
         c_null_ptr, r4, c_null_ptr)

! Finished
    return
  end function ent

end program test_curved
