! Curved point and plane-wave entries (handbook ch:curved): frozen literals (potentials:
! this kernel at high orders; plane wave: the prototype benchmark/curved/ by
! test/gen/curved_reference.py callbacks); flat nodes against the planar entries; gradient
! and curl against central differences; frozen against forced orders; status.
! Runs the checks named on the command line.

program test_curvedcb
! Constants
  use, intrinsic :: iso_c_binding, only: c_null_ptr, c_ptr, c_loc
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use pm_kinds, only: dp
! Interfaces
  use pm_geom, only: cross3
  use pm_api, only: peakmom_eval_point_moments, peakmom_eval_pw_moments, &
       peakmom_eval_point_curved, peakmom_eval_pw_curved
  use pm_curved, only: pm_cfamily, pm_cpotentials, pm_cpw
  use test_common, only: vt, unit, k, kcr, kci, kc, check, rel, run_checks, cnodes

  implicit none

! Constant definitions
! Mid-node shift, heights of the field points above the centroid, directions.
  real(dp), parameter :: bulge = 0.08_dp
  real(dp), parameter :: hs(2) = [0.15_dp, 1.5_dp]
  real(dp), parameter :: dirs(3, 2) = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.6_dp, 0.0_dp, &
       -0.8_dp], [3, 2])
! At k = kc: A, Phi, grad Phi, C of this kernel at the two points (point 1: near
! remainder 44, equal to 40 within 3e-12 and to the prototype within 3e-9; point 2:
! collapsed rule 30 x 30, equal to 36 x 36 within 4e-15; an independent rule agrees within
! 7e-13); plane-wave moments of f and n x f of the prototype.
  complex(dp), parameter :: refa(3, 3, 2) = reshape([ &
       (7.364897645284e-02_dp, 2.806934088055e-02_dp), &
       (7.831271172402e-02_dp, 3.039626815620e-02_dp), &
       (8.964560218411e-03_dp, 2.248916618318e-03_dp), &
       (-1.036152080632e-01_dp, -3.978414972761e-02_dp), &
       (2.754748714052e-02_dp, 1.093784927871e-02_dp), &
       (1.640514034690e-02_dp, 5.169014820662e-03_dp), &
       (3.025950824066e-02_dp, 1.147051484493e-02_dp), &
       (-9.688646859137e-02_dp, -3.671032460692e-02_dp), &
       (-3.817996122548e-02_dp, -1.569383779970e-02_dp), &
       (-5.477432328663e-03_dp, 7.768231440755e-03_dp), &
       (-5.964934844508e-03_dp, 8.403431652836e-03_dp), &
       (-3.786375691051e-04_dp, 6.416100893494e-04_dp), &
       (7.769761443566e-03_dp, -1.100459123067e-02_dp), &
       (-2.163269881987e-03_dp, 3.020244563963e-03_dp), &
       (-9.555695548931e-04_dp, 1.448603302958e-03_dp), &
       (-2.237611084664e-03_dp, 3.175738991354e-03_dp), &
       (7.140877527221e-03_dp, -1.016220282658e-02_dp), &
       (3.114558105425e-03_dp, -4.323907710718e-03_dp)], [3, 3, 2])
  complex(dp), parameter :: refphi(3, 2) = reshape([ &
       (3.305615729679e-01_dp, 1.265479831135e-01_dp), &
       (3.166338889736e-01_dp, 1.212160859329e-01_dp), &
       (3.095836423738e-01_dp, 1.185170593048e-01_dp), &
       (-2.470749667481e-02_dp, 3.501144395715e-02_dp), &
       (-2.366648575848e-02_dp, 3.353629267674e-02_dp), &
       (-2.313952207405e-02_dp, 3.278956548913e-02_dp)], [3, 2])
  complex(dp), parameter :: refg(3, 3, 2) = reshape([ &
       (-1.240762554845e-01_dp, -2.073452753756e-03_dp), &
       (2.783946627547e-01_dp, 4.355250336621e-03_dp), &
       (-9.464711650814e-01_dp, -1.533859846695e-02_dp), &
       (-1.188485006004e-01_dp, -1.986091133129e-03_dp), &
       (2.666649482155e-01_dp, 4.171748818704e-03_dp), &
       (-9.065931139860e-01_dp, -1.469233111517e-02_dp), &
       (-1.162021911988e-01_dp, -1.941868348563e-03_dp), &
       (2.607273221119e-01_dp, 4.078859652546e-03_dp), &
       (-8.864066928799e-01_dp, -1.436518812418e-02_dp), &
       (-3.357344798067e-03_dp, -8.485938591432e-03_dp), &
       (7.874023201103e-03_dp, 2.000129568145e-02_dp), &
       (-2.618951282576e-02_dp, -6.635547073156e-02_dp), &
       (-3.215888436435e-03_dp, -8.128397120306e-03_dp), &
       (7.542263807764e-03_dp, 1.915857302852e-02_dp), &
       (-2.508605952558e-02_dp, -6.355968893713e-02_dp), &
       (-3.144282688270e-03_dp, -7.947408268022e-03_dp), &
       (7.374325941296e-03_dp, 1.873198361704e-02_dp), &
       (-2.452748726901e-02_dp, -6.214445356145e-02_dp)], [3, 3, 2])
  complex(dp), parameter :: refc(3, 3, 2) = reshape([ &
       (2.120733211636e-01_dp, 2.571418898372e-03_dp), &
       (-1.889328153056e-01_dp, -2.291724820491e-03_dp), &
       (-8.329839768299e-02_dp, -9.880204572816e-04_dp), &
       (8.678870340722e-02_dp, 1.050363123610e-03_dp), &
       (2.769035764459e-01_dp, 3.373566747920e-03_dp), &
       (6.985342105052e-02_dp, 7.852129828095e-04_dp), &
       (-2.834331529058e-01_dp, -3.431500028782e-03_dp), &
       (-9.381166121675e-02_dp, -1.153699384255e-03_dp), &
       (9.704272010957e-03_dp, 1.566521601826e-04_dp), &
       (6.320611684808e-03_dp, 1.601023724698e-02_dp), &
       (-5.655344230176e-03_dp, -1.430940697034e-02_dp), &
       (-2.510521248703e-03_dp, -6.360671019682e-03_dp), &
       (2.537394709040e-03_dp, 6.444166938776e-03_dp), &
       (8.245472209698e-03_dp, 2.082553831703e-02_dp), &
       (2.153608307479e-03_dp, 5.453107110657e-03_dp), &
       (-8.452043860570e-03_dp, -2.133453280634e-02_dp), &
       (-2.744847620129e-03_dp, -6.944840883720e-03_dp), &
       (2.583535323409e-04_dp, 6.351235202230e-04_dp)], [3, 3, 2])
  complex(dp), parameter :: refpw(3, 3, 2, 2) = reshape([ &
       (1.857846233447e-01_dp, 1.440339117926e-01_dp), &
       (1.858866955481e-01_dp, 1.694659736434e-01_dp), &
       (1.049682202269e-02_dp, 1.341307736316e-02_dp), &
       (-2.517322336113e-01_dp, -2.140898058302e-01_dp), &
       (6.062663947702e-02_dp, 6.654565104473e-02_dp), &
       (3.030324916522e-02_dp, 2.814860567122e-02_dp), &
       (7.791677257857e-02_dp, 5.713679934213e-02_dp), &
       (-2.447617883884e-01_dp, -1.864914224152e-01_dp), &
       (-1.092751380301e-01_dp, -7.773287418659e-02_dp), &
       (2.555626586613e-01_dp, 1.712521028285e-02_dp), &
       (2.879535840077e-01_dp, -2.986087189516e-02_dp), &
       (2.303219386732e-02_dp, -1.421561240937e-02_dp), &
       (-3.817568533049e-01_dp, 5.819619104144e-02_dp), &
       (1.061819637464e-01_dp, -2.219498672292e-02_dp), &
       (4.684031925266e-02_dp, -6.050441338163e-04_dp), &
       (1.002240822884e-01_dp, 2.464419362486e-02_dp), &
       (-3.424682302359e-01_dp, 1.165885493830e-02_dp), &
       (-1.453550487109e-01_dp, -4.710852589513e-03_dp), &
       (-1.791996754418e-01_dp, -1.655485121589e-01_dp), &
       (1.749548866174e-01_dp, 1.359172138404e-01_dp), &
       (7.879816870658e-02_dp, 5.961961258199e-02_dp), &
       (-6.609993153571e-02_dp, -7.114400054172e-02_dp), &
       (-2.422093413958e-01_dp, -2.074260364660e-01_dp), &
       (-6.748693929020e-02_dp, -5.123817650980e-02_dp), &
       (2.636941265039e-01_dp, 1.994498959687e-01_dp), &
       (8.727103424400e-02_dp, 6.344524780112e-02_dp), &
       (-7.731926851873e-03_dp, -5.966435967504e-03_dp), &
       (-2.810081294354e-01_dp, 3.442993063216e-02_dp), &
       (2.407659528656e-01_dp, 1.612557694778e-02_dp), &
       (1.063929460764e-01_dp, 1.053559285590e-02_dp), &
       (-1.140227268159e-01_dp, 2.129282758936e-02_dp), &
       (-3.684116155953e-01_dp, 5.557917297855e-02_dp), &
       (-9.664753821106e-02_dp, 1.325515861390e-02_dp), &
       (3.673094822370e-01_dp, -1.114170148841e-02_dp), &
       (1.116333874740e-01_dp, 2.759909791292e-02_dp), &
       (-1.081574170532e-02_dp, 1.157516770105e-04_dp)], [3, 3, 2, 2])

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

    select case (name)
    case ('prototype')
      call point_prototype()
      call pw_prototype()
    case ('flat')
      call point_flat()
      call pw_flat()
    case ('point_derivatives')
      call point_derivatives()
    case ('orders')
      call point_orders()
      call pw_orders()
    case ('pw_distorted')
      call pw_distorted()
    case ('guards')
      call guards()
    case ('status')
      call status()
      call point_curvature()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! Unit normal of the chord triangle of the nodes x.

  pure function normal(x) result(nn)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3, 6)
    real(dp) :: nn(3)

    nn = cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1))
    nn = nn/norm2(nn)

! Finished
    return
  end function normal


!=========================================================================================
! Status of the RWG potentials of the curved source x at n points through the C entry.

  integer function cpoint(x, kk, n, pts, order, a, phi, g, c)
    implicit none

! Parameters
    integer, value :: n, order
    real(dp), intent(in) :: x(3, 6), pts(3, n)
    complex(dp), value :: kk
    complex(dp), intent(out) :: a(3, 3, n), phi(3, n), g(3, 3, n), c(3, 3, n)

    cpoint = peakmom_eval_point_curved(x, kk%re, kk%im, 1, 1, 3, c_null_ptr, c_null_ptr, &
         n, pts, order, a, phi, g, c)

! Finished
    return
  end function cpoint


!=========================================================================================
! Curved source, near and far point: the potentials equal the reference within 1e-9.

  subroutine point_prototype()
    implicit none

! Local variables
    complex(dp) :: a(3, 3, 2), phi(3, 2), g(3, 3, 2), c(3, 3, 2)
    real(dp) :: x(3, 6), nn(3), pts(3, 2)
    integer :: st, i

    x = cnodes(vt, bulge)
    nn = normal(x)
    do i = 1, 2
      pts(:, i) = sum(x(:, 1:3), 2)/3 + hs(i)*nn
    end do
    st = cpoint(x, kc, 2, pts, 0, a, phi, g, c)
    call check(st.eq.0 .and. rel([a(:, :, 1)], [refa(:, :, 1)]).lt.1.0e-9_dp .and. &
         rel([a(:, :, 2)], [refa(:, :, 2)]).lt.1.0e-9_dp, 'A equals the reference')
    call check(rel([phi(:, 1)], [refphi(:, 1)]).lt.1.0e-9_dp .and. &
         rel([phi(:, 2)], [refphi(:, 2)]).lt.1.0e-9_dp, 'Phi equals the reference')
    call check(rel([g(:, :, 1)], [refg(:, :, 1)]).lt.1.0e-9_dp .and. &
         rel([g(:, :, 2)], [refg(:, :, 2)]).lt.1.0e-9_dp, 'grad Phi equals the reference')
    call check(rel([c(:, :, 1)], [refc(:, :, 1)]).lt.1.0e-9_dp .and. &
         rel([c(:, :, 2)], [refc(:, :, 2)]).lt.1.0e-9_dp, 'C equals the reference')

! Finished
    return
  end subroutine point_prototype


!=========================================================================================
! Flat nodes: the potentials equal the RWG sums of the planar point moments within 1e-6:
! f_a = l_a/(2A) sum_j (p_j - p_a) N_j, div f_a = l_a/A.

  subroutine point_flat()
    implicit none

! Local variables
    integer, parameter :: n = 4
    real(dp), parameter :: h(n) = [0.03_dp, 0.12_dp, 0.4_dp, 2.0_dp]
    complex(dp) :: a(3, 3, n), phi(3, n), g(3, 3, n), c(3, 3, n)
    complex(dp) :: pa(3, 3, n), pphi(3, n), pg(3, 3, n), pc(3, 3, n)
    complex(dp) :: s(3, n), sp(3, n), gs(3, 3, n)
    real(dp) :: x(3, 6), nn(3), pts(3, n), l, a2, e(3)
    integer :: st, sq, i, ia, j

    x = cnodes(vt, 0.0_dp)
    nn = normal(x)
    do i = 1, n
      pts(:, i) = 0.5_dp*x(:, 1) + 0.3_dp*x(:, 2) + 0.2_dp*x(:, 3) + h(i)*nn
    end do
    a2 = norm2(cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1)))
    st = cpoint(x, kc, n, pts, 0, a, phi, g, c)
    sq = peakmom_eval_point_moments(reshape(x(:, 1:3), [3, 3]), kcr, kci, 1, n, pts, &
         0, s, sp, gs)
    pa = 0
    pc = 0
    do i = 1, n
      do ia = 1, 3
        l = norm2(x(:, mod(ia, 3) + 1) - x(:, mod(ia + 1, 3) + 1))
        do j = 1, 3
          e = l/a2*(x(:, j) - x(:, ia))
          pa(:, ia, i) = pa(:, ia, i) + e*s(j, i)
          pc(1, ia, i) = pc(1, ia, i) + gs(2, j, i)*e(3) - gs(3, j, i)*e(2)
          pc(2, ia, i) = pc(2, ia, i) + gs(3, j, i)*e(1) - gs(1, j, i)*e(3)
          pc(3, ia, i) = pc(3, ia, i) + gs(1, j, i)*e(2) - gs(2, j, i)*e(1)
        end do
        pphi(ia, i) = 2*l/a2*sum(s(:, i))
        pg(:, ia, i) = 2*l/a2*sum(gs(:, :, i), 2)
      end do
    end do
    call check(st + sq.eq.0 .and. rel([a], [pa]).lt.1.0e-6_dp, &
         'flat A equals the planar entry')
    call check(rel([phi], [pphi]).lt.1.0e-6_dp, 'flat Phi equals the planar entry')
    call check(rel([g], [pg]).lt.1.0e-6_dp, 'flat grad Phi equals the planar entry')
    call check(rel([c], [pc]).lt.1.0e-6_dp, 'flat C equals the planar entry')

! Finished
    return
  end subroutine point_flat


!=========================================================================================
! Curved source at order 16: grad Phi and C equal the fourth-order central differences of
! Phi and A (step 1e-3) within 1e-6, near and far point.

  subroutine point_derivatives()
    implicit none

! Local variables
    real(dp), parameter :: step = 1.0e-3_dp
    real(dp), parameter :: cf(4) = [1.0_dp, -8.0_dp, 8.0_dp, -1.0_dp]/(12*step)
    real(dp), parameter :: off(4) = [-2.0_dp, -1.0_dp, 1.0_dp, 2.0_dp]*step
    complex(dp) :: a(3, 3, 13), phi(3, 13), g(3, 3, 13), c(3, 3, 13)
    complex(dp) :: da(3, 3, 3), dg(3, 3), dc(3, 3)
    real(dp) :: x(3, 6), nn(3), pts(3, 13)
    integer :: st, ih, id, i, ia

    x = cnodes(vt, bulge)
    nn = normal(x)
    do ih = 1, 2
      ! Point 1: centre; 2 + 4 (id - 1) + i: offset off(i) along axis id.
      pts = spread(sum(x(:, 1:3), 2)/3 + hs(ih)*nn + [0.02_dp, -0.03_dp, 0.0_dp], 2, 13)
      do id = 1, 3
        do i = 1, 4
          pts(id, 1 + 4*(id - 1) + i) = pts(id, 1) + off(i)
        end do
      end do
      st = cpoint(x, kc, 13, pts, 16, a, phi, g, c)
      ! da(:, ia, id) = d A_ia / d x_id.
      do id = 1, 3
        dg(id, :) = matmul(phi(:, 2 + 4*(id - 1):5 + 4*(id - 1)), cf)
        do ia = 1, 3
          da(:, ia, id) = matmul(a(:, ia, 2 + 4*(id - 1):5 + 4*(id - 1)), cf)
        end do
      end do
      do ia = 1, 3
        dc(1, ia) = da(3, ia, 2) - da(2, ia, 3)
        dc(2, ia) = da(1, ia, 3) - da(3, ia, 1)
        dc(3, ia) = da(2, ia, 1) - da(1, ia, 2)
      end do
      call check(st.eq.0 .and. rel([g(:, :, 1)], [dg]).lt.1.0e-6_dp, &
           'grad Phi equals the difference')
      call check(rel([c(:, :, 1)], [dc]).lt.1.0e-6_dp, 'C equals the curl by differences')
    end do

! Finished
    return
  end subroutine point_derivatives


!=========================================================================================
! Curved source, |k| diameter 1.8 and 4.9, points from 0.03 to 3 above the surface (the
! centre of the surface is 4/3 bulge above the chord plane): frozen orders against order
! 16 (near) and 24 (far) within 1e-6.

  subroutine point_orders()
    implicit none

! Local variables
    integer, parameter :: n = 8
    real(dp), parameter :: h(n) = [0.03_dp, 0.06_dp, 0.15_dp, 0.25_dp, 0.4_dp, 0.7_dp, &
         1.4_dp, 3.0_dp]
    complex(dp) :: a(3, 3, n, 2), phi(3, n, 2), g(3, 3, n, 2), c(3, 3, n, 2)
    real(dp) :: x(3, 6), nn(3), pts(3, n)
    integer :: st, i, io, ik
    complex(dp) :: kk

    x = cnodes(vt, bulge)
    nn = normal(x)
    do i = 1, n
      pts(:, i) = 0.2_dp*x(:, 1) + 0.3_dp*x(:, 2) + 0.5_dp*x(:, 3) + &
           (h(i) + 4*bulge/3)*nn
    end do
    do ik = 1, 2
      kk = merge(kc, cmplx(4.0_dp, 0.0_dp, dp), ik.eq.1)
      st = 0
      do i = 1, n
        do io = 1, 2
          st = st + cpoint(x, kk, 1, pts(:, i:i), &
               merge(0, merge(16, 24, h(i).lt.0.25_dp), io.eq.1), a(:, :, i:i, io), &
               phi(:, i:i, io), g(:, :, i:i, io), c(:, :, i:i, io))
        end do
      end do
      call check(st.eq.0 .and. rel([a(:, :, :, 1)], [a(:, :, :, 2)]).lt.1.0e-6_dp, &
           'frozen A')
      call check(rel([phi(:, :, 1)], [phi(:, :, 2)]).lt.1.0e-6_dp, 'frozen Phi')
      call check(rel([g(:, :, :, 1)], [g(:, :, :, 2)]).lt.1.0e-6_dp, 'frozen grad Phi')
      call check(rel([c(:, :, :, 1)], [c(:, :, :, 2)]).lt.1.0e-6_dp, 'frozen C')
    end do

! Finished
    return
  end subroutine point_orders


!=========================================================================================
! Near point beyond the centre of curvature of the source triangle: status 0.

  subroutine point_curvature()
    implicit none

! Local variables
    complex(dp) :: a(3, 3, 1), phi(3, 1), g(3, 3, 1), c(3, 3, 1)
    real(dp) :: x(3, 6)
    integer :: st

    x = cnodes(unit, -0.3_dp)
    st = cpoint(x, kc, 1, reshape([0.3_dp, 0.3_dp, -0.1_dp], [3, 1]), 0, a, phi, g, c)
    call check(st.eq.0, 'near point beyond the centre of curvature: status 0')

! Finished
    return
  end subroutine point_curvature


!=========================================================================================
! Curved triangle: plane-wave moments of f and n x f equal the prototype within 1e-9.

  subroutine pw_prototype()
    implicit none

! Local variables
    complex(dp) :: pm(3, 3, 2)
    real(dp) :: x(3, 6)
    integer :: st, rot

    x = cnodes(vt, bulge)
    do rot = 0, 1
      st = peakmom_eval_pw_curved(x, kcr, kci, 1, 1, 3, c_null_ptr, c_null_ptr, rot, &
           2, dirs, 0, pm)
      call check(st.eq.0 .and. rel([pm], [refpw(:, :, :, rot + 1)]).lt.1.0e-9_dp, &
           'plane-wave moments equal the prototype: '//merge('n x f', 'f    ', rot.eq.1))
    end do

! Finished
    return
  end subroutine pw_prototype


!=========================================================================================
! Flat nodes: moments of f equal the RWG sums of the planar moments, moments of n x f
! their cross product with the normal, within 1e-12.

  subroutine pw_flat()
    implicit none

! Local variables
    complex(dp) :: pm(3, 3, 2, 2), pp(3, 2), q(3, 3, 2), qn(3, 3, 2)
    real(dp) :: x(3, 6), nn(3), l, a2, e(3)
    integer :: sq, rot, ia, j, id

    x = cnodes(vt, 0.0_dp)
    nn = normal(x)
    a2 = norm2(cross3(x(:, 2) - x(:, 1), x(:, 3) - x(:, 1)))
    sq = peakmom_eval_pw_moments(reshape(x(:, 1:3), [3, 3]), k, 0.0_dp, 1, 2, dirs, 0, pp)
    do rot = 0, 1
      sq = sq + peakmom_eval_pw_curved(x, k, 0.0_dp, 1, 1, 3, c_null_ptr, c_null_ptr, &
           rot, 2, dirs, 0, pm(:, :, :, rot + 1))
    end do
    q = 0
    do id = 1, 2
      do ia = 1, 3
        l = norm2(x(:, mod(ia, 3) + 1) - x(:, mod(ia + 1, 3) + 1))
        do j = 1, 3
          e = l/a2*(x(:, j) - x(:, ia))
          q(:, ia, id) = q(:, ia, id) + e*pp(j, id)
        end do
        qn(1, ia, id) = nn(2)*q(3, ia, id) - nn(3)*q(2, ia, id)
        qn(2, ia, id) = nn(3)*q(1, ia, id) - nn(1)*q(3, ia, id)
        qn(3, ia, id) = nn(1)*q(2, ia, id) - nn(2)*q(1, ia, id)
      end do
    end do
    call check(sq.eq.0 .and. rel([pm(:, :, :, 1)], [q]).lt.1.0e-12_dp, &
         'flat moments of f')
    call check(rel([pm(:, :, :, 2)], [qn]).lt.1.0e-12_dp, 'flat moments of n x f')

! Finished
    return
  end subroutine pw_flat


!=========================================================================================
! Curved triangle, |k| diameter 1.8 and 9.7: default order against order 48 within 1e-7;
! |k| diameter 29 (above 16): order 0 status 2, order 48 status 0.

  subroutine pw_orders()
    implicit none

! Local variables
    real(dp), parameter :: ks(3) = [1.5_dp, 8.0_dp, 24.0_dp]
    complex(dp) :: pm(3, 3, 2, 2)
    real(dp) :: x(3, 6)
    integer :: st, ik, io, rot

    x = cnodes(vt, bulge)
    do ik = 1, 3
      do rot = 0, 1
        do io = 1, 2
          st = peakmom_eval_pw_curved(x, ks(ik), 0.0_dp, 1, 1, 3, c_null_ptr, &
               c_null_ptr, rot, 2, dirs, 48*(io - 1), pm(:, :, :, io))
          call check(st.eq.merge(2, 0, ik.eq.3 .and. io.eq.1), &
               'curved plane-wave moments: status')
        end do
        if (ik.lt.3) call check(rel([pm(:, :, :, 1)], [pm(:, :, :, 2)]).lt.1.0e-7_dp, &
             'default plane-wave order')
      end do
    end do

! Finished
    return
  end subroutine pw_orders


!=========================================================================================
! Status codes: bad arguments 2, null outputs or tables 1, non-finite input 3, degenerate
! triangle 4.

  subroutine status()
    implicit none

! Local variables
    complex(dp) :: a(3, 3, 1), phi(3, 1), g(3, 3, 1), c(3, 3, 1), pm(3, 3, 1)
    real(dp) :: x(3, 6), xd(3, 6), nn(3), pt(3, 1), bad(3, 1)
    type(pm_cfamily) :: fam
    type(c_ptr) :: nul
    integer :: st

    nul = c_null_ptr
    x = cnodes(vt, bulge)
    nn = normal(x)
    pt(:, 1) = x(:, 1) + nn
    bad = pt
    bad(2, 1) = ieee_value(1.0_dp, ieee_quiet_nan)
    xd = x
    xd(:, 2) = xd(:, 1)
    call check(peakmom_eval_point_curved(x, k, 0.0_dp, 1, 4, 3, nul, nul, 1, pt, 0, a, &
         phi, g, c).eq.2, 'point: p = 4')
    call check(peakmom_eval_point_curved(x, k, 0.0_dp, 4, 1, 3, nul, nul, 1, pt, 0, a, &
         phi, g, c).eq.2, 'point: family 4')
    call check(peakmom_eval_point_curved(x, k, 0.0_dp, 1, 1, 3, nul, nul, 0, pt, 0, a, &
         phi, g, c).eq.2, 'point: no points')
    call check(peakmom_eval_point_curved(x, k, 0.0_dp, 1, 1, 3, nul, nul, 1, pt, 0, a, &
         phi, g).eq.1, 'point: null output')
    call check(peakmom_eval_point_curved(x, k, 0.0_dp, 0, 1, 3, nul, nul, 1, pt, 0, a, &
         phi, g, c).eq.1, 'point: null tables')
    call check(cpoint(x, cmplx(k, 0.0_dp, dp), 1, bad, 0, a, phi, g, c).eq.3, &
         'point: non-finite point')
    call check(cpoint(xd, cmplx(k, 0.0_dp, dp), 1, pt, 0, a, phi, g, c).eq.4, &
         'point: degenerate source')
    call check(peakmom_eval_pw_curved(x, k, 0.0_dp, 1, 4, 3, nul, nul, 0, 1, dirs, 0, &
         pm).eq.2, 'plane wave: p = 4')
    call check(peakmom_eval_pw_curved(x, k, 0.0_dp, 1, 1, 3, nul, nul, 2, 1, dirs, 0, &
         pm).eq.2, 'plane wave: rot = 2')
    call check(peakmom_eval_pw_curved(x, k, 0.0_dp, 1, 1, 3, nul, nul, 0, 1, dirs, &
         0).eq.1, 'plane wave: null output')
    call check(peakmom_eval_pw_curved(x, k, 0.0_dp, 0, 1, 3, nul, nul, 0, 1, dirs, 0, &
         pm).eq.1, 'plane wave: null tables')
    call check(peakmom_eval_pw_curved(x, k, 0.0_dp, 1, 1, 3, nul, nul, 0, 1, bad, 0, &
         pm).eq.3, 'plane wave: non-finite direction')
    call check(peakmom_eval_pw_curved(xd, k, 0.0_dp, 1, 1, 3, nul, nul, 0, 1, dirs, 0, &
         pm).eq.4, 'plane wave: degenerate triangle')
    st = peakmom_eval_pw_curved(2*x, 10.0_dp, 0.0_dp, 1, 1, 3, nul, nul, 0, 1, dirs, 0, &
         pm)
    call check(st.eq.2, 'plane wave: k 10, nodes x 2, kd above 16')
    st = peakmom_eval_pw_curved(x/2, 20.0_dp, 0.0_dp, 1, 1, 3, nul, nul, 0, 1, dirs, 0, &
         pm)
    call check(st.eq.0, 'plane wave: k 20, nodes / 2, kd below 16')
    ! Family not set: p = 0.
    call pm_cpotentials(fam, cmplx(k, 0.0_dp, dp), 1, pt, 0, a, phi, g, c, st)
    call check(st.eq.2, 'potentials: family not set')
    call pm_cpw(fam, cmplx(k, 0.0_dp, dp), 1, dirs(:, 1:1), 0, .false., pm, st)
    call check(st.eq.2, 'plane wave: family not set')

! Finished
    return
  end subroutine status

!=========================================================================================
! Plane-wave moments of n x f at k d near 0 on a distorted triangle (mid nodes moved in
! the plane and off it, Jacobian ratio 0.61): frozen rule within 1e-6 of order 40.

  subroutine pw_distorted()
    implicit none

! Local variables
    real(dp), parameter :: mv(3, 3) = reshape([-0.16_dp, -0.16_dp, 0.11_dp, 0.06_dp, &
         -0.12_dp, 0.02_dp, -0.05_dp, 0.0_dp, 0.16_dp], [3, 3])
    complex(dp) :: p(3, 3, 2), pr(3, 3, 2)
    real(dp) :: x(3, 6)
    integer :: st, sr, i, ir

    x = cnodes(unit, 0.0_dp)
    x(:, 4:6) = x(:, 4:6) + mv
    do i = 0, 4
      do ir = 0, 1
        st = peakmom_eval_pw_curved(x, 0.05_dp*i, 0.0_dp, 2 - ir, 1, 3, c_null_ptr, &
             c_null_ptr, ir, 2, dirs, 0, p)
        sr = peakmom_eval_pw_curved(x, 0.05_dp*i, 0.0_dp, 2 - ir, 1, 3, c_null_ptr, &
             c_null_ptr, ir, 2, dirs, 40, pr)
        call check(st + sr.eq.0 .and. rel([p], [pr]).lt.1.0e-6_dp, &
             'n x f, k d near 0, distorted triangle: frozen equals order 40')
      end do
    end do

! Finished
    return
  end subroutine pw_distorted


!=========================================================================================
! Limits of the callbacks: point on the triangle (face, edge, vertex, curved mid node):
! NaN; 1e-9 above it finite.  Status: direction not a unit vector 2; growing wave 3.

  subroutine guards()
    implicit none

! Local variables
    complex(dp) :: a(3, 3, 1), phi(3, 1), g(3, 3, 1), c(3, 3, 1), p(3, 3, 1)
    real(dp) :: x(3, 6), xb(3, 6), q(3, 1)
    integer :: st, i, ic

    x = cnodes(unit, 0.0_dp)
    xb = cnodes(unit, bulge)
    do ic = 0, 1
      do i = 1, 4
        if (i.eq.1) q(:, 1) = [0.3_dp, 0.25_dp, 0.0_dp]
        if (i.eq.2) q(:, 1) = x(:, 6)
        if (i.eq.3) q(:, 1) = x(:, 2)
        if (i.eq.4) q(:, 1) = xb(:, 4)
        st = cpoint(merge(xb, x, i.eq.4), kc, 1, q, 12*ic, a, phi, g, c)
        call check(st.eq.0 .and. all(a.ne.a) .and. all(phi.ne.phi) .and. all(g.ne.g) &
             .and. all(c.ne.c), 'point on the triangle: NaN')
      end do
    end do
    q(:, 1) = [0.3_dp, 0.25_dp, 1.0e-9_dp]
    st = cpoint(x, kc, 1, q, 0, a, phi, g, c)
    call check(st.eq.0 .and. all(abs(g).lt.1.0e3_dp), 'point 1e-9 off: status 0')
    q(:, 1) = [0.0_dp, 0.0_dp, 200.0_dp]
    st = cpoint(x, (0.0_dp, -8.0_dp), 1, q, 0, a, phi, g, c)
    call check(st.eq.3, 'point, growing wave: status 3')
    st = peakmom_eval_pw_curved(x, k, 0.0_dp, 1, 1, 3, c_null_ptr, c_null_ptr, 0, 1, &
         [0.0_dp, 0.0_dp, 1.001_dp], 0, p)
    call check(st.eq.2, 'plane wave: direction not a unit vector')
    st = peakmom_eval_pw_curved(x, 0.0_dp, -2000.0_dp, 1, 1, 3, c_null_ptr, c_null_ptr, &
         0, 1, [1.0_dp, 0.0_dp, 0.0_dp], 8, p)
    call check(st.eq.3, 'plane wave, growing wave: status 3')

! Finished
    return
  end subroutine guards

end program test_curvedcb
