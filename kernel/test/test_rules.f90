! Compile-time rules (pm_tables, pm_quadrature): Gauss-Legendre exact to degree 2n - 1,
! symmetric and collapsed triangle rules exact to their rule degree, touching tables
! against the Legendre expansion they stand for, the plane-wave order limit.  Runs the
! checks named on the command line.

program test_rules
! Constants
  use, intrinsic :: iso_c_binding, only: c_double_complex
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument
! Interfaces
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n, pm_tri_rule, pm_tri_product, &
       pm_tri_max_degree, pm_tri_max_points
  use pm_tables, only: tri_start, tch_nl, tch_nd, tch_ga, tch_gc, tch_start, tch_bq, &
       tch_tp, tch_wq
  use pm_api, only: peakmom_eval_pw_moments
  use pm_geom, only: tri_diam
  use test_common, only: vt, tri, check, run_checks

  implicit none

  call run_checks(one)

contains

!=========================================================================================
! The check called name.

  subroutine one(name)
    implicit none

! Parameters
    character(len=*), intent(in) :: name

    select case (name)
    case ('gauss_exact')
      call gauss_exact()
    case ('tri_exact', 'product_exact')
      call tri_exact(name.eq.'product_exact')
    case ('touch_tables')
      call touch_tables()
    case ('pw_limit')
      call pw_limit()
    case default
      call check(.false., 'unknown check '//name)
    end select

! Finished
    return
  end subroutine one


!=========================================================================================
! n = 1..64: sum w x^j = 1/(j + 1), j <= 2n - 1, within 1e-14; x ascending in (0, 1),
! x(i) + x(n + 1 - i) = 1 within 2 ulp; n = 0 and 65 refused.

  subroutine gauss_exact()
    implicit none

! Local variables
    real(dp) :: x(pm_gauss_max_n), w(pm_gauss_max_n), e, s
    integer :: n, j, st
    logical :: ok

    ok = .true.
    e = 0
    do n = 1, pm_gauss_max_n
      call pm_gauss_1d(n, x, w, st)
      ok = ok .and. st.eq.pm_status_ok .and. all(x(1:n).gt.0) .and. all(x(1:n).lt.1)
      ok = ok .and. all(x(2:n).gt.x(1:n - 1))
      ok = ok .and. all(abs(x(1:n) + x(n:1:-1) - 1).le.2*epsilon(1.0_dp))
      do j = 0, 2*n - 1
        s = sum(w(1:n)*x(1:n)**j)
        e = max(e, abs(s*(j + 1) - 1))
      end do
    end do
    call pm_gauss_1d(0, x, w, st)
    ok = ok .and. st.eq.pm_err_invalid_argument
    call pm_gauss_1d(pm_gauss_max_n + 1, x, w, st)
    ok = ok .and. st.eq.pm_err_invalid_argument
    call check(ok .and. e.le.1.0e-14_dp, 'Gauss-Legendre 1-64 exact, symmetric, bounded')

! Finished
    return
  end subroutine gauss_exact


!=========================================================================================
! Each rule of degree d (symmetric 1-40, or collapsed 18-40): rule degree >= d, interior
! nodes, mean of x^a y^b over the triangle 2 a! b!/(a + b + 2)! for a + b <= rule degree
! within 4e-15; orbit rules have orbit_npts points.  Degrees out of range refused.

  subroutine tri_exact(prod)
    implicit none

! Parameters
    logical, value :: prod

! Local variables
! Points of the orbit rules, degrees 18, 20, ..., 40 (validation/data/tri_rules.f90).
    integer, parameter :: orbit_npts(12) = [67, 81, 99, 114, 132, 150, 171, 192, 216, &
         243, 267, 294]
    real(dp) :: b(3, pm_tri_max_points), w(pm_tri_max_points), e, s
    integer :: d, rd, np, st, a, c, d0
    logical :: ok

    ok = .true.
    e = 0
    d0 = merge(18, 1, prod)
    do d = d0, pm_tri_max_degree
      if (prod) then
        call pm_tri_product(d, rd, np, b, w, st)
      else
        call pm_tri_rule(d, rd, np, b, w, st)
        if (d.ge.18) ok = ok .and. np.eq.orbit_npts((rd - 18)/2 + 1) .and. &
             np.eq.tri_start(13 + (rd - 18)/2 + 1) - tri_start(13 + (rd - 18)/2)
      end if
      ok = ok .and. st.eq.pm_status_ok .and. rd.ge.d .and. all(b(:, 1:np).gt.0) .and. &
           all(abs(sum(b(:, 1:np), 1) - 1).le.4*epsilon(1.0_dp))
      do a = 0, rd
        do c = 0, rd - a
          s = sum(w(1:np)*b(2, 1:np)**a*b(3, 1:np)**c)
          e = max(e, abs(s - 2*gamma(a + 1.0_dp)*gamma(c + 1.0_dp)/gamma(a + c + 3.0_dp)))
        end do
      end do
    end do
    if (prod) then
      call pm_tri_product(d0 - 1, rd, np, b, w, st)
    else
      call pm_tri_rule(d0 - 1, rd, np, b, w, st)
    end if
    ok = ok .and. st.eq.pm_err_invalid_argument .and. np.eq.0
    call check(ok .and. e.le.4.0e-15_dp, merge('collapsed', 'symmetric', prod)// &
         ' rules exact to their degree, interior')

! Finished
    return
  end subroutine tri_exact


!=========================================================================================
! Every touching table t: sum_j tch_ga(j + 1, ml, t) P_j(2s - 1) = s^ka (1 - s)^kb
! L_ml(s) (k /= 0; gc with s^(ka - 1)) at s = 0.13, 0.71 within 1e-12; k = 0: ga(1, ml) =
! w_ml s_ml^ka (1 - s_ml)^kb on the nl Gauss nodes; points: mu = bq/(1 - tp) on the
! shared simplex of dimension kb, weights summing to 1 (kb < 2) or 1/2.

  subroutine touch_tables()
    implicit none

! Local variables
    real(dp), parameter :: sv(2) = [0.13_dp, 0.71_dp]
    integer, parameter :: kav(5) = [2, 1, 0, 1, 0], kbv(5) = [0, 1, 2, 0, 1]
    real(dp) :: tl(8), wl(8), leg(0:8), lag, f, g, e, ws
    integer :: t, c, ka, kb, p, nl, nd, ml, j, is, i0, np, st
    logical :: ok

    ok = .true.
    e = 0
    do t = 1, 30
      c = mod(t - 1, 5) + 1
      p = mod((t - 1)/5, 3) + 1
      ka = kav(c)
      kb = kbv(c)
      nl = tch_nl(t)
      nd = tch_nd(t)
      call pm_gauss_1d(nl, tl, wl, st)
      if (t.gt.15) then
        ok = ok .and. nl.eq.p + 2 .and. nd.eq.0
        e = max(e, maxval(abs(tch_ga(1, 1:nl, t) - wl(1:nl)*tl(1:nl)**ka* &
             (1 - tl(1:nl))**kb)))
      else
        ok = ok .and. nl.eq.2*p + 1 .and. nd.eq.ka + kb + nl - 1
        do is = 1, 2
          leg(0) = 1
          leg(1) = 2*sv(is) - 1
          do j = 1, nd - 1
            leg(j + 1) = ((2*j + 1)*leg(1)*leg(j) - j*leg(j - 1))/(j + 1)
          end do
          do ml = 1, nl
            lag = product((sv(is) - tl(1:nl))/(tl(ml) - tl(1:nl)), &
                 mask=[(j.ne.ml, j = 1, nl)])
            f = sum(tch_ga(1:nd + 1, ml, t)*leg(0:nd))
            g = sum(tch_gc(1:nd + 1, ml, t)*leg(0:nd))
            e = max(e, abs(f - sv(is)**ka*(1 - sv(is))**kb*lag))
            if (ka.gt.0) e = max(e, abs(g - sv(is)**(ka - 1)*(1 - sv(is))**kb*lag))
          end do
        end do
      end if
      i0 = tch_start(t)
      np = tch_start(t + 1) - i0
      ws = sum(tch_wq(i0:i0 + np - 1))/nl
      ok = ok .and. abs(ws - merge(0.5_dp, 1.0_dp, kb.eq.2)).le.1.0e-15_dp
      ok = ok .and. all(abs(sum(tch_bq(:, i0:i0 + np - 1), 1) + tch_tp(i0:i0 + np - 1) &
           - 1).le.4*epsilon(1.0_dp))
      if (kb.lt.2) ok = ok .and. all(tch_bq(3, i0:i0 + np - 1).eq.0)
      if (kb.eq.0) ok = ok .and. all(tch_bq(2, i0:i0 + np - 1).eq.0)
    end do
    call check(ok .and. e.le.1.0e-12_dp, 'touching tables equal their expansions')

! Finished
    return
  end subroutine touch_tables


!=========================================================================================
! Plane-wave moment: |k| diam 160 (order 63) ok and finite; 170 (order 65 > 64) refused.

  subroutine pw_limit()
    implicit none

! Local variables
    real(dp), parameter :: dir(3) = [0.6_dp, 0.0_dp, 0.8_dp]
    complex(c_double_complex) :: q(3)
    real(dp) :: dm
    integer :: st1, st2

    dm = tri_diam(tri(vt))
    st1 = peakmom_eval_pw_moments(vt, 160/dm, 0.0_dp, 1, 1, dir, 0, q)
    st2 = peakmom_eval_pw_moments(vt, 170/dm, 0.0_dp, 1, 1, dir, 0, q)
    call check(st1.eq.pm_status_ok .and. all(abs(q).lt.1) .and. &
         st2.eq.pm_err_invalid_argument, 'plane wave order limit 64')

! Finished
    return
  end subroutine pw_limit

end program test_rules
