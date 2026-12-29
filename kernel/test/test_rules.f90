! Compile-time rules (pm_tables, pm_quadrature): Gauss-Legendre exact to degree 2n - 1,
! symmetric and collapsed triangle rules exact to their rule degree, touching tables
! against the Legendre expansion they stand for, the plane-wave order limit; the sinh rule
! in parts when the buffer is short; exp and log without libm.  Runs the
! checks named on the command line.

program test_rules
! Constants
  use, intrinsic :: iso_c_binding, only: c_double_complex
  use pm_kinds, only: dp, pm_status_ok, pm_err_invalid_argument
! Interfaces
  use pm_quadrature, only: pm_gauss_1d, pm_gauss_max_n, pm_tri_rule, pm_tri_product, &
       pm_tri_max_degree, pm_tri_max_points, pm_sinh_rule
  use pm_near, only: pm_near_level, pm_near_center, pm_near_line
  use pm_tables, only: tri_start, tch_nl, tch_nd, tch_ga, tch_gc, tch_start, tch_bq, &
       tch_tp, tch_wq
  use pm_api, only: peakmom_eval_pw_moments
  use pm_geom, only: tri_diam
  use pm_fmath, only: pm_fexp, pm_flog
  use test_common, only: check, check_lt, vt, tri, run_checks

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
    case ('tri_exact')
      call tri_exact(.false.)
      call tri_exact(.true.)
    case ('touch_tables')
      call touch_tables()
    case ('pw_limit')
      call pw_limit()
    case ('exp_log')
      call exp_log()
    case ('short_buffer')
      call short_buffer()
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
    call check_lt(e, 1.0e-14_dp, 'Gauss-Legendre 1-64 exact, symmetric, bounded', also=ok)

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
! Points of the orbit rules, degrees 18, 20, ..., 40 (src/gen/tri_rules.f90).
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
    call check_lt(e, 4.0e-15_dp, merge('collapsed', 'symmetric', prod)// &
         ' rules exact to their degree, interior', also=ok)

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
    call check_lt(e, 1.0e-12_dp, 'touching tables equal their expansions', also=ok)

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


!=========================================================================================
! A level with two centres takes several calls with a short buffer: the parts joined are
! the rule of one call; the rule integrates 1/(v - c)^2 + h^2.  pm_sinh_rule counts
! the points that do not fit and leaves the entries past its last whole panel.

  subroutine short_buffer()
    implicit none

! Local variables
    integer, parameter :: n = 8, nb = 200
    real(dp), parameter :: c(2) = [0.2_dp, 0.7_dp], h = 1.0e-3_dp
    type(pm_near_level) :: lv
    real(dp) :: s(nb), w(nb), t(nb), v(nb), a(nb), b(nb), e
    integer :: nk, nt, np, i1, i, calls

    lv%nc = 0
    call pm_near_center(lv, c(1), h)
    call pm_near_center(lv, c(2), h)
    i1 = 1
    call pm_near_line(n, 0, lv, 0.0_dp, s, w, nk, i1)
    e = 0
    do i = 1, 2
      e = max(e, abs(sum(w(1:nk)*h/((s(1:nk) - c(i))**2 + h*h))/ &
           (atan((1 - c(i))/h) + atan(c(i)/h)) - 1))
    end do
    call check_lt(e, 1.0e-6_dp, 'rule of two centres', also=i1.eq.0 .and. nk.le.nb)
    nt = 0
    i1 = 1
    calls = 0
    do while (i1.gt.0 .and. calls.lt.10)
      calls = calls + 1
      call pm_near_line(n, 0, lv, 0.0_dp, a(1:nk - 1), b(1:nk - 1), np, i1)
      t(nt + 1:nt + np) = a(1:np)
      v(nt + 1:nt + np) = b(1:np)
      nt = nt + np
    end do
    call check(calls.eq.2 .and. nt.eq.nk .and. maxval(abs(t(1:nk) - s(1:nk))).le.0 .and. &
         maxval(abs(v(1:nk) - w(1:nk))).le.0, 'rule in two calls: the rule of one call')
    call pm_sinh_rule(n, 0, 0.0_dp, 0.0_dp, 1.0_dp, c(1), h, .true., s, w, nk)
    a = -1
    call pm_sinh_rule(n, 0, 0.0_dp, 0.0_dp, 1.0_dp, c(1), h, .true., a(1:nk - 1), &
         b(1:nk - 1), np)
    call check(np.eq.nk .and. maxval(abs(a(1:nk - n) - s(1:nk - n))).le.0 .and. &
         all(a(nk - n + 1:).lt.0), 'sinh rule: points that do not fit are counted')

! Finished
    return
  end subroutine short_buffer


!=========================================================================================
! pm_fexp and pm_flog against the intrinsics to 8 ulp over the range of real(dp),
! subnormal numbers (library branch) too; exp below the range is 0.

  subroutine exp_log()
    implicit none

! Local variables
    real(dp) :: x, e, el
    integer :: i

    e = 0
    el = 0
    do i = -7440, 7090
      x = 0.1_dp*i + 0.037_dp
      e = max(e, abs(pm_fexp(x) - exp(x))/max(exp(x), tiny(x)))
      if (exp(x).gt.0) el = max(el, abs(pm_flog(exp(x)) - log(exp(x)))/ &
           max(1.0_dp, abs(x)))
    end do
    call check_lt(e, 8*epsilon(x), 'exp without libm', also=pm_fexp(-1.0e3_dp).le.0)
    call check_lt(el, 8*epsilon(x), 'log without libm')

! Finished
    return
  end subroutine exp_log

end program test_rules
