! Contact of two triangles beyond shared vertices: touch points, conforming split at
! them, coplanar-overlap test, pieces of the overlap arrangement.

module pm_contact
! Constants
  use pm_kinds, only: dp
! Interfaces
  use pm_geom, only: cross3, tri_normal, tri_diam, pt_tri_at, seg_seg_at, seg_hits_at

  implicit none

! Private by default.
  private

! Public entities.
  public :: pm_max_contacts
  public :: pm_max_pieces
  public :: pm_contact_points
  public :: pm_overlap
  public :: pm_split
  public :: pm_overlap_pieces

! Constant definitions
! Max contact points per pair; max pieces per split triangle (two per point).
  integer, parameter :: pm_max_contacts = 12
  integer, parameter :: pm_max_pieces = 1 + 2*pm_max_contacts
  real(dp), parameter :: pi = 3.14159265358979324_dp

contains

!=========================================================================================
! n points q within eps of both triangles, shared vertices excluded: vertices on the
! other, proper edge crossings, edges piercing the other face; n = -1 if more than
! pm_max_contacts.

  pure subroutine pm_contact_points(pt, ps, eps, n, q)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    real(dp), value :: eps
    integer, intent(out) :: n
    real(dp), intent(out) :: q(3, pm_max_contacts)

! Local variables
    real(dp) :: xc(3), nt(3), ns(3), d, s, t
    integer :: i, j, i2, j2
    logical :: hit

    n = 0
    nt = tri_normal(pt)
    ns = tri_normal(ps)
    do j = 1, 3
      call pt_tri_at(ps(:, j), pt, xc, d)
      if (d.le.eps) call add_point(ps(:, j), pt, ps, eps, n, q)
      call pt_tri_at(pt(:, j), ps, xc, d)
      if (d.le.eps) call add_point(pt(:, j), pt, ps, eps, n, q)
    end do
    do i = 1, 3
      i2 = mod(i, 3) + 1
      do j = 1, 3
        j2 = mod(j, 3) + 1
        if (crossing(pt(:, i), pt(:, i2), ps(:, j), ps(:, j2), eps)) then
          call seg_seg_at(pt(:, i), pt(:, i2), ps(:, j), ps(:, j2), s, t, d)
          call add_point(pt(:, i) + s*(pt(:, i2) - pt(:, i)), pt, ps, eps, n, q)
        end if
      end do
      ! Piercing needs both ends clear of the other plane.
      if (min(abs(dot_product(pt(:, i) - ps(:, 1), ns)), &
           abs(dot_product(pt(:, i2) - ps(:, 1), ns))).gt.eps) then
        call seg_hits_at(pt(:, i), pt(:, i2), ps, xc, hit)
        if (hit) call add_point(xc, pt, ps, eps, n, q)
      end if
      if (min(abs(dot_product(ps(:, i) - pt(:, 1), nt)), &
           abs(dot_product(ps(:, i2) - pt(:, 1), nt))).gt.eps) then
        call seg_hits_at(ps(:, i), ps(:, i2), pt, xc, hit)
        if (hit) call add_point(xc, pt, ps, eps, n, q)
      end if
    end do

! Finished
    return
  end subroutine pm_contact_points


!=========================================================================================
! True if segments p q and a b cross properly: lines within eps along common normal, ends
! of each on opposite sides of the other line by eps (robust for near-parallel edges).

  pure logical function crossing(p, q, a, b, eps)
    implicit none

! Parameters
    real(dp), intent(in) :: p(3), q(3), a(3), b(3)
    real(dp), value :: eps

! Local variables
    real(dp) :: nrm(3)

    crossing = .false.
    nrm = cross3(q - p, b - a)
    if (norm2(nrm).le.eps*norm2(q - p)*norm2(b - a)) return
    nrm = nrm/norm2(nrm)
    crossing = abs(dot_product(a - p, nrm)).le.eps .and. across(p, q, a, b) .and. &
         across(a, b, p, q)

! Finished
    return

  contains

    ! a, b on opposite sides of line p q, both clear by eps.
    pure logical function across(p, q, a, b)
      real(dp), intent(in) :: p(3), q(3), a(3), b(3)
      real(dp) :: nl(3), ha, hb
      nl = cross3(nrm, q - p)
      ha = dot_product(a - p, nl)/norm2(nl)
      hb = dot_product(b - p, nl)/norm2(nl)
      across = ha*hb.lt.0 .and. min(abs(ha), abs(hb)).gt.eps
    end function across
  end function crossing


!=========================================================================================
! Appends x to q(:, 1:n) unless within eps of a listed point or a shared vertex; n = -1
! when full.

  pure subroutine add_point(x, pt, ps, eps, n, q)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3), pt(3, 3), ps(3, 3)
    real(dp), value :: eps
    integer, intent(inout) :: n
    real(dp), intent(inout) :: q(3, pm_max_contacts)

! Local variables
    integer :: i

    if (n.lt.0) return
    do i = 1, n
      if (norm2(x - q(:, i)).le.eps) return
    end do
    if (any(norm2(pt - spread(x, 2, 3), dim=1).le.eps) .and. &
         any(norm2(ps - spread(x, 2, 3), dim=1).le.eps)) return
    if (n.eq.pm_max_contacts) then
      n = -1
      return
    end if
    n = n + 1
    q(:, n) = x

! Finished
    return
  end subroutine add_point


!=========================================================================================
! True if coplanar (within tol of diameter) with intersecting interiors: a vertex inside
! the other, or proper edge crossing.

  pure logical function pm_overlap(pt, ps, tol)
    implicit none

! Parameters
    real(dp), intent(in) :: pt(3, 3), ps(3, 3)
    real(dp), value :: tol

! Local variables
    real(dp) :: nrm(3), lam(3), dm
    integer :: i, j, i2, j2
    logical :: on

    pm_overlap = .false.
    nrm = tri_normal(pt)
    dm = max(tri_diam(pt), tri_diam(ps))
    do j = 1, 3
      if (abs(dot_product(ps(:, j) - pt(:, 1), nrm)).gt.tol*dm) return
    end do
    do j = 1, 3
      call bary_in(pt, ps(:, j), tol, lam, on)
      pm_overlap = pm_overlap .or. (on .and. all(lam.gt.0))
      call bary_in(ps, pt(:, j), tol, lam, on)
      pm_overlap = pm_overlap .or. (on .and. all(lam.gt.0))
    end do
    do i = 1, 3
      i2 = mod(i, 3) + 1
      do j = 1, 3
        j2 = mod(j, 3) + 1
        pm_overlap = pm_overlap .or. &
             crossing(pt(:, i), pt(:, i2), ps(:, j), ps(:, j2), tol*dm)
      end do
    end do

! Finished
    return
  end function pm_overlap


!=========================================================================================
! Barycentrics lam of x in plane of t, values within tol of 0 set to 0; on if x on closed
! t within tol diam.  Uses normal and edge cross products (conditioning 1/area); Gram
! system would square it.

  pure subroutine bary_in(t, x, tol, lam, on)
    implicit none

! Parameters
    real(dp), intent(in) :: t(3, 3), x(3)
    real(dp), value :: tol
    real(dp), intent(out) :: lam(3)
    logical, intent(out) :: on

! Local variables
    real(dp) :: e2(3), e3(3), r(3), nrm(3), a2

    e2 = t(:, 2) - t(:, 1)
    e3 = t(:, 3) - t(:, 1)
    r = x - t(:, 1)
    nrm = cross3(e2, e3)
    a2 = dot_product(nrm, nrm)
    lam(2) = dot_product(cross3(r, e3), nrm)/a2
    lam(3) = dot_product(cross3(e2, r), nrm)/a2
    lam(1) = 1 - lam(2) - lam(3)
    where (abs(lam).le.tol) lam = 0
    on = all(lam.ge.0) .and. norm2(r - lam(2)*e2 - lam(3)*e3).le.tol*tri_diam(t)

! Finished
    return
  end subroutine bary_in


!=========================================================================================
! Splits t at points q(:, 1:np) on it (others ignored) into ns pieces sub(:, 1:ns):
! indices 1..3 vertices of t, 3 + i point q(:, i); barycentrics lam(:, j) in t.  Point
! inside a piece: 3 pieces; on an edge: every piece on it in two; at a vertex: skipped.

  pure subroutine pm_split(t, np, q, tol, ns, sub, lam)
    implicit none

! Parameters
    integer, value :: np
    real(dp), intent(in) :: t(3, 3), q(3, np)
    real(dp), value :: tol
    integer, intent(out) :: ns, sub(3, pm_max_pieces)
    real(dp), intent(out) :: lam(3, 3 + pm_max_contacts)

! Local variables
    real(dp) :: mu(3), x1(2), x2(2), x3(2), xq(2), det
    integer :: i, j, ip, np0, v(3), nz, k
    logical :: on

    lam(:, 1:3) = 0
    lam(1, 1) = 1
    lam(2, 2) = 1
    lam(3, 3) = 1
    ns = 1
    sub(:, 1) = [1, 2, 3]
    do i = 1, np
      j = 3 + i
      call bary_in(t, q(:, i), tol, lam(:, j), on)
      if (.not.on) cycle
      xq = lam(2:3, j)
      np0 = ns
      do ip = 1, np0
        v = sub(:, ip)
        x1 = lam(2:3, v(1))
        x2 = lam(2:3, v(2))
        x3 = lam(2:3, v(3))
        det = (x2(1) - x1(1))*(x3(2) - x1(2)) - (x2(2) - x1(2))*(x3(1) - x1(1))
        mu(2) = ((xq(1) - x1(1))*(x3(2) - x1(2)) - (xq(2) - x1(2))*(x3(1) - x1(1)))/det
        mu(3) = ((x2(1) - x1(1))*(xq(2) - x1(2)) - (x2(2) - x1(2))*(xq(1) - x1(1)))/det
        mu(1) = 1 - mu(2) - mu(3)
        where (abs(mu).le.tol) mu = 0
        if (any(mu.lt.0)) cycle
        nz = count(mu.le.0)
        if (nz.ge.2) cycle
        if (nz.eq.0) then
          sub(:, ip) = [v(1), v(2), j]
          sub(:, ns + 1) = [v(2), v(3), j]
          sub(:, ns + 2) = [v(3), v(1), j]
          ns = ns + 2
        else
          ! On edge opposite vertex k: pieces (v(k), v(k+1), j), (v(k), j, v(k+2)).
          k = findloc(mu.le.0, .true., 1)
          sub(:, ip) = [v(k), v(mod(k, 3) + 1), j]
          sub(:, ns + 1) = [v(k), j, v(mod(k + 1, 3) + 1)]
          ns = ns + 1
        end if
      end do
    end do

! Finished
    return
  end subroutine pm_split

!=========================================================================================
! Pieces of coplanar overlapping t, t': overlap polygon P (nq vertices q, <= 6) fanned
! from first vertex; rest of each triangle swept between P and boundary about centroid of
! P, so each piece pair is one triangle pair, touching or apart.  Pieces: vertex index
! triples into [vertices of t, q] and [vertices of t', q], barycentrics lt, ls, P pieces
! first; nq = 0 if P degenerate.

  pure subroutine pm_overlap_pieces(t, ts, tol, nq, q, nt, st, lt, ns, ss, ls)
    implicit none

! Parameters
    real(dp), intent(in) :: t(3, 3), ts(3, 3)
    real(dp), value :: tol
    integer, intent(out) :: nq, nt, ns
    real(dp), intent(out) :: q(3, 6)
    integer, intent(out) :: st(3, pm_max_pieces), ss(3, pm_max_pieces)
    real(dp), intent(out) :: lt(3, 3 + pm_max_contacts), ls(3, 3 + pm_max_contacts)

! Local variables
    real(dp) :: poly(3, 8)
    integer :: i, j, n
    logical :: on

    ! P in barycentrics of t: t' clipped by lam_i >= 0, i = 1, 2, 3.
    n = 3
    do j = 1, 3
      call bary_in(t, ts(:, j), tol, poly(:, j), on)
    end do
    do i = 1, 3
      call clip_half(i, tol, n, poly)
    end do
    nq = 0
    if (n.lt.3) return
    ! P vertices in space, snapped to vertices of t, t' within tol diam.
    do j = 1, n
      q(:, j) = matmul(t, poly(:, j))
      do i = 1, 3
        if (norm2(q(:, j) - ts(:, i)).le.tol*tri_diam(ts)) q(:, j) = ts(:, i)
        if (norm2(q(:, j) - t(:, i)).le.tol*tri_diam(t)) q(:, j) = t(:, i)
      end do
    end do
    nq = n
    call pieces_of(t, nq, q, tol, nt, st, lt)
    call pieces_of(ts, nq, q, tol, ns, ss, ls)
    if (nt.lt.nq - 2 .or. ns.lt.nq - 2) nq = 0

! Finished
    return
  end subroutine pm_overlap_pieces


!=========================================================================================
! Clips poly(:, 1:n) (barycentric) by lam_i >= 0 (Sutherland-Hodgman); drops points within
! tol of predecessor.

  pure subroutine clip_half(i, tol, n, poly)
    implicit none

! Parameters
    integer, value :: i
    real(dp), value :: tol
    integer, intent(inout) :: n
    real(dp), intent(inout) :: poly(3, 8)

! Local variables
    real(dp) :: out(3, 8), a(3), b(3)
    integer :: j, m

    m = 0
    do j = 1, n
      a = poly(:, j)
      b = poly(:, mod(j, n) + 1)
      if (a(i).ge.0) call push_point(a, tol, m, out)
      if (a(i)*b(i).lt.0) then
        a = a + (b - a)*(a(i)/(a(i) - b(i)))
        a(i) = 0
        call push_point(a, tol, m, out)
      end if
    end do
    if (m.gt.1) then
      if (norm2(out(:, m) - out(:, 1)).le.tol) m = m - 1
    end if
    n = m
    poly(:, 1:n) = out(:, 1:n)

! Finished
    return
  end subroutine clip_half


!=========================================================================================
! Appends x to out(:, 1:m) unless within tol of last point.

  pure subroutine push_point(x, tol, m, out)
    implicit none

! Parameters
    real(dp), intent(in) :: x(3)
    real(dp), value :: tol
    integer, intent(inout) :: m
    real(dp), intent(inout) :: out(3, 8)

    if (m.gt.0) then
      if (norm2(x - out(:, m)).le.tol) return
    end if
    m = m + 1
    out(:, m) = x

! Finished
    return
  end subroutine push_point


!=========================================================================================
! Pieces of t around overlap polygon q(:, 1:nq): polygon fan, then sweep between polygon
! and vertices of t about polygon centroid; barycentrics lam of t.

  pure subroutine pieces_of(t, nq, q, tol, n, sub, lam)
    implicit none

! Parameters
    real(dp), intent(in) :: t(3, 3), q(3, 6)
    integer, value :: nq
    real(dp), value :: tol
    integer, intent(out) :: n, sub(3, pm_max_pieces)
    real(dp), intent(out) :: lam(3, 3 + pm_max_contacts)

! Local variables
    real(dp) :: c(2), ao(9), ai(6), x1(2), x2(2), x3(2), det
    integer :: outer(9), inner(6), no, ni, i, j, j0, ii, jj, v(3)
    logical :: on

    lam(:, 1:3) = 0
    lam(1, 1) = 1
    lam(2, 2) = 1
    lam(3, 3) = 1
    do j = 1, nq
      call bary_in(t, q(:, j), tol, lam(:, 3 + j), on)
    end do
    n = 0
    do i = 2, nq - 1
      n = n + 1
      sub(:, n) = [4, 3 + i, 4 + i]
    end do
    ! Rings by angle about polygon centroid.
    ao = 0
    ai = 0
    c = sum(lam(2:3, 4:3 + nq), 2)/nq
    no = 3
    outer(1:3) = [1, 2, 3]
    do j = 1, nq
      if (any(lam(:, 3 + j).le.0)) then
        no = no + 1
        outer(no) = 3 + j
      end if
    end do
    do i = 1, no
      ao(i) = atan2(lam(3, outer(i)) - c(2), lam(2, outer(i)) - c(1))
    end do
    call sort_by(no, ao, outer)
    ni = nq
    do j = 1, ni
      inner(j) = 3 + j
      ai(j) = atan2(lam(3, 3 + j) - c(2), lam(2, 3 + j) - c(1))
    end do
    call sort_by(ni, ai, inner)
    ! Last inner point before first outer one; angle taken below.
    j0 = ni
    do j = 1, ni
      if (ai(j).le.ao(1)) j0 = j
    end do
    if (ai(j0).gt.ao(1)) ai = ai - 2*pi
    ! Merge by angle: next outer or inner point, whichever first.
    i = 1
    j = 1
    do while (i.le.no .or. j.le.ni)
      ii = mod(i, no) + 1
      jj = mod(j0 + j - 1, ni) + 1
      if (i.le.no .and. (j.gt.ni .or. unwrapped(ao, no, i + 1).le. &
           unwrapped(ai, ni, j0, j + 1))) then
        v = [outer(mod(i - 1, no) + 1), outer(ii), inner(mod(j0 + j - 2, ni) + 1)]
        i = i + 1
      else
        v = [outer(mod(i - 1, no) + 1), inner(jj), inner(mod(j0 + j - 2, ni) + 1)]
        j = j + 1
      end if
      ! Keep piece if it has area, oriented like t.
      x1 = lam(2:3, v(1))
      x2 = lam(2:3, v(2))
      x3 = lam(2:3, v(3))
      det = (x2(1) - x1(1))*(x3(2) - x1(2)) - (x2(2) - x1(2))*(x3(1) - x1(1))
      if (abs(det).le.tol .or. n.ge.pm_max_pieces) cycle
      n = n + 1
      sub(:, n) = merge(v, [v(1), v(3), v(2)], det.gt.0)
    end do

! Finished
    return

  contains

    ! Angle at ring position pos (m points), continued past end.
    pure real(dp) function unwrapped(ang, m, start, pos)
      real(dp), intent(in) :: ang(:)
      integer, value :: m, start
      integer, value, optional :: pos
      integer :: p, k
      if (present(pos)) then
        p = pos
        k = start
      else
        p = start
        k = 1
      end if
      unwrapped = ang(mod(k + p - 2, m) + 1) + 2*pi*((k + p - 2)/m)
    end function unwrapped
  end subroutine pieces_of


!=========================================================================================
! Insertion sort of angles a ascending, with indices idx.

  pure subroutine sort_by(n, a, idx)
    implicit none

! Parameters
    integer, value :: n
    real(dp), intent(inout) :: a(:)
    integer, intent(inout) :: idx(:)

! Local variables
    real(dp) :: t
    integer :: i, j, k

    do i = 2, n
      t = a(i)
      k = idx(i)
      j = i - 1
      do while (j.ge.1)
        if (a(j).le.t) exit
        a(j + 1) = a(j)
        idx(j + 1) = idx(j)
        j = j - 1
      end do
      a(j + 1) = t
      idx(j + 1) = k
    end do

! Finished
    return
  end subroutine sort_by

end module pm_contact
