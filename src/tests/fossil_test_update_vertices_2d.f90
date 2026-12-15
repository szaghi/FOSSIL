!< FOSSIL test: new vertex positions of a deforming curve (issue #125, #109 WP5), the 2-D twin of
!< fossil_test_update_vertices.
!<
!< 1. Rigid positions (the vertices placed by an in-plane pose) equal `move(pose)` bit for bit: every output of
!<    `query_many`, the 2-D fast winding number, area, perimeter, centroid.
!< 2. Non-rigid positions equal the same loops built from scratch (`adopt_loops`) bit for bit: distances, feet, closest
!<    vertex kinds, area, perimeter, centroid; segments and pseudo-normals where the foot is inside a segment (at a
!<    vertex two segments tie); the winding-number sign at points away from the curve. Curves: an ellipse stretched and
!<    sheared, a NACA 0012 cambered by a vertex map.
!< 3. The curvature of `build_curvature` is rebuilt by the update and equals a fresh build at the feet.
!< 4. Refusals (wrong size, NaN) return STATUS_INVALID_INPUT and leave the curve unchanged.
program fossil_test_update_vertices_2d

use fossil, only : curve_object, rigid_pose_2d_t, pose_2d, to_world, STATUS_OK, STATUS_INVALID_INPUT
use penf,   only : I4P, R8P

implicit none

integer(I4P), parameter :: NP = 400, NE = 64, NF = 60 !< Query points, ellipse and foil vertices.
real(R8P),    parameter :: PI = acos(-1._R8P)
type(curve_object)      :: a, b
type(rigid_pose_2d_t)   :: pose
real(R8P), allocatable  :: u(:), v(:), pu(:), pv(:)
real(R8P)               :: area0, nan
logical                 :: ok(5)
integer(I4P)            :: st, m, i

! 1. rigid
call ellipse(u, v)
call a%adopt_loops(u=u, v=v, loop_sizes=[NE])
call b%adopt_loops(u=u, v=v, loop_sizes=[NE])
pose = pose_2d(angle=0.7_R8P, translation=[0.3_R8P, -1.2_R8P])
call vertices(a, pu, pv)
do i = 1, size(pu)
   call place(pu(i), pv(i))
enddo
call a%update_vertices(pu, pv, status=st)
call b%move(pose)
m = mismatches(a, b, .true.)
ok(1) = st == STATUS_OK .and. m == 0
print '(A,L1,A,I0)', '1. rigid positions = move: ', ok(1), '  mismatches ', m

! 2. non-rigid
call ellipse(u, v)
ok(2) = nonrigid(u, v, 1_I4P, .false., 'ellipse')
call foil(u, v)
ok(3) = nonrigid(u, v, 2_I4P, .false., 'NACA 0012')

! 3. curvature rebuilt
call ellipse(u, v)
ok(4) = nonrigid(u, v, 1_I4P, .true., 'ellipse')

! 4. refusals
call a%adopt_loops(u=u, v=v, loop_sizes=[NE])
area0 = a%get_area()
call vertices(a, pu, pv)
call a%update_vertices(pu(2:), pv(2:), status=st)
ok(5) = st == STATUS_INVALID_INPUT
nan = 0._R8P ; nan = nan / nan
pv(3) = nan
call a%update_vertices(pu, pv, status=st)
ok(5) = ok(5) .and. st == STATUS_INVALID_INPUT .and. a%get_area() == area0
print '(A,L1)', '4. refusals leave the curve unchanged: ', ok(5)

print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1
contains
   subroutine place(x, y)
   !< (x, y) placed by the module's pose.
   real(R8P), intent(inout) :: x, y
   real(R8P)                :: w(2)

   w = to_world(pose, [x, y]) ; x = w(1) ; y = w(2)
   endsubroutine place

   subroutine ellipse(u, v)
   !< An ellipse of semi-axes 1 and 0.5, counter-clockwise.
   real(R8P), allocatable, intent(out) :: u(:), v(:)
   integer(I4P)                        :: k

   allocate(u(NE), v(NE))
   do k = 1, NE
      u(k) = cos(2._R8P * PI * (k - 1) / NE) ; v(k) = 0.5_R8P * sin(2._R8P * PI * (k - 1) / NE)
   enddo
   endsubroutine ellipse

   subroutine foil(u, v)
   !< A NACA 0012 section of chord 1, counter-clockwise from the trailing edge over the upper side.
   real(R8P), allocatable, intent(out) :: u(:), v(:)
   real(R8P)                           :: x, t
   integer(I4P)                        :: k, n

   n = NF / 2
   allocate(u(NF), v(NF))
   do k = 1, NF
      if (k <= n) then
         x = 0.5_R8P * (1._R8P + cos(PI * (k - 1) / n))
      else
         x = 0.5_R8P * (1._R8P - cos(PI * (k - n - 1) / n))
      endif
      t = 0.6_R8P * (0.2969_R8P * sqrt(x) - 0.126_R8P * x - 0.3516_R8P * x ** 2 + 0.2843_R8P * x ** 3 - 0.1036_R8P * x ** 4)
      u(k) = x ; v(k) = merge(t, -t, k <= n)
   enddo
   endsubroutine foil

   pure subroutine deform(kind, x, y)
   !< The deformations: 1 a stretch and a shear, 2 a camber line added (bending).
   integer(I4P), intent(in)    :: kind
   real(R8P),    intent(inout) :: x, y
   real(R8P)                   :: x0

   x0 = x
   select case (kind)
   case (1)
      x = 1.3_R8P * x0 + 0.2_R8P * y ; y = 0.8_R8P * y + 0.05_R8P * sin(3._R8P * x0)
   case (2)
      y = y + 0.06_R8P * sin(PI * x0)
   endselect
   endsubroutine deform

   subroutine vertices(c, u, v)
   !< The curve's vertices in its own order.
   type(curve_object),     intent(in)  :: c
   real(R8P), allocatable, intent(out) :: u(:), v(:)
   real(R8P)                           :: w(2)
   integer(I4P)                        :: k

   allocate(u(c%get_vertices_number()), v(c%get_vertices_number()))
   do k = 1, c%get_vertices_number()
      w = c%get_vertex(k) ; u(k) = w(1) ; v(k) = w(2)
   enddo
   endsubroutine vertices

   function nonrigid(u0, v0, kind, curvature, label) result(pass)
   !< The loop (u0, v0), deformed by update_vertices and by adopt_loops of the deformed vertices; compared.
   real(R8P),    intent(in) :: u0(:), v0(:)
   integer(I4P), intent(in) :: kind
   logical,      intent(in) :: curvature
   character(*), intent(in) :: label
   logical                  :: pass
   type(curve_object)       :: s, r
   real(R8P), allocatable   :: pu(:), pv(:), du(:), dv(:)
   integer(I4P)             :: k, st, m

   call s%adopt_loops(u=u0, v=v0, loop_sizes=[size(u0)])
   if (curvature) call s%build_curvature
   call vertices(s, pu, pv)
   do k = 1, size(pu)
      call deform(kind, pu(k), pv(k))
   enddo
   du = u0 ; dv = v0
   do k = 1, size(du)
      call deform(kind, du(k), dv(k))
   enddo
   call s%update_vertices(pu, pv, status=st)
   call r%adopt_loops(u=du, v=dv, loop_sizes=[size(du)])
   if (curvature) call r%build_curvature
   m = mismatches(s, r, .false., curvature)
   if (curvature) m = m + merge(0, 1, s%is_curvature_built())
   pass = st == STATUS_OK .and. m == 0
   print '(A,A,A,L1,A,L1,A,I0)', '2. non-rigid ', label, ' curvature ', curvature, ': ', pass, '  mismatches ', m
   endfunction nonrigid

   function mismatches(s, r, exact, curvature) result(m)
   !< Differing outputs of s and r at NP points around them, and of their totals (see the header).
   type(curve_object), intent(in) :: s, r
   logical,            intent(in) :: exact     !< Every output bit for bit (the same tree).
   logical, optional,  intent(in) :: curvature !< Also the curvature at the feet.
   integer(I4P)                   :: m
   real(R8P)                      :: p(2, NP), ds(NP), dr(NP), cs(2, NP), cr(2, NP), ns(2, NP), nr(2, NP), ks(1, NP)
   real(R8P)                      :: kr(1, NP), lo(2), hi(2), diag, ws, wr, gs(2), gr(2)
   integer(I4P)                   :: es(NP), er(NP), vs(NP), vr(NP), i, seed
   logical                        :: curv

   curv = .false. ; if (present(curvature)) curv = curvature
   lo = s%get_bmin() ; hi = s%get_bmax() ; diag = norm2(hi - lo)
   seed = 4242_I4P
   do i = 1, NP
      p(1, i) = lo(1) - 0.2_R8P * diag + 1.4_R8P * diag * rnd(seed)
      p(2, i) = lo(2) - 0.2_R8P * diag + 1.4_R8P * diag * rnd(seed)
   enddo
   if (curv) then
      call s%query_many(p, ds, closest_points=cs, segments=es, vertices=vs, normals=ns, principal_curvatures=ks)
      call r%query_many(p, dr, closest_points=cr, segments=er, vertices=vr, normals=nr, principal_curvatures=kr)
   else
      call s%query_many(p, ds, closest_points=cs, segments=es, vertices=vs, normals=ns)
      call r%query_many(p, dr, closest_points=cr, segments=er, vertices=vr, normals=nr)
   endif
   m = count(ds /= dr) + count((vs == 0) .neqv. (vr == 0))
   if (s%get_area() /= r%get_area() .or. s%get_perimeter() /= r%get_perimeter()) m = m + 1
   gs = s%get_centroid() ; gr = r%get_centroid()
   if (any(gs /= gr)) m = m + 1
   do i = 1, NP
      if (exact .or. vs(i) == 0) then
         if (es(i) /= er(i) .or. any(ns(:, i) /= nr(:, i)) .or. any(cs(:, i) /= cr(:, i))) m = m + 1
         if (curv) then
            if (any(ks(:, i) /= kr(:, i))) m = m + 1
         endif
      elseif (maxval(abs(cs(:, i) - cr(:, i))) > 32._R8P * epsilon(1._R8P) * diag) then
         m = m + 1 ! a vertex foot of either tied segment: the same point to a few ulps
      endif
      ws = s%winding_number(p(:, i)) ; wr = r%winding_number(p(:, i))
      if (exact) then
         if (ws /= wr) m = m + 1
      elseif (abs(ds(i)) > 1.e-3_R8P * diag) then
         if ((ws > 0.5_R8P) .neqv. (wr > 0.5_R8P)) m = m + 1
      endif
   enddo
   endfunction mismatches

   function rnd(seed) result(x)
   !< Park-Miller minimal standard generator in [0, 1).
   integer(I4P), intent(inout) :: seed
   real(R8P)                   :: x

   seed = int(mod(16807_8 * int(seed, 8), 2147483647_8), I4P)
   x = real(seed, R8P) / 2147483647._R8P
   endfunction rnd
endprogram fossil_test_update_vertices_2d
