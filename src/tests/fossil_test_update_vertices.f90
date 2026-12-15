!< FOSSIL test: new vertex positions of a deforming surface (issue #125, #109 WP5).
!<
!< 1. Rigid positions (the pool's vertices placed by a pose) equal `move(pose)` bit for bit: every output of
!<    `query_many`, the fast winding number, `box_classify_many`, area, volume, centroid.
!< 2. Non-rigid positions equal the same facets built from scratch (`adopt_facets`, which analyzes) bit for bit:
!<    distances, feature kinds, area, volume, centroid; facets, feet and pseudo-normals where the foot is inside a facet;
!<    at an edge or vertex two facets tie and either may be reported, its foot the same point to a few ulps (measured
!<    <= 3.6e-15 on the dragon; checked to 32 eps diagonal); the winding-number sign at points away from the surface (its
!<    value sums over the tree's nodes, refitted here, rebuilt there). Bodies: cube-01 projected on a sphere, and the
!<    dragon (raw, 62 duplicates) under a non-linear map.
!< 3. The shape operator of `build_curvature` is rebuilt by the update and equals a fresh build (principal curvatures
!<    and directions at the feet, bit for bit).
!< 4. Refusals (wrong shape, NaN) return STATUS_INVALID_INPUT and leave the surface unchanged.
program fossil_test_update_vertices

use fossil,              only : surface_stl_object, rigid_pose_t, pose_from_axis_angle, to_world, FEATURE_FACE, &
                               STATUS_OK, STATUS_INVALID_INPUT, BOX_CUT
use fossil_facet_object, only : facet_object
use fossil_vertex_pool_object, only : vertex_pool_object
use penf,                only : I4P, R8P
use vecfor,              only : vector_R8P

implicit none

integer(I4P), parameter  :: NP = 400 !< Query points.
type(surface_stl_object) :: a, b
type(rigid_pose_t)       :: pose
real(R8P), allocatable   :: pos(:,:)
real(R8P)                :: v0, nan
logical                  :: ok(5)
integer(I4P)             :: st, m

! 1. rigid
call a%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
call b%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
pose = pose_from_axis_angle([0.3_R8P, -1._R8P, 0.5_R8P], 0.7_R8P, [0.2_R8P, -0.4_R8P, 1.1_R8P])
call positions(a, 0_I4P, pos, pose)
call a%update_vertices(pos, status=st)
call b%move(pose)
m = mismatches(a, b, .true.)
ok(1) = st == STATUS_OK .and. m == 0
print '(A,L1,A,I0)', '1. rigid positions = move: ', ok(1), '  mismatches ', m

! 2. non-rigid: cube projected on a sphere; the dragon under a non-linear map
ok(2) = nonrigid('src/tests/cube-01.stl', 1_I4P, .false.)
ok(3) = nonrigid('src/tests/dragon.stl', 2_I4P, .false.)

! 3. the shape operator rebuilt
ok(4) = nonrigid('src/tests/cube-01.stl', 1_I4P, .true.)

! 4. refusals
call a%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
v0 = a%get_volume()
call positions(a, 1_I4P, pos)
call a%update_vertices(pos(:, 2:), status=st)
ok(5) = st == STATUS_INVALID_INPUT
nan = 0._R8P ; nan = nan / nan
pos(2, 3) = nan
call a%update_vertices(pos, status=st)
ok(5) = ok(5) .and. st == STATUS_INVALID_INPUT .and. a%get_volume() == v0
print '(A,L1)', '5. refusals leave the surface unchanged: ', ok(5)

print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1
contains
   function map(kind, x) result(y)
   !< The deformations: 0 none, 1 cube-01 projected on the sphere of radius 0.8 about its centre, 2 a bend and a shear.
   integer(I4P), intent(in) :: kind
   real(R8P),    intent(in) :: x(3)
   real(R8P)                :: y(3), d(3)

   select case (kind)
   case (1)
      d = x - 0.5_R8P
      y = 0.5_R8P + 0.8_R8P * d / sqrt(d(1) ** 2 + d(2) ** 2 + d(3) ** 2)
   case (2)
      y = [x(1) + 0.15_R8P * x(2) + 0.05_R8P * sin(3._R8P * x(3)), x(2) * (1._R8P + 0.1_R8P * x(1)), &
           x(3) + 0.08_R8P * cos(2._R8P * x(1))]
   case default
      y = x
   endselect
   endfunction map

   subroutine positions(s, kind, pos, pose)
   !< The pool's vertices mapped by `map(kind)`, then placed by `pose` if given: positions [3, nv] by pool id.
   type(surface_stl_object),     intent(in)  :: s
   integer(I4P),                 intent(in)  :: kind
   real(R8P), allocatable,       intent(out) :: pos(:,:)
   type(rigid_pose_t), optional, intent(in)  :: pose
   type(vertex_pool_object), pointer         :: pool
   type(vector_R8P)                          :: c
   integer(I4P)                              :: vid

   pool => s%get_vertex_pool()
   allocate(pos(3, pool%vertex_count()))
   do vid = 1_I4P, pool%vertex_count()
      c = pool%coord(vid)
      pos(:, vid) = map(kind, [c%x, c%y, c%z])
      if (present(pose)) pos(:, vid) = to_world(pose, pos(:, vid))
   enddo
   endsubroutine positions

   function nonrigid(file, kind, curvature) result(pass)
   !< Load `file`, deform it by update_vertices and by building the mapped facets from scratch; compare.
   character(*), intent(in)        :: file
   integer(I4P), intent(in)        :: kind
   logical,      intent(in)        :: curvature !< Build the shape operator before the update and compare it.
   logical                         :: pass
   type(surface_stl_object)        :: s, r
   type(facet_object), allocatable :: f(:)
   type(facet_object), pointer     :: p
   real(R8P), allocatable          :: pos(:,:)
   real(R8P)                       :: y(3)
   integer(I4P)                    :: i, k, st, m

   call s%load_from_file(file_name=file, guess_format=.true.)
   allocate(f(s%get_facets_number()))
   do i = 1_I4P, s%get_facets_number()
      p => s%facet_at(i) ; f(i) = p
      do k = 1, 3
         y = map(kind, [f(i)%vertex(k)%x, f(i)%vertex(k)%y, f(i)%vertex(k)%z])
         f(i)%vertex(k) = vector_R8P(y(1), y(2), y(3))
      enddo
   enddo
   if (curvature) call s%build_curvature
   call positions(s, kind, pos)
   call s%update_vertices(pos, status=st)
   call r%adopt_facets(facets=f)
   if (curvature) call r%build_curvature
   m = mismatches(s, r, .false., curvature)
   if (curvature) m = m + merge(0, 1, s%is_curvature_built())
   pass = st == STATUS_OK .and. m == 0
   print '(A,A,A,I0,A,L1,A,L1,A,I0)', '2. non-rigid ', file, ' map ', kind, ' curvature ', curvature, ': ', pass, &
         '  mismatches ', m
   endfunction nonrigid

   function mismatches(s, r, exact, curvature) result(m)
   !< Differing outputs of s and r at NP points in the box around them, and of their totals (see the header).
   type(surface_stl_object), intent(in) :: s, r
   logical,                  intent(in) :: exact     !< Every output bit for bit (the same tree).
   logical, optional,        intent(in) :: curvature !< Also the principal curvatures and directions.
   integer(I4P)                         :: m
   type(vector_R8P)                     :: pts(NP), lo, hi
   real(R8P)                            :: ds(NP), dr(NP), cs(3, NP), cr(3, NP), ns(3, NP), nr(3, NP), ws, wr, diag
   real(R8P)                            :: ks(2, NP), kr(2, NP), es(3, 2, NP), er(3, 2, NP), blo(3, NP), bhi(3, NP)
   integer(I4P)                         :: fs(NP), fr(NP), ts(NP), tr(NP), bs(NP), br(NP), i
   integer(I4P)                         :: seed
   logical                              :: curv

   curv = .false. ; if (present(curvature)) curv = curvature
   lo = s%get_bmin() ; hi = s%get_bmax()
   diag = sqrt((hi%x - lo%x) ** 2 + (hi%y - lo%y) ** 2 + (hi%z - lo%z) ** 2)
   seed = 12345_I4P
   do i = 1, NP
      pts(i)%x = lo%x - 0.2_R8P * diag + 1.4_R8P * diag * rnd(seed)
      pts(i)%y = lo%y - 0.2_R8P * diag + 1.4_R8P * diag * rnd(seed)
      pts(i)%z = lo%z - 0.2_R8P * diag + 1.4_R8P * diag * rnd(seed)
      blo(:, i) = [pts(i)%x, pts(i)%y, pts(i)%z] - 0.01_R8P * diag
      bhi(:, i) = [pts(i)%x, pts(i)%y, pts(i)%z] + 0.01_R8P * diag
   enddo
   if (curv) then
      call s%query_many(pts, ds, closest_points=cs, facets=fs, features=ts, normals=ns, principal_curvatures=ks, &
                        principal_directions=es)
      call r%query_many(pts, dr, closest_points=cr, facets=fr, features=tr, normals=nr, principal_curvatures=kr, &
                        principal_directions=er)
   else
      call s%query_many(pts, ds, closest_points=cs, facets=fs, features=ts, normals=ns)
      call r%query_many(pts, dr, closest_points=cr, facets=fr, features=tr, normals=nr)
   endif
   m = count(ds /= dr) + count(ts /= tr)
   if (s%get_area() /= r%get_area() .or. s%get_volume() /= r%get_volume()) m = m + 1
   lo = s%get_centroid() ; hi = r%get_centroid()
   if (lo%x /= hi%x .or. lo%y /= hi%y .or. lo%z /= hi%z) m = m + 1
   do i = 1, NP
      if (exact .or. ts(i) == FEATURE_FACE) then
         if (fs(i) /= fr(i) .or. any(ns(:, i) /= nr(:, i)) .or. any(cs(:, i) /= cr(:, i))) m = m + 1
         if (curv) then
            if (any(ks(:, i) /= kr(:, i)) .or. any(es(:, :, i) /= er(:, :, i))) m = m + 1
         endif
      elseif (maxval(abs(cs(:, i) - cr(:, i))) > 32._R8P * epsilon(1._R8P) * diag) then
         m = m + 1 ! an edge or vertex foot of either tied facet: the same point to a few ulps
      endif
      ws = s%winding_number(pts(i)) ; wr = r%winding_number(pts(i))
      if (exact) then
         if (ws /= wr) m = m + 1
      elseif (abs(ds(i)) > 1.e-3_R8P * diag) then
         if ((ws > 0.5_R8P) .neqv. (wr > 0.5_R8P)) m = m + 1
      endif
   enddo
   call s%box_classify_many(blo, bhi, bs)
   call r%box_classify_many(blo, bhi, br)
   if (exact) then
      m = m + count(bs /= br)
   else
      m = m + count((bs == BOX_CUT) .neqv. (br == BOX_CUT))
   endif
   endfunction mismatches

   function rnd(seed) result(x)
   !< Park-Miller minimal standard generator in [0, 1).
   integer(I4P), intent(inout) :: seed
   real(R8P)                   :: x

   seed = int(mod(16807_8 * int(seed, 8), 2147483647_8), I4P)
   x = real(seed, R8P) / 2147483647._R8P
   endfunction rnd
endprogram fossil_test_update_vertices
