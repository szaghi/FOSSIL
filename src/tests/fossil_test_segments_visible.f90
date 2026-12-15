!< FOSSIL test: visibility of arbitrary segments, `surface%segments_visible` (issue #127).
!<
!< On cube-01, a marching-cubes sphere and dragon.stl:
!< 1. probes: the segments foot -> probe of `probe_many` give its visibility bit for bit (default tolerance);
!< 2. random segments (8000 per body, both ends in the grown box): the SAH BVH kernel equals the same surface analyzed
!<    with an octree, whose path is the ray query of the probes (`segment_clear`): an independent tree and code path;
!< 3. on cube-01, segments built from its facets: through an edge midpoint, through a vertex, ending exactly on a facet
!<    (blocked: the end is closed), in a facet's plane outside the body (visible), from the centroid of a facet outward
!<    (visible, the start facet within the tolerance) and inward through the body (blocked); SAH = octree on all;
!< 4. posed: the call with `pose=` equals the call on the body-frame points (`to_body`) bit for bit;
!< 5. the device twin (`enter_device`, `device=.true.`; the host twin under gfortran) equals the host bit for bit;
!< 6. refusals: wrong shapes, a non-finite coordinate, a negative tolerance, `device` on an unmapped surface.
program fossil_test_segments_visible
use fossil,                only : surface_stl_object, facet_object, rigid_pose_t, pose_from_axis_angle, to_body, &
                                  AABB_TREE_OCTREE, STATUS_OK, STATUS_INVALID_INPUT
use fossil_boolean_bodies, only : BODY_SPHERE, mc_body
use penf,                  only : I4P, R8P
use vecfor,                only : vector_R8P

implicit none

integer(I4P), parameter  :: NR = 8000  !< Random segments per body.
type(surface_stl_object) :: s          !< Body.
logical                  :: ok(6)      !< Checks.
integer(I4P)             :: nb, nd(5)  !< Bodies, mismatch counters.

ok = .true. ; nd = 0
do nb = 1, 3
   call load(nb, s)
   call body_checks(s, nb)
   call s%destroy
enddo
call load(1_I4P, s)
call cube_cases(s)
ok(1) = nd(1) == 0 ; ok(2) = nd(2) == 0 ; ok(4) = nd(4) == 0 ; ok(5) = nd(5) == 0
call refusals(s)
print '(A,5(1X,I0))', 'mismatches: probes, random, cube cases, posed, device:', nd
print '(A,6L2)', 'checks:', ok
print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1

contains
   subroutine load(k, sf)
   !< Body k: cube-01, a marching-cubes sphere, dragon.stl.
   integer(I4P),             intent(in)    :: k  !< Body.
   type(surface_stl_object), intent(inout) :: sf !< Surface.

   select case (k)
   case (1) ; call sf%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
   case (2) ; call mc_body(BODY_SPHERE, 16_I4P, sf)
   case default ; call sf%load_from_file(file_name='src/tests/dragon.stl', guess_format=.true.)
   endselect
   endsubroutine load

   subroutine body_checks(sf, k)
   !< Checks 1, 2, 4, 5 on one body.
   type(surface_stl_object), intent(inout) :: sf !< Surface.
   integer(I4P),             intent(in)    :: k  !< Body.
   type(surface_stl_object)                :: so !< Octree copy.
   type(vector_R8P), allocatable           :: q(:) !< Probe query points.
   real(R8P), allocatable                  :: lens(:,:), pp(:,:,:), fp(:,:), a(:,:), b(:,:), ab(:,:), bb(:,:)
   logical, allocatable                    :: vp(:,:), v1(:), v2(:)
   type(rigid_pose_t)                      :: pose
   type(vector_R8P)                        :: lo, hi
   real(R8P)                               :: r(6), ext(3)
   integer(I4P)                            :: i, m, st

   lo = sf%get_bmin() ; hi = sf%get_bmax()
   ext = [hi%x - lo%x, hi%y - lo%y, hi%z - lo%z]
   ! 1. probes
   m = 300
   allocate(q(m), lens(2, m), pp(3, 2, m), vp(2, m), fp(3, m), v1(m))
   do i = 1, m
      call random_number(r)
      q(i) = vector_R8P(lo%x - 0.1_R8P * ext(1) + 1.2_R8P * ext(1) * r(1), lo%y - 0.1_R8P * ext(2) + 1.2_R8P * ext(2) * r(2), &
                        lo%z - 0.1_R8P * ext(3) + 1.2_R8P * ext(3) * r(3))
      lens(:, i) = [0.3_R8P, -0.3_R8P] * maxval(ext) * (0.2_R8P + r(4))
   enddo
   call sf%probe_many(points=q, lengths=lens, probe_points=pp, visible=vp, foot_points=fp)
   do i = 1, 2
      call sf%segments_visible(fp, pp(:, i, :), v1, status=st)
      nd(1) = nd(1) + count(v1 .neqv. vp(i, :)) + merge(0, 1, st == STATUS_OK)
   enddo
   ! 2. random segments: SAH kernel vs the octree's ray query
   allocate(a(3, NR), b(3, NR), v2(NR))
   deallocate(v1) ; allocate(v1(NR))
   do i = 1, NR
      call random_number(r)
      a(:, i) = [lo%x, lo%y, lo%z] - 0.1_R8P * ext + 1.2_R8P * ext * r(1:3)
      b(:, i) = [lo%x, lo%y, lo%z] - 0.1_R8P * ext + 1.2_R8P * ext * r(4:6)
   enddo
   so = sf
   call so%analyze(aabb_tree_kind=AABB_TREE_OCTREE)
   call sf%segments_visible(a, b, v1)
   call so%segments_visible(a, b, v2)
   nd(2) = nd(2) + count(v1 .neqv. v2)
   ! 4. posed: pose= equals the body-frame points
   pose = pose_from_axis_angle([0.3_R8P, -1._R8P, 0.6_R8P], 0.7_R8P, [1.5_R8P, -0.4_R8P, 2._R8P])
   allocate(ab(3, NR), bb(3, NR))
   do i = 1, NR
      ab(:, i) = to_body(pose, a(:, i)) ; bb(:, i) = to_body(pose, b(:, i))
   enddo
   call sf%segments_visible(ab, bb, v2)        ! body-frame points on the unposed surface
   call sf%segments_visible(a, b, v1, pose=pose) ! a, b taken as world points: their images are ab, bb
   nd(4) = nd(4) + count(v1 .neqv. v2)
   ! 5. device twin
   call sf%enter_device
   call sf%segments_visible(a, b, v2, device=.true., status=st)
   call sf%segments_visible(a, b, v1)
   nd(5) = nd(5) + count(v1 .neqv. v2) + merge(0, 1, st == STATUS_OK)
   call sf%exit_device
   print '(A,I0,A,I0,A,I0,A,I0)', '  body ', k, ': probes ', 2 * m, ', random ', NR, ', visible ', count(v1)
   endsubroutine body_checks

   subroutine cube_cases(sf)
   !< Check 3: segments built from cube-01's facets, SAH kernel vs octree path, and the expected outcomes.
   type(surface_stl_object), intent(inout) :: sf   !< cube-01.
   type(surface_stl_object)                :: so   !< Octree copy.
   type(facet_object), pointer             :: f    !< A facet.
   real(R8P)                               :: a(3, 6), b(3, 6), v0(3), v1(3), v2(3), c(3), n(3), cc(3), mid(3), ext
   logical                                 :: vs(6), vo(6), expect(6)
   type(vector_R8P)                        :: lo, hi

   lo = sf%get_bmin() ; hi = sf%get_bmax()
   cc = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z] ; ext = hi%x - lo%x
   f => sf%facet_at(1)
   v0 = [f%vertex(1)%x, f%vertex(1)%y, f%vertex(1)%z]
   v1 = [f%vertex(2)%x, f%vertex(2)%y, f%vertex(2)%z]
   v2 = [f%vertex(3)%x, f%vertex(3)%y, f%vertex(3)%z]
   c = (v0 + v1 + v2) / 3._R8P ; n = [f%normal%x, f%normal%y, f%normal%z]
   mid = 0.5_R8P * (v0 + v1)
   a(:, 1) = mid + ext * (mid - cc) ; b(:, 1) = cc                    ! through an edge midpoint into the body
   a(:, 2) = v0 + ext * (v0 - cc)   ; b(:, 2) = cc                    ! through a vertex
   a(:, 3) = c + ext * n            ; b(:, 3) = c                     ! ending exactly on a facet
   a(:, 4) = c + 2._R8P * ext * (v1 - v0) / norm2(v1 - v0) + 0.25_R8P * ext * (v2 - v0) / norm2(v2 - v0)
   b(:, 4) = a(:, 4) + 0.5_R8P * ext * (v1 - v0) / norm2(v1 - v0)     ! in the facet's plane, outside the body
   a(:, 5) = c                      ; b(:, 5) = c + ext * n           ! from the facet outward
   a(:, 6) = c                      ; b(:, 6) = c - 2._R8P * ext * n  ! from the facet inward, through the body
   expect = [.false., .false., .false., .true., .true., .false.]
   so = sf
   call so%analyze(aabb_tree_kind=AABB_TREE_OCTREE)
   call sf%segments_visible(a, b, vs)
   call so%segments_visible(a, b, vo)
   nd(3) = count(vs .neqv. vo) + count(vs .neqv. expect)
   ok(3) = nd(3) == 0
   print '(A,6L2,A,6L2)', '  cube cases SAH:', vs, '   octree:', vo
   endsubroutine cube_cases

   subroutine refusals(sf)
   !< Check 6.
   type(surface_stl_object), intent(inout) :: sf !< Surface.
   real(R8P)                               :: a(3, 2), b(3, 2), a2(2, 2)
   logical                                 :: v(2), v3(3)
   integer(I4P)                            :: st

   a = 0._R8P ; b = 1._R8P ; a2 = 0._R8P
   call sf%segments_visible(a, b, v3, status=st) ; ok(6) = st == STATUS_INVALID_INPUT
   call sf%segments_visible(a2, b, v, status=st) ; ok(6) = ok(6) .and. st == STATUS_INVALID_INPUT
   a(1, 1) = huge(1._R8P) ; a(1, 1) = a(1, 1) * 10._R8P
   call sf%segments_visible(a, b, v, status=st) ; ok(6) = ok(6) .and. st == STATUS_INVALID_INPUT
   a = 0._R8P
   call sf%segments_visible(a, b, v, status=st, tolerance=-1._R8P) ; ok(6) = ok(6) .and. st == STATUS_INVALID_INPUT
   call sf%segments_visible(a, b, v, status=st, device=.true.) ; ok(6) = ok(6) .and. st == STATUS_INVALID_INPUT
   call sf%segments_visible(a, b, v, status=st) ; ok(6) = ok(6) .and. st == STATUS_OK
   endsubroutine refusals
endprogram fossil_test_segments_visible
