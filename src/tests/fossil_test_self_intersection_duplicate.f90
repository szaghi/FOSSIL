!< FOSSIL test: overlaps made of exact duplicate facets (issue #113).
!<
!< 1. cube-01 and a copy offset by (0, 0.5, 0), merged: the cubes overlap, and every contact between them is an exact
!<    duplicate facet (the 16 side-face triangles with y in [0.5, 1]) or an edge shared between them. The 16 duplicates
!<    are reported, nothing else.
!< 2. cube-01 and an exact copy (offset 0): its 48 duplicates are reported, nothing else.
!< 3. One facet and its reversed twin: 1 pair.
!< Controls, unchanged by the fix: the copy offset by 0.5000001 gives 64 pairs (128 with include_touching); one cube
!< alone gives none.
!< Every duplicate carries SELFINT_DUPLICATE, p = q.
!< 5. resolve_self_intersections on the cubes of 1: nothing to cut, status OK, the surface unchanged (96 facets).
!< Negative control (base 172ae0e): duplicates were never tested, so 1-3 report no pair.
program fossil_test_self_intersection_duplicate

use fossil,              only : surface_stl_object, intersection_pair_t, pose_from_axis_angle, SELFINT_DUPLICATE, &
                               BOOL_STATUS_OK
use fossil_facet_object, only : facet_object
use penf,                only : I4P, R8P
use vecfor,              only : vector_R8P

implicit none

type(intersection_pair_t), allocatable :: found(:)
type(surface_stl_object)               :: s
type(facet_object),        allocatable :: f(:)
logical                                :: ok(5)
integer(I4P)                           :: n, nd, k, st

! 1. offset 0.5
call cubes(0.5_R8P, s, found)
call duplicates(s, found, nd)
ok(1) = size(found) == 16 .and. nd == 16
print '(A,L1,A,I0,A,I0)', '1. cubes offset 0.5: ', ok(1), '  pairs ', size(found), '  duplicates ', nd

! 2. offset 0
call cubes(0._R8P, s, found)
call duplicates(s, found, nd)
ok(2) = size(found) == 48 .and. nd == 48
print '(A,L1,A,I0,A,I0)', '2. cube and its copy: ', ok(2), '  pairs ', size(found), '  duplicates ', nd

! 3. a facet and its reversed twin
allocate(f(2))
f(1)%vertex(1) = vector_R8P(0._R8P, 0._R8P, 0._R8P) ; f(1)%vertex(2) = vector_R8P(1._R8P, 0._R8P, 0._R8P)
f(1)%vertex(3) = vector_R8P(0._R8P, 1._R8P, 0._R8P)
f(2)%vertex(1) = f(1)%vertex(1) ; f(2)%vertex(2) = f(1)%vertex(3) ; f(2)%vertex(3) = f(1)%vertex(2)
do k = 1, 2
   f(k)%id = k
enddo
call s%adopt_facets(facets=f)
call s%find_self_intersections(pairs=found)
call duplicates(s, found, nd)
ok(3) = size(found) == 1 .and. nd == 1
print '(A,L1,A,I0)', '3. reversed twin: ', ok(3), '  pairs ', size(found)

! controls
call cubes(0.5000001_R8P, s, found)
n = size(found)
call s%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
call s%find_self_intersections(pairs=found)
ok(4) = n == 64 .and. size(found) == 0
print '(A,L1,A,I0,A,I0)', '4. controls: ', ok(4), '  offset 0.5000001 pairs ', n, '  one cube ', size(found)

! 5. resolve_self_intersections skips duplicates: the offset-0.5 cubes come back unchanged, as before the kind existed
call cubes(0.5_R8P, s, found)
n = s%get_facets_number()
call s%resolve_self_intersections(status=st)
ok(5) = st == BOOL_STATUS_OK .and. s%get_facets_number() == n
print '(A,L1,A,I0,A,I0)', '5. resolve skips duplicates: ', ok(5), '  status ', st, '  facets ', s%get_facets_number()

print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1
contains
   subroutine cubes(offset, s, found)
   !< cube-01 merged with a copy offset by (0, offset, 0); its pairs.
   real(R8P),                              intent(in)    :: offset !< Offset along y.
   type(surface_stl_object),               intent(inout) :: s      !< The merged surface.
   type(intersection_pair_t), allocatable, intent(out)   :: found(:) !< Its pairs.
   type(surface_stl_object)                              :: b

   call s%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
   call b%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
   call b%move(pose_from_axis_angle([1._R8P, 0._R8P, 0._R8P], 0._R8P, [0._R8P, offset, 0._R8P]))
   call s%merge_solids(b)
   call s%find_self_intersections(pairs=found)
   endsubroutine cubes

   subroutine duplicates(s, found, nd)
   !< Number of reported pairs whose facets share their three vertices (exact coordinates) and that carry the kind
   !< SELFINT_DUPLICATE with p = q (the centroid).
   type(surface_stl_object),  intent(in), target :: s !< Surface.
   type(intersection_pair_t), intent(in)  :: found(:) !< Its pairs.
   integer(I4P),              intent(out) :: nd       !< Duplicates among them.
   type(facet_object), pointer            :: fa, fb
   integer(I4P)                           :: k, i, j, shared

   nd = 0
   do k = 1, size(found)
      fa => s%facet_at(found(k)%a) ; fb => s%facet_at(found(k)%b)
      shared = 0
      do i = 1, 3
         do j = 1, 3
            if (fa%vertex(i)%x == fb%vertex(j)%x .and. fa%vertex(i)%y == fb%vertex(j)%y .and. &
                fa%vertex(i)%z == fb%vertex(j)%z) then
               shared = shared + 1 ; exit
            endif
         enddo
      enddo
      if (shared == 3 .and. found(k)%kind == SELFINT_DUPLICATE .and. found(k)%p%x == found(k)%q%x .and. &
          found(k)%p%y == found(k)%q%y .and. found(k)%p%z == found(k)%q%z) nd = nd + 1
   enddo
   endsubroutine duplicates
endprogram fossil_test_self_intersection_duplicate
