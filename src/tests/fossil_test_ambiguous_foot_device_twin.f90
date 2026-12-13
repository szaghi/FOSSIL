!< CPU and device comparison for the secondary foot search (issue #119).
program fossil_test_ambiguous_foot_device_twin
use fossil, only : surface_stl_object, facet_object, STATUS_OK, STATUS_INVALID_INPUT, &
                   rigid_pose_t, pose_from_axis_angle, to_world
use vecfor, only : vector_R8P
use penf, only : I4P, I8P, R8P
#ifdef _OPENACC
use openacc, only : acc_get_device_type, acc_device_nvidia
#endif
implicit none

type(surface_stl_object) :: cube, cubes
type(facet_object), allocatable :: facets(:)
type(facet_object), pointer :: facet
type(vector_R8P) :: points(6), posed(6)
type(rigid_pose_t) :: pose
real(R8P) :: world(3)
integer(I4P) :: i, j, n
integer(I4P) :: queries, ties
logical :: ok

#ifdef _OPENACC
if (acc_get_device_type() /= acc_device_nvidia) error stop 'the OpenACC twin requires a GPU'
#endif
queries = 0 ; ties = 0 ; ok = .true.
call cube%load_from_file(file_name='src/tests/cube-02.stl', guess_format=.true.)
call cube%enter_device
points = [vector_R8P(0.5_R8P, 0.5_R8P, 0.5_R8P), vector_R8P(0.3_R8P, 0.3_R8P, 0.5_R8P), &
          vector_R8P(0.2_R8P, 0.35_R8P, 0.6_R8P), vector_R8P(-0.15_R8P, -0.15_R8P, -0.15_R8P), &
          vector_R8P(0.3_R8P, 0.3000001_R8P, 0.5_R8P), vector_R8P(0.125_R8P, 0.125_R8P, 0.5_R8P)]
call check(cube, points, [.true., .true., .false., .false., .true., .true.])
call check(cube, points(5:5), [.false.], rel=0._R8P)
call check(cube, points(2:2), [.false.], foot=1._R8P)
call check(cube, points(5:5), [.true.], radius=0.30000005_R8P)
call check(cube, points(5:5), [.false.], radius=0.29_R8P)
call check(cube, points(6:6), [.true.], radius=0.125_R8P)
pose = pose_from_axis_angle([0._R8P, 0._R8P, 1._R8P], 0.125_R8P, [1._R8P, 0.25_R8P, -0.5_R8P])
do i = 1, size(points)
   world = to_world(pose, [points(i)%x, points(i)%y, points(i)%z])
   posed(i) = vector_R8P(world(1), world(2), world(3))
enddo
call check(cube, posed(2:5), [.true., .false., .false., .true.], pose=pose)
call check(cube, posed(5:5), [.false.], radius=0.29_R8P, pose=pose)
call cube%exit_device

n = cube%get_facets_number()
allocate(facets(2 * n))
do i = 1, n
   facet => cube%facet_at(i)
   facets(i) = facet
   facets(i)%vertex_id = 0_I4P
   facets(i+n) = facets(i)
   do j = 1, 3
      facets(i+n)%vertex(j)%x = facets(i+n)%vertex(j)%x + 1.2_R8P
   enddo
   call facets(i+n)%compute_metrix
enddo
call cubes%adopt_facets(facets=facets)
call cubes%enter_device
call check(cubes, [vector_R8P(1.1_R8P, 0.55_R8P, 0.4_R8P)], [.true.])
call cubes%exit_device
print '(A,I0,A,I0)', 'Queries compared: ', queries, ', ties: ', ties
print '(A,L1)', 'Are all tests passed? ', ok
if (.not. ok) error stop 1

contains
   subroutine check(geometry, p, expected, rel, foot, radius, pose)
   !< Compare flags and feet in the public wrapper and directly on the resident arrays.
   type(surface_stl_object), intent(inout) :: geometry !< Mapped geometry.
   type(vector_R8P), intent(in) :: p(:) !< Input points.
   logical, intent(in) :: expected(:) !< Independently expected flag at each query.
   real(R8P), optional, intent(in) :: rel, foot, radius !< Overrides.
   type(rigid_pose_t), optional, intent(in) :: pose !< Pose in the batch wrappers.
   real(R8P) :: d(size(expected)), hd(size(expected)), pts(3, size(expected))
   real(R8P) :: cp(3, size(expected)), normal(3, size(expected))
   real(R8P) :: second(3, size(expected)), host_second(3, size(expected))
   integer(I4P) :: n, i, status, id(size(expected)), feature(size(expected)), body(size(expected)), local(size(expected))
   logical :: amb(size(expected)), host_amb(size(expected)), far(size(expected)), host_far(size(expected))
   logical :: passed

   n = size(expected, kind=I4P)
   if (size(p) /= n) error stop 'bad fixture'
   call geometry%query_many(p, hd, ambiguous=host_amb, second_foot_points=host_second, &
                            rel_tolerance=rel, foot_tolerance=foot, max_distance=radius, beyond=host_far, pose=pose)
   call geometry%query_many_device(p, d, ambiguous=amb, second_foot_points=second, &
                                   rel_tolerance=rel, foot_tolerance=foot, max_distance=radius, beyond=far, &
                                   pose=pose, status=status)
   passed = status == STATUS_OK .and. all(expected .eqv. host_amb) .and. all(amb .eqv. host_amb)
   passed = passed .and. all(far .eqv. host_far) .and. same_feet(second, host_second)

   call geometry%query_many_device(p, d, ambiguous=amb, rel_tolerance=rel, foot_tolerance=foot, &
                                   max_distance=radius, pose=pose)
   passed = passed .and. all(amb .eqv. host_amb)
   call geometry%query_many_device(p, d, second_foot_points=second, rel_tolerance=rel, foot_tolerance=foot, &
                                   max_distance=radius, pose=pose)
   passed = passed .and. same_feet(second, host_second)
   call geometry%query_many_device(p, d, ambiguous=amb(:n-1), status=status)
   passed = passed .and. status == STATUS_INVALID_INPUT
   call geometry%query_many_device(p, d, second_foot_points=second(:2, :), status=status)
   passed = passed .and. status == STATUS_INVALID_INPUT
   if (.not. present(pose)) then
   do i = 1, n
      pts(:, i) = [p(i)%x, p(i)%y, p(i)%z]
   enddo
      !$acc data copyin(pts) create(d, cp, normal, id, feature, body, local) copyout(amb, second)
      call geometry%query_points_present(n, pts, .true., .false., d, cp, normal, id, feature, local, body, radius)
      call geometry%second_feet_present(n, pts, d, cp, id, amb, second, rel, foot)
      !$acc end data
      passed = passed .and. all(amb .eqv. host_amb) .and. same_feet(second, host_second)
   endif
   if (.not. passed) print *, 'Mismatch at batch starting with query ', queries + 1, ', n=', n, ' expected flags ', expected
   ok = ok .and. passed
   queries = queries + n ; ties = ties + count(expected)
   endsubroutine check

   pure logical function same_feet(a, b) result(same)
   !< The host twin requires identical bits. The GPU allows one ULP per coordinate.
   real(R8P), intent(in) :: a(:,:), b(:,:)
#ifdef _OPENACC
   same = all(abs(a - b) <= spacing(b))
#else
   same = all(transfer(a, [0_I8P]) == transfer(b, [0_I8P]))
#endif
   endfunction same_feet
endprogram fossil_test_ambiguous_foot_device_twin
