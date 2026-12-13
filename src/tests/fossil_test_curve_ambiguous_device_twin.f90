!< CPU and device comparison for the secondary foot search (issue #119).
program fossil_test_curve_ambiguous_device_twin
use fossil, only : curve_object, STATUS_OK, STATUS_INVALID_INPUT, rigid_pose_2d_t, pose_2d, to_world
use penf, only : I4P, I8P, R8P
#ifdef _OPENACC
use openacc, only : acc_get_device_type, acc_device_nvidia
#endif
implicit none

type(curve_object) :: curve, square
real(R8P) :: points(2, 6), posed(2, 6)
type(rigid_pose_2d_t) :: pose
integer(I4P) :: i
integer(I4P) :: queries, ties
logical :: ok

#ifdef _OPENACC
if (acc_get_device_type() /= acc_device_nvidia) error stop 'the OpenACC twin requires a GPU'
#endif
queries = 0 ; ties = 0 ; ok = .true.
call curve%adopt_loops(u=[0._R8P, 2._R8P, 2._R8P, 1._R8P, 1._R8P, 0._R8P], &
                       v=[0._R8P, 0._R8P, 1._R8P, 1._R8P, 2._R8P, 2._R8P], loop_sizes=[6_I4P])
call curve%enter_device
points(:, 1:3) = reshape([1.5_R8P, 1.5_R8P, 1.5_R8P, 0.5_R8P, 0.3_R8P, 0.2_R8P], [2, 3])
call check(curve, points(:, 1:3), [.true., .true., .false.])
call curve%exit_device

call square%adopt_loops(u=[0._R8P, 1._R8P, 1._R8P, 0._R8P], v=[0._R8P, 0._R8P, 1._R8P, 1._R8P], loop_sizes=[4_I4P])
call square%enter_device
points = reshape([0.5_R8P, 0.5_R8P, 0.3_R8P, 0.3_R8P, 0.2_R8P, 0.35_R8P, -0.15_R8P, -0.15_R8P, &
                  0.3_R8P, 0.3000001_R8P, 0.125_R8P, 0.125_R8P], [2, 6])
call check(square, points, [.true., .true., .false., .false., .true., .true.])
call check(square, points(:, 1:6:2), [.true., .false., .true.])
call check(square, points(:, 5:5), [.false.], rel=0._R8P)
call check(square, points(:, 2:2), [.false.], foot=1._R8P)
! The farthest distinct foot at the centre is exactly one unit from the primary.
call check(square, points(:, 1:1), [.false.], foot=1._R8P)
call check(square, points(:, 1:1), [.true.], foot=nearest(1._R8P, -1._R8P))
call check(square, points(:, 5:5), [.true.], radius=0.30000005_R8P)
call check(square, points(:, 5:5), [.false.], radius=0.29_R8P)
call check(square, points(:, 6:6), [.true.], radius=0.125_R8P)
pose = pose_2d(0.125_R8P, [1._R8P, 0.25_R8P])
do i = 1, size(points, 2)
   posed(:, i) = to_world(pose, points(:, i))
enddo
call check(square, posed(:, 2:5), [.true., .false., .false., .true.], pose=pose)
call check(square, posed(:, 5:5), [.false.], radius=0.29_R8P, pose=pose)
call square%exit_device
print '(A,I0,A,I0)', 'Queries compared: ', queries, ', ties: ', ties
print '(A,L1)', 'Are all tests passed? ', ok
if (.not. ok) error stop 1

contains
   subroutine check(geometry, p, expected, rel, foot, radius, pose)
   !< Compare flags and feet in the public wrapper and directly on the resident arrays.
   type(curve_object), intent(inout) :: geometry !< Mapped geometry.
   real(R8P), intent(in) :: p(:,:) !< Input points.
   logical, intent(in) :: expected(:) !< Independently expected flag at each query.
   real(R8P), optional, intent(in) :: rel, foot, radius !< Overrides.
   type(rigid_pose_2d_t), optional, intent(in) :: pose !< Pose in the batch wrappers.
   real(R8P) :: d(size(expected)), hd(size(expected)), pts(2, size(expected))
   real(R8P) :: cp(2, size(expected)), normal(2, size(expected))
   real(R8P) :: second(2, size(expected)), host_second(2, size(expected))
   integer(I4P) :: n, status, id(size(expected)), feature(size(expected)), body(size(expected))
   logical :: amb(size(expected)), host_amb(size(expected)), far(size(expected)), host_far(size(expected))
   logical :: passed

   n = size(expected, kind=I4P)
   if (size(p, 2) /= n) error stop 'bad fixture'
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
   call geometry%query_many_device(p, d, second_foot_points=second(:1, :), status=status)
   passed = passed .and. status == STATUS_INVALID_INPUT
   if (.not. present(pose)) then
   pts = p
      !$acc data copyin(pts) create(d, cp, normal, id, feature, body) copyout(amb, second)
      call geometry%query_present(n, pts, .true., .false., d, cp, id, feature, normal, body, radius)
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
endprogram fossil_test_curve_ambiguous_device_twin
