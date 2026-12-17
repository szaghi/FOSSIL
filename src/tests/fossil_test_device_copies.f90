!< FOSSIL test: copies and assignments of a device-mapped object (issue #130).
!<
!< An assignment copies the flag of `enter_device`, not the mapping. Up to v3.5.0 a copy of a mapped surface, curve or block
!< looked mapped (its device query aborted), and an object overwritten while mapped, then entered again, was answered from
!< its old arrays, with no message. Now `get_is_on_device` is true only for the object that is mapped with its present
!< arrays, and `enter_device` always leaves these on the device.
!< Each case ends with a device query compared bit for bit with the host's. With gfortran the device routines run on the
!< host: the flags are tested there, the values by the same program built with nvfortran (and by the benches).
!< Cases, for a surface (S) and a curve (C): 1 a copy is not mapped, is refused, and is mapped by its own `enter_device`;
!< 2 `exit_device` on a copy leaves the original mapped; 3 a mapped object overwritten by one of the same size, a larger and
!< a smaller one; 4 a mapped object restored from a copy saved before a `move`; 5 overwritten by a copy of itself that was
!< moved; 6 rebuilt while mapped (`analyze`, `adopt_loops`); 7 the curvature built on a copy; 8 a saved copy of an object
!< that left the device.
program fossil_test_device_copies

use fossil, only : surface_stl_object, curve_object, facet_object, rigid_pose_t, rigid_pose_2d_t, pose_from_axis_angle, &
                   pose_2d, STATUS_OK, STATUS_INVALID_INPUT
use penf,   only : I4P, R8P
use vecfor, only : vector_R8P

implicit none

integer(I4P), parameter :: NP = 50_I4P !< Query points.
logical                 :: ok(2)       !< Surface, curve.

call surfaces(ok(1))
call curves(ok(2))
print '(A,2L2)', 'surface, curve: ', ok
print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1

contains
   subroutine surfaces(ok)
   !< The cases on surfaces.
   logical, intent(out)     :: ok      !< Verdict.
   type(surface_stl_object) :: a, b, r !< Mapped surface, copy, another one.
   type(rigid_pose_t)       :: pose    !< Motion.
   real(R8P)                :: d(NP)   !< Distances.
   type(vector_R8P)         :: p(NP)   !< Points.
   logical                  :: c(8)    !< Cases.
   integer(I4P)             :: status, i, m !< Counters.
   integer(I4P), parameter  :: sizes(3) = [12_I4P, 30_I4P, 5_I4P] !< Same size, larger, smaller.

   pose = pose_from_axis_angle(axis=[0._R8P, 0._R8P, 1._R8P], angle=0.4_R8P, translation=[0.3_R8P, -0.2_R8P, 0.7_R8P])
   c = .true.
   call sheet(a, 12_I4P, 1._R8P)                     ! 1: a copy
   call a%enter_device
   b = a
   c(1) = a%get_is_on_device() .and. .not. b%get_is_on_device()
   call points(p)
   call b%distance_many_device(points=p, distances=d, is_signed=.false., status=status)
   c(1) = c(1) .and. status == STATUS_INVALID_INPUT
   call b%enter_device
   c(1) = c(1) .and. b%get_is_on_device() .and. same(b) .and. same(a)
   call b%exit_device
   c(1) = c(1) .and. .not. b%get_is_on_device() .and. same(a)
   b = a                                             ! 2: exit on a copy
   call b%exit_device
   c(2) = a%get_is_on_device() .and. same(a)
   do i = 1, 3                                       ! 3: overwritten
      do m = 1, 2                                    ! by an unmapped, by a mapped one
         call sheet(r, sizes(i), 1.5_R8P)
         if (m == 2) call r%enter_device
         a = r
         c(3) = c(3) .and. .not. a%get_is_on_device()
         call a%enter_device
         c(3) = c(3) .and. a%get_is_on_device() .and. same(a)
         if (m == 2) then
            c(3) = c(3) .and. r%get_is_on_device() .and. same(r)
            call r%exit_device
         endif
         call a%exit_device
         call sheet(a, 12_I4P, 1._R8P)
         call a%enter_device
      enddo
   enddo
   b = a                                             ! 4: saved, moved, restored
   call a%move(pose)
   c(4) = a%get_is_on_device() .and. same(a)
   a = b
   c(4) = c(4) .and. .not. a%get_is_on_device()
   call a%enter_device
   c(4) = c(4) .and. same(a)
   b = a                                             ! 5: copied, the copy moved, assigned back
   call b%move(pose)
   c(5) = .not. b%get_is_on_device() .and. same(a)
   a = b
   call a%enter_device
   c(5) = c(5) .and. a%get_is_on_device() .and. same(a)
   call a%resize(x=2._R8P, y=2._R8P, z=2._R8P)       ! 6: rebuilt while mapped
   call a%analyze
   c(6) = .not. a%get_is_on_device()
   call a%enter_device
   c(6) = c(6) .and. same(a)
   call a%exit_device                                ! 7: the curvature
   call a%build_curvature
   call a%enter_device
   b = a
   c(7) = a%is_curvature_on_device() .and. .not. b%is_curvature_on_device()
   call b%build_curvature(status=status)             ! refused only while mapped
   c(7) = c(7) .and. status == STATUS_OK .and. a%is_curvature_on_device()
   call b%enter_device
   c(7) = c(7) .and. b%is_curvature_on_device() .and. same(b) .and. same(a)
   call b%exit_device
   b = a                                             ! 8: the original left the device
   call a%exit_device
   c(8) = .not. b%get_is_on_device()
   a = b
   c(8) = c(8) .and. .not. a%get_is_on_device()
   call a%enter_device
   c(8) = c(8) .and. same(a)
   call a%exit_device
   print '(A,8L2)', 'surface cases 1-8: ', c
   ok = all(c)
   endsubroutine surfaces

   subroutine curves(ok)
   !< The cases on curves.
   logical, intent(out)    :: ok      !< Verdict.
   type(curve_object)      :: a, b, r !< Mapped curve, copy, another one.
   type(rigid_pose_2d_t)   :: pose    !< Motion.
   real(R8P)               :: d(NP), p(2, NP) !< Distances, points.
   logical                 :: c(8)    !< Cases.
   integer(I4P)            :: status, i, m !< Counters.
   integer(I4P), parameter :: sizes(3) = [40_I4P, 400_I4P, 7_I4P] !< Same size, larger, smaller.

   pose = pose_2d(angle=0.4_R8P, translation=[0.3_R8P, -0.2_R8P])
   c = .true.
   call circle(a, 40_I4P, 1._R8P)                    ! 1
   call a%enter_device
   b = a
   c(1) = a%get_is_on_device() .and. .not. b%get_is_on_device()
   call points_2d(p)
   call b%distance_many_device(points=p, distances=d, status=status)
   c(1) = c(1) .and. status == STATUS_INVALID_INPUT
   call b%enter_device
   c(1) = c(1) .and. b%get_is_on_device() .and. same_2d(b) .and. same_2d(a)
   call b%exit_device
   c(1) = c(1) .and. .not. b%get_is_on_device() .and. same_2d(a)
   b = a                                             ! 2
   call b%exit_device
   c(2) = a%get_is_on_device() .and. same_2d(a)
   do i = 1, 3                                       ! 3
      do m = 1, 2
         call circle(r, sizes(i), 1.5_R8P)
         if (m == 2) call r%enter_device
         a = r
         c(3) = c(3) .and. .not. a%get_is_on_device()
         call a%enter_device
         c(3) = c(3) .and. a%get_is_on_device() .and. same_2d(a)
         if (m == 2) then
            c(3) = c(3) .and. r%get_is_on_device() .and. same_2d(r)
            call r%exit_device
         endif
         call a%exit_device
         call circle(a, 40_I4P, 1._R8P)
         call a%enter_device
      enddo
   enddo
   b = a                                             ! 4
   call a%move(pose)
   c(4) = a%get_is_on_device() .and. same_2d(a)
   a = b
   c(4) = c(4) .and. .not. a%get_is_on_device()
   call a%enter_device
   c(4) = c(4) .and. same_2d(a)
   b = a                                             ! 5
   call b%move(pose)
   c(5) = .not. b%get_is_on_device() .and. same_2d(a)
   a = b
   call a%enter_device
   c(5) = c(5) .and. a%get_is_on_device() .and. same_2d(a)
   call circle(a, 40_I4P, 2._R8P)                    ! 6: adopt_loops while mapped
   c(6) = .not. a%get_is_on_device()
   call a%enter_device
   c(6) = c(6) .and. same_2d(a)
   call a%exit_device                                ! 7
   call a%build_curvature
   call a%enter_device
   b = a
   c(7) = a%is_curvature_on_device() .and. .not. b%is_curvature_on_device()
   call b%build_curvature(status=status)
   c(7) = c(7) .and. status == STATUS_OK .and. a%is_curvature_on_device()
   call b%enter_device
   c(7) = c(7) .and. b%is_curvature_on_device() .and. same_2d(b) .and. same_2d(a)
   call b%exit_device
   b = a                                             ! 8
   call a%exit_device
   c(8) = .not. b%get_is_on_device()
   a = b
   c(8) = c(8) .and. .not. a%get_is_on_device()
   call a%enter_device
   c(8) = c(8) .and. same_2d(a)
   call a%exit_device
   print '(A,8L2)', 'curve cases 1-8:   ', c
   ok = all(c)
   endsubroutine curves

   function same(s) result(yes)
   !< The device distances of the mapped surface s equal the host's, bit for bit.
   type(surface_stl_object), intent(inout) :: s            !< Surface.
   logical                                 :: yes          !< Equal.
   real(R8P)                               :: h(NP), d(NP) !< Host, device.
   type(vector_R8P)                        :: p(NP)        !< Points.
   integer(I4P)                            :: status       !< Status.

   call points(p)
   call s%distance_many(points=p, distances=h, is_signed=.false.)
   d = -1._R8P
   call s%distance_many_device(points=p, distances=d, is_signed=.false., status=status)
   yes = status == STATUS_OK .and. all(h == d)
   endfunction same

   function same_2d(s) result(yes)
   !< The device distances of the mapped curve s equal the host's, bit for bit.
   type(curve_object), intent(inout) :: s                      !< Curve.
   logical                           :: yes                    !< Equal.
   real(R8P)                         :: h(NP), d(NP), p(2, NP) !< Host, device, points.
   integer(I4P)                      :: status                 !< Status.

   call points_2d(p)
   call s%distance_many(points=p, distances=h)
   d = -1.e9_R8P
   call s%distance_many_device(points=p, distances=d, status=status)
   yes = status == STATUS_OK .and. all(h == d)
   endfunction same_2d

   subroutine points(p)
   !< The query points.
   type(vector_R8P), intent(out) :: p(NP) !< Points.
   integer(I4P)                  :: i     !< Counter.

   do i = 1, NP
      p(i)%x = 0.07_R8P * i - 1._R8P ; p(i)%y = 0.05_R8P * i - 0.7_R8P ; p(i)%z = 0.4_R8P - 0.013_R8P * i
   enddo
   endsubroutine points

   subroutine points_2d(p)
   !< The query points.
   real(R8P), intent(out) :: p(2, NP) !< Points.
   integer(I4P)           :: i        !< Counter.

   do i = 1, NP
      p(:, i) = [0.07_R8P * i - 1.7_R8P, 0.05_R8P * i - 0.7_R8P]
   enddo
   endsubroutine points_2d

   subroutine sheet(s, m, side)
   !< A wavy sheet of 2 m^2 facets over [0, side]^2.
   type(surface_stl_object), intent(inout) :: s    !< Surface.
   integer(I4P),             intent(in)    :: m    !< Cells per side.
   real(R8P),                intent(in)    :: side !< Side.
   type(facet_object), allocatable         :: f(:) !< Facets.
   integer(I4P)                            :: i, j, k !< Counters.

   allocate(f(2 * m * m))
   k = 0
   do j = 1, m
      do i = 1, m
         k = k + 1
         f(k)%vertex(1) = node(i - 1, j - 1, m, side) ; f(k)%vertex(2) = node(i, j - 1, m, side)
         f(k)%vertex(3) = node(i, j, m, side)
         k = k + 1
         f(k)%vertex(1) = node(i - 1, j - 1, m, side) ; f(k)%vertex(2) = node(i, j, m, side)
         f(k)%vertex(3) = node(i - 1, j, m, side)
      enddo
   enddo
   do k = 1, size(f)
      call f(k)%compute_metrix
   enddo
   call s%adopt_facets(facets=f)
   endsubroutine sheet

   pure function node(i, j, m, side) result(p)
   !< Node (i, j) of the sheet.
   integer(I4P), intent(in) :: i, j, m !< Indexes, cells per side.
   real(R8P),    intent(in) :: side    !< Side.
   type(vector_R8P)         :: p       !< Node.

   p%x = side * i / m ; p%y = side * j / m ; p%z = 0.1_R8P * side * sin(5._R8P * i / m) * cos(4._R8P * j / m)
   endfunction node

   subroutine circle(s, n, radius)
   !< A circle of n segments.
   type(curve_object), intent(inout) :: s          !< Curve.
   integer(I4P),       intent(in)    :: n          !< Segments.
   real(R8P),          intent(in)    :: radius     !< Radius.
   real(R8P)                         :: u(n), v(n) !< Vertices.
   integer(I4P)                      :: i          !< Counter.

   do i = 1, n
      u(i) = radius * cos(8._R8P * atan(1._R8P) * i / n) ; v(i) = radius * sin(8._R8P * atan(1._R8P) * i / n)
   enddo
   call s%adopt_loops(u=u, v=v, loop_sizes=[n])
   endsubroutine circle
endprogram fossil_test_device_copies
