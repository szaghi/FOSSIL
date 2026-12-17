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
!< that left the device. For the curvilinear blocks (3-D and 2-D): a copy, and a block overwritten by one of the same size,
!< a larger and a smaller one, restored from a copy saved before a remapping, and rebuilt; the points located on the device
!< against the host. At the end every object has left the device, and no array of an overwritten one is still recorded.
program fossil_test_device_copies

use fossil, only : surface_stl_object, curve_object, curvilinear_block_t, curvilinear_block_2d_t, facet_object, &
                   rigid_pose_t, rigid_pose_2d_t, pose_from_axis_angle, pose_2d, STATUS_OK, STATUS_INVALID_INPUT
use fossil_device_map, only : device_map_size
use penf,   only : I4P, R8P
use vecfor, only : vector_R8P

implicit none

integer(I4P), parameter :: NP = 50_I4P !< Query points.
logical                 :: ok(5)       !< Surface, curve, block 3-D, block 2-D, nothing left mapped.

call surfaces(ok(1))
call curves(ok(2))
call blocks_3d(ok(3))
call blocks_2d(ok(4))
ok(5) = device_map_size() == 0_I4P ! every object released: also what the overwritten ones had left
print '(A,5L2)', 'surface, curve, block 3-D, block 2-D, nothing left mapped: ', ok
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

   subroutine blocks_3d(ok)
   !< The cases on 3-D blocks.
   logical, intent(out)      :: ok      !< Verdict.
   type(curvilinear_block_t) :: a, b, r !< Mapped block, copy, another one.
   logical                   :: c(4)    !< Cases.
   integer(I4P)              :: i       !< Counter.
   integer(I4P), parameter   :: sizes(3) = [6_I4P, 11_I4P, 3_I4P] !< Same size, larger, smaller.

   c = .true.
   call block_3d(a, 6_I4P, 1._R8P)
   call a%enter_device
   b = a                                             ! a copy
   c(1) = a%get_is_on_device() .and. .not. b%get_is_on_device() .and. located_3d(b) .and. located_3d(a)
   call b%enter_device
   c(1) = c(1) .and. b%get_is_on_device() .and. located_3d(b)
   call b%exit_device
   c(1) = c(1) .and. a%get_is_on_device() .and. located_3d(a)
   do i = 1, 3                                       ! overwritten
      call block_3d(r, sizes(i), 1.5_R8P)
      a = r
      c(2) = c(2) .and. .not. a%get_is_on_device()
      call a%enter_device
      c(2) = c(2) .and. a%get_is_on_device() .and. located_3d(a)
      call a%exit_device
      call block_3d(a, 6_I4P, 1._R8P)
      call a%enter_device
   enddo
   b = a                                             ! restored from a copy saved before a remapping
   call block_3d(a, 6_I4P, 2._R8P)
   call a%enter_device
   a = b
   c(3) = .not. a%get_is_on_device()
   call a%enter_device
   c(3) = c(3) .and. located_3d(a)
   call a%build_search                               ! rebuilt while mapped
   c(4) = .not. a%get_is_on_device()
   call a%enter_device
   c(4) = c(4) .and. located_3d(a)
   call a%exit_device
   print '(A,4L2)', 'block 3-D cases:   ', c
   ok = all(c)
   endsubroutine blocks_3d

   subroutine blocks_2d(ok)
   !< The cases on 2-D blocks.
   logical, intent(out)         :: ok      !< Verdict.
   type(curvilinear_block_2d_t) :: a, b, r !< Mapped block, copy, another one.
   logical                      :: c(4)    !< Cases.
   integer(I4P)                 :: i       !< Counter.
   integer(I4P), parameter      :: sizes(3) = [9_I4P, 40_I4P, 3_I4P] !< Same size, larger, smaller.

   c = .true.
   call block_2d(a, 9_I4P, 1._R8P)
   call a%enter_device
   b = a
   c(1) = a%get_is_on_device() .and. .not. b%get_is_on_device() .and. located_2d(b) .and. located_2d(a)
   call b%enter_device
   c(1) = c(1) .and. b%get_is_on_device() .and. located_2d(b)
   call b%exit_device
   c(1) = c(1) .and. a%get_is_on_device() .and. located_2d(a)
   do i = 1, 3
      call block_2d(r, sizes(i), 1.5_R8P)
      a = r
      c(2) = c(2) .and. .not. a%get_is_on_device()
      call a%enter_device
      c(2) = c(2) .and. a%get_is_on_device() .and. located_2d(a)
      call a%exit_device
      call block_2d(a, 9_I4P, 1._R8P)
      call a%enter_device
   enddo
   b = a
   call block_2d(a, 9_I4P, 2._R8P)
   call a%enter_device
   a = b
   c(3) = .not. a%get_is_on_device()
   call a%enter_device
   c(3) = c(3) .and. located_2d(a)
   call a%build_search
   c(4) = .not. a%get_is_on_device()
   call a%enter_device
   c(4) = c(4) .and. located_2d(a)
   call a%exit_device
   print '(A,4L2)', 'block 2-D cases:   ', c
   ok = all(c)
   endsubroutine blocks_2d

   function located_3d(b) result(yes)
   !< The points located on the device equal the host's, bit for bit, and some are inside.
   type(curvilinear_block_t), intent(inout) :: b                  !< Block.
   logical                                  :: yes                !< Equal.
   integer(I4P), allocatable                :: ch(:,:), cd(:,:), sh(:), sd(:) !< Cells, statuses.
   real(R8P),    allocatable                :: xh(:,:), xd(:,:)   !< Local coordinates.
   real(R8P)                                :: p(NP, 3)           !< Points.
   integer(I4P)                             :: i                  !< Counter.

   do i = 1, NP
      p(i, :) = [0.023_R8P * i, 0.017_R8P * i, 0.019_R8P * i]
   enddo
   call b%locate_many(p(:, 1), p(:, 2), p(:, 3), ch, xh, sh)
   call b%locate_many_device(p(:, 1), p(:, 2), p(:, 3), cd, xd, sd)
   yes = all(ch == cd) .and. all(xh == xd) .and. all(sh == sd) .and. any(ch(1, :) > 0_I4P)
   endfunction located_3d

   function located_2d(b) result(yes)
   !< The points located on the device equal the host's, bit for bit, and some are inside.
   type(curvilinear_block_2d_t), intent(inout) :: b                !< Block.
   logical                                     :: yes              !< Equal.
   integer(I4P), allocatable                   :: ch(:,:), cd(:,:), sh(:), sd(:) !< Cells, statuses.
   real(R8P),    allocatable                   :: xh(:,:), xd(:,:) !< Local coordinates.
   real(R8P)                                   :: p(NP, 2)         !< Points.
   integer(I4P)                                :: i                !< Counter.

   do i = 1, NP
      p(i, :) = [0.023_R8P * i, 0.017_R8P * i]
   enddo
   call b%locate_many(p(:, 1), p(:, 2), ch, xh, sh)
   call b%locate_many_device(p(:, 1), p(:, 2), cd, xd, sd)
   yes = all(ch == cd) .and. all(xh == xd) .and. all(sh == sd) .and. any(ch(1, :) > 0_I4P)
   endfunction located_2d

   subroutine block_3d(b, n, side)
   !< A skewed block of n^3 vertices over a cube of the given side, ready for the location.
   type(curvilinear_block_t), intent(inout) :: b    !< Block.
   integer(I4P),              intent(in)    :: n    !< Vertices per direction.
   real(R8P),                 intent(in)    :: side !< Side.
   real(R8P)                                :: x(n, n, n), y(n, n, n), z(n, n, n) !< Vertices.
   integer(I4P)                             :: i, j, k !< Counters.

   do k = 1, n
      do j = 1, n
         do i = 1, n
            x(i, j, k) = side * (i - 1 + 0.1_R8P * (j - 1)) / (n - 1)
            y(i, j, k) = side * (j - 1 + 0.1_R8P * (k - 1)) / (n - 1)
            z(i, j, k) = side * real(k - 1, R8P) / (n - 1)
         enddo
      enddo
   enddo
   call b%initialize(x=x, y=y, z=z)
   call b%build_search
   endsubroutine block_3d

   subroutine block_2d(b, n, side)
   !< A skewed block of n^2 vertices over a square of the given side, ready for the location.
   type(curvilinear_block_2d_t), intent(inout) :: b    !< Block.
   integer(I4P),                 intent(in)    :: n    !< Vertices per direction.
   real(R8P),                    intent(in)    :: side !< Side.
   real(R8P)                                   :: u(n, n), v(n, n) !< Vertices.
   integer(I4P)                                :: i, j !< Counters.

   do j = 1, n
      do i = 1, n
         u(i, j) = side * (i - 1 + 0.1_R8P * (j - 1)) / (n - 1) ; v(i, j) = side * real(j - 1, R8P) / (n - 1)
      enddo
   enddo
   call b%initialize(u=u, v=v)
   call b%build_search
   endsubroutine block_2d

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
