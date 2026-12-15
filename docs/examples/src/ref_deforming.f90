!run ref_deforming ref_deforming
!< Reference page "Moving bodies", section "Deforming bodies": the unit cube's vertices moved onto a sphere by
!< update_vertices (positions by vertex-pool id), compared with the same facets built from scratch; a rigid motion given
!< as positions keeps the volume; a wrong shape is refused.
program ref_deforming
use fossil,              only : surface_stl_object, facet_object, rigid_pose_t, pose_from_axis_angle, to_world, &
                                STATUS_OK
use fossil_vertex_pool_object, only : vertex_pool_object
use penf,                only : I4P, R8P
use vecfor,              only : vector_R8P
implicit none
real(R8P), parameter              :: PI = acos(-1._R8P), R = 0.8_R8P
type(surface_stl_object)          :: body, rebuilt
type(vertex_pool_object), pointer :: pool
type(facet_object), allocatable   :: f(:)
type(facet_object), pointer       :: p
type(rigid_pose_t)                :: pose
type(vector_R8P)                  :: c, points(8)
real(R8P), allocatable            :: positions(:,:)
real(R8P)                         :: d1(8), d2(8), v0, y(3)
integer(I4P)                      :: vid, i, k, status
!region update
call body%load_from_file(file_name='cube-01.stl', guess_format=.true.)
pool => body%get_vertex_pool()
allocate(positions(3, pool%vertex_count()))
do vid = 1, pool%vertex_count()                              ! every vertex onto the sphere of radius R about the centre
   c = pool%coord(vid)
   positions(:, vid) = onto_sphere([c%x, c%y, c%z])
enddo
call body%update_vertices(positions, status=status)          ! the same facets, new positions: no rebuild
print '(A,I0,A,I0,A,L1)', 'vertices ', pool%vertex_count(), ', facets ', body%get_facets_number(), ', status OK ', &
      status == STATUS_OK
print '(A,F8.5,A,F8.5,A)', 'volume ', body%get_volume(), ' (sphere ', 4._R8P / 3._R8P * PI * R ** 3, ')'
!endregion update
!region rebuilt
allocate(f(body%get_facets_number()))                        ! the same facets, deformed and built from scratch
call rebuilt%load_from_file(file_name='cube-01.stl', guess_format=.true.)
do i = 1, rebuilt%get_facets_number()
   p => rebuilt%facet_at(i) ; f(i) = p
   do k = 1, 3
      y = onto_sphere([f(i)%vertex(k)%x, f(i)%vertex(k)%y, f(i)%vertex(k)%z])
      f(i)%vertex(k) = vector_R8P(y(1), y(2), y(3))
   enddo
enddo
call rebuilt%adopt_facets(facets=f)
do i = 1, 8
   points(i) = vector_R8P(0.5_R8P + 0.9_R8P * cos(i * 0.7_R8P), 0.5_R8P + 0.6_R8P * sin(i * 1.3_R8P), 0.1_R8P * i)
enddo
call body%distance_many(points, d1, is_signed=.true., is_square_root=.true.)
call rebuilt%distance_many(points, d2, is_signed=.true., is_square_root=.true.)
print '(A,L1,A,I0,A)', 'distances equal to the rebuilt surface bit for bit: ', all(d1 == d2), ' (', count(d1 < 0), &
      ' of 8 points inside)'
!endregion rebuilt
!region rigid
v0 = body%get_volume()
pose = pose_from_axis_angle([0._R8P, 0._R8P, 1._R8P], PI / 5._R8P, [0.3_R8P, 0._R8P, 0._R8P])
do vid = 1, pool%vertex_count()                              ! a rigid motion given as positions
   positions(:, vid) = to_world(pose, positions(:, vid))
enddo
call body%update_vertices(positions)
print '(A,F8.5,A,ES9.2)', 'after the pose: volume ', body%get_volume(), ', change ', body%get_volume() - v0
call body%update_vertices(positions(:, 2:), status=status)  ! a wrong shape: refused, the surface unchanged
print '(A,L1,A,F8.5)', 'wrong shape refused: ', status /= STATUS_OK, ', volume still ', body%get_volume()
!endregion rigid
contains
   function onto_sphere(x) result(y)
   !< The point of the sphere of radius R about the cube's centre on the ray from the centre through x.
   real(R8P), intent(in) :: x(3)
   real(R8P)             :: y(3)

   y = 0.5_R8P + R * (x - 0.5_R8P) / norm2(x - 0.5_R8P)
   endfunction onto_sphere
endprogram ref_deforming
