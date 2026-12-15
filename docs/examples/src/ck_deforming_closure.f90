!run ck_deforming_closure ck_deforming_closure
!< Recipe "Closure table of a deforming body": a body that pulsates (the unit cube's vertices on a sphere whose radius
!< grows at 0.3 per unit time), one stage: update_vertices, the closure table, the wall velocity at the feet from the
!< vertex velocities (transfer_to_closure).
program ck_deforming_closure
use fossil,                    only : surface_stl_object, ib_closure_t, fd_closure_3d, transfer_to_closure
use fossil_vertex_pool_object, only : vertex_pool_object
use penf,                      only : I4P, R8P
use vecfor,                    only : vector_R8P
implicit none
real(R8P), parameter              :: R = 0.6_R8P, RDOT = 0.3_R8P        ! radius and its rate at this stage
type(surface_stl_object)          :: body
type(vertex_pool_object), pointer :: pool
type(ib_closure_t)                :: closure
type(vector_R8P)                  :: c
real(R8P), allocatable            :: positions(:,:), velocities(:,:), v(:,:)
real(R8P)                         :: x(14), n(3), speed(2), radial
integer(I4P)                      :: vid, i

call body%load_from_file(file_name='cube-01.stl', guess_format=.true.)
pool => body%get_vertex_pool()
allocate(positions(3, pool%vertex_count()), velocities(3, pool%vertex_count()))
do vid = 1, pool%vertex_count()                              ! by vertex-pool id
   c = pool%coord(vid)
   n = ([c%x, c%y, c%z] - 0.5_R8P) / norm2([c%x, c%y, c%z] - 0.5_R8P)
   positions(:, vid) = 0.5_R8P + R * n                      ! where the vertex is
   velocities(:, vid) = RDOT * n                            ! how fast it moves
enddo
call body%update_vertices(positions)                         ! the stage's shape, no rebuild
x = [(-0.2_R8P + 0.1_R8P * i, i = 0, 13)]                    ! the solver's point lines
call fd_closure_3d(body, x, x, x, [3_I4P, 3_I4P, 3_I4P], closure)
allocate(v(3, closure%n))
call transfer_to_closure(body, closure, v, vertex_field=velocities)
speed = [huge(1._R8P), 0._R8P] ; radial = huge(1._R8P)
do i = 1, closure%n                                          ! the wall velocity at every foot
   speed = [min(speed(1), norm2(v(:, i))), max(speed(2), norm2(v(:, i)))]
   radial = min(radial, dot_product(v(:, i), closure%normal(:, i)))
enddo
print '(A,I0)', 'ghost points: ', closure%n
print '(A,F6.4,A,F6.4,A,F6.4,A)', 'wall speed at the feet: ', speed(1), ' to ', speed(2), ' (vertices ', RDOT, ')'
print '(A,F6.4)', 'smallest normal component: ', radial
endprogram ck_deforming_closure
