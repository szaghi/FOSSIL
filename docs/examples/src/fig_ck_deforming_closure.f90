!run figck-deforming-closure fig_ck_deforming_closure
!fig ck-deforming-closure
!< Figure of the recipe "Closure table of a deforming body": the pulsating body of the recipe (translucent) and, at the
!< feet of the ghost points in the half z < 0.5, the wall velocity from the vertex velocities (ember segments, scaled
!< by 0.5), the ghost points in teal.
program fig_ck_deforming_closure
use fossil,                    only : surface_stl_object, ib_closure_t, fd_closure_3d, transfer_to_closure
use fossil_vertex_pool_object, only : vertex_pool_object
use fossil_fig,                only : fig_open, fig_surface, fig_segments, fig_points, fig_close
use penf,                      only : I4P, R8P
use vecfor,                    only : vector_R8P
implicit none
real(R8P), parameter              :: R = 0.6_R8P, RDOT = 0.3_R8P
type(surface_stl_object)          :: body
type(vertex_pool_object), pointer :: pool
type(ib_closure_t)                :: closure
type(vector_R8P)                  :: c
type(vector_R8P), allocatable     :: a(:), b(:), g(:)
real(R8P), allocatable            :: positions(:,:), velocities(:,:), v(:,:)
real(R8P)                         :: x(14), n(3)
logical, allocatable              :: half(:)
character(100)                    :: caption
integer(I4P)                      :: vid, i, u

call body%load_from_file(file_name='cube-01.stl', guess_format=.true.)
pool => body%get_vertex_pool()
allocate(positions(3, pool%vertex_count()), velocities(3, pool%vertex_count()))
do vid = 1, pool%vertex_count()
   c = pool%coord(vid)
   n = ([c%x, c%y, c%z] - 0.5_R8P) / norm2([c%x, c%y, c%z] - 0.5_R8P)
   positions(:, vid) = 0.5_R8P + R * n ; velocities(:, vid) = RDOT * n
enddo
call body%update_vertices(positions)
x = [(-0.2_R8P + 0.1_R8P * i, i = 0, 13)]
call fd_closure_3d(body, x, x, x, [3_I4P, 3_I4P, 3_I4P], closure)
allocate(v(3, closure%n))
call transfer_to_closure(body, closure, v, vertex_field=velocities)
half = closure%points(3, :) < 0.5_R8P
allocate(a(closure%n), b(closure%n), g(closure%n))
do i = 1, closure%n
   a(i) = vector_R8P(closure%foot(1, i), closure%foot(2, i), closure%foot(3, i))
   b(i) = vector_R8P(closure%foot(1, i) + 0.5_R8P * v(1, i), closure%foot(2, i) + 0.5_R8P * v(2, i), &
                     closure%foot(3, i) + 0.5_R8P * v(3, i))
   g(i) = vector_R8P(closure%points(1, i), closure%points(2, i), closure%points(3, i))
enddo
print '(A,I0,A,I0)', 'ghost points ', closure%n, ', drawn ', count(half)
write(caption, '(A,I0,A)') 'a pulsating body: the wall velocity at the feet of ', count(half), &
                           ' ghost points (lower half)'
call fig_open(u, 'ck-deforming-closure', trim(caption), -50._R8P, 20._R8P)
call fig_surface(u, 'ghost', body)
call fig_points(u, 'probe', pack(g, half))
call fig_segments(u, 'outside', pack(a, half), pack(b, half))
call fig_close(u)
endprogram fig_ck_deforming_closure
