!run figref-deforming fig_ref_deforming
!fig ref-deforming
!< Figure of the reference page "Moving bodies", section "Deforming bodies": the unit cube (ghost) and the same 48 facets
!< after update_vertices moved every vertex onto the sphere of radius 0.8 about its centre (stone); from 12 points
!< around it, the segments to their closest points on the deformed surface (red), queried right after the update.
program fig_ref_deforming
use fossil,     only : surface_stl_object
use fossil_vertex_pool_object, only : vertex_pool_object
use fossil_fig, only : fig_open, fig_surface, fig_segments, fig_points, fig_close
use penf,       only : I4P, R8P
use vecfor,     only : vector_R8P
implicit none
real(R8P), parameter              :: R = 0.8_R8P
type(surface_stl_object)          :: cube, body
type(vertex_pool_object), pointer :: pool
type(vector_R8P)                  :: c, points(12), feet(12)
real(R8P), allocatable            :: positions(:,:)
real(R8P)                         :: d(12), cp(3, 12)
character(100)                    :: caption
integer(I4P)                      :: vid, i, u

call cube%load_from_file(file_name='cube-01.stl', guess_format=.true.)
call body%load_from_file(file_name='cube-01.stl', guess_format=.true.)
pool => body%get_vertex_pool()
allocate(positions(3, pool%vertex_count()))
do vid = 1, pool%vertex_count()
   c = pool%coord(vid)
   positions(:, vid) = 0.5_R8P + R * ([c%x, c%y, c%z] - 0.5_R8P) / norm2([c%x, c%y, c%z] - 0.5_R8P)
enddo
call body%update_vertices(positions)
do i = 1, 12
   points(i) = vector_R8P(0.5_R8P + 1.3_R8P * cos(i * 0.52_R8P), 0.5_R8P + 1.3_R8P * sin(i * 0.52_R8P), &
                          0.5_R8P + 0.9_R8P * sin(i * 1.7_R8P))
enddo
call body%query_many(points, d, closest_points=cp)
do i = 1, 12
   feet(i) = vector_R8P(cp(1, i), cp(2, i), cp(3, i))
enddo
print '(A,I0,A,F8.5,A,F8.5)', 'vertices moved ', pool%vertex_count(), ', volume ', body%get_volume(), &
      ', smallest distance ', minval(d)
write(caption, '(A,I0,A)') 'update_vertices: the 48 facets of the cube on a sphere; 12 closest points (red), ', &
                           pool%vertex_count(), ' vertices moved'
call fig_open(u, 'ref-deforming', trim(caption), -55._R8P, 25._R8P)
call fig_surface(u, 'ghost', cube)
call fig_surface(u, 'body', body)
call fig_points(u, 'probe', points)
call fig_segments(u, 'hole', points, feet)
call fig_close(u)
endprogram fig_ref_deforming
