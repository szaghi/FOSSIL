!run figref-ib-queries-segments fig_ref_ib_queries_segments
!fig ref-ib-queries-segments
!< Figure of the IB-queries section "Segment visibility" and of the cookbook recipe "Visible cloud of a ghost point":
!< two unit cubes 0.2 apart; a foot point on the face x = 1 of the first, and the fluid nodes of a grid of spacing
!< h = 0.1 within 5h of it (the cloud of a least-squares closure); each node joined to the foot point, teal where the
!< segment crosses no facet, ember where it crosses a cube.
program fig_ref_ib_queries_segments
use fossil,     only : surface_stl_object
use fossil_fig, only : fig_open, fig_surface, fig_segments, fig_points, fig_close
use penf,       only : I4P, R8P
use vecfor,     only : vector_R8P
implicit none
real(R8P), parameter          :: h = 0.1_R8P
type(surface_stl_object)      :: bodies, second
real(R8P)                     :: foot(3), x(3)
real(R8P), allocatable        :: a(:,:), b(:,:)
logical,   allocatable        :: visible(:)
type(vector_R8P), allocatable :: p(:), q(:)
integer(I4P)                  :: i, j, k, n, un

call bodies%load_from_file(file_name='cube-01.stl', guess_format=.true.)  ! [0, 1]^3
second = bodies
call second%translate(x=1.2_R8P)                                         ! [1.2, 2.2] x [0, 1]^2
call bodies%merge_solids(second)
call bodies%analyze
foot = [1._R8P, 0.08_R8P, 0.92_R8P]
allocate(a(3, 0), b(3, 0))
do k = -5, 5 ; do j = -5, 5 ; do i = -5, 5
   x = foot + h * [real(i, R8P) + 0.5_R8P, real(j, R8P), real(k, R8P)]
   if (norm2(x - foot) > 5._R8P * h) cycle
   if (bodies%is_point_inside(point=vector_R8P(x(1), x(2), x(3)))) cycle  ! solid nodes are not in the cloud
   a = reshape([a, foot], [3, size(a, 2) + 1]) ; b = reshape([b, x], [3, size(b, 2) + 1])
enddo ; enddo ; enddo
n = size(b, 2)
allocate(visible(n))
call bodies%segments_visible(a, b, visible)
call fig_open(un, 'ref-ib-queries-segments', 'cloud of fluid nodes within 5h of a foot point: visible (teal), '// &
              'blocked (ember)', -60._R8P, 25._R8P)
call fig_surface(un, 'ghost', bodies)
p = [(vector_R8P(a(1, i), a(2, i), a(3, i)), i = 1, n)] ; q = [(vector_R8P(b(1, i), b(2, i), b(3, i)), i = 1, n)]
call fig_segments(un, 'inside', pack(p, visible), pack(q, visible))
call fig_segments(un, 'outside', pack(p, .not. visible), pack(q, .not. visible))
call fig_points(un, 'foot', [vector_R8P(foot(1), foot(2), foot(3))])
call fig_close(un)
print '(A,I0,A,I0,A,I0,A)', 'cloud nodes ', n, ': ', count(visible), ' visible, ', count(.not. visible), ' blocked'
endprogram fig_ref_ib_queries_segments
