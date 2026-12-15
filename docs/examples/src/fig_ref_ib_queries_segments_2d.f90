!run figref-ib-queries-segments-2d fig_ref_ib_queries_segments_2d
!fig ref-ib-queries-segments-2d
!< Second figure of the IB-queries section "Segment visibility": the ellipse and the island of the probes recipe, a foot
!< point at the ellipse's left vertex and the fluid nodes of a grid of spacing h = 0.05 within 5h of it; each node
!< joined to the foot point (its vertex excluded, the probes' rule), teal where the segment meets no curve segment,
!< ember where it crosses the island or the ellipse.
program fig_ref_ib_queries_segments_2d
use fossil,     only : curve_object
use fossil_fig, only : fig_open, fig_zoom, fig_segments, fig_points, fig_close
use penf,       only : I4P, R8P
use vecfor,     only : vector_R8P
implicit none
real(R8P), parameter          :: h = 0.05_R8P
type(curve_object)            :: body
real(R8P)                     :: u(68), v(68), nodes(2, 441), d(441), foot(2)
real(R8P), allocatable        :: a(:,:), b(:,:)
logical,   allocatable        :: visible(:), keep(:)
integer(I4P), allocatable     :: vx(:)
type(vector_R8P), allocatable :: p(:), q(:)
integer(I4P)                  :: i, j, n, un

u(1:64) = [(0.51_R8P + 0.35_R8P * cos(2._R8P * acos(-1._R8P) * i / 64), i = 0, 63)]
v(1:64) = [(0.52_R8P + 0.20_R8P * sin(2._R8P * acos(-1._R8P) * i / 64), i = 0, 63)]
u(65:68) = [0.05_R8P, 0.11_R8P, 0.11_R8P, 0.05_R8P] ; v(65:68) = [0.40_R8P, 0.40_R8P, 0.64_R8P, 0.64_R8P]
call body%adopt_loops(u=u, v=v, loop_sizes=[64_I4P, 4_I4P])
foot = [u(33), v(33)]                                                       ! the ellipse's left vertex
nodes = reshape([((real(i, R8P) * h, real(j, R8P) * h, i = 0, 20), j = 0, 20)], [2, 441])
call body%distance_many(points=nodes, distances=d)
keep = d > 0._R8P .and. norm2(nodes - spread(foot, 2, 441), 1) <= 5._R8P * h  ! fluid nodes within 5h
n = count(keep)
b = reshape(pack(nodes, spread(keep, 1, 2)), [2, n]) ; a = spread(foot, 2, n)
allocate(visible(n), vx(n)) ; vx = 33
call body%segments_visible(a, b, visible, vertices=vx)
call fig_open(un, 'ref-ib-queries-segments-2d', 'cloud of fluid nodes within 5h of a foot point: visible (teal), '// &
              'blocked (ember)', -90._R8P, 90._R8P)
call fig_zoom(un, vector_R8P(0.2_R8P, 0.52_R8P, 0._R8P), 0.3_R8P)
p = [(vector_R8P(u(i), v(i), 0._R8P), i = 1, 64), (vector_R8P(u(i), v(i), 0._R8P), i = 65, 68)]
q = [(vector_R8P(u(mod(i, 64) + 1), v(mod(i, 64) + 1), 0._R8P), i = 1, 64), &
     (vector_R8P(u(65 + mod(i - 64, 4)), v(65 + mod(i - 64, 4)), 0._R8P), i = 65, 68)]
call fig_segments(un, 'accent', p, q)
p = [(vector_R8P(a(1, i), a(2, i), 0._R8P), i = 1, n)] ; q = [(vector_R8P(b(1, i), b(2, i), 0._R8P), i = 1, n)]
call fig_segments(un, 'inside', pack(p, visible), pack(q, visible))
call fig_segments(un, 'outside', pack(p, .not. visible), pack(q, .not. visible))
call fig_points(un, 'foot', [vector_R8P(foot(1), foot(2), 0._R8P)])
call fig_close(un)
print '(A,I0,A,I0,A,I0,A)', 'cloud nodes ', n, ': ', count(visible), ' visible, ', count(.not. visible), ' blocked'
endprogram fig_ref_ib_queries_segments_2d
