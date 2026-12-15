!run figref-deforming-2d fig_ref_deforming_2d
!fig ref-deforming-2d
!< Figure of the reference page "Moving bodies", section "Deforming bodies": an ellipse of semi-axes 1 and 0.5 (64
!< vertices, dark brown) bent into a crescent-like arc by curve%update_vertices (yellow), every vertex moved by the same
!< map; from 10 points, the segments to their closest points on the deformed curve (red).
program fig_ref_deforming_2d
use fossil,     only : curve_object
use fossil_fig, only : fig_open, fig_segments, fig_points, fig_close
use penf,       only : I4P, R8P
use vecfor,     only : vector_R8P
implicit none
real(R8P),    parameter :: PI = acos(-1._R8P)
integer(I4P), parameter :: NE = 64, NQ = 10
type(curve_object)      :: c
real(R8P)               :: u(NE), v(NE), du(NE), dv(NE), p(2, NQ), d(NQ), cp(2, NQ), a0
type(vector_R8P)        :: a(NE), b(NE), q(NQ), f(NQ)
character(100)          :: caption
integer(I4P)            :: k, uo

do k = 1, NE
   u(k) = cos(2._R8P * PI * (k - 1) / NE) ; v(k) = 0.5_R8P * sin(2._R8P * PI * (k - 1) / NE)
   du(k) = u(k) ; dv(k) = v(k) + 0.35_R8P * (1._R8P - u(k) ** 2)                ! a bend: the ends stay, the middle rises
enddo
call c%adopt_loops(u=u, v=v, loop_sizes=[NE])
a0 = c%get_area()
call c%update_vertices(du, dv)                                                   ! v + f(u): a shear, the area kept
do k = 1, NQ
   p(:, k) = [1.6_R8P * cos(2._R8P * PI * k / NQ + 0.3_R8P), 0.3_R8P + 1.1_R8P * sin(2._R8P * PI * k / NQ + 0.3_R8P)]
enddo
call c%query_many(p, d, closest_points=cp)
print '(A,F8.5,A,F8.5,A,ES9.2,A,F8.5)', 'polygon area before ', a0, ', after ', c%get_area(), ' (change ', &
      c%get_area() - a0, '), smallest distance ', minval(abs(d))
write(caption, '(A)') 'curve%update_vertices: an ellipse (brown) bent by a vertex map (yellow); closest points (red)'
call fig_open(u=uo, name='ref-deforming-2d', caption=trim(caption), azimuth=-90._R8P, elevation=90._R8P, width=700_I4P, &
              height=420_I4P)
do k = 1, NE
   a(k) = vector_R8P(u(k), v(k), 0._R8P) ; b(k) = vector_R8P(u(mod(k, NE) + 1), v(mod(k, NE) + 1), 0._R8P)
enddo
call fig_segments(uo, 'cell', a, b)
do k = 1, NE
   a(k) = vector_R8P(du(k), dv(k), 0._R8P) ; b(k) = vector_R8P(du(mod(k, NE) + 1), dv(mod(k, NE) + 1), 0._R8P)
enddo
call fig_segments(uo, 'accent', a, b)
do k = 1, NQ
   q(k) = vector_R8P(p(1, k), p(2, k), 0._R8P) ; f(k) = vector_R8P(cp(1, k), cp(2, k), 0._R8P)
enddo
call fig_points(uo, 'probe', q)
call fig_segments(uo, 'hole', q, f)
call fig_close(uo)
endprogram fig_ref_deforming_2d
