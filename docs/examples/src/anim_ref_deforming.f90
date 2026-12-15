!run anim-ref-deforming anim_ref_deforming
!fig anim-ref-deforming
!< Animation of the reference page "Moving bodies", section "Deforming bodies": the unit cube's vertices on a sphere
!< whose radius pulsates, R(t) = 0.5 (1 + 0.25 sin(2 pi t)), over one period in 12 stages. Each stage: update_vertices,
!< the closure table on fixed point lines, the wall velocity at the feet by transfer_to_closure of the vertex
!< velocities R'(t) u. Drawn: the body (translucent), the ghost points of the lower half (teal) and the wall velocity
!< at their feet (ember, scaled by 0.3): outward while the body grows, inward while it shrinks.
program anim_ref_deforming
use fossil,                    only : surface_stl_object, ib_closure_t, fd_closure_3d, transfer_to_closure
use fossil_vertex_pool_object, only : vertex_pool_object
use fossil_fig,                only : fig_open, fig_anim, fig_frame, fig_surface, fig_segments, fig_points, fig_close
use penf,                      only : I4P, R8P
use vecfor,                    only : vector_R8P
implicit none
integer(I4P), parameter           :: NF = 12
real(R8P),    parameter           :: PI = acos(-1._R8P)
type(surface_stl_object)          :: body
type(vertex_pool_object), pointer :: pool
type(ib_closure_t)                :: closure
type(vector_R8P)                  :: c
type(vector_R8P), allocatable     :: a(:), b(:), g(:)
real(R8P), allocatable            :: un(:,:), pos(:,:), vel(:,:), v(:,:)
real(R8P)                         :: x(14), r, rd, t, vmax
logical, allocatable              :: half(:)
character(100)                    :: caption
integer(I4P)                      :: vid, i, k, u, ng

call body%load_from_file(file_name='cube-01.stl', guess_format=.true.)
pool => body%get_vertex_pool()
allocate(un(3, pool%vertex_count()), pos(3, pool%vertex_count()), vel(3, pool%vertex_count()))
do vid = 1, pool%vertex_count()
   c = pool%coord(vid)
   un(:, vid) = ([c%x, c%y, c%z] - 0.5_R8P) / norm2([c%x, c%y, c%z] - 0.5_R8P)
enddo
x = [(-0.15_R8P + 0.1_R8P * i, i = 0, 13)]
call fig_open(u, 'anim-ref-deforming', '', -50._R8P, 20._R8P)
call fig_anim(u, 0.35_R8P)
vmax = 0._R8P ; ng = 0
do k = 0, NF - 1
   t = real(k, R8P) / NF
   r = 0.5_R8P * (1._R8P + 0.25_R8P * sin(2._R8P * PI * t)) ; rd = 0.25_R8P * PI * cos(2._R8P * PI * t)
   do vid = 1, pool%vertex_count()
      pos(:, vid) = 0.5_R8P + r * un(:, vid) ; vel(:, vid) = rd * un(:, vid)
   enddo
   call body%update_vertices(pos)
   call fd_closure_3d(body, x, x, x, [3_I4P, 3_I4P, 3_I4P], closure)
   if (allocated(v)) deallocate(v, a, b, g)
   allocate(v(3, closure%n), a(closure%n), b(closure%n), g(closure%n))
   call transfer_to_closure(body, closure, v, vertex_field=vel)
   do i = 1, closure%n
      a(i) = vector_R8P(closure%foot(1, i), closure%foot(2, i), closure%foot(3, i))
      b(i) = vector_R8P(closure%foot(1, i) + 0.3_R8P * v(1, i), closure%foot(2, i) + 0.3_R8P * v(2, i), &
                        closure%foot(3, i) + 0.3_R8P * v(3, i))
      g(i) = vector_R8P(closure%points(1, i), closure%points(2, i), closure%points(3, i))
      vmax = max(vmax, norm2(v(:, i)))
   enddo
   half = closure%points(3, :) < 0.5_R8P
   ng = max(ng, closure%n)
   write(caption, '(A,I0,A,F5.3,A,F6.3,A,I0,A)') 'stage ', k, ': R ', r, ', dR/dt ', rd, ', ', closure%n, ' ghost points'
   call fig_frame(u, caption=trim(caption))
   call fig_surface(u, 'ghost', body)
   call fig_points(u, 'probe', pack(g, half))
   call fig_segments(u, 'outside', pack(a, half), pack(b, half))
enddo
call fig_close(u)
print '(A,I0,A,I0,A,F6.4,A,F6.4,A)', 'stages ', NF, ', most ghost points ', ng, ', fastest wall ', vmax, &
      ' (vertices at most ', 0.25_R8P * PI, ')'
endprogram anim_ref_deforming
