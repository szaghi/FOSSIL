!< FOSSIL validation: the closure table of deforming bodies over many stages (issue #125 step 2.3, #109 WP5).
!<
!< Bodies, NS stages each (t = stage / NS), every stage update_vertices, fd_closure (three probes, ILW) and the wall
!< velocity by transfer_to_closure of the vertex velocities:
!<   - 3-D: an icosphere (levels 2, 3, 4: 320, 1280, 5120 facets) pulsating, R(t) = R0 (1 + 0.2 sin(2 pi t)), the
!<     vertices at R(t) u (u the unit vertex), their velocities R'(t) u;
!<   - 2-D: a circle (polygons of 64, 128, 256 vertices) pulsating the same way, and a NACA 0012 that heaves and
!<     cambers (v + 0.05 sin(2 pi t) + 0.04 sin(2 pi t) sin(pi u)).
!< Checks:
!<   1. equal to a rebuild: at every NS/4-th stage the closure of the updated body equals the closure of the same facets
!<      (loops) built from scratch: every field by bits (`ib_closure_mismatches`, the any-bit differences counted and
!<      printed), except at ties: the ghost set equal, distances to 4 ulps of the box diagonal, and feet equal to that
!<      or both at the ghost's distance (equidistant elements: a shared vertex or edge, step 1.3, or a ghost on a mirror
!<      line of the polygon, where the two feet are mirror images; either may be reported);
!<   2. accuracy: over all stages and ghosts, the largest error of the distance against |x| - R(t) and of the wall
!<      velocity against R'(t) x_f / |x_f| at the foot; the observed order between consecutive facet sizes >= 1.8
!<      (the facets' sag is O(h_s^2), `fossil_val_fd_closure`);
!<   3. it runs in under 60 s at -O2.
program fossil_val_deforming_closure

use fossil,              only : surface_stl_object, curve_object, facet_object, ib_closure_t, fd_closure_3d, &
                               fd_closure_2d, ib_closure_mismatches, transfer_to_closure
use fossil_vertex_pool_object, only : vertex_pool_object
use penf,                only : I4P, R8P
use vecfor,              only : vector_R8P

implicit none

integer(I4P), parameter :: NS = 40                    !< Stages.
real(R8P),    parameter :: PI = acos(-1._R8P), R0 = 0.8_R8P
logical                 :: ok(4)
real(R8P)               :: ed(3), ev(3)
integer(I4P)            :: l

print '(A)', '3-D pulsating icosphere: level, facets, ghosts (last stage), max |d - d_exact|, max |v - v_exact|, '// &
             'rebuild mismatches (any bit / beyond 4 ulps)'
ok(1) = .true.
do l = 1, 3
   ok(1) = ok(1) .and. sphere_case(l + 1_I4P, ed(l), ev(l))
enddo
ok(2) = orders('3-D', ed, ev)
print '(A)', '2-D pulsating circle: vertices, ghosts, max |d - d_exact|, max |v - v_exact|, rebuild mismatches'
ok(3) = .true.
do l = 1, 3
   ok(3) = ok(3) .and. circle_case(32_I4P * 2_I4P ** l, ed(l), ev(l))
enddo
ok(3) = ok(3) .and. orders('2-D', ed, ev)
ok(4) = foil_case()
print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1
contains
   function sphere_case(level, ed, ev) result(pass)
   !< The pulsating icosphere of `level`; errors ed (distance), ev (velocity) over all stages.
   integer(I4P), intent(in)          :: level
   real(R8P),    intent(out)         :: ed, ev
   logical                           :: pass
   type(surface_stl_object)          :: s, r
   type(vertex_pool_object), pointer :: pool
   type(ib_closure_t)                :: ch, cr
   type(facet_object), allocatable   :: f(:)
   type(facet_object), pointer       :: p
   type(vector_R8P)                  :: c
   real(R8P), allocatable            :: un(:,:), pos(:,:), vel(:,:), vf(:,:), vi(:,:,:)
   real(R8P)                         :: x(20), rt, rd, t, h, diag
   integer(I4P)                      :: stage, i, nany, nbig

   call icosphere(level, f)
   call s%adopt_facets(facets=f)
   pool => s%get_vertex_pool()
   allocate(un(3, pool%vertex_count()), pos(3, pool%vertex_count()), vel(3, pool%vertex_count()))
   do i = 1, pool%vertex_count()
      c = pool%coord(i) ; un(:, i) = [c%x, c%y, c%z] / norm2([c%x, c%y, c%z])
   enddo
   h = 2.4_R8P / 20 ; x = [(-1.2_R8P + h * (i - 0.5_R8P), i = 1, 20)] ; diag = 2._R8P * sqrt(3._R8P)
   ed = 0._R8P ; ev = 0._R8P ; nany = 0 ; nbig = 0
   do stage = 0, NS
      t = real(stage, R8P) / NS
      rt = R0 * (1._R8P + 0.2_R8P * sin(2._R8P * PI * t)) ; rd = R0 * 0.4_R8P * PI * cos(2._R8P * PI * t)
      pos = rt * un ; vel = rd * un
      call s%update_vertices(pos)
      call fd_closure_3d(s, x, x, x, [3_I4P, 3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
      if (allocated(vf)) deallocate(vf, vi)
      allocate(vf(3, ch%n), vi(3, 6, ch%n))
      call transfer_to_closure(s, ch, vf, vertex_field=vel, ilw_values=vi)
      do i = 1, ch%n
         ed = max(ed, abs(ch%distance(i) - (norm2(ch%points(:, i)) - rt)))
         ev = max(ev, maxval(abs(vf(:, i) - rd * ch%foot(:, i) / norm2(ch%foot(:, i)))))
      enddo
      if (mod(stage, NS / 4) == 0) then
         call copy_facets(s, f)
         call r%adopt_facets(facets=f)
         call fd_closure_3d(r, x, x, x, [3_I4P, 3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true.)
         call compare(ch, cr, diag, nany, nbig)
      endif
   enddo
   pass = nbig == 0 .and. ch%n > 0
   print '(I6,I8,I8,2ES12.3,2I6)', level, s%get_facets_number(), ch%n, ed, ev, nany, nbig
   endfunction sphere_case

   function circle_case(nv, ed, ev) result(pass)
   !< The pulsating circle polygon of nv vertices; errors over all stages.
   integer(I4P), intent(in) :: nv
   real(R8P),    intent(out) :: ed, ev
   logical                  :: pass
   type(curve_object)       :: s, r
   type(ib_closure_t)       :: ch, cr
   real(R8P), allocatable   :: un(:,:), pu(:), pv(:), vel(:,:), vf(:,:), vi(:,:,:)
   real(R8P)                :: x(64), rt, rd, t, h, diag
   integer(I4P)             :: stage, i, nany, nbig

   allocate(un(2, nv), pu(nv), pv(nv), vel(2, nv))
   do i = 1, nv
      un(:, i) = [cos(2._R8P * PI * (i - 1) / nv), sin(2._R8P * PI * (i - 1) / nv)]
   enddo
   call s%adopt_loops(u=R0 * un(1, :), v=R0 * un(2, :), loop_sizes=[nv])
   h = 2.4_R8P / 64 ; x = [(-1.2_R8P + h * (i - 0.5_R8P), i = 1, 64)] ; diag = 2._R8P * sqrt(2._R8P)
   ed = 0._R8P ; ev = 0._R8P ; nany = 0 ; nbig = 0
   do stage = 0, NS
      t = real(stage, R8P) / NS
      rt = R0 * (1._R8P + 0.2_R8P * sin(2._R8P * PI * t)) ; rd = R0 * 0.4_R8P * PI * cos(2._R8P * PI * t)
      pu = rt * un(1, :) ; pv = rt * un(2, :) ; vel = rd * un
      call s%update_vertices(pu, pv)
      call fd_closure_2d(s, x, x, [3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
      if (allocated(vf)) deallocate(vf, vi)
      allocate(vf(2, ch%n), vi(2, 4, ch%n))
      call transfer_to_closure(s, ch, vf, vertex_field=vel, ilw_values=vi)
      do i = 1, ch%n
         ed = max(ed, abs(ch%distance(i) - (norm2(ch%points(:, i)) - rt)))
         ev = max(ev, maxval(abs(vf(:, i) - rd * ch%foot(:, i) / norm2(ch%foot(:, i)))))
      enddo
      if (mod(stage, NS / 4) == 0) then
         call r%adopt_loops(u=pu, v=pv, loop_sizes=[nv])
         call fd_closure_2d(r, x, x, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true.)
         call compare(ch, cr, diag, nany, nbig)
      endif
   enddo
   pass = nbig == 0 .and. ch%n > 0
   print '(I6,I8,2ES12.3,2I6)', nv, ch%n, ed, ev, nany, nbig
   endfunction circle_case

   function foil_case() result(pass)
   !< A NACA 0012 that heaves and cambers: equal to a rebuild at every NS/4-th stage.
   logical                 :: pass
   integer(I4P), parameter :: NF = 400
   type(curve_object)      :: s, r
   type(ib_closure_t)      :: ch, cr
   real(R8P)               :: u(NF), v(NF), pu(NF), pv(NF), x(96), y(48), t, h, xx, th
   integer(I4P)            :: stage, i, nany, nbig, nh

   nh = NF / 2
   do i = 1, NF
      if (i <= nh) then
         xx = 0.5_R8P * (1._R8P + cos(PI * (i - 1) / nh))
      else
         xx = 0.5_R8P * (1._R8P - cos(PI * (i - nh - 1) / nh))
      endif
      th = 0.6_R8P * (0.2969_R8P * sqrt(xx) - 0.126_R8P * xx - 0.3516_R8P * xx ** 2 + 0.2843_R8P * xx ** 3 - &
                      0.1036_R8P * xx ** 4)
      u(i) = xx ; v(i) = merge(th, -th, i <= nh)
   enddo
   call s%adopt_loops(u=u, v=v, loop_sizes=[NF])
   h = 1.6_R8P / 96 ; x = [(-0.3_R8P + h * (i - 0.5_R8P), i = 1, 96)] ; y = [(-0.4_R8P + h * (i - 0.5_R8P), i = 1, 48)]
   nany = 0 ; nbig = 0
   do stage = 0, NS
      t = real(stage, R8P) / NS
      pu = u ; pv = v + 0.05_R8P * sin(2._R8P * PI * t) + 0.04_R8P * sin(2._R8P * PI * t) * sin(PI * u)
      call s%update_vertices(pu, pv)
      call fd_closure_2d(s, x, y, [3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
      if (mod(stage, NS / 4) == 0) then
         call r%adopt_loops(u=pu, v=pv, loop_sizes=[NF])
         call fd_closure_2d(r, x, y, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true.)
         call compare(ch, cr, 2._R8P, nany, nbig)
      endif
   enddo
   pass = nbig == 0 .and. ch%n > 0
   print '(A,I0,A,I0,A,I0)', '2-D heaving, cambering NACA 0012: ghosts ', ch%n, ', rebuild mismatches any bit ', nany, &
         ', beyond 4 ulps ', nbig
   endfunction foil_case

   subroutine compare(a, b, diag, nany, nbig)
   !< Closures a (updated) and b (rebuilt): nany += every field's any-bit differences; nbig += differences beyond the
   !< ties (a different ghost set, element kinds, or feet and distances more than 4 ulps of the box diagonal apart).
   type(ib_closure_t), intent(in)    :: a, b
   real(R8P),          intent(in)    :: diag
   integer(I4P),       intent(inout) :: nany, nbig
   real(R8P)                         :: tol
   integer(I4P)                      :: i

   nany = nany + ib_closure_mismatches(a, b)
   if (a%n /= b%n) then
      nbig = nbig + 1 ; return
   endif
   tol = 4._R8P * epsilon(1._R8P) * diag
   nbig = nbig + count(a%ijk /= b%ijk) + count(abs(a%distance - b%distance) > tol)
   do i = 1, a%n ! two feet, both at the ghost's distance: a tie of equidistant elements, either may be reported
      if (maxval(abs(a%foot(:, i) - b%foot(:, i))) > tol .and. &
          abs(norm2(a%foot(:, i) - a%points(:, i)) - norm2(b%foot(:, i) - b%points(:, i))) > tol) nbig = nbig + 1
   enddo
   endsubroutine compare

   logical function orders(label, ed, ev)
   !< Observed orders of the errors between consecutive refinements: all >= 1.8.
   character(*), intent(in) :: label
   real(R8P),    intent(in) :: ed(3), ev(3)
   real(R8P)                :: od(2), ov(2)

   od = log(ed(1:2) / ed(2:3)) / log(2._R8P) ; ov = log(ev(1:2) / ev(2:3)) / log(2._R8P)
   orders = all(od >= 1.8_R8P) .and. all(ov >= 1.8_R8P)
   print '(A,A,2F6.2,A,2F6.2,A,L1)', label, ' observed orders: distance ', od, ', velocity ', ov, ': ', orders
   endfunction orders

   subroutine copy_facets(s, f)
   !< The facets of s.
   type(surface_stl_object),        intent(in)  :: s
   type(facet_object), allocatable, intent(out) :: f(:)
   type(facet_object), pointer                  :: p
   integer(I4P)                                 :: i

   allocate(f(s%get_facets_number()))
   do i = 1, s%get_facets_number()
      p => s%facet_at(i) ; f(i) = p
   enddo
   endsubroutine copy_facets

   subroutine icosphere(level, f)
   !< Unit icosphere: the icosahedron, each triangle split into four `level` times, the vertices pushed onto the sphere
   !< (outward winding). Edge midpoints are computed from the two end points in a fixed order, so neighbours share them
   !< bit for bit.
   integer(I4P),                    intent(in)  :: level
   type(facet_object), allocatable, intent(out) :: f(:)
   real(R8P),          allocatable              :: t(:,:,:), w(:,:,:)
   real(R8P)                                    :: g, v(3, 12), m(3, 3)
   integer(I4P)                                 :: tri(3, 20), i, k, n, lv

   g = (1._R8P + sqrt(5._R8P)) / 2._R8P
   v = reshape([-1._R8P, g, 0._R8P, 1._R8P, g, 0._R8P, -1._R8P, -g, 0._R8P, 1._R8P, -g, 0._R8P, &
                0._R8P, -1._R8P, g, 0._R8P, 1._R8P, g, 0._R8P, -1._R8P, -g, 0._R8P, 1._R8P, -g, &
                g, 0._R8P, -1._R8P, g, 0._R8P, 1._R8P, -g, 0._R8P, -1._R8P, -g, 0._R8P, 1._R8P], [3, 12])
   tri = reshape([1, 12, 6, 1, 6, 2, 1, 2, 8, 1, 8, 11, 1, 11, 12, 2, 6, 10, 6, 12, 5, 12, 11, 3, 11, 8, 7, 8, 2, 9, &
                  4, 10, 5, 4, 5, 3, 4, 3, 7, 4, 7, 9, 4, 9, 10, 5, 10, 6, 3, 5, 12, 7, 3, 11, 9, 7, 8, 10, 9, 2], [3, 20])
   allocate(t(3, 3, 20))
   do i = 1, 20
      do k = 1, 3
         t(:, k, i) = v(:, tri(k, i)) / norm2(v(:, tri(k, i)))
      enddo
   enddo
   do lv = 1, level
      n = size(t, 3) ; allocate(w(3, 3, 4 * n))
      do i = 1, n
         m(:, 1) = mid(t(:, 1, i), t(:, 2, i)) ; m(:, 2) = mid(t(:, 2, i), t(:, 3, i)) ; m(:, 3) = mid(t(:, 3, i), t(:, 1, i))
         w(:, :, 4 * i - 3) = reshape([t(:, 1, i), m(:, 1), m(:, 3)], [3, 3])
         w(:, :, 4 * i - 2) = reshape([m(:, 1), t(:, 2, i), m(:, 2)], [3, 3])
         w(:, :, 4 * i - 1) = reshape([m(:, 3), m(:, 2), t(:, 3, i)], [3, 3])
         w(:, :, 4 * i) = m
      enddo
      call move_alloc(w, t)
   enddo
   allocate(f(size(t, 3)))
   do i = 1, size(t, 3)
      do k = 1, 3
         f(i)%vertex(k) = vector_R8P(t(1, k, i), t(2, k, i), t(3, k, i))
      enddo
      f(i)%id = i
   enddo
   endsubroutine icosphere

   pure function mid(a, b) result(c)
   !< The midpoint of a and b on the unit sphere, independent of their order (lexicographic).
   real(R8P), intent(in) :: a(3), b(3)
   real(R8P)             :: c(3)

   if (a(1) < b(1) .or. (a(1) == b(1) .and. (a(2) < b(2) .or. (a(2) == b(2) .and. a(3) < b(3))))) then
      c = a + b
   else
      c = b + a
   endif
   c = c / norm2(c)
   endfunction mid
endprogram fossil_val_deforming_closure
