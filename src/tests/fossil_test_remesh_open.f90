!< FOSSIL test: isotropic_remesh on the default path keeps the rim of an open surface (issue #129).
!<
!< Up to v3.4.0 every iteration pulled the boundary inwards, with status OK: the relaxation moved a rim vertex towards the
!< centroid of its facets, and the collapse merged it with an interior vertex at their midpoint. A flat unit square of
!< 800 facets kept 0.772 of its area after 2 iterations at L = 0.05 (its spacing), 0.432 after 3 at L = 0.15.
!< Now the rim vertices move along the input rim only.
!< 1. Square at L = 0.05, 2 and 10 iterations: the area stays 1 to round-off, the four corners stay.
!< 2. Square at L = 0.15 (3 times its spacing), 5 iterations: the same, and the rim coarsens with the rest: its edges are
!<    within 4L/5 and 4L/3 (26 of them, 80 in the input), no angle is below 20 degrees (rim vertices locked in place
!<    instead gave facets flat on the rim).
!< 3. Unit disc (a smooth rim, without corners) at L = 0.3, 5 iterations: the input stays within the error bound 0.07 L of
!<    the result, and the result of the input; the area falls by the sag of the longer chords only (1.7 %).
!< 4. Square in two patches at L = 0.15: the ends of their boundary on the rim stay, each patch keeps its half.
program fossil_test_remesh_open

use fossil, only : surface_stl_object, facet_object, FEATURE_EDGE_BOUNDARY, REM_STATUS_OK
use penf,   only : I4P, R8P
use vecfor, only : vector_R8P

implicit none

type(surface_stl_object) :: input, s
real(R8P)                :: shortest, longest, angle !< Rim edges, smallest angle.
real(R8P)                :: there, back              !< Deviations input -> result, result -> input.
real(R8P)                :: half                     !< Area of patch 1.
integer(I4P)             :: it, nrim, status         !< Counters.
logical                  :: ok(4)                    !< Test results.
logical                  :: corners                  !< The corners are vertices of the result.

ok = .true.
call sheet(.false., input)
do it = 2, 10, 8
   s = input
   call s%isotropic_remesh(target_length=0.05_R8P, iterations=it, status=status)
   corners = has_vertex(s, 0._R8P, 0._R8P) .and. has_vertex(s, 1._R8P, 0._R8P) .and. &
             has_vertex(s, 0._R8P, 1._R8P) .and. has_vertex(s, 1._R8P, 1._R8P)
   print '(A,I0,A,I0,A,F14.11,A,L1)', 'square L=0.05, ', it, ' iterations: facets ', s%get_facets_number(), &
         ', area ', s%get_area(), ', corners kept ', corners
   ok(1) = ok(1) .and. status == REM_STATUS_OK .and. abs(s%get_area() - 1._R8P) < 1.e-12_R8P .and. corners
enddo

s = input
call s%isotropic_remesh(target_length=0.15_R8P, iterations=5_I4P, status=status)
call measure(s, nrim, shortest, longest, angle)
print '(A,I0,A,F14.11,A,I0,2(A,F6.3),A,F5.1)', 'square L=0.15, 5 iterations: facets ', s%get_facets_number(), ', area ', &
      s%get_area(), ', rim edges ', nrim, ', over L ', shortest / 0.15_R8P, ' to ', longest / 0.15_R8P, ', smallest angle ', angle
ok(2) = status == REM_STATUS_OK .and. abs(s%get_area() - 1._R8P) < 1.e-12_R8P .and. shortest > 0.8_R8P * 0.15_R8P .and. &
        longest < 4._R8P / 3._R8P * 0.15_R8P .and. angle > 20._R8P

call sheet(.false., input)
do it = 1, input%get_facets_number() ! half the facets in a second patch
   if (centroid_x(input, it) > 0.5_R8P) call input%set_patch(facets=[it], name='right')
enddo
s = input
call s%isotropic_remesh(target_length=0.15_R8P, iterations=5_I4P, status=status)
half = 0._R8P
do it = 1, s%get_facets_number()
   if (s%facet_patch(it) == 1_I4P) half = half + facet_area(s, it)
enddo
print '(A,F14.11,A,F14.11)', 'square in two patches: area ', s%get_area(), ', of the first ', half
ok(4) = status == REM_STATUS_OK .and. abs(s%get_area() - 1._R8P) < 1.e-12_R8P .and. abs(half - 0.5_R8P) < 1.e-12_R8P .and. &
        has_vertex(s, 0.5_R8P, 0._R8P) .and. has_vertex(s, 0.5_R8P, 1._R8P)

call sheet(.true., input)
s = input
call s%isotropic_remesh(target_length=0.3_R8P, iterations=5_I4P, status=status)
call measure(s, nrim, shortest, longest, angle)
call input%deviation(other=s, lower=there)
call s%deviation(other=input, lower=back)
print '(A,I0,A,F8.5,A,F8.5,A,I0,2(A,F7.4))', 'disc L=0.3, 5 iterations: facets ', s%get_facets_number(), ', area ', &
      s%get_area(), ' of ', input%get_area(), ', rim edges ', nrim, ', input to result / L ', there / 0.3_R8P, &
      ', result to input / L ', back / 0.3_R8P
ok(3) = status == REM_STATUS_OK .and. max(there, back) <= 0.07_R8P * 0.3_R8P .and. &
        s%get_area() > 0.98_R8P * input%get_area() .and. longest < 4._R8P / 3._R8P * 0.3_R8P .and. nrim <= 26_I4P

print '(A,4L2)', 'square, coarsened square, disc, patches: ', ok
print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1

contains
   subroutine sheet(disc, body)
   !< The unit square [0, 1]^2 in 20 x 20 x 2 facets, or mapped onto the unit disc (its sides onto the circle).
   logical,                  intent(in)  :: disc  !< Disc.
   type(surface_stl_object), intent(out) :: body  !< Surface.
   type(facet_object), allocatable       :: f(:)  !< Facets.
   integer(I4P)                          :: i, j, k !< Counters.
   integer(I4P), parameter               :: m = 20_I4P !< Cells per side.

   allocate(f(2 * m * m))
   k = 0
   do j = 1, m
      do i = 1, m
         k = k + 1
         f(k)%vertex(1) = node(disc, i - 1, j - 1, m)
         f(k)%vertex(2) = node(disc, i,     j - 1, m)
         f(k)%vertex(3) = node(disc, i,     j,     m)
         k = k + 1
         f(k)%vertex(1) = node(disc, i - 1, j - 1, m)
         f(k)%vertex(2) = node(disc, i,     j,     m)
         f(k)%vertex(3) = node(disc, i - 1, j,     m)
      enddo
   enddo
   do k = 1, size(f)
      call f(k)%compute_metrix
   enddo
   call body%adopt_facets(facets=f)
   endsubroutine sheet

   pure function node(disc, i, j, m) result(p)
   !< Node (i, j) of the sheet.
   logical,      intent(in) :: disc    !< On the disc.
   integer(I4P), intent(in) :: i, j, m !< Indexes, cells per side.
   type(vector_R8P)         :: p       !< Node.
   real(R8P)                :: x, y, r !< Square coordinates, radius.

   x = real(i, R8P) / m ; y = real(j, R8P) / m
   if (disc) then
      x = 2._R8P * x - 1._R8P ; y = 2._R8P * y - 1._R8P
      r = norm2([x, y])
      if (r > 0._R8P) then
         r = max(abs(x), abs(y)) / r
         x = r * x ; y = r * y
      endif
   endif
   p%x = x ; p%y = y ; p%z = 0._R8P
   endfunction node

   function has_vertex(body, x, y) result(yes)
   !< Whether (x, y, 0) is a vertex, bit for bit.
   type(surface_stl_object), intent(in), target :: body !< Surface.
   real(R8P),                intent(in)         :: x, y !< Coordinates.
   logical                                      :: yes  !< Found.
   type(facet_object), pointer                  :: f    !< Facet.
   integer(I4P)                                 :: i    !< Counter.

   yes = .false.
   do i = 1, body%get_facets_number()
      f => body%facet_at(i)
      yes = yes .or. any(f%vertex%x == x .and. f%vertex%y == y)
   enddo
   endfunction has_vertex

   function centroid_x(body, i) result(x)
   !< Abscissa of the centroid of facet i.
   type(surface_stl_object), intent(in), target :: body !< Surface.
   integer(I4P),             intent(in)         :: i    !< Facet.
   real(R8P)                                    :: x    !< Abscissa.
   type(facet_object), pointer                  :: f    !< Facet.

   f => body%facet_at(i)
   x = sum(f%vertex%x) / 3._R8P
   endfunction centroid_x

   function facet_area(body, i) result(area)
   !< Area of facet i (in the plane z = 0).
   type(surface_stl_object), intent(in), target :: body !< Surface.
   integer(I4P),             intent(in)         :: i    !< Facet.
   real(R8P)                                    :: area !< Area.
   type(facet_object), pointer                  :: f    !< Facet.

   f => body%facet_at(i)
   area = 0.5_R8P * abs((f%vertex(2)%x - f%vertex(1)%x) * (f%vertex(3)%y - f%vertex(1)%y) - &
                        (f%vertex(2)%y - f%vertex(1)%y) * (f%vertex(3)%x - f%vertex(1)%x))
   endfunction facet_area

   subroutine measure(body, nrim, shortest, longest, angle)
   !< The rim edges, their shortest and longest, and the smallest facet angle [degrees].
   type(surface_stl_object), intent(in), target :: body              !< Surface.
   integer(I4P),             intent(out)        :: nrim              !< Rim edges.
   real(R8P),                intent(out)        :: shortest, longest !< Their lengths.
   real(R8P),                intent(out)        :: angle             !< Smallest angle.
   integer(I4P), allocatable                    :: edges(:,:), kinds(:), corners(:), start(:), poly(:) !< Feature edges.
   type(facet_object), pointer                  :: f                 !< Facet.
   real(R8P)                                    :: a(2), b(2), d     !< Sides, length.
   integer(I4P)                                 :: i, j, k, l, e     !< Counters.

   call body%feature_edges(edges=edges, kinds=kinds, corners=corners, polyline_start=start, polyline_vertices=poly)
   nrim = 0 ; shortest = huge(1._R8P) ; longest = 0._R8P ; angle = 180._R8P
   do i = 1, body%get_facets_number()
      f => body%facet_at(i)
      do j = 1, 3
         k = mod(j, 3) + 1 ; l = mod(j + 1, 3) + 1
         a = [f%vertex(k)%x - f%vertex(j)%x, f%vertex(k)%y - f%vertex(j)%y]
         b = [f%vertex(l)%x - f%vertex(j)%x, f%vertex(l)%y - f%vertex(j)%y]
         angle = min(angle, acos(max(-1._R8P, min(1._R8P, dot_product(a, b) / (norm2(a) * norm2(b))))) * 45._R8P / atan(1._R8P))
         do e = 1, size(kinds)
            if (kinds(e) /= FEATURE_EDGE_BOUNDARY) cycle
            if (minval(edges(:, e)) /= min(f%vertex_id(j), f%vertex_id(k))) cycle
            if (maxval(edges(:, e)) /= max(f%vertex_id(j), f%vertex_id(k))) cycle
            d = norm2(a) ; nrim = nrim + 1
            shortest = min(shortest, d) ; longest = max(longest, d)
         enddo
      enddo
   enddo
   endsubroutine measure
endprogram fossil_test_remesh_open
