!run figref-isotropic-remesh-open fig_ref_isotropic_remesh_open
!fig ref-isotropic-remesh-open
!< Figure of the reference page "Isotropic remeshing", section "Open surfaces": a flat square plate of side 2 with a round
!< hole of radius 0.4, 72 sectors by 10 rings (1440 facets), remeshed to L = 0.16 without preserve_features. The rims are
!< drawn in their own colour: the hole coarsens to a polygon on the input circle, the sides and the corners stay.
program fig_ref_isotropic_remesh_open
use fossil,     only : surface_stl_object, facet_object, REM_STATUS_OK
use fossil_fig, only : fig_open, fig_triangle, fig_segment, fig_label, fig_close
use penf,       only : I4P, R8P
use vecfor,     only : vector_R8P

implicit none
integer(I4P), parameter         :: NS = 72, NR = 10
type(surface_stl_object)        :: plate, input
type(facet_object), allocatable :: facets(:)
real(R8P)                       :: there, back
character(120)                  :: caption
integer(I4P)                    :: u, i, j, k, status

allocate(facets(2 * NS * NR))
k = 0
do j = 1, NR ; do i = 1, NS
   k = k + 1 ; facets(k)%vertex(1) = node(i - 1, j - 1) ; facets(k)%vertex(2) = node(i, j) ; facets(k)%vertex(3) = node(i, j - 1)
   k = k + 1 ; facets(k)%vertex(1) = node(i - 1, j - 1) ; facets(k)%vertex(2) = node(i - 1, j) ; facets(k)%vertex(3) = node(i, j)
enddo ; enddo
do k = 1, size(facets)
   call facets(k)%compute_metrix
enddo
call input%adopt_facets(facets=facets)
!region open
plate = input                                                    ! a square plate with a round hole, 1440 facets
print '(A,I4,A,F7.5)', 'input:    ', plate%get_facets_number(), ' facets, area ', plate%get_area()
call plate%isotropic_remesh(target_length=0.16_R8P, iterations=5_I4P, status=status)
if (status /= REM_STATUS_OK) error stop 'remesh failed'
print '(A,I4,A,F7.5)', 'remeshed: ', plate%get_facets_number(), ' facets, area ', plate%get_area()
call input%deviation(other=plate, lower=there)
call plate%deviation(other=input, lower=back)
print '(A,F6.4,A,F6.4,A)', 'input to result ', there, ', result to input ', back, ' (bound 0.07 L = 0.0112)'
!endregion open
write(caption, '(A,I0,A,I0,A)') 'a plate with a hole: input ', input%get_facets_number(), ' facets; isotropic_remesh(0.16) ', &
      plate%get_facets_number(), ' facets, rims in place'
call fig_open(u, 'ref-isotropic-remesh-open', trim(caption), -90._R8P, 89._R8P, 720_I4P, 380_I4P)
call draw(input, -1.15_R8P)
call draw(plate, 1.15_R8P)
call fig_close(u)
contains
   pure function node(i, j) result(p)
   !< Node of sector i and ring j: from the hole (j = 0) to the side of the square (j = NR).
   integer(I4P), intent(in) :: i, j !< Sector, ring.
   type(vector_R8P)         :: p    !< Node.
   real(R8P)                :: c, s, r, t !< Direction, radii ratio.

   c = cos(8._R8P * atan(1._R8P) * modulo(i, NS) / NS) ; s = sin(8._R8P * atan(1._R8P) * modulo(i, NS) / NS)
   t = real(j, R8P) / NR
   r = 0.4_R8P + t * (1._R8P / max(abs(c), abs(s)) - 0.4_R8P)
   p%x = r * c ; p%y = r * s ; p%z = 0._R8P
   if (j == NR) then ! on the side bit for bit
      if (abs(c) >= abs(s) - 1.e-12_R8P) p%x = sign(1._R8P, c)
      if (abs(s) >= abs(c) - 1.e-12_R8P) p%y = sign(1._R8P, s)
   endif
   endfunction node

   subroutine draw(s, dx)
   !< The facets of s moved by dx along x, then its boundary edges.
   type(surface_stl_object), intent(in) :: s  !< Surface.
   real(R8P),                intent(in) :: dx !< Shift.
   type(facet_object), pointer          :: f  !< Facet.
   type(vector_R8P)                     :: d  !< Shift.
   integer(I4P)                         :: m, e !< Counters.

   d = vector_R8P(dx, 0._R8P, 0._R8P)
   do m = 1, s%get_facets_number()
      f => s%facet_at(m)
      call fig_triangle(u, 'body', f%vertex(1) + d, f%vertex(2) + d, f%vertex(3) + d)
   enddo
   do m = 1, s%get_facets_number()
      f => s%facet_at(m)
      do e = 1, 3
         if (f%fcon_edge(e) == 0_I4P) call fig_segment(u, 'hole', f%vertex(e) + d, f%vertex(mod(e, 3) + 1) + d)
      enddo
   enddo
   endsubroutine draw
endprogram fig_ref_isotropic_remesh_open
