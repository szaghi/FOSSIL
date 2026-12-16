!< FOSSIL test: isotropic_remesh splits every over-long edge on the default path (issue #128).
!<
!< Up to v3.4.0 the path without `preserve_features` made one split pass per iteration. A pass skips an edge whose facets
!< an earlier split consumed, and it walks the edges in the same order every time, so a coarse mesh was barely refined:
!< cube-01 (48 facets, edges 0.5 and 0.71) at L = 0.1 had 92, 178, 340 facets and edges up to 9.0, 9.0, 5.7 L after 1, 2, 3
!< iterations. Now each iteration splits in rounds until no edge is above 4L/3: 1748, 1488, 1420 facets, edges up to
!< 1.56, 1.65, 1.54 L (the collapses and flips after the splits leave a few above 4L/3).
!< 1. cube-01 at L = 0.1, 1 to 3 iterations: the longest edge is below 2 L, at most 2 % of the edges are above 4L/3, and
!<    the facets number at least half of an equilateral tiling of the area, 6 / (sqrt(3)/4 L^2) = 1386.
!< 2. The result stays a closed body: watertight, manifold, volume within 0.5 % (the edges are chamfered by at most the
!<    error bound, 0.07 L; measured 0.29 %).
!< 3. cube-01 at L = 2 (nothing to split): the split rounds change nothing, the facets do not grow.
program fossil_test_remesh_splits

use fossil, only : surface_stl_object, facet_object, REM_STATUS_OK
use penf,   only : I4P, R8P

implicit none

type(surface_stl_object) :: cube, s
real(R8P), parameter     :: L = 0.1_R8P !< Target length.
real(R8P)                :: longest     !< Longest edge over L.
real(R8P)                :: over        !< Share of the facet edges above 4L/3.
integer(I4P)             :: it, status  !< Counters.
logical                  :: ok(3)       !< Test results.

ok = .true.
call cube%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)

do it = 1, 3
   s = cube
   call s%isotropic_remesh(target_length=L, iterations=it, status=status)
   call edges(s, L, longest, over)
   print '(A,I0,A,I0,A,F6.3,A,F7.3,A,F8.5)', 'cube L=0.1, ', it, ' iteration(s): facets ', s%get_facets_number(), &
         ', longest edge / L ', longest, ', above 4L/3 % ', 100._R8P * over, ', volume ', s%get_volume()
   ok(1) = ok(1) .and. status == REM_STATUS_OK .and. longest < 2._R8P .and. over < 0.02_R8P .and. &
           s%get_facets_number() > 693_I4P
   ok(2) = ok(2) .and. s%is_watertight() .and. s%is_manifold() .and. abs(s%get_volume() - 1._R8P) < 5.e-3_R8P
enddo

s = cube
call s%isotropic_remesh(target_length=2._R8P, iterations=1_I4P, status=status)
print '(A,I0)', 'cube L=2: facets ', s%get_facets_number()
ok(3) = status == REM_STATUS_OK .and. s%get_facets_number() <= cube%get_facets_number() .and. s%is_watertight()

print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1

contains
   subroutine edges(body, length, longest, over)
   !< Longest facet edge over `length`, and the share of the facet edges above 4/3 of it.
   type(surface_stl_object), intent(in), target :: body    !< Surface.
   real(R8P),                intent(in)         :: length  !< Target length.
   real(R8P),                intent(out)        :: longest !< Longest edge / length.
   real(R8P),                intent(out)        :: over    !< Share above 4 length / 3.
   type(facet_object), pointer                  :: f       !< Facet.
   real(R8P)                                    :: e       !< Edge length.
   integer(I4P)                                 :: i, j, k !< Counters.

   longest = 0._R8P ; over = 0._R8P
   do i = 1, body%get_facets_number()
      f => body%facet_at(i)
      do j = 1, 3
         k = mod(j, 3) + 1
         e = norm2([f%vertex(k)%x - f%vertex(j)%x, f%vertex(k)%y - f%vertex(j)%y, f%vertex(k)%z - f%vertex(j)%z]) / length
         longest = max(longest, e)
         if (e > 4._R8P / 3._R8P) over = over + 1._R8P
      enddo
   enddo
   over = over / real(3 * body%get_facets_number(), R8P)
   endsubroutine edges
endprogram fossil_test_remesh_splits
