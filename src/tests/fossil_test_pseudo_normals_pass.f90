!< FOSSIL test: the per-vertex pseudo-normal pass equals the per-facet one bit for bit (issue #126 step 1.2).
!<
!< `compute_pseudo_normals_all` sums each vertex's angle-weighted fan once and copies it to every corner;
!< `compute_pseudo_normals_via_pool` (the reference) sums the fan for each corner. Both sum the pool's fan in the
!< same order, so every edge and vertex pseudo-normal must agree in all 64 bits of each component, on:
!< 1. dragon.stl (open, irregular), 2. cube-01.stl (creases), 3. a marching-cubes sphere,
!< 4. a facet whose vertex ids are unassigned (0): the fallback path gives the reference's values.
program fossil_test_pseudo_normals_pass
use fossil,                    only : surface_stl_object
use fossil_boolean_bodies,     only : BODY_SPHERE, mc_body
use fossil_facet_object,       only : facet_object
use fossil_surface_stl_object, only : compute_pseudo_normals_all, compute_pseudo_normals_via_pool
use fossil_vertex_pool_object, only : vertex_pool_object
use penf,                      only : I4P, I8P, R8P

implicit none

type(surface_stl_object) :: s          !< Surface.
logical                  :: ok         !< Verdict.
integer(I4P)             :: nd         !< Differing components.

ok = .true.

call s%load_from_file(file_name='src/tests/dragon.stl', guess_format=.true.)
call compare(s, 'dragon', .false., nd) ; ok = ok .and. nd == 0_I4P
call s%destroy

call s%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
call compare(s, 'cube-01', .false., nd) ; ok = ok .and. nd == 0_I4P
call s%destroy

call mc_body(BODY_SPHERE, 16_I4P, s)
call compare(s, 'mc sphere', .false., nd) ; ok = ok .and. nd == 0_I4P
call compare(s, 'mc sphere, ids unset', .true., nd) ; ok = ok .and. nd == 0_I4P

print '(A,L1)', 'Are all tests passed? ', ok
if (.not. ok) error stop 1

contains
   subroutine compare(s, label, unset, nd)
   !< Run both passes on copies of the facets of s and count the components whose bits differ.
   type(surface_stl_object), intent(in)  :: s      !< Surface (analyzed).
   character(*),             intent(in)  :: label  !< Label.
   logical,                  intent(in)  :: unset  !< Clear the vertex ids of facet 1 first.
   integer(I4P),             intent(out) :: nd     !< Differing components.
   type(facet_object), allocatable       :: fr(:), fa(:), fn(:) !< Read copy, reference, new.
   type(vertex_pool_object)              :: pool   !< Pool.
   integer(I4P)                          :: nf, f, k !< Counters.

   nf = s%get_facets_number()
   allocate(fr(nf))
   do f = 1, nf
      fr(f) = s%facet_at(f)
   enddo
   if (unset) fr(1)%vertex_id = 0_I4P
   pool = s%get_vertex_pool()
   fa = fr ; fn = fr
   do f = 1, nf
      call compute_pseudo_normals_via_pool(fa(f), fr, pool)
   enddo
   call compute_pseudo_normals_all(fn, pool)
   nd = 0_I4P
   do f = 1, nf
      do k = 1, 3
         nd = nd + differ(fa(f)%vertex_pnormal(k)%x, fn(f)%vertex_pnormal(k)%x) &
                 + differ(fa(f)%vertex_pnormal(k)%y, fn(f)%vertex_pnormal(k)%y) &
                 + differ(fa(f)%vertex_pnormal(k)%z, fn(f)%vertex_pnormal(k)%z) &
                 + differ(fa(f)%edge_pnormal(k)%x, fn(f)%edge_pnormal(k)%x) &
                 + differ(fa(f)%edge_pnormal(k)%y, fn(f)%edge_pnormal(k)%y) &
                 + differ(fa(f)%edge_pnormal(k)%z, fn(f)%edge_pnormal(k)%z)
      enddo
   enddo
   print '(A,A,A,I0,A,I0)', '  ', label, ': facets ', nf, ', differing pseudo-normal components ', nd
   endsubroutine compare

   elemental function differ(a, b) result(n)
   !< 1 if the bit patterns of a and b differ.
   real(R8P), intent(in) :: a, b !< Values.
   integer(I4P)          :: n    !< 0 or 1.

   n = merge(1_I4P, 0_I4P, transfer(a, 0_I8P) /= transfer(b, 0_I8P))
   endfunction differ
endprogram fossil_test_pseudo_normals_pass
