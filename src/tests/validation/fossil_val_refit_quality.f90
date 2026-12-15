!< FOSSIL validation: the refitted tree of a deforming surface (issue #125 step 1.3 and gate G1).
!<
!< Two deformations over NS stages, applied by `update_vertices` from the input vertices:
!<   - bunny.stl stretched along x to an aspect of 4 (x scaled by 1 + 3 s, s = stage / NS);
!<   - dragon-fine.stl twisted by up to 90 degrees about the long axis of its box (angle proportional to the position
!<     along the axis and to s), and by up to 720 degrees (two turns: the facets of a leaf spread around the axis, the
!<     harsh case that calibrates the trigger; the other two never loosen the tree).
!< Per case, three passes over the stages, each stage one `update_vertices` and one `query_many` of NQ^3 points:
!<   - never: `rebuild_ratio = huge` (the tree only refitted);
!<   - always: `rebuild_ratio = 1` (rebuilt whenever its cost grew at all);
!<   - default: the default ratio (DEFAULT_REBUILD_RATIO of fossil_surface_stl).
!< Checks:
!<   1. the distances of the three passes equal each other to 2 ulps at every stage, the count of any-bit differences
!<      printed: a rebuild changes no closest facet, but where the closest feature is a vertex or edge shared by facets
!<      their computed distances differ in the last bit and the box pruning of another tree may keep another of them
!<      (measured: 9 values of 1 ulp at one stage of the 720-degree twist, far points);
!<   2. the default pass costs at most 1.05 times the cheaper of never and always, or it rebuilt exactly as one of them
!<      (the same work: the totals then differ by timing noise only);
!<   3. G1: one update_vertices costs less than adopt_facets of the same facets (which analyzes), on both bodies.
!< The table (every NS/5 stages): SAH cost ratio of the refitted tree, query time refitted and after a rebuild.
program fossil_val_refit_quality

use fossil,              only : surface_stl_object, STATUS_OK
use fossil_facet_object, only : facet_object
use fossil_vertex_pool_object, only : vertex_pool_object
use fossil_surface_stl_object, only : DEFAULT_REBUILD_RATIO
use iso_fortran_env,     only : int64
use penf,                only : I4P, R8P
use vecfor,              only : vector_R8P

implicit none

integer(I4P), parameter :: NS = 30, NQ = 20 !< Stages, query points per axis.
real(R8P),    parameter :: SWEEP(3) = [1.1_R8P, 1.5_R8P, 2._R8P] !< Other ratios tried on the harsh case (the default: 1.2).
logical                 :: ok(3)

print '(A,F6.2)', 'default rebuild_ratio: ', DEFAULT_REBUILD_RATIO
ok(1) = run_case('src/tests/bunny.stl', 1_I4P, 'bunny stretched to aspect 4')
ok(2) = run_case('src/tests/dragon-fine.stl', 2_I4P, 'dragon-fine twisted by 90 degrees')
ok(3) = run_case('src/tests/dragon-fine.stl', 3_I4P, 'dragon-fine twisted by 720 degrees')
print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1
contains
   function run_case(file, kind, label) result(pass)
   !< The three passes of one deformation, the table, checks 1-3.
   character(*), intent(in)          :: file
   integer(I4P), intent(in)          :: kind
   character(*), intent(in)          :: label
   logical                           :: pass
   type(surface_stl_object)          :: s, r
   type(vertex_pool_object), pointer :: pool
   type(facet_object), allocatable   :: f(:)
   type(vector_R8P), allocatable     :: pts(:)
   type(vector_R8P)                  :: c
   real(R8P), allocatable            :: x0(:,:), pos(:,:), d(:,:,:)
   real(R8P)                         :: lo(3), hi(3), total(3), tq_refit, tq_rebuilt, ratio, t_update, t_adopt
   integer(I4P)                      :: npass, stage, i, j, k, st, nrebuild(3), mism, nexact
   logical                           :: worth
   real(R8P), parameter              :: RATIOS(3) = [huge(1._R8P), 1._R8P, -1._R8P]
   character(8), parameter           :: NAMES(3) = [character(8) :: 'never', 'always', 'default']

   call s%load_from_file(file_name=file, guess_format=.true.)
   pool => s%get_vertex_pool()
   allocate(x0(3, pool%vertex_count()), pos(3, pool%vertex_count()))
   do i = 1, pool%vertex_count()
      c = pool%coord(i) ; x0(:, i) = [c%x, c%y, c%z]
   enddo
   lo = minval(x0, 2) ; hi = maxval(x0, 2)
   allocate(pts(NQ ** 3), d(NQ ** 3, 0:NS, 3))
   do k = 1, NQ
      do j = 1, NQ
         do i = 1, NQ
            pts(i + NQ * (j - 1 + NQ * (k - 1)))%x = lo(1) - 0.5_R8P * (hi(1) - lo(1)) + 4._R8P * (hi(1) - lo(1)) * (i - 1) / NQ
            pts(i + NQ * (j - 1 + NQ * (k - 1)))%y = lo(2) - 0.5_R8P * (hi(2) - lo(2)) + 2._R8P * (hi(2) - lo(2)) * (j - 1) / NQ
            pts(i + NQ * (j - 1 + NQ * (k - 1)))%z = lo(3) - 0.5_R8P * (hi(3) - lo(3)) + 2._R8P * (hi(3) - lo(3)) * (k - 1) / NQ
         enddo
      enddo
   enddo
   print '(A)', ''
   print '(A,A,A,I0,A)', 'case: ', label, ' (', s%get_facets_number(), ' facets)'
   print '(A)', '  stage  cost ratio (refit)  query refit [s]  query rebuilt [s]'
   total = 0._R8P ; nrebuild = 0
   do npass = 1, 3
      call s%load_from_file(file_name=file, guess_format=.true.)
      do stage = 0, NS
         call deform(kind, real(stage, R8P) / NS, lo, hi, x0, pos)
         total(npass) = total(npass) - clock()
         if (RATIOS(npass) > 0._R8P) then
            call s%update_vertices(pos, status=st, rebuild_ratio=RATIOS(npass))
         else
            call s%update_vertices(pos, status=st)
         endif
         if (s%get_tree_cost_ratio() == 1._R8P .and. stage > 0) nrebuild(npass) = nrebuild(npass) + 1
         call s%distance_many(pts, d(:, stage, npass), is_signed=.true., is_square_root=.true.)
         total(npass) = total(npass) + clock()
         if (npass == 1 .and. mod(stage, NS / 5) == 0) then
            ratio = s%get_tree_cost_ratio()
            tq_refit = best_query(s, pts)
            call copy_facets(s, f)
            call r%adopt_facets(facets=f)
            tq_rebuilt = best_query(r, pts)
            print '(I7,F20.3,2F18.4)', stage, ratio, tq_refit, tq_rebuilt
         endif
      enddo
   enddo
   nexact = count(d(:, :, 2) /= d(:, :, 1)) + count(d(:, :, 3) /= d(:, :, 1))
   mism = count(abs(d(:, :, 2) - d(:, :, 1)) > 2._R8P * spacing(abs(d(:, :, 1)))) + &
          count(abs(d(:, :, 3) - d(:, :, 1)) > 2._R8P * spacing(abs(d(:, :, 1))))
   ! worth: the default pass costs at most 1.05 the cheaper extreme, or it did the same work as one (equal rebuilds)
   worth = total(3) <= 1.05_R8P * min(total(1), total(2)) .or. nrebuild(3) == nrebuild(1) .or. nrebuild(3) == nrebuild(2)
   do npass = 1, 3
      print '(A,A8,A,F9.4,A,I0)', '  pass ', NAMES(npass), ': total ', total(npass), ' s, rebuilds ', nrebuild(npass)
   enddo
   if (kind == 3) then ! how the default was chosen: the same stages at other ratios (no check)
      do i = 1, size(SWEEP)
         call s%load_from_file(file_name=file, guess_format=.true.)
         ratio = 0._R8P ; k = 0
         do stage = 0, NS
            call deform(kind, real(stage, R8P) / NS, lo, hi, x0, pos)
            ratio = ratio - clock()
            call s%update_vertices(pos, rebuild_ratio=SWEEP(i))
            if (s%get_tree_cost_ratio() == 1._R8P .and. stage > 0) k = k + 1
            call s%distance_many(pts, d(:, stage, 2), is_signed=.true., is_square_root=.true.)
            ratio = ratio + clock()
         enddo
         print '(A,F5.2,A,F9.4,A,I0)', '  sweep rebuild_ratio ', SWEEP(i), ': total ', ratio, ' s, rebuilds ', k
      enddo
   endif
   ! G1: one update against one build from scratch, on the final shape
   call s%load_from_file(file_name=file, guess_format=.true.)
   call deform(kind, 1._R8P, lo, hi, x0, pos)
   t_update = huge(1._R8P) ; t_adopt = huge(1._R8P)
   do i = 1, 5
      ratio = -clock() ; call s%update_vertices(pos, rebuild_ratio=huge(1._R8P)) ; ratio = ratio + clock()
      t_update = min(t_update, ratio)
      call copy_facets(s, f)
      ratio = -clock() ; call r%adopt_facets(facets=f) ; ratio = ratio + clock()
      t_adopt = min(t_adopt, ratio)
   enddo
   print '(A,F9.5,A,F9.5,A,F7.2,A)', '  G1: update_vertices ', t_update, ' s, adopt_facets ', t_adopt, ' s (', &
         t_adopt / t_update, 'x)'
   pass = mism == 0 .and. worth .and. t_update < t_adopt
   print '(A,I0,A,I0,A,L1,A,L1,A,L1)', '  distances differing between passes: ', nexact, ' by any bit, ', mism, &
         ' by more than 2 ulps; trigger worth it ', worth, '; G1 ', t_update < t_adopt, ': ', pass
   endfunction run_case

   subroutine deform(kind, s, lo, hi, x0, pos)
   !< The deformation at s in [0, 1] of the input vertices x0 (box lo, hi).
   integer(I4P), intent(in)  :: kind
   real(R8P),    intent(in)  :: s, lo(3), hi(3), x0(:,:)
   real(R8P),    intent(out) :: pos(:,:)
   real(R8P)                 :: c(3), t, a, ca, sa
   integer(I4P)              :: i, ax, b1, b2

   c = 0.5_R8P * (lo + hi)
   select case (kind)
   case (1)
      do i = 1, size(x0, 2)
         pos(:, i) = x0(:, i) ; pos(1, i) = c(1) + (1._R8P + 3._R8P * s) * (x0(1, i) - c(1))
      enddo
   case (2, 3)
      ax = maxloc(hi - lo, 1) ; b1 = mod(ax, 3) + 1 ; b2 = mod(ax + 1, 3) + 1
      do i = 1, size(x0, 2)
         t = (x0(ax, i) - lo(ax)) / (hi(ax) - lo(ax))
         a = merge(0.5_R8P, 4._R8P, kind == 2) * acos(-1._R8P) * s * t ; ca = cos(a) ; sa = sin(a)
         pos(:, i) = x0(:, i)
         pos(b1, i) = c(b1) + ca * (x0(b1, i) - c(b1)) - sa * (x0(b2, i) - c(b2))
         pos(b2, i) = c(b2) + sa * (x0(b1, i) - c(b1)) + ca * (x0(b2, i) - c(b2))
      enddo
   endselect
   endsubroutine deform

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

   function best_query(s, pts) result(t)
   !< Best of 3 of one distance_many over pts.
   type(surface_stl_object), intent(in) :: s
   type(vector_R8P),         intent(in) :: pts(:)
   real(R8P)                            :: t, t0, d(size(pts))
   integer(I4P)                         :: i

   t = huge(1._R8P)
   do i = 1, 3
      t0 = clock() ; call s%distance_many(pts, d, is_signed=.true., is_square_root=.true.) ; t = min(t, clock() - t0)
   enddo
   endfunction best_query

   function clock() result(t)
   !< Wall clock [s].
   real(R8P)      :: t
   integer(int64) :: c, r

   call system_clock(c, r) ; t = real(c, R8P) / real(r, R8P)
   endfunction clock
endprogram fossil_val_refit_quality
