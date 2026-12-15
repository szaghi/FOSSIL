!< VALIDATION (WP1 step 01 follow-up): the visibility of `probe_many` / `image_points` (the shared any-hit kernels of
!< `fossil_segment_visibility`) equals the issue #37 definition it replaced, on many meshes, run by
!< scripts/run_validation.sh at -O2.
program fossil_val_probe_visibility
!< VALIDATION (WP1 step 01 follow-up): the visibility of `probe_many` / `image_points` (the shared any-hit kernels of
!< `fossil_segment_visibility`) equals the issue #37 definition it replaced, on many meshes.
!<
!< 3-D (kernel `bvh_segment_blocked_oac`): the reference is the former host path `segment_clear`, rewritten here: a
!< ray from the foot point a along (b - a) / |b - a| (`intersect_ray_all`), blocked by a hit at tol < t <= |b - a|,
!< tol = 1e-9 of the box diagonal; clear when |b - a| <= tol. Meshes: bunny, dragon-fine, dragon (open), cube-01,
!< cube-05, naca0012-binary, cube_disconnect, a thin plate (cube-01 flattened to 1e-3 of its height) and a narrow
!< gap (two cube-01 copies 1e-3 of their width apart).
!< 2-D (kernel `curve_segment_blocked_oac`): the reference is brute force over every segment, the closed segment a-b
!< meets no segment but those at the foot (the closest segment, or the two at the closest vertex), exact
!< `segments_intersect_2d` (the former box-filtered `path_clear` tested a subset holding every meeting segment).
!< Curves: an ellipse with a square hole and a square island, a NACA 0012 (closed trailing edge, 240 vertices), two
!< thin plates 1e-3 apart.
!< Per mesh NP points (fixed Park-Miller seed) in the box enlarged by 10 % of its diagonal, every fifth with one
!< coordinate (every tenth with two) rounded to a coarse grid (points on facet planes and lines of the axis-aligned
!< bodies); per point 4 probes (sqrt(2) dx, -dx with dx = 0.02 diagonal, uniform lengths in +-0.4 and +-1.2 diagonal:
!< the long inward ones cross the far side of a convex body) and the image point. Passes iff every mismatch count is 0
!< and each mesh has blocked and visible probes.
!< Arbitrary segments (#127, `segments_visible`): per mesh the clouds of NC feet (the grid nodes of spacing
!< h = diagonal / 64 within 5h of each foot, foot -> node, default tolerance; curves: the foot's segment or vertex
!< excluded) and NP random point pairs (tolerance 0; curves: no exclusion), against the same references; each mesh
!< must have blocked and visible segments; the host time of the batch is printed.
use fossil,                only : surface_stl_object, facet_object, curve_object
use fossil_box_predicates, only : segments_intersect_2d
use fossil_ray_query,      only : ray_hit_t
use penf,                  only : I4P, I8P, R8P
use vecfor,                only : vector_R8P

implicit none

integer(I4P), parameter         :: NP = 20000_I4P !< Points per mesh.
integer(I4P), parameter         :: M = 4_I4P      !< Probes per point.
integer(I4P), parameter         :: NC = 300_I4P   !< Feet whose clouds are tested (#127).
character(len=*), parameter     :: FILES(7) = [character(len=32) :: 'src/tests/bunny.stl', 'src/tests/dragon-fine.stl', &
                                               'src/tests/dragon.stl', 'src/tests/cube-01.stl', 'src/tests/cube-05.stl', &
                                               'src/tests/naca0012-binary.stl', 'src/tests/cube_disconnect.stl']
type(surface_stl_object)        :: s
type(facet_object), allocatable :: f(:)
type(facet_object), pointer     :: fp
type(vector_R8P)                :: bmn, bmx
real(R8P), allocatable          :: u(:), v(:)
integer(I4P), allocatable       :: nxt(:)
real(R8P)                       :: zmin, xmax, w, x, yt
integer(I4P)                    :: i, k, nf, total, mism
integer(I8P)                    :: seed
logical                         :: ok

ok = .true. ; total = 0_I4P ; mism = 0_I4P
seed = 20261115_I8P

do i = 1, size(FILES)
   call s%destroy
   call s%load_from_file(file_name=trim(FILES(i)), guess_format=.true.)
   call check_surface(trim(FILES(i)(11:)))
enddo

! thin plate: cube-01 flattened to 1e-3 of its height
call s%destroy
call s%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
bmn = s%get_bmin() ; zmin = bmn%z ; bmx = s%get_bmax()
nf = s%get_facets_number()
allocate(f(nf))
do i = 1, nf
   fp => s%facet_at(i)
   f(i) = fp ; f(i)%vertex_id = 0_I4P
   do k = 1, 3
      f(i)%vertex(k)%z = zmin + 1.e-3_R8P * (f(i)%vertex(k)%z - zmin)
   enddo
   call f(i)%compute_metrix
enddo
call s%destroy
call s%adopt_facets(facets=f)
call check_surface('thin plate (cube-01, 1e-3 thick)')

! narrow gap: two cube-01 copies 1e-3 of their width apart along x
call s%destroy
call s%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
bmn = s%get_bmin() ; bmx = s%get_bmax() ; xmax = bmx%x - bmn%x
allocate(f(2 * nf))
do i = 1, nf
   fp => s%facet_at(i)
   f(i) = fp ; f(i)%vertex_id = 0_I4P
   f(nf + i) = fp ; f(nf + i)%vertex_id = 0_I4P
   do k = 1, 3
      f(nf + i)%vertex(k)%x = f(nf + i)%vertex(k)%x + 1.001_R8P * xmax
   enddo
   call f(nf + i)%compute_metrix
enddo
call s%destroy
call s%adopt_facets(facets=f)
call check_surface('narrow gap (two cube-01, 1e-3 apart)')

! 2-D: ellipse (160 segments, CCW) + square hole (CW) + square island (CCW)
allocate(u(168), v(168), nxt(168))
do i = 1, 160
   u(i) = 0.6_R8P * cos(2._R8P * acos(-1._R8P) * (i - 1) / 160) ; v(i) = 0.35_R8P * sin(2._R8P * acos(-1._R8P) * (i - 1) / 160)
enddo
u(161:164) = [-0.2_R8P, -0.2_R8P, 0.2_R8P, 0.2_R8P] ; v(161:164) = [-0.1_R8P, 0.1_R8P, 0.1_R8P, -0.1_R8P]
u(165:168) = [0.8_R8P, 1.0_R8P, 1.0_R8P, 0.8_R8P] ; v(165:168) = [-0.1_R8P, -0.1_R8P, 0.1_R8P, 0.1_R8P]
call set_next([160_I4P, 4_I4P, 4_I4P])
call check_curve('ellipse + hole + island', [160_I4P, 4_I4P, 4_I4P])

! 2-D: NACA 0012, closed trailing edge, 240 vertices CCW (upper surface first, from the trailing edge)
deallocate(u, v, nxt) ; allocate(u(240), v(240), nxt(240))
do i = 1, 240
   w = 2._R8P * acos(-1._R8P) * (i - 1) / 240
   x = 0.5_R8P * (1._R8P + cos(w))
   yt = 0.6_R8P * (0.2969_R8P * sqrt(x) - 0.1260_R8P * x - 0.3516_R8P * x**2 + 0.2843_R8P * x**3 - 0.1036_R8P * x**4)
   u(i) = x ; v(i) = sign(1._R8P, sin(w)) * yt
   if (i == 1 .or. i == 121) v(i) = 0._R8P
enddo
call set_next([240_I4P])
call check_curve('NACA 0012', [240_I4P])

! 2-D: two thin plates [0,1] x [0,0.002] and [0,1] x [0.003,0.005] (CCW)
deallocate(u, v, nxt) ; allocate(u(8), v(8), nxt(8))
u = [0._R8P, 1._R8P, 1._R8P, 0._R8P, 0._R8P, 1._R8P, 1._R8P, 0._R8P]
v = [0._R8P, 0._R8P, 0.002_R8P, 0.002_R8P, 0.003_R8P, 0.003_R8P, 0.005_R8P, 0.005_R8P]
call set_next([4_I4P, 4_I4P])
call check_curve('two thin plates 1e-3 apart', [4_I4P, 4_I4P])

print '(A,I0,A,I0)', 'all meshes: probes, images and segments ', total, ', visibility mismatches ', mism
print '(A,L1)', 'Are all tests passed? ', ok
if (.not. ok) error stop 1

contains
   subroutine check_surface(name)
   !< NP points around s: probe/image visibility of the library against the ray-query reference.
   character(len=*), intent(in) :: name !< Mesh label.
   type(vector_R8P), allocatable :: p(:) !< Points.
   real(R8P), allocatable :: lengths(:,:), pp(:,:,:), ft(:,:), img(:,:), fi(:,:) !< Work.
   logical, allocatable   :: vis(:,:), ivis(:) !< Visibility.
   real(R8P)              :: lo(3), hi(3), diag, dx, tol !< Box, scales.
   integer(I4P)           :: i, k, nref, nb, nprobe !< Counters.

   allocate(p(NP), lengths(M, NP), pp(3, M, NP), ft(3, NP), img(3, NP), fi(3, NP), vis(M, NP), ivis(NP))
   bmn = s%get_bmin() ; bmx = s%get_bmax()
   lo = [bmn%x, bmn%y, bmn%z] ; hi = [bmx%x, bmx%y, bmx%z]
   diag = norm2(hi - lo) ; dx = 0.02_R8P * diag ; tol = 1.e-9_R8P * diag
   lo = lo - 0.1_R8P * diag ; hi = hi + 0.1_R8P * diag
   do i = 1, NP
      p(i) = vector_R8P(lo(1) + rnd() * (hi(1) - lo(1)), lo(2) + rnd() * (hi(2) - lo(2)), lo(3) + rnd() * (hi(3) - lo(3)))
      if (mod(i, 5_I4P) == 0_I4P) p(i)%y = grid(p(i)%y, lo(2), hi(2))
      if (mod(i, 10_I4P) == 0_I4P) p(i)%z = grid(p(i)%z, lo(3), hi(3))
      lengths(1:2, i) = [sqrt(2._R8P) * dx, -dx]
      lengths(3, i) = (rnd() - 0.5_R8P) * 0.8_R8P * diag
      lengths(4, i) = (rnd() - 0.5_R8P) * 2.4_R8P * diag
   enddo
   call s%probe_many(points=p, lengths=lengths, probe_points=pp, visible=vis, foot_points=ft)
   call s%image_points(points=p, images=img, visible=ivis, foot_points=fi)
   nref = 0_I4P ; nb = count(.not. vis) + count(.not. ivis) ; nprobe = (M + 1_I4P) * NP
   do i = 1, NP
      do k = 1, M
         if (vis(k, i) .neqv. ray_visible(ft(:, i), pp(:, k, i), tol)) nref = nref + 1_I4P
      enddo
      if (ivis(i) .neqv. ray_visible(fi(:, i), img(:, i), tol)) nref = nref + 1_I4P
   enddo
   call report(name, s%get_facets_number(), nprobe, nb, nref)
   call segments_surface(name, ft, lo, hi, diag)
   endsubroutine check_surface

   subroutine segments_surface(name, ft, lo, hi, diag)
   !< Arbitrary segments against the ray-query reference: clouds of NC feet (default tolerance) and NP random pairs
   !< (tolerance 0).
   character(len=*), intent(in) :: name           !< Mesh label.
   real(R8P),        intent(in) :: ft(:,:)        !< Foot points [3, NP].
   real(R8P),        intent(in) :: lo(3), hi(3), diag !< Grown box, diagonal.
   real(R8P), allocatable       :: a(:,:), b(:,:) !< Segments.
   logical, allocatable         :: vis(:)         !< Visibility.
   real(R8P)                    :: h, x(3), t0, t1, tol !< Work.
   integer(I4P)                 :: i, j, k, l, n, ncl, nref, nb, np2 !< Counters.
   integer(I8P)                 :: c0, c1, cr     !< Clock.

   h = diag / 64._R8P ; tol = 1.e-9_R8P * diag
   allocate(a(3, NC * 1000), b(3, NC * 1000))
   n = 0
   do i = 1, NC
      do l = -5, 5 ; do k = -5, 5 ; do j = -5, 5
         x = h * [real(nint(ft(1, i) / h) + j, R8P), real(nint(ft(2, i) / h) + k, R8P), real(nint(ft(3, i) / h) + l, R8P)]
         if (norm2(x - ft(:, i)) > 5._R8P * h .or. n >= size(a, 2)) cycle
         n = n + 1 ; a(:, n) = ft(:, i) ; b(:, n) = x
      enddo ; enddo ; enddo
   enddo
   ncl = n
   allocate(vis(ncl))
   call system_clock(c0, cr) ; call s%segments_visible(a(:, 1:ncl), b(:, 1:ncl), vis) ; call system_clock(c1)
   t0 = real(c1 - c0, R8P) / real(cr, R8P)
   nref = 0 ; nb = count(.not. vis)
   do i = 1, ncl
      if (vis(i) .neqv. ray_visible(a(:, i), b(:, i), tol)) nref = nref + 1_I4P
   enddo
   call report_segments(name // ' clouds', ncl, nb, nref, t0)
   np2 = NP
   deallocate(a, b, vis) ; allocate(a(3, np2), b(3, np2), vis(np2))
   do i = 1, np2
      a(:, i) = [lo(1) + rnd() * (hi(1) - lo(1)), lo(2) + rnd() * (hi(2) - lo(2)), lo(3) + rnd() * (hi(3) - lo(3))]
      b(:, i) = [lo(1) + rnd() * (hi(1) - lo(1)), lo(2) + rnd() * (hi(2) - lo(2)), lo(3) + rnd() * (hi(3) - lo(3))]
   enddo
   call system_clock(c0, cr) ; call s%segments_visible(a, b, vis, tolerance=0._R8P) ; call system_clock(c1)
   t1 = real(c1 - c0, R8P) / real(cr, R8P)
   nref = 0 ; nb = count(.not. vis)
   do i = 1, np2
      if (vis(i) .neqv. ray_visible(a(:, i), b(:, i), 0._R8P)) nref = nref + 1_I4P
   enddo
   call report_segments(name // ' random pairs', np2, nb, nref, t1)
   endsubroutine segments_surface

   subroutine report_segments(name, n, nb, nref, t)
   !< One line per segment batch; updates the totals and the pass flag.
   character(len=*), intent(in) :: name !< Label.
   integer(I4P),     intent(in) :: n, nb, nref !< Segments, blocked, mismatches.
   real(R8P),        intent(in) :: t    !< Host time of the call [s].

   print '(A,A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2,A)', name, ': segments ', n, ', blocked ', nb, ', visibility mismatches ', &
         nref, ', host time ', t, ' s (', t * 1.e6_R8P / real(max(n, 1_I4P), R8P), ' s per 10^6)'
   total = total + n ; mism = mism + nref
   ok = ok .and. nref == 0_I4P .and. nb > 0_I4P .and. nb < n
   endsubroutine report_segments

   function ray_visible(a, b, tol) result(clear)
   !< The former `segment_clear`: no hit of the ray from a along (b - a) / |b - a| at tol < t <= |b - a|.
   real(R8P), intent(in)        :: a(3), b(3) !< Foot point, probe.
   real(R8P), intent(in)        :: tol        !< Hits at t <= tol (the facets at a) ignored.
   logical                      :: clear      !< Result.
   type(ray_hit_t), allocatable :: hits(:)    !< Ray hits.
   type(vector_R8P)             :: va, vb, d, dir !< Work.
   real(R8P)                    :: len        !< Segment length.
   integer(I4P)                 :: h          !< Counter.

   clear = .true.
   va = vector_R8P(a(1), a(2), a(3)) ; vb = vector_R8P(b(1), b(2), b(3))
   d = vb - va
   len = sqrt(d%x * d%x + d%y * d%y + d%z * d%z)
   if (len <= tol) return
   dir = d / len
   call s%intersect_ray_all(ray_origin=va, ray_direction=dir, hits=hits)
   do h = 1, size(hits)
      if (hits(h)%t > tol .and. hits(h)%t <= len) then
         clear = .false.
         return
      endif
   enddo
   endfunction ray_visible

   subroutine set_next(sizes)
   !< nxt(j): the vertex after j in its closed loop.
   integer(I4P), intent(in) :: sizes(:) !< Loop sizes.
   integer(I4P)             :: l, j, j0 !< Counters.

   j0 = 0_I4P
   do l = 1, size(sizes)
      do j = j0 + 1, j0 + sizes(l)
         nxt(j) = j + 1_I4P
      enddo
      nxt(j0 + sizes(l)) = j0 + 1_I4P
      j0 = j0 + sizes(l)
   enddo
   endsubroutine set_next

   subroutine check_curve(name, sizes)
   !< NP points around the curve (u, v): probe/image visibility of the library against brute force.
   character(len=*), intent(in) :: name     !< Curve label.
   integer(I4P),     intent(in) :: sizes(:) !< Loop sizes.
   type(curve_object)     :: c              !< Curve.
   real(R8P), allocatable :: p(:,:), lengths(:,:), pp(:,:,:), ft(:,:), img(:,:), fi(:,:), d(:) !< Work.
   integer(I4P), allocatable :: sg(:), vx(:) !< Closest segments and vertices.
   logical, allocatable   :: vis(:,:), ivis(:) !< Visibility.
   real(R8P)              :: lo(2), hi(2), diag, dx !< Box, scales.
   integer(I4P)           :: i, k, nref, nb, nprobe !< Counters.

   call c%adopt_loops(u=u, v=v, loop_sizes=sizes)
   allocate(p(2, NP), lengths(M, NP), pp(2, M, NP), ft(2, NP), img(2, NP), fi(2, NP), d(NP), sg(NP), vx(NP), &
            vis(M, NP), ivis(NP))
   lo = [minval(u), minval(v)] ; hi = [maxval(u), maxval(v)]
   diag = norm2(hi - lo) ; dx = 0.02_R8P * diag
   lo = lo - 0.1_R8P * diag ; hi = hi + 0.1_R8P * diag
   do i = 1, NP
      p(:, i) = [lo(1) + rnd() * (hi(1) - lo(1)), lo(2) + rnd() * (hi(2) - lo(2))]
      if (mod(i, 5_I4P) == 0_I4P) p(2, i) = grid(p(2, i), lo(2), hi(2))
      if (mod(i, 10_I4P) == 0_I4P) p(1, i) = grid(p(1, i), lo(1), hi(1))
      lengths(1:2, i) = [sqrt(2._R8P) * dx, -dx]
      lengths(3, i) = (rnd() - 0.5_R8P) * 0.8_R8P * diag
      lengths(4, i) = (rnd() - 0.5_R8P) * 2.4_R8P * diag
   enddo
   call c%probe_many(points=p, lengths=lengths, probe_points=pp, visible=vis, foot_points=ft)
   call c%image_points(points=p, images=img, visible=ivis, foot_points=fi)
   call c%query_many(points=p, distances=d, segments=sg, vertices=vx)
   nref = 0_I4P ; nb = count(.not. vis) + count(.not. ivis) ; nprobe = (M + 1_I4P) * NP
   do i = 1, NP
      do k = 1, M
         if (vis(k, i) .neqv. brute_visible(ft(:, i), pp(:, k, i), sg(i), vx(i))) nref = nref + 1_I4P
      enddo
      if (ivis(i) .neqv. brute_visible(fi(:, i), img(:, i), sg(i), vx(i))) nref = nref + 1_I4P
   enddo
   call report(name, size(u, kind=I4P), nprobe, nb, nref)
   call segments_curve(c, name, ft, sg, vx, lo, hi, diag)
   endsubroutine check_curve

   subroutine segments_curve(c, name, ft, sg, vx, lo, hi, diag)
   !< Arbitrary segments against brute force: clouds of NC feet (the foot's segment or vertex excluded) and NP random
   !< pairs (no exclusion).
   type(curve_object), intent(in) :: c            !< Curve.
   character(len=*),   intent(in) :: name         !< Label.
   real(R8P),          intent(in) :: ft(:,:)      !< Foot points [2, NP].
   integer(I4P),       intent(in) :: sg(:), vx(:) !< Foot segments and vertices.
   real(R8P),          intent(in) :: lo(2), hi(2), diag !< Grown box, diagonal.
   real(R8P), allocatable         :: a(:,:), b(:,:) !< Segments.
   integer(I4P), allocatable      :: es(:), ev(:) !< Exclusions.
   logical, allocatable           :: vis(:)       !< Visibility.
   real(R8P)                      :: h, x(2), t0, t1 !< Work.
   integer(I4P)                   :: i, j, k, n, nref, nb, np2 !< Counters.
   integer(I8P)                   :: c0, c1, cr   !< Clock.

   h = diag / 64._R8P
   allocate(a(2, NC * 100), b(2, NC * 100), es(NC * 100), ev(NC * 100))
   n = 0
   do i = 1, NC
      do k = -5, 5 ; do j = -5, 5
         x = h * [real(nint(ft(1, i) / h) + j, R8P), real(nint(ft(2, i) / h) + k, R8P)]
         if (norm2(x - ft(:, i)) > 5._R8P * h .or. n >= size(a, 2)) cycle
         n = n + 1 ; a(:, n) = ft(:, i) ; b(:, n) = x ; es(n) = sg(i) ; ev(n) = vx(i)
      enddo ; enddo
   enddo
   allocate(vis(n))
   call system_clock(c0, cr)
   call c%segments_visible(a(:, 1:n), b(:, 1:n), vis, segments=es(1:n), vertices=ev(1:n))
   call system_clock(c1) ; t0 = real(c1 - c0, R8P) / real(cr, R8P)
   nref = 0 ; nb = count(.not. vis)
   do i = 1, n
      if (vis(i) .neqv. brute_visible(a(:, i), b(:, i), es(i), ev(i))) nref = nref + 1_I4P
   enddo
   call report_segments(name // ' clouds', n, nb, nref, t0)
   np2 = NP
   deallocate(a, b, vis) ; allocate(a(2, np2), b(2, np2), vis(np2))
   do i = 1, np2
      a(:, i) = [lo(1) + rnd() * (hi(1) - lo(1)), lo(2) + rnd() * (hi(2) - lo(2))]
      b(:, i) = [lo(1) + rnd() * (hi(1) - lo(1)), lo(2) + rnd() * (hi(2) - lo(2))]
   enddo
   call system_clock(c0, cr) ; call c%segments_visible(a, b, vis) ; call system_clock(c1)
   t1 = real(c1 - c0, R8P) / real(cr, R8P)
   nref = 0 ; nb = count(.not. vis)
   do i = 1, np2
      if (vis(i) .neqv. brute_visible(a(:, i), b(:, i), 0_I4P, 0_I4P)) nref = nref + 1_I4P
   enddo
   call report_segments(name // ' random pairs', np2, nb, nref, t1)
   endsubroutine segments_curve

   function brute_visible(a, b, s0, v0) result(clear)
   !< The issue #37 definition by brute force: the closed segment a-b meets no curve segment but those at the foot (the
   !< closest segment s0 when v0 = 0, else the two at the closest vertex v0).
   real(R8P),    intent(in) :: a(2), b(2) !< Foot point, probe.
   integer(I4P), intent(in) :: s0, v0     !< Closest segment and vertex.
   logical                  :: clear      !< Result.
   integer(I4P)             :: j          !< Counter.

   clear = .true.
   do j = 1, size(u, kind=I4P)
      if (v0 == 0_I4P .and. j == s0) cycle
      if (v0 > 0_I4P .and. (j == v0 .or. nxt(j) == v0)) cycle
      if (segments_intersect_2d(a(1), a(2), b(1), b(2), u(j), v(j), u(nxt(j)), v(nxt(j)))) then
         clear = .false.
         return
      endif
   enddo
   endfunction brute_visible

   subroutine report(name, nel, nprobe, nb, nref)
   !< One line per mesh; updates the totals and the pass flag.
   character(len=*), intent(in) :: name   !< Mesh label.
   integer(I4P),     intent(in) :: nel    !< Facets or segments.
   integer(I4P),     intent(in) :: nprobe !< Probes + images.
   integer(I4P),     intent(in) :: nb     !< Blocked.
   integer(I4P),     intent(in) :: nref   !< Mismatches.

   print '(A,A,I0,A,I0,A,I0,A,I0)', name, ': elements ', nel, ', probes and images ', nprobe, ', blocked ', nb, &
         ', visibility mismatches ', nref
   total = total + nprobe ; mism = mism + nref
   ok = ok .and. nref == 0_I4P .and. nb > 0_I4P .and. nb < nprobe
   endsubroutine report

   pure function grid(y, lo, hi) result(g)
   !< y rounded to a multiple of the power of 2 just below (hi - lo) / 16: on the facet planes and lines of bodies with
   !< dyadic coordinates (the cubes, the thin plates).
   real(R8P), intent(in) :: y, lo, hi !< Value, range.
   real(R8P)             :: g         !< Rounded value.
   real(R8P)             :: h         !< Grid step (a power of 2).

   h = 2._R8P**floor(log((hi - lo) / 16._R8P) / log(2._R8P))
   g = real(nint(y / h, I8P), R8P) * h
   endfunction grid

   function rnd() result(r)
   !< Deterministic uniform in (0, 1) (Park-Miller, the generator of `fossil_test_cut_links_3d`).
   real(R8P) :: r !< Value.

   seed = mod(seed * 48271_I8P, 2147483647_I8P)
   r = real(seed, R8P) / 2147483647._R8P
   endfunction rnd
endprogram fossil_val_probe_visibility
