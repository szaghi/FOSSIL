!< FOSSIL, the rim of an open surface during the isotropic remeshing (issue #129).

module fossil_remesh_rim
!< FOSSIL, the rim of an open surface during the isotropic remeshing (issue #129).
!<
!< The default path of `isotropic_remesh` pulled the boundary of an open surface inwards: the relaxation moved a rim vertex
!< towards the centroid of its facets, which lie on one side only, and the collapse merged a rim vertex and an interior one
!< at their midpoint. The error bound did not see it: it measures the new facets against the input, never the input
!< against the result. Here the rim vertices move along the input rim only:
!< - The input rim is cut into runs between fixed vertices: those where the number of boundary edges is not 2, those on a
!<   non-manifold edge, those the caller locks (patch boundaries), the corners, and one vertex of a loop without any.
!< - Corner: the rim turns there by more than 30 degrees and the vertex stands off the chord between the points half a
!<   target length before and after it by more than the tolerance (a jag smaller than that is noise, not a corner).
!< - Every other rim vertex slides: it knows its run, its arc length on it and its two neighbours along it.
!< - A rim edge splits at the point of the input rim halfway between its ends, collapses to it (or to an end), and the
!<   relaxation moves a sliding vertex halfway between its neighbours. A change is refused when an input rim vertex
!<   between two new neighbours is farther than the tolerance from the segment joining them: the rim does not retreat.
!<
!< Plain mesh arrays only: the mesh itself is changed by `fossil_remesh`.

use fossil_feature_edges, only : FEATURE_EDGE_BOUNDARY, FEATURE_EDGE_DEFAULT_ANGLE, feature_cos, find_feature_edges
use penf,                 only : I4P, R8P

implicit none
private
public :: rim_t
public :: distance_to_segment
public :: rim_build, rim_grow, rim_is_fixed, rim_merge_apply, rim_merge_plan, rim_relax_plan, rim_split_apply, rim_split_plan

type :: rim_t
   !< The input rim (runs of points) and the state of the rim vertices of the mesh.
   logical                   :: active=.false. !< The input has a boundary.
   real(R8P)                 :: tolerance=0._R8P !< Largest distance of an input rim vertex from the new rim.
   integer(I4P)              :: nr=0_I4P       !< Number of runs.
   integer(I4P), allocatable :: first(:)       !< First point of a run [nr].
   integer(I4P), allocatable :: last(:)        !< Last point of a run [nr].
   integer(I4P), allocatable :: ends(:,:)      !< Fixed vertices at its ends [2, nr].
   integer(I4P), allocatable :: live(:)        !< Sliding vertices on it [nr].
   real(R8P),    allocatable :: p(:,:)         !< Points of the runs [3, np].
   real(R8P),    allocatable :: arc(:)         !< Arc length of a point from the start of its run [np].
   logical,      allocatable :: on(:)          !< The vertex is on the rim.
   integer(I4P), allocatable :: run(:)         !< Run of a sliding vertex, 0 otherwise.
   integer(I4P), allocatable :: prv(:)         !< Its neighbour towards the start of the run.
   integer(I4P), allocatable :: nxt(:)         !< Its neighbour towards the end of the run.
   real(R8P),    allocatable :: s(:)           !< Its arc length.
endtype rim_t

contains
   subroutine rim_build(rim, f_v, vcoord, nv, length, tolerance, locked)
   !< Build the rim of the input mesh; `rim%active` is false, and nothing else is set, when it has no boundary edge.
   type(rim_t),  intent(out)  :: rim         !< Rim.
   integer(I4P), intent(in)   :: f_v(:,:)    !< Facets [3, nf], all live.
   real(R8P),    intent(in)   :: vcoord(:,:) !< Vertices [3, >= nv].
   integer(I4P), intent(in)   :: nv          !< Number of vertices.
   real(R8P),    intent(in)   :: length      !< Target edge length (scale of a corner).
   real(R8P),    intent(in)   :: tolerance   !< Largest distance of an input rim vertex from the new rim.
   logical,      intent(in)   :: locked(:)   !< Vertices the caller keeps in place [>= nv].
   integer(I4P), allocatable  :: e(:,:), kinds(:), corners(:), start(:), poly(:), chain(:) !< Boundary polylines.
   logical,      allocatable  :: fixed(:)    !< Fixed vertices [nv].
   real(R8P),    allocatable  :: arc(:)      !< Arc length along a polyline.
   integer(I4P)               :: np, nseg, ndeg, i, j, k, m, v !< Counters.
   logical                    :: closed      !< The polyline is a loop.

   ! 180 degrees: no edge is sharp and no turn makes a corner, the polylines end where a vertex has not 2 feature edges
   call find_feature_edges(f_v=f_v, vcoord=vcoord(:, 1:nv), angle=180._R8P, corner_angle=180._R8P, &
                           include_boundary=.true., include_nonmanifold=.true., edges=e, kinds=kinds, corners=corners, &
                           polyline_start=start, polyline_vertices=poly, degenerate=ndeg)
   nseg = count(kinds == FEATURE_EDGE_BOUNDARY)
   if (nseg == 0_I4P) return
   rim%active = .true.
   rim%tolerance = tolerance
   allocate(rim%on(nv), source=.false.)
   allocate(rim%run(nv), rim%prv(nv), rim%nxt(nv), source=0_I4P)
   allocate(rim%s(nv), source=0._R8P)
   allocate(rim%first(nseg), rim%last(nseg), rim%live(nseg), source=0_I4P)
   allocate(rim%ends(2, nseg), source=0_I4P)
   allocate(rim%p(3, 2 * nseg), rim%arc(2 * nseg), source=0._R8P) ! a run of n segments has n + 1 <= 2 n points
   fixed = locked(1:nv)
   fixed(corners) = .true.
   do i = 1, size(kinds)
      if (kinds(i) == FEATURE_EDGE_BOUNDARY) then
         rim%on(e(:, i)) = .true.
      else
         fixed(e(:, i)) = .true.
      endif
   enddo

   np = 0_I4P
   do j = 1, size(start) - 1
      chain = poly(start(j):start(j + 1) - 1)
      m = size(chain)
      if (m < 2_I4P) cycle
      closed = chain(1) == chain(m)
      arc = arc_lengths(vcoord(:, chain))
      do i = 1, m - 1
         if (i == 1_I4P .and. .not. closed) cycle
         if (.not. fixed(chain(i))) fixed(chain(i)) = is_corner(vcoord(:, chain), arc, closed, i, length, tolerance)
      enddo
      if (closed) then ! start the loop at a fixed vertex: the first one, or its first vertex, which becomes fixed
         k = 1_I4P
         do i = 1, m - 1
            if (fixed(chain(i))) then
               k = i ; exit
            endif
         enddo
         fixed(chain(k)) = .true.
         chain = [chain(k:m - 1), chain(1:k)]
      endif
      fixed(chain(1)) = .true. ; fixed(chain(m)) = .true.
      k = 1_I4P
      do i = 2, m
         if (.not. fixed(chain(i))) cycle
         if (i > k + 1_I4P .or. is_boundary(chain(k), chain(i))) call add_run(chain(k:i))
         k = i
      enddo
   enddo
   contains
      pure function is_boundary(a, b) result(yes)
      !< Whether the feature edge (a, b) is a boundary edge (a stretch of one edge can be non-manifold).
      integer(I4P), intent(in) :: a, b !< Vertices.
      logical                  :: yes  !< Boundary.
      integer(I4P)             :: lo, hi, l, r, c !< Bisection in the sorted edges.

      yes = .false.
      lo = min(a, b) ; hi = max(a, b) ; l = 1_I4P ; r = size(kinds)
      do while (l <= r)
         c = (l + r) / 2_I4P
         if (e(1, c) == lo .and. e(2, c) == hi) then
            yes = kinds(c) == FEATURE_EDGE_BOUNDARY ; return
         elseif (e(1, c) < lo .or. (e(1, c) == lo .and. e(2, c) < hi)) then
            l = c + 1_I4P
         else
            r = c - 1_I4P
         endif
      enddo
      endfunction is_boundary

      subroutine add_run(c)
      !< Append the run of the vertices c, the first and the last fixed, the others sliding.
      integer(I4P), intent(in) :: c(:) !< Vertices.
      integer(I4P)             :: n, q !< Counters.

      n = size(c)
      rim%nr = rim%nr + 1_I4P
      rim%first(rim%nr) = np + 1_I4P
      rim%last(rim%nr) = np + n
      rim%ends(:, rim%nr) = [c(1), c(n)]
      rim%live(rim%nr) = n - 2_I4P
      rim%p(:, np + 1:np + n) = vcoord(:, c)
      rim%arc(np + 1:np + n) = arc_lengths(vcoord(:, c))
      do q = 2, n - 1
         v = c(q)
         rim%run(v) = rim%nr ; rim%s(v) = rim%arc(np + q)
         rim%prv(v) = c(q - 1) ; rim%nxt(v) = c(q + 1)
      enddo
      np = np + n
      endsubroutine add_run
   endsubroutine rim_build

   subroutine rim_grow(rim, n)
   !< Room for the state of n vertices.
   type(rim_t),  intent(inout) :: rim    !< Rim.
   integer(I4P), intent(in)    :: n      !< Vertices.
   logical,      allocatable   :: on(:)  !< Work.
   integer(I4P), allocatable   :: ids(:) !< Work.
   real(R8P),    allocatable   :: s(:)   !< Work.
   integer(I4P)                :: m, cap !< Old and new size.

   m = size(rim%on)
   if (n <= m) return
   cap = 2_I4P * n
   allocate(on(cap), source=.false.) ; on(1:m) = rim%on ; call move_alloc(from=on, to=rim%on)
   allocate(s(cap), source=0._R8P) ; s(1:m) = rim%s ; call move_alloc(from=s, to=rim%s)
   allocate(ids(cap), source=0_I4P) ; ids(1:m) = rim%run ; call move_alloc(from=ids, to=rim%run)
   allocate(ids(cap), source=0_I4P) ; ids(1:m) = rim%prv ; call move_alloc(from=ids, to=rim%prv)
   allocate(ids(cap), source=0_I4P) ; ids(1:m) = rim%nxt ; call move_alloc(from=ids, to=rim%nxt)
   endsubroutine rim_grow

   pure function rim_is_fixed(rim, v) result(yes)
   !< Whether v is a fixed rim vertex.
   type(rim_t),  intent(in) :: rim !< Rim.
   integer(I4P), intent(in) :: v   !< Vertex.
   logical                  :: yes !< Fixed.

   yes = rim%on(v) .and. rim%run(v) == 0_I4P
   endfunction rim_is_fixed

   pure subroutine rim_split_plan(rim, vcoord, va, vb, run, left, right, s, x)
   !< The vertex splitting the rim edge (va, vb): on the input rim, halfway between the ends in arc length. `run` is 0 when
   !< the edge is not found on the rim: x is then the midpoint, and the new vertex is to be fixed.
   type(rim_t),  intent(in)  :: rim         !< Rim.
   real(R8P),    intent(in)  :: vcoord(:,:) !< Vertices.
   integer(I4P), intent(in)  :: va, vb      !< Edge.
   integer(I4P), intent(out) :: run         !< Its run.
   integer(I4P), intent(out) :: left, right !< Its ends in the order of the run.
   real(R8P),    intent(out) :: s           !< Arc length of the new vertex.
   real(R8P),    intent(out) :: x(3)        !< Its position.
   real(R8P)                 :: sl, sr      !< Arc lengths of the ends.

   x = 0.5_R8P * (vcoord(:, va) + vcoord(:, vb)) ; s = 0._R8P
   call locate_edge(rim, va, vb, run, left, right, sl, sr)
   if (run == 0_I4P) return
   s = 0.5_R8P * (sl + sr)
   associate(q => point_at(rim, run, s))
      if (chord_holds(rim, run, sl, s, vcoord(:, left), q) .and. chord_holds(rim, run, s, sr, q, vcoord(:, right))) x = q
   endassociate
   endsubroutine rim_split_plan

   subroutine rim_split_apply(rim, vm, run, left, right, s)
   !< Insert the vertex vm between the neighbours left and right of its run (the plan of `rim_split_plan`).
   type(rim_t),  intent(inout) :: rim         !< Rim.
   integer(I4P), intent(in)    :: vm          !< New vertex.
   integer(I4P), intent(in)    :: run         !< Its run, 0 = fixed vertex.
   integer(I4P), intent(in)    :: left, right !< Its neighbours.
   real(R8P),    intent(in)    :: s           !< Its arc length.

   call rim_grow(rim, vm)
   rim%on(vm) = .true.
   rim%run(vm) = run
   if (run == 0_I4P) return
   rim%s(vm) = s ; rim%prv(vm) = left ; rim%nxt(vm) = right
   if (rim%run(left) == run) rim%nxt(left) = vm
   if (rim%run(right) == run) rim%prv(right) = vm
   rim%live(run) = rim%live(run) + 1_I4P
   endsubroutine rim_split_apply

   pure subroutine rim_merge_plan(rim, vcoord, va, vb, attempt, keep, remove, s, x, possible)
   !< The collapse of the rim edge (va, vb): onto its fixed end, or, between two sliding vertices, to the point of the input
   !< rim halfway between them (attempt 1), to the lower or to the upper end (attempts 2 and 3). Not possible between two
   !< fixed vertices, or when the new rim edges would leave an input rim vertex farther than the tolerance.
   type(rim_t),  intent(in)  :: rim          !< Rim.
   real(R8P),    intent(in)  :: vcoord(:,:)  !< Vertices.
   integer(I4P), intent(in)  :: va, vb       !< Edge.
   integer(I4P), intent(in)  :: attempt      !< 1 to 3.
   integer(I4P), intent(out) :: keep, remove !< Vertex kept (moved to x), vertex removed.
   real(R8P),    intent(out) :: s            !< Arc length of the merged vertex.
   real(R8P),    intent(out) :: x(3)         !< Its position.
   logical,      intent(out) :: possible     !< The collapse keeps the rim.
   integer(I4P)              :: run, left, right, w !< Run, ends, outer neighbour.
   real(R8P)                 :: sl, sr, sw   !< Arc lengths.
   logical                   :: slides(2)    !< Which ends slide.

   keep = va ; remove = vb ; s = 0._R8P ; x = vcoord(:, va) ; possible = .false.
   call locate_edge(rim, va, vb, run, left, right, sl, sr)
   if (run == 0_I4P) return
   slides = [rim%run(left) == run, rim%run(right) == run]
   if (.not. any(slides)) return
   if (all(slides)) then
      keep = left ; remove = right
      select case(attempt)
      case(1_I4P)
         s = 0.5_R8P * (sl + sr) ; x = point_at(rim, run, s)
      case(2_I4P)
         s = sl ; x = vcoord(:, left)
      case default
         keep = right ; remove = left
         s = sr ; x = vcoord(:, right)
      endselect
   else
      if (attempt > 1_I4P) return
      if (slides(1)) then
         keep = right ; remove = left ; s = sr
      else
         keep = left ; remove = right ; s = sl
      endif
      x = vcoord(:, keep)
   endif
   if (slides(1)) then
      w = rim%prv(left)
      sw = 0._R8P ; if (rim%run(w) == run) sw = rim%s(w)
      if (.not. chord_holds(rim, run, sw, s, vcoord(:, w), x)) return
   endif
   if (slides(2)) then
      w = rim%nxt(right)
      sw = rim%arc(rim%last(run)) ; if (rim%run(w) == run) sw = rim%s(w)
      if (.not. chord_holds(rim, run, s, sw, x, vcoord(:, w))) return
   endif
   possible = .true.
   endsubroutine rim_merge_plan

   pure subroutine rim_merge_apply(rim, keep, remove, s)
   !< Take `remove` out of the chain, its place taken by `keep` at arc length s (the plan of `rim_merge_plan`).
   type(rim_t),  intent(inout) :: rim          !< Rim.
   integer(I4P), intent(in)    :: keep, remove !< Vertices.
   real(R8P),    intent(in)    :: s            !< Arc length of the merged vertex.
   integer(I4P)                :: run, w       !< Run, outer neighbour.
   logical                     :: upper        !< `remove` follows `keep` along the run.

   run = rim%run(remove)
   upper = rim%prv(remove) == keep
   ! a run whose ends are one fixed vertex: with one sliding vertex left both its neighbours are that vertex, and the edge
   ! cannot collapse (the link condition), so the side is never ambiguous here
   if (upper) then
      w = rim%nxt(remove)
      if (rim%run(w) == run) rim%prv(w) = keep
      if (rim%run(keep) == run) rim%nxt(keep) = w
   else
      w = rim%prv(remove)
      if (rim%run(w) == run) rim%nxt(w) = keep
      if (rim%run(keep) == run) rim%prv(keep) = w
   endif
   if (rim%run(keep) == run) rim%s(keep) = s
   rim%on(remove) = .false. ; rim%run(remove) = 0_I4P ; rim%prv(remove) = 0_I4P ; rim%nxt(remove) = 0_I4P
   rim%live(run) = rim%live(run) - 1_I4P
   endsubroutine rim_merge_apply

   pure subroutine rim_relax_plan(rim, vcoord, v, s, x, possible)
   !< The relaxation of the sliding vertex v: to the point of the input rim halfway between its neighbours. Not possible when
   !< an input rim vertex would end farther than the tolerance from the new rim edges.
   type(rim_t),  intent(in)  :: rim         !< Rim.
   real(R8P),    intent(in)  :: vcoord(:,:) !< Vertices.
   integer(I4P), intent(in)  :: v           !< Sliding vertex.
   real(R8P),    intent(out) :: s           !< New arc length.
   real(R8P),    intent(out) :: x(3)        !< New position.
   logical,      intent(out) :: possible    !< The move keeps the rim.
   real(R8P)                 :: sl, sr      !< Arc lengths of the neighbours.
   integer(I4P)              :: run         !< Run.

   run = rim%run(v)
   sl = 0._R8P ; if (rim%run(rim%prv(v)) == run) sl = rim%s(rim%prv(v))
   sr = rim%arc(rim%last(run)) ; if (rim%run(rim%nxt(v)) == run) sr = rim%s(rim%nxt(v))
   s = 0.5_R8P * (sl + sr)
   x = point_at(rim, run, s)
   possible = chord_holds(rim, run, sl, s, vcoord(:, rim%prv(v)), x) .and. &
              chord_holds(rim, run, s, sr, x, vcoord(:, rim%nxt(v)))
   endsubroutine rim_relax_plan

   pure function distance_to_segment(p, a, b) result(d)
   !< Distance from p to the segment [a, b].
   real(R8P), intent(in) :: p(3), a(3), b(3) !< Point, segment ends.
   real(R8P)             :: d                !< Distance.
   real(R8P)             :: u(3), t          !< Direction, parameter.

   u = b - a
   t = 0._R8P
   if (dot_product(u, u) > 0._R8P) t = max(0._R8P, min(1._R8P, dot_product(p - a, u) / dot_product(u, u)))
   d = norm2(p - a - t * u)
   endfunction distance_to_segment

   ! private
   pure function arc_lengths(x) result(arc)
   !< Arc length of the points x from the first one.
   real(R8P), intent(in)  :: x(:,:) !< Points [3, n].
   real(R8P), allocatable :: arc(:) !< Arc lengths [n].
   integer(I4P)           :: i      !< Counter.

   allocate(arc(size(x, 2)), source=0._R8P)
   do i = 2, size(x, 2)
      arc(i) = arc(i - 1) + norm2(x(:, i) - x(:, i - 1))
   enddo
   endfunction arc_lengths

   pure function is_corner(x, arc, closed, i, length, tolerance) result(yes)
   !< Whether the vertex i of the polyline x turns by more than 30 degrees and stands off, by more than the tolerance, the
   !< chord between the points half a length before and after it (a third of the loop at most, up to the ends if open).
   real(R8P),    intent(in) :: x(:,:)    !< Polyline [3, n]; a loop repeats its first vertex.
   real(R8P),    intent(in) :: arc(:)    !< Arc lengths.
   logical,      intent(in) :: closed    !< Loop.
   integer(I4P), intent(in) :: i         !< Vertex, 1 to n - 1 (2 to n - 1 if open).
   real(R8P),    intent(in) :: length    !< Target edge length.
   real(R8P),    intent(in) :: tolerance !< Rim tolerance.
   logical                  :: yes       !< Corner.
   integer(I4P)             :: n, h      !< Points, previous vertex.
   real(R8P)                :: a(3), b(3), reach, total !< Directions, then chord ends; half window, whole length.

   n = size(x, 2)
   h = i - 1_I4P ; if (h == 0_I4P) h = n - 1_I4P
   a = x(:, i) - x(:, h) ; b = x(:, i + 1) - x(:, i)
   yes = dot_product(a, b) < feature_cos(FEATURE_EDGE_DEFAULT_ANGLE) * norm2(a) * norm2(b)
   if (.not. yes) return
   total = arc(n)
   reach = 0.5_R8P * length
   if (closed) reach = min(reach, total / 3._R8P)
   a = point_on(x, arc, wrap(arc(i) - reach)) ; b = point_on(x, arc, wrap(arc(i) + reach))
   yes = distance_to_segment(x(:, i), a, b) > tolerance
   contains
      pure function wrap(s) result(w)
      !< The arc length s taken round the loop, or clamped to the open polyline.
      real(R8P), intent(in) :: s !< Arc length.
      real(R8P)             :: w !< In [0, total].

      w = s
      if (closed) then
         if (w < 0._R8P) w = w + total
         if (w > total) w = w - total
      endif
      w = max(0._R8P, min(total, w))
      endfunction wrap
   endfunction is_corner

   pure function point_on(x, arc, s) result(q)
   !< The point of the polyline x at arc length s (a vertex exactly at its own arc length).
   real(R8P), intent(in) :: x(:,:) !< Points [3, n].
   real(R8P), intent(in) :: arc(:) !< Arc lengths [n].
   real(R8P), intent(in) :: s      !< Arc length.
   real(R8P)             :: q(3)   !< Point.
   integer(I4P)          :: l, r, c !< Bisection.

   l = 1_I4P ; r = size(arc)
   if (s <= arc(l)) then
      q = x(:, l) ; return
   elseif (s >= arc(r)) then
      q = x(:, r) ; return
   endif
   do while (r - l > 1_I4P)
      c = (l + r) / 2_I4P
      if (arc(c) <= s) then
         l = c
      else
         r = c
      endif
   enddo
   q = x(:, l) + (s - arc(l)) / (arc(r) - arc(l)) * (x(:, r) - x(:, l))
   endfunction point_on

   pure function point_at(rim, run, s) result(q)
   !< The point of a run at arc length s.
   type(rim_t),  intent(in) :: rim  !< Rim.
   integer(I4P), intent(in) :: run  !< Run.
   real(R8P),    intent(in) :: s    !< Arc length.
   real(R8P)                :: q(3) !< Point.

   q = point_on(rim%p(:, rim%first(run):rim%last(run)), rim%arc(rim%first(run):rim%last(run)), s)
   endfunction point_at

   pure function chord_holds(rim, run, s1, s2, x1, x2) result(holds)
   !< Whether every input rim vertex between the arc lengths s1 and s2 of a run is within the tolerance of [x1, x2].
   type(rim_t),  intent(in) :: rim          !< Rim.
   integer(I4P), intent(in) :: run          !< Run.
   real(R8P),    intent(in) :: s1, s2       !< Arc lengths of the segment's ends, s1 <= s2.
   real(R8P),    intent(in) :: x1(3), x2(3) !< Segment.
   logical                  :: holds        !< The segment follows the rim.
   integer(I4P)             :: i, l, r, c   !< Counters.

   holds = .true.
   l = rim%first(run) ; r = rim%last(run) + 1_I4P ! the first point beyond s1
   do while (l < r)
      c = (l + r) / 2_I4P
      if (rim%arc(c) <= s1) then
         l = c + 1_I4P
      else
         r = c
      endif
   enddo
   do i = l, rim%last(run)
      if (rim%arc(i) >= s2) return
      if (distance_to_segment(rim%p(:, i), x1, x2) > rim%tolerance) then
         holds = .false. ; return
      endif
   enddo
   endfunction chord_holds

   pure subroutine locate_edge(rim, va, vb, run, left, right, sl, sr)
   !< The run of the rim edge (va, vb), its ends in the order of the run and their arc lengths; run = 0 if not found.
   type(rim_t),  intent(in)  :: rim         !< Rim.
   integer(I4P), intent(in)  :: va, vb      !< Edge.
   integer(I4P), intent(out) :: run         !< Run.
   integer(I4P), intent(out) :: left, right !< Ends.
   real(R8P),    intent(out) :: sl, sr      !< Arc lengths.
   integer(I4P)              :: v, w, r     !< Sliding end, other end, counter.

   run = 0_I4P ; left = va ; right = vb ; sl = 0._R8P ; sr = 0._R8P
   v = va ; w = vb
   if (rim%run(v) == 0_I4P) then
      v = vb ; w = va
   endif
   if (rim%run(v) > 0_I4P) then
      if (rim%nxt(v) == w) then
         left = v ; right = w
      elseif (rim%prv(v) == w) then
         left = w ; right = v
      else
         return
      endif
      run = rim%run(v)
   else ! two fixed vertices: the run between them with no sliding vertex left (one at most: an edge is in the mesh once)
      do r = 1, rim%nr
         if (rim%live(r) > 0_I4P) cycle
         if (all(rim%ends(:, r) == [va, vb]) .or. all(rim%ends(:, r) == [vb, va])) then
            run = r ; left = rim%ends(1, r) ; right = rim%ends(2, r) ; exit
         endif
      enddo
      if (run == 0_I4P) return
   endif
   if (rim%run(left) == run) sl = rim%s(left)
   sr = rim%arc(rim%last(run))
   if (rim%run(right) == run) sr = rim%s(right)
   endsubroutine locate_edge
endmodule fossil_remesh_rim
