!< FOSSIL, isotropic remeshing for triangle surfaces (issue #18 §1.7).

module fossil_remesh
!< FOSSIL, isotropic remeshing (Botsch & Kobbelt 2004 — *A Remeshing Approach
!< to Multiresolution Modeling*, SGP 2004).
!<
!< STATUS: incremental rebuild after the first attempt's heap-corruption bug
!< (see issue #18 §1.7 history). This iteration uses simpler rectangular
!< (max_valence × nv) incidence arrays instead of the packed flat-array
!< design that proved hard to debug. Each step adds one pass with its own
!< standalone test before moving on.
!<
!< STEP 1: public API + collect_state + materialize round-trip. No topology.
!< STEP 2: build_edges + median L exposed via two private helpers.
!< STEP 3: pass_split — insert midpoints on over-length edges.
!< STEP 4: pass_collapse — collapse short edges with safety checks.
!< STEP 5: pass_flip — flip interior edges when doing so improves valence
!< balance.
!< STEP 6: pass_relax — area-weighted Laplacian update projected on the vertex tangent plane (issue #91) +
!< projection onto the input. Issue #91 also bounds the error of collapse, flip and relax: a change whose new facets
!< leave the input surface by more than REMESH_ERROR_TOL * L is refused (Dunyach et al. 2013).
!< STEP 7 (this commit): feature preservation via dihedral-angle vertex
!< lock + the public TBP `surface_stl_object%isotropic_remesh`. Vertices
!< incident to any edge whose dihedral angle exceeds the threshold
!< (default 30°) are marked locked: collapse, flip, and relax all skip
!< them. Sharp corners and crease edges (cube edges, mechanical CAD
!< features) are preserved through remeshing.
!<
!< Without feature preservation the boundary of an open surface is kept by `fossil_remesh_rim` (issue #129): its vertices
!< move along the input rim only, within REMESH_ERROR_TOL * L of it both ways.

use fossil_aabb_tree_object, only : aabb_tree_object
use fossil_facet_object,     only : facet_object
use fossil_feature_edges,    only : FEATURE_EDGE_DEFAULT_ANGLE, FEATURE_EDGE_NONMANIFOLD, feature_cos, find_feature_edges, &
                                    is_sharp_dihedral
use fossil_remesh_rim,       only : distance_to_segment, rim_build, rim_grow, rim_is_fixed, rim_merge_apply, rim_merge_plan, &
                                    rim_relax_plan, rim_split_apply, rim_split_plan, rim_t
use penf,                    only : I4P, R8P
use vecfor,                  only : vector_R8P

implicit none
private
public :: isotropic_remesh
public :: REM_STATUS_OK, REM_STATUS_BAD_INPUT
! Testing-only helpers (used by fossil_test_isotropic_remesh during the
! incremental rebuild; kept public so each step can be verified in
! isolation without touching the algorithm's main path).
public :: count_unique_edges
public :: compute_median_edge_length
public :: run_split_only
public :: run_split_and_collapse
public :: run_split_collapse_flip
public :: run_full_pipeline

integer(I4P), parameter :: MAX_VAL = 32_I4P  !< Max vertex valence supported (rectangular incidence cap).
real(R8P),    parameter :: FEATURE_DIHEDRAL_DEG = FEATURE_EDGE_DEFAULT_ANGLE !< Sharp-edge threshold (shared, issue #61).

!< Error bound of the collapse, flip and relax passes, relative to the target length L (issue #91, after Dunyach et al.
!< 2013): a collapse, a flip or a relaxation move is refused when a facet it creates has a sample (centroid, edge
!< midpoints) farther than REMESH_ERROR_TOL * L from the input surface. 0.07 from a sweep over 0.03..0.3 (cube-01 at
!< L = 1 keeps 95 % of its volume, a unit sphere at L = 0.4 still coarsens 7-fold); see isotropic-remesh.md.
real(R8P), parameter, public :: REMESH_ERROR_TOL = 0.07_R8P
!< Straight feature runs (issue #92 WP5 c): a run is straight when its vertices lie within STRAIGHT_TOL times its length
!< of its chord; a crease vertex sliding along it may not leave a facet less than SLIVER_FRACTION of its area vector.
real(R8P), parameter :: STRAIGHT_TOL    = 1.e-9_R8P
real(R8P), parameter :: SLIVER_FRACTION = 0.1_R8P
integer(I4P), parameter :: SPLIT_ROUNDS = 8_I4P !< Split rounds per iteration (issue #92 WP5 c; every path since #128).
integer(I4P), parameter :: REM_STATUS_OK        = 0_I4P
integer(I4P), parameter :: REM_STATUS_BAD_INPUT = 1_I4P  !< Empty input or vertex_id unset.

contains

   subroutine isotropic_remesh(facet, target_length, iterations, preserve_features, &
                                reference_facet, reference_tree, status)
   !< Remesh `facet` to (approximately) uniform edge length `target_length`.
   !<
   !< Each iteration: split every edge above 4L/3 (rounds, until none is left or
   !< SPLIT_ROUNDS), collapse the edges below 4L/5, flip towards valence 6, relax
   !< tangentially; the relaxation and the error bound need the reference surface.
   !<
   !< If `target_length <= 0`, defaults to median input edge length.
   !<
   !< Cycle-break note: takes raw `(facet, tree)` for the projection
   !< reference rather than `surface_stl_object`, mirroring
   !< `fossil_winding_number` and `fossil_boolean`.
   type(facet_object), allocatable,            intent(inout)        :: facet(:)
   real(R8P),                                  intent(in)           :: target_length
   integer(I4P),                               intent(in)           :: iterations
   logical,                                    intent(in)           :: preserve_features
   type(facet_object),                         intent(in), optional, target :: reference_facet(:)
   type(aabb_tree_object),                     intent(in), optional, target :: reference_tree
   integer(I4P),                               intent(out), optional :: status
   integer(I4P)                                                     :: nf_in, nv, nf_alive, st_local, it
   integer(I4P), allocatable                                        :: f_v(:, :)
   real(R8P),    allocatable                                        :: vcoord(:, :)
   logical,      allocatable                                        :: facet_alive(:)
   logical,      allocatable                                        :: vertex_locked(:)
   logical,      allocatable                                        :: new_lock(:)
   logical,      allocatable                                        :: slide(:)     !< Crease vertices (WP5 c).
   real(R8P),    allocatable                                        :: chord(:, :)  !< Their run chords.
   integer(I4P), allocatable                                        :: redges(:, :) !< Straight run edges.
   integer(I4P)                                                     :: nre          !< Their count.
   integer(I4P)                                                     :: k, ns        !< Split rounds, splits.
   integer(I4P), allocatable                                        :: f_p(:)   !< Patch per facet slot (issue #66).
   logical                                                          :: patched  !< More than one patch.
   type(rim_t)                                                      :: rim      !< Rim of an open surface (issue #129).
   real(R8P)                                                        :: L

   if (present(status)) status = REM_STATUS_OK

   if (.not. allocated(facet)) then
      if (present(status)) status = REM_STATUS_BAD_INPUT
      return
   endif
   nf_in = size(facet, dim=1)
   if (nf_in == 0_I4P) then
      if (present(status)) status = REM_STATUS_BAD_INPUT
      return
   endif

   ! Stage 1: read input.
   call collect_state(facet=facet, f_v=f_v, vcoord=vcoord, nv=nv, st=st_local)
   if (st_local /= REM_STATUS_OK) then
      if (present(status)) status = st_local
      return
   endif
   allocate(facet_alive(nf_in), source=.true.)
   nf_alive = nf_in
   ! patches (issue #66): every facet keeps the patch of the facet it comes from, and the patch boundaries are locked
   ! like sharp features (vertices fixed, edges never flipped), whatever `preserve_features` says
   allocate(f_p(nf_in))
   do it = 1, nf_in
      f_p(it) = facet(it)%patch
   enddo
   patched = any(f_p /= f_p(1))

   ! Stage 2: target edge length.
   if (target_length > 0._R8P) then
      L = target_length
   else
      L = compute_median_edge_length(facet=facet)
   endif

   ! Stage 2b: feature lock — mark vertices on sharp edges as immovable.
   ! The lock array starts with capacity = current vertex count; the split
   ! pass appends new midpoint vertices that get appended-as-unlocked
   ! automatically (they're in vcoord but not in vertex_locked, so the
   ! collapse / flip / relax checks treat them as unlocked).
   call build_vertex_lock(f_v=f_v, vcoord=vcoord, nv=nv, &
                          preserve_features=preserve_features, &
                          vertex_locked=vertex_locked, f_p=f_p)

   ! Stage 2c: the rim of an open surface (issue #129); inactive, and nothing below changes, on a surface without boundary
   ! and with preserve_features, which locks the rim itself
   if (.not. preserve_features) call rim_build(rim=rim, f_v=f_v, vcoord=vcoord, nv=nv, length=L, &
                                               tolerance=REMESH_ERROR_TOL * L, locked=vertex_locked)

   ! Stage 3: outer loop. Steps 3-6 wire split + collapse + flip + relax;
   ! step 7 threads vertex_locked into collapse / flip / relax.
   do it = 1, iterations
      ! every edge above 4L/3 split (issue #92 WP5 c; on every path since #128): one split pass leaves the edges whose
      ! facets an earlier split consumed, and in the same order every pass, so some stayed long for many iterations, and
      ! the faces along a crease refused the crease collapses
      do k = 1, SPLIT_ROUNDS
         call apply_split_pass(L=L, f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                               nv=nv, nf_alive=nf_alive, f_p=f_p, nsplit=ns, rim=rim)
         if (ns == 0_I4P) exit
      enddo
      ! Grow vertex_locked to match the new nv. Midpoints inserted on a sharp
      ! edge lie on the crease too: re-detect the features on the split mesh
      ! and lock them, or the relax pass pulls them off the crease and chamfers
      ! every sharp edge (a cube lost 6 % of its area, issue #42).
      call grow_lock(vertex_locked=vertex_locked, new_size=nv)
      if (rim%active) call rim_grow(rim=rim, n=size(vcoord, dim=2))
      if (preserve_features .or. patched) then
         call build_vertex_lock(f_v=f_v, vcoord=vcoord, nv=nv, preserve_features=preserve_features, &
                                vertex_locked=new_lock, alive=facet_alive, f_p=f_p)
         vertex_locked = vertex_locked .or. new_lock(1:size(vertex_locked))
      endif
      if (present(reference_facet) .and. present(reference_tree) .and. preserve_features) then
         ! straight crease runs (issue #92 WP5 c): their edges collapse along the run, their vertices slide along it
         call crease_runs(f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, nv=nv, patched=patched, f_p=f_p, &
                          slide=slide, chord=chord, redges=redges, nre=nre)
         call apply_collapse_pass(L=L, f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                                  nf_alive=nf_alive, vertex_locked=vertex_locked, &
                                  reference_facet=reference_facet, reference_tree=reference_tree, &
                                  slide=slide, redges=redges, nre=nre)
      elseif (present(reference_facet) .and. present(reference_tree)) then
         call apply_collapse_pass(L=L, f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                                  nf_alive=nf_alive, vertex_locked=vertex_locked, &
                                  reference_facet=reference_facet, reference_tree=reference_tree, rim=rim)
      else
         call apply_collapse_pass(L=L, f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                                  nf_alive=nf_alive, vertex_locked=vertex_locked, rim=rim)
      endif
      if (present(reference_facet) .and. present(reference_tree)) then
         call apply_flip_pass(f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, vertex_locked=vertex_locked, &
                              reference_facet=reference_facet, reference_tree=reference_tree, tolerance=REMESH_ERROR_TOL * L, &
                              rim=rim)
      else
         call apply_flip_pass(f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                              vertex_locked=vertex_locked, rim=rim)
      endif
      if (present(reference_facet) .and. present(reference_tree) .and. preserve_features) then
         call crease_runs(f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, nv=nv, patched=patched, f_p=f_p, &
                          slide=slide, chord=chord, redges=redges, nre=nre)
         call apply_crease_relax(f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, slide=slide, chord=chord, &
                                 redges=redges, nre=nre, reference_facet=reference_facet, &
                                 reference_tree=reference_tree, tolerance=REMESH_ERROR_TOL * L)
      endif
      if (present(reference_facet) .and. present(reference_tree)) then
         if (rim%active) call apply_rim_relax(f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, rim=rim, &
                                              reference_facet=reference_facet, reference_tree=reference_tree, &
                                              tolerance=REMESH_ERROR_TOL * L)
         call apply_relax_pass(f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                               reference_facet=reference_facet, reference_tree=reference_tree, &
                               vertex_locked=vertex_locked, tolerance=REMESH_ERROR_TOL * L, rim=rim)
      endif
   enddo

   ! Stage final: materialize.
   call materialize(facet=facet, f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, f_p=f_p)
   endsubroutine isotropic_remesh

   subroutine run_split_only(facet, target_length, n_iterations)
   !< Testing helper: run `n_iterations` split+collapse passes (the steps
   !< wired by the public API as of step 4). The split-only naming is now
   !< slightly misleading but preserved for the step-3 test.
   type(facet_object), allocatable, intent(inout) :: facet(:)
   real(R8P),                       intent(in)    :: target_length
   integer(I4P),                    intent(in)    :: n_iterations
   integer(I4P)                                   :: status

   call isotropic_remesh(facet=facet, target_length=target_length, &
                          iterations=n_iterations, preserve_features=.false., status=status)
   endsubroutine run_split_only

   subroutine run_split_and_collapse(facet, target_length, n_iterations)
   !< Testing helper: split + collapse only (no flip). Used by the step-4
   !< test to verify split+collapse correctness in isolation, before flip
   !< was wired in step 5.
   type(facet_object), allocatable, intent(inout) :: facet(:)
   real(R8P),                       intent(in)    :: target_length
   integer(I4P),                    intent(in)    :: n_iterations
   integer(I4P), allocatable :: f_v(:, :)
   real(R8P),    allocatable :: vcoord(:, :)
   logical,      allocatable :: facet_alive(:)
   logical,      allocatable :: vertex_locked(:)
   integer(I4P) :: nv, nf_alive, st, it
   real(R8P) :: L

   if (.not. allocated(facet) .or. size(facet) == 0_I4P) return
   call collect_state(facet=facet, f_v=f_v, vcoord=vcoord, nv=nv, st=st)
   if (st /= REM_STATUS_OK) return
   allocate(facet_alive(size(facet)), source=.true.)
   nf_alive = size(facet)
   if (target_length > 0._R8P) then
      L = target_length
   else
      L = compute_median_edge_length(facet=facet)
   endif
   ! No feature lock — testing helper.
   allocate(vertex_locked(nv), source=.false.)
   do it = 1, n_iterations
      call apply_split_pass(L=L, f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                            nv=nv, nf_alive=nf_alive)
      call grow_lock(vertex_locked=vertex_locked, new_size=nv)
      call apply_collapse_pass(L=L, f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                               nf_alive=nf_alive, vertex_locked=vertex_locked)
   enddo
   call materialize(facet=facet, f_v=f_v, vcoord=vcoord, facet_alive=facet_alive)
   endsubroutine run_split_and_collapse

   subroutine run_split_collapse_flip(facet, target_length, n_iterations)
   !< Testing helper: split + collapse + flip (no relax / projection,
   !< since no reference surface is supplied). Named for clarity in the
   !< step-5 test.
   type(facet_object), allocatable, intent(inout) :: facet(:)
   real(R8P),                       intent(in)    :: target_length
   integer(I4P),                    intent(in)    :: n_iterations

   call run_split_only(facet=facet, target_length=target_length, n_iterations=n_iterations)
   endsubroutine run_split_collapse_flip

   subroutine run_full_pipeline(facet, target_length, n_iterations, reference_facet, reference_tree)
   !< Testing helper: split + collapse + flip + relax (with projection
   !< onto the supplied reference surface). The full passes wired as of
   !< step 6.
   type(facet_object), allocatable, intent(inout) :: facet(:)
   real(R8P),                       intent(in)    :: target_length
   integer(I4P),                    intent(in)    :: n_iterations
   type(facet_object),              intent(in), target :: reference_facet(:)
   type(aabb_tree_object),          intent(in), target :: reference_tree
   integer(I4P)                                   :: status

   call isotropic_remesh(facet=facet, target_length=target_length, &
                          iterations=n_iterations, preserve_features=.false., &
                          reference_facet=reference_facet, reference_tree=reference_tree, &
                          status=status)
   endsubroutine run_full_pipeline

   ! ===========================================================================
   ! Stage helpers
   ! ===========================================================================

   subroutine collect_state(facet, f_v, vcoord, nv, st)
   !< Read canonical pool vertex IDs from each input facet, derive the maximum
   !< id (= vertex count), and resolve each vertex's 3D coordinates by reading
   !< from the first facet that references it.
   !<
   !< Pre-condition: every input facet has `vertex_id(:) > 0`. This is true
   !< after `surface%load_from_file`, `analyze`, or `adopt_facets`.
   type(facet_object),         intent(in)            :: facet(:)
   integer(I4P),  allocatable, intent(out)           :: f_v(:, :)
   real(R8P),     allocatable, intent(out)           :: vcoord(:, :)
   integer(I4P),               intent(out)           :: nv
   integer(I4P),               intent(out)           :: st
   integer(I4P)                                      :: f, k
   logical, allocatable                              :: seen(:)

   st = REM_STATUS_OK
   nv = 0_I4P
   allocate(f_v(3, size(facet, dim=1)))
   do f = 1, size(facet, dim=1)
      do k = 1, 3
         if (facet(f)%vertex_id(k) <= 0_I4P) then
            st = REM_STATUS_BAD_INPUT
            return
         endif
         f_v(k, f) = facet(f)%vertex_id(k)
         if (f_v(k, f) > nv) nv = f_v(k, f)
      enddo
   enddo
   allocate(vcoord(3, nv), source=0._R8P)
   allocate(seen(nv), source=.false.)
   do f = 1, size(facet, dim=1)
      do k = 1, 3
         if (.not. seen(f_v(k, f))) then
            vcoord(1, f_v(k, f)) = facet(f)%vertex(k)%x
            vcoord(2, f_v(k, f)) = facet(f)%vertex(k)%y
            vcoord(3, f_v(k, f)) = facet(f)%vertex(k)%z
            seen(f_v(k, f)) = .true.
         endif
      enddo
   enddo
   endsubroutine collect_state

   subroutine materialize(facet, f_v, vcoord, facet_alive, f_p)
   !< Rebuild the public facet array from surviving alive facets, with each
   !< facet's metrix recomputed from the (possibly moved) vertex positions.
   !<
   !< The intrinsic-assignment-of-derived-types-with-allocatable-components
   !< trap from the first attempt is sidestepped here by:
   !<   - never doing array-section assignment of facet_object arrays
   !<     (gfortran's "TODO" warning fires on those and the deep-copy is
   !<     potentially incomplete);
   !<   - explicitly deallocating the input before reallocating (so an
   !<     existing facet with allocatable internal state doesn't get
   !<     double-freed on move_alloc).
   type(facet_object), allocatable, intent(inout) :: facet(:)
   integer(I4P),                    intent(in)    :: f_v(:, :)
   real(R8P),                       intent(in)    :: vcoord(:, :)
   logical,                         intent(in)    :: facet_alive(:)
   integer(I4P),          optional, intent(in)    :: f_p(:) !< Patch per facet slot.
   type(facet_object), allocatable                :: out(:)
   integer(I4P)                                   :: f, n_out, k, j

   n_out = count(facet_alive)
   if (allocated(facet)) deallocate(facet)
   allocate(out(n_out))
   k = 0_I4P
   do f = 1, size(f_v, dim=2)
      if (.not. facet_alive(f)) cycle
      k = k + 1
      do j = 1, 3
         out(k)%vertex(j)%x = vcoord(1, f_v(j, f))
         out(k)%vertex(j)%y = vcoord(2, f_v(j, f))
         out(k)%vertex(j)%z = vcoord(3, f_v(j, f))
      enddo
      out(k)%vertex_id = 0_I4P  ! caller's adopt_facets re-runs analyze
      out(k)%fcon_edge = 0_I4P
      if (present(f_p)) out(k)%patch = f_p(f)
      call out(k)%compute_metrix
   enddo
   call move_alloc(from=out, to=facet)
   endsubroutine materialize

   ! ===========================================================================
   ! Step 2: edge enumeration + median length
   ! ===========================================================================

   function count_unique_edges(facet) result(ne)
   !< Count unique (canonical-min-max) edges across the input facets.
   !< Public for incremental testing; the main algorithm calls
   !< `build_edge_list` for the full edge array.
   type(facet_object), intent(in) :: facet(:)
   integer(I4P)                   :: ne
   integer(I4P), allocatable      :: f_v(:, :), e_v(:, :)
   integer(I4P)                   :: nv, st

   call collect_state_for_edges(facet=facet, f_v=f_v, nv=nv, st=st)
   if (st /= REM_STATUS_OK) then
      ne = 0_I4P ; return
   endif
   call build_edge_list(f_v=f_v, e_v=e_v, ne=ne)
   endfunction count_unique_edges

   function compute_median_edge_length(facet) result(med)
   !< Median edge length across the input facets. Returns 0 on empty input.
   type(facet_object), intent(in) :: facet(:)
   real(R8P)                      :: med
   integer(I4P), allocatable      :: f_v(:, :), e_v(:, :)
   real(R8P),    allocatable      :: vcoord(:, :)
   integer(I4P)                   :: nv, ne, st, e
   real(R8P), allocatable         :: lens(:)
   real(R8P)                      :: dx, dy, dz

   med = 0._R8P
   call collect_state(facet=facet, f_v=f_v, vcoord=vcoord, nv=nv, st=st)
   if (st /= REM_STATUS_OK) return
   call build_edge_list(f_v=f_v, e_v=e_v, ne=ne)
   if (ne == 0_I4P) return
   allocate(lens(ne))
   do e = 1, ne
      dx = vcoord(1, e_v(1, e)) - vcoord(1, e_v(2, e))
      dy = vcoord(2, e_v(1, e)) - vcoord(2, e_v(2, e))
      dz = vcoord(3, e_v(1, e)) - vcoord(3, e_v(2, e))
      lens(e) = sqrt(dx*dx + dy*dy + dz*dz)
   enddo
   call qsort_real(lens, 1_I4P, ne)
   med = lens((ne + 1) / 2)
   endfunction compute_median_edge_length

   subroutine collect_state_for_edges(facet, f_v, nv, st)
   !< Cheap variant of collect_state when we only need vertex IDs (no coords).
   !< Used by `count_unique_edges` to avoid a wasted vcoord allocation.
   type(facet_object),         intent(in)  :: facet(:)
   integer(I4P),  allocatable, intent(out) :: f_v(:, :)
   integer(I4P),               intent(out) :: nv
   integer(I4P),               intent(out) :: st
   integer(I4P)                            :: f, k

   st = REM_STATUS_OK
   nv = 0_I4P
   allocate(f_v(3, size(facet, dim=1)))
   do f = 1, size(facet, dim=1)
      do k = 1, 3
         if (facet(f)%vertex_id(k) <= 0_I4P) then
            st = REM_STATUS_BAD_INPUT
            return
         endif
         f_v(k, f) = facet(f)%vertex_id(k)
         if (f_v(k, f) > nv) nv = f_v(k, f)
      enddo
   enddo
   endsubroutine collect_state_for_edges

   subroutine build_edge_list(f_v, e_v, ne)
   !< Build the unique-edge list from per-facet vertex IDs. Each edge is
   !< canonicalized as (min, max) and emitted exactly once even though both
   !< sides of an interior edge contribute the same (min, max) pair.
   !<
   !< Algorithm: walk all (3 × nf) half-edges, sort by packed (lo, hi) key,
   !< scan for unique runs. Same approach as `fossil_decimate%build_edges`
   !< and `surface_stl_object%build_connectivity`.
   integer(I4P),              intent(in)  :: f_v(:, :)
   integer(I4P), allocatable, intent(out) :: e_v(:, :)
   integer(I4P),              intent(out) :: ne
   integer(I4P)                           :: f, k, h, va, vb, total_he
   integer(I4P), allocatable              :: he_lo(:), he_hi(:), order(:)
   integer(I4P)                           :: prev_lo, prev_hi
   integer(I4P), allocatable              :: e_lo(:), e_hi(:)

   total_he = 3 * size(f_v, dim=2)
   allocate(he_lo(total_he), he_hi(total_he))
   h = 0_I4P
   do f = 1, size(f_v, dim=2)
      do k = 1, 3
         va = f_v(k, f) ; vb = f_v(mod(k, 3) + 1, f)
         h = h + 1
         he_lo(h) = min(va, vb)
         he_hi(h) = max(va, vb)
      enddo
   enddo
   allocate(order(total_he))
   do h = 1, total_he ; order(h) = h ; enddo
   call qsort_he(he_lo=he_lo, he_hi=he_hi, order=order, lo=1_I4P, hi=total_he)
   ! Scan for unique (lo, hi) runs.
   allocate(e_lo(total_he), e_hi(total_he))
   ne = 0_I4P
   prev_lo = -1_I4P ; prev_hi = -1_I4P
   do h = 1, total_he
      if (he_lo(order(h)) /= prev_lo .or. he_hi(order(h)) /= prev_hi) then
         ne = ne + 1
         e_lo(ne) = he_lo(order(h))
         e_hi(ne) = he_hi(order(h))
         prev_lo = e_lo(ne) ; prev_hi = e_hi(ne)
      endif
   enddo
   allocate(e_v(2, ne))
   e_v(1, 1:ne) = e_lo(1:ne)
   e_v(2, 1:ne) = e_hi(1:ne)
   endsubroutine build_edge_list

   recursive subroutine qsort_he(he_lo, he_hi, order, lo, hi)
   !< Quicksort `order` by (he_lo, he_hi) lexicographic key.
   integer(I4P), intent(in)    :: he_lo(:), he_hi(:)
   integer(I4P), intent(inout) :: order(:)
   integer(I4P), intent(in)    :: lo, hi
   integer(I4P)                :: i, j, mid, pivot_lo, pivot_hi, tmp

   if (hi - lo < 1) return
   mid = (lo + hi) / 2
   pivot_lo = he_lo(order(mid))
   pivot_hi = he_hi(order(mid))
   i = lo ; j = hi
   do
      do while (he_lo(order(i)) < pivot_lo .or. &
                (he_lo(order(i)) == pivot_lo .and. he_hi(order(i)) < pivot_hi))
         i = i + 1
      enddo
      do while (he_lo(order(j)) > pivot_lo .or. &
                (he_lo(order(j)) == pivot_lo .and. he_hi(order(j)) > pivot_hi))
         j = j - 1
      enddo
      if (i >= j) exit
      tmp = order(i) ; order(i) = order(j) ; order(j) = tmp
      i = i + 1 ; j = j - 1
   enddo
   call qsort_he(he_lo=he_lo, he_hi=he_hi, order=order, lo=lo, hi=j)
   call qsort_he(he_lo=he_lo, he_hi=he_hi, order=order, lo=j + 1, hi=hi)
   endsubroutine qsort_he

   ! ===========================================================================
   ! Step 3: split pass
   ! ===========================================================================

   subroutine ensure_facet_capacity(f_v, facet_alive, used, needed, f_p)
   !< Ensure `f_v` and `facet_alive` have logical size at least `needed`.
   !< Geometric growth: if reallocation is required, grow to `2 * needed`
   !< (so subsequent appends amortize to O(1) per call).
   integer(I4P), allocatable, intent(inout) :: f_v(:, :)
   logical,      allocatable, intent(inout) :: facet_alive(:)
   integer(I4P),              intent(in)    :: used    !< Currently-occupied slot count.
   integer(I4P),              intent(in)    :: needed  !< Required logical size.
   integer(I4P), allocatable, intent(inout), optional :: f_p(:) !< Patch per facet slot, grown alongside.
   integer(I4P), allocatable                :: new_fv(:, :), new_p(:)
   logical,      allocatable                :: new_alive(:)
   integer(I4P)                             :: cap, new_cap

   cap = size(facet_alive)
   if (needed <= cap) return
   new_cap = max(2 * needed, 16_I4P)
   allocate(new_fv(3, new_cap), source=0_I4P)
   new_fv(:, 1:used) = f_v(:, 1:used)
   call move_alloc(from=new_fv, to=f_v)
   allocate(new_alive(new_cap), source=.false.)
   new_alive(1:used) = facet_alive(1:used)
   call move_alloc(from=new_alive, to=facet_alive)
   if (present(f_p)) then
      if (allocated(f_p)) then
         allocate(new_p(new_cap), source=1_I4P)
         new_p(1:min(used, size(f_p))) = f_p(1:min(used, size(f_p)))
         call move_alloc(from=new_p, to=f_p)
      endif
   endif
   endsubroutine ensure_facet_capacity

   ! ===========================================================================
   ! Step 7: feature lock helpers
   ! ===========================================================================

   subroutine build_vertex_lock(f_v, vcoord, nv, preserve_features, vertex_locked, alive, f_p)
   !< Allocate `vertex_locked(nv)` and populate it. When `preserve_features
   !< = .false.`, every entry stays `.false.` (no locks; the lock-aware
   !< checks downstream are no-ops). When `.true.`, walk every interior
   !< edge: if the dihedral angle between its two incident facets exceeds
   !< `FEATURE_DIHEDRAL_DEG`, mark both endpoints as locked. Boundary
   !< edges (only one incident facet) and non-manifold edges (3+ incidents)
   !< have their endpoints locked unconditionally — those are degenerate
   !< topology cases that the algorithm shouldn't try to smooth over.
   integer(I4P),              intent(in)  :: f_v(:, :)
   real(R8P),                 intent(in)  :: vcoord(:, :)
   integer(I4P),              intent(in)  :: nv
   logical,                   intent(in)  :: preserve_features
   logical,      allocatable, intent(out) :: vertex_locked(:)
   logical,      optional,    intent(in)  :: alive(:) !< Live facets (default: all; set after the first pass).
   integer(I4P), optional,    intent(in)  :: f_p(:)   !< Patch per facet slot: patch boundaries are locked (issue #66).
   integer(I4P), allocatable              :: e_v(:, :), e_facets(:, :)
   integer(I4P)                           :: ne, e
   real(R8P)                              :: cos_thr
   real(R8P)                              :: n1(3), n2(3), len1, len2
   logical, allocatable                   :: facet_alive(:)

   allocate(vertex_locked(nv), source=.false.)
   ! All input facets are alive before the first pass; later calls pass the live set.
   allocate(facet_alive(size(f_v, dim=2)), source=.true.)
   if (present(alive)) facet_alive = alive(1:size(f_v, dim=2))
   if (present(f_p)) then ! patch boundaries: an edge between facets of two patches (issue #66)
      call build_edges_with_facets(f_v=f_v, facet_alive=facet_alive, e_v=e_v, e_facets=e_facets, ne=ne)
      do e = 1, ne
         if (e_facets(1, e) == 0_I4P .or. e_facets(2, e) == 0_I4P) cycle
         if (f_p(e_facets(1, e)) /= f_p(e_facets(2, e))) then
            vertex_locked(e_v(1, e)) = .true.
            vertex_locked(e_v(2, e)) = .true.
         endif
      enddo
   endif
   if (.not. preserve_features) return
   if (.not. allocated(e_v)) call build_edges_with_facets(f_v=f_v, facet_alive=facet_alive, &
                                                         e_v=e_v, e_facets=e_facets, ne=ne)

   cos_thr = feature_cos(FEATURE_DIHEDRAL_DEG)

   do e = 1, ne
      if (e_facets(1, e) == 0_I4P .or. e_facets(2, e) == 0_I4P) then
         ! Boundary edge — lock both endpoints.
         vertex_locked(e_v(1, e)) = .true.
         vertex_locked(e_v(2, e)) = .true.
         cycle
      endif
      n1 = facet_normal_uv(f_v=f_v, vcoord=vcoord, f=e_facets(1, e))
      n2 = facet_normal_uv(f_v=f_v, vcoord=vcoord, f=e_facets(2, e))
      len1 = sqrt(n1(1)**2 + n1(2)**2 + n1(3)**2)
      len2 = sqrt(n2(1)**2 + n2(2)**2 + n2(3)**2)
      if (len1 < tiny(1._R8P) .or. len2 < tiny(1._R8P)) cycle
      n1 = n1 / len1 ; n2 = n2 / len2
      if (is_sharp_dihedral(n1, n2, cos_thr)) then   ! the predicate of fossil_feature_edges (issue #61)
         ! Sharp edge.
         vertex_locked(e_v(1, e)) = .true.
         vertex_locked(e_v(2, e)) = .true.
      endif
   enddo
   endsubroutine build_vertex_lock

   subroutine grow_lock(vertex_locked, new_size)
   !< Grow `vertex_locked` to length `new_size`, padding with `.false.`
   !< entries (newly-inserted midpoint vertices are always unlocked).
   logical, allocatable, intent(inout) :: vertex_locked(:)
   integer(I4P),         intent(in)    :: new_size
   logical, allocatable                :: new_lock(:)
   integer(I4P)                        :: old_size

   old_size = size(vertex_locked)
   if (new_size <= old_size) return
   allocate(new_lock(new_size), source=.false.)
   new_lock(1:old_size) = vertex_locked(1:old_size)
   call move_alloc(from=new_lock, to=vertex_locked)
   endsubroutine grow_lock

   ! ===========================================================================
   ! Straight crease runs (issue #92 WP5 c)
   ! ===========================================================================

   subroutine crease_runs(f_v, vcoord, facet_alive, nv, patched, f_p, slide, chord, redges, nre)
   !< The straight runs of the feature lines (issue #92 WP5 c): a run is a stretch of a feature polyline
   !< (`find_feature_edges`: sharp, boundary and non-manifold edges) between fixed vertices (corners, the ends of a
   !< non-manifold edge, the vertices on a patch boundary when `patched`); it is straight when its interior vertices
   !< lie within STRAIGHT_TOL of its length from its chord, and has no non-manifold edge. The interior vertices of a
   !< straight run may slide along it (`slide`, with the chord's ends in `chord`), and its edges (`redges`, sorted by
   !< (low, high)) may be collapsed: the collapse and relax passes then move the crease vertices along their line only.
   !< A curved feature line keeps its vertices (its input vertices carry the curve), as before.
   integer(I4P),              intent(in)  :: f_v(:, :)       !< Facet vertices.
   real(R8P),                 intent(in)  :: vcoord(:, :)    !< Vertex coordinates.
   logical,                   intent(in)  :: facet_alive(:)  !< Live facets.
   integer(I4P),              intent(in)  :: nv              !< Vertices used.
   logical,                   intent(in)  :: patched         !< More than one patch.
   integer(I4P),              intent(in)  :: f_p(:)          !< Patch per facet slot.
   logical,      allocatable, intent(out) :: slide(:)        !< Vertex may slide along its run [nv].
   real(R8P),    allocatable, intent(out) :: chord(:, :)     !< Run chord ends of a sliding vertex [6, nv].
   integer(I4P), allocatable, intent(out) :: redges(:, :)    !< Edges of the straight runs [2, nre], sorted.
   integer(I4P),              intent(out) :: nre             !< Run edges.
   integer(I4P), allocatable :: live(:), lf_v(:, :), fe(:, :), fk(:), cor(:), ps(:), pv(:), poly(:), tmp(:), order(:)
   integer(I4P), allocatable :: lo(:), hi(:)
   logical,      allocatable :: fixed(:), plock(:)
   integer(I4P)              :: nfe, ndeg, p, m, j, jf, a, q, i, c
   real(R8P)                 :: len, dev

   allocate(slide(nv), source=.false.)
   allocate(chord(6, nv), source=0._R8P)
   nre = 0_I4P
   allocate(redges(2, 0))
   live = pack([(i, i = 1, size(facet_alive))], facet_alive)
   lf_v = f_v(:, live)
   call find_feature_edges(f_v=lf_v, vcoord=vcoord(:, 1:nv), angle=FEATURE_DIHEDRAL_DEG, corner_angle=FEATURE_DIHEDRAL_DEG, &
                           include_boundary=.true., include_nonmanifold=.true., edges=fe, kinds=fk, corners=cor, &
                           polyline_start=ps, polyline_vertices=pv, degenerate=ndeg)
   nfe = size(fk)
   if (nfe == 0_I4P) return
   allocate(fixed(nv), source=.false.)
   fixed(cor) = .true.
   do j = 1, nfe
      if (fk(j) == FEATURE_EDGE_NONMANIFOLD) fixed(fe(:, j)) = .true.
   enddo
   if (patched) then
      call build_vertex_lock(f_v=f_v, vcoord=vcoord, nv=nv, preserve_features=.false., vertex_locked=plock, &
                             alive=facet_alive, f_p=f_p)
      fixed = fixed .or. plock(1:nv)
   endif
   allocate(lo(nfe), hi(nfe))
   do p = 1, size(ps) - 1
      poly = pv(ps(p):ps(p + 1) - 1)
      m = size(poly) - 1
      if (m < 2_I4P) cycle ! a single edge has no interior vertex
      if (poly(1) == poly(m + 1) .and. .not. fixed(poly(1))) then ! a loop starts at a fixed vertex, or is curved
         c = 0
         do j = 2, m
            if (fixed(poly(j))) then
               c = j ; exit
            endif
         enddo
         if (c == 0) cycle
         tmp = [poly(c:m + 1), poly(2:c)] ; call move_alloc(from=tmp, to=poly)
      endif
      a = 1
      do jf = 2, m + 1
         if (jf <= m) then
            if (.not. fixed(poly(jf))) cycle
         endif
         q = jf - a
         if (q >= 2_I4P .and. poly(a) /= poly(jf)) then
            len = norm2(vcoord(:, poly(jf)) - vcoord(:, poly(a)))
            dev = 0._R8P ; c = 0
            do i = 1, q - 1
               dev = max(dev, distance_to_segment(vcoord(:, poly(a + i)), vcoord(:, poly(a)), vcoord(:, poly(jf))))
            enddo
            do i = 1, q
               j = edge_index(fe, nfe, poly(a + i - 1), poly(a + i))
               if (j > 0_I4P) then
                  if (fk(j) == FEATURE_EDGE_NONMANIFOLD) c = 1
               endif
            enddo
            if (c == 0 .and. len > 0._R8P .and. dev <= STRAIGHT_TOL * len) then
               do i = 1, q - 1
                  slide(poly(a + i)) = .true.
                  chord(1:3, poly(a + i)) = vcoord(:, poly(a)) ; chord(4:6, poly(a + i)) = vcoord(:, poly(jf))
               enddo
               do i = 1, q ! a run edge is a feature edge: at most nfe of them
                  nre = nre + 1
                  lo(nre) = min(poly(a + i - 1), poly(a + i)) ; hi(nre) = max(poly(a + i - 1), poly(a + i))
               enddo
            endif
         endif
         a = jf
      enddo
   enddo
   if (nre == 0_I4P) return
   allocate(order(nre))
   do i = 1, nre
      order(i) = i
   enddo
   call qsort_he(he_lo=lo, he_hi=hi, order=order, lo=1_I4P, hi=nre)
   deallocate(redges) ; allocate(redges(2, nre))
   redges(1, :) = lo(order) ; redges(2, :) = hi(order)
   endsubroutine crease_runs

   subroutine apply_crease_relax(f_v, vcoord, facet_alive, slide, chord, redges, nre, reference_facet, reference_tree, &
                                 tolerance)
   !< Tangential relaxation of the crease vertices along their straight run (issue #92 WP5 c): a sliding vertex with
   !< its two run neighbours p, q moves to the point of its chord nearest to (p + q) / 2, kept between p and q (on an
   !< axis-aligned run the fixed coordinates stay bit for bit). The move is refused if a facet around the vertex would
   !< flip or keep less than SLIVER_FRACTION of its area vector (no new slivers), or if its fan would leave the input by
   !< more than `tolerance` (the error bound of the other passes).
   integer(I4P),           intent(in)    :: f_v(:, :)          !< Facet vertices.
   real(R8P),              intent(inout) :: vcoord(:, :)       !< Vertex coordinates.
   logical,                intent(in)    :: facet_alive(:)     !< Live facets.
   logical,                intent(in)    :: slide(:)           !< Sliding vertices.
   real(R8P),              intent(in)    :: chord(:, :)        !< Their chord ends.
   integer(I4P),           intent(in)    :: redges(:, :)       !< Run edges.
   integer(I4P),           intent(in)    :: nre                !< Run edges count.
   type(facet_object),     intent(in)    :: reference_facet(:) !< Input surface.
   type(aabb_tree_object), intent(in)    :: reference_tree     !< Its AABB tree.
   real(R8P),              intent(in)    :: tolerance          !< Error bound.
   integer(I4P), allocatable             :: v2f(:, :), v2f_count(:), nb(:, :), cnt(:)
   integer(I4P)                          :: nv, v, e, k, i, f
   real(R8P)                             :: a(3), u(3), t, tp, tq, target(3)
   logical                               :: bad

   nv = size(vcoord, dim=2)
   allocate(nb(2, nv), source=0_I4P)
   allocate(cnt(nv), source=0_I4P)
   do e = 1, nre
      do k = 1, 2
         v = redges(k, e)
         if (v > size(slide)) cycle
         if (.not. slide(v)) cycle
         cnt(v) = cnt(v) + 1
         if (cnt(v) <= 2) nb(cnt(v), v) = redges(3 - k, e)
      enddo
   enddo
   allocate(v2f_count(nv), source=0_I4P)
   allocate(v2f(MAX_VAL, nv), source=0_I4P)
   call build_v2f(f_v=f_v, facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count)
   do v = 1, min(nv, size(slide))
      if (.not. slide(v) .or. cnt(v) /= 2) cycle
      if (v2f_count(v) == 0_I4P .or. v2f_count(v) >= MAX_VAL) cycle
      a = chord(1:3, v) ; u = chord(4:6, v) - a
      if (.not. (dot_product(u, u) > 0._R8P)) cycle
      tp = dot_product(vcoord(:, nb(1, v)) - a, u) / dot_product(u, u)
      tq = dot_product(vcoord(:, nb(2, v)) - a, u) / dot_product(u, u)
      t = dot_product(0.5_R8P * (vcoord(:, nb(1, v)) + vcoord(:, nb(2, v))) - a, u) / dot_product(u, u)
      t = max(min(tp, tq), min(max(tp, tq), t))
      target = a + t * u
      bad = .false.
      do i = 1, v2f_count(v)
         f = v2f(i, v)
         if (.not. facet_alive(f)) cycle
         if (facet_shrinks(f_v=f_v, vcoord=vcoord, f=f, va=v, vb=v, target=target, fraction=SLIVER_FRACTION)) then
            bad = .true. ; exit
         endif
      enddo
      if (bad) cycle
      if (fan_off_reference(va=v, vb=v, f1=0_I4P, f2=0_I4P, target=target, f_v=f_v, vcoord=vcoord, &
                            facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count, reference_facet=reference_facet, &
                            reference_tree=reference_tree, tolerance=tolerance)) cycle
      vcoord(:, v) = target
   enddo
   endsubroutine apply_crease_relax

   pure function facet_shrinks(f_v, vcoord, f, va, vb, target, fraction) result(yes)
   !< Whether moving the vertices va and vb of facet f to `target` flips it or leaves it less than `fraction` of its
   !< area vector (projected on the old one): the sliver test of the crease moves and of the collapses with
   !< preserve_features (issue #92 WP5 c; `facet_would_flip` alone lets a facet fold flat).
   integer(I4P), intent(in) :: f_v(:, :), f, va, vb !< Facets, facet, moved vertices.
   real(R8P),    intent(in) :: vcoord(:, :)         !< Vertex coordinates.
   real(R8P),    intent(in) :: target(3)            !< New position.
   real(R8P),    intent(in) :: fraction             !< Smallest fraction kept.
   logical                  :: yes                  !< Refused.
   real(R8P)                :: p(3, 3), n_old(3), n_new(3)
   integer(I4P)             :: j

   p = vcoord(:, f_v(:, f))
   n_old = cross(p(:, 2) - p(:, 1), p(:, 3) - p(:, 1))
   do j = 1, 3
      if (f_v(j, f) == va .or. f_v(j, f) == vb) p(:, j) = target
   enddo
   n_new = cross(p(:, 2) - p(:, 1), p(:, 3) - p(:, 1))
   yes = dot_product(n_old, n_new) < fraction * dot_product(n_old, n_old)
   endfunction facet_shrinks

   pure function high_water(f_v) result(used)
   !< The last facet slot ever used (dead or alive): the slots beyond it are empty capacity (f_v = 0).
   integer(I4P), intent(in) :: f_v(:, :) !< Facet vertices.
   integer(I4P)             :: used      !< High-water mark.

   do used = size(f_v, 2), 1, -1
      if (f_v(1, used) /= 0_I4P) return
   enddo
   used = 0_I4P
   endfunction high_water

   pure function edge_index(e, ne, va, vb) result(j)
   !< Index of the edge (min(va, vb), max(va, vb)) in the list e(2, ne) sorted by (low, high), 0 if absent.
   integer(I4P), intent(in) :: e(:, :) !< Edges [2, ne], sorted.
   integer(I4P), intent(in) :: ne      !< Edges used.
   integer(I4P), intent(in) :: va, vb  !< End vertices.
   integer(I4P)             :: j       !< Index.
   integer(I4P)             :: lo, hi, l, r, md

   lo = min(va, vb) ; hi = max(va, vb)
   j = 0_I4P ; l = 1_I4P ; r = ne
   do while (l <= r)
      md = (l + r) / 2
      if (e(1, md) == lo .and. e(2, md) == hi) then
         j = md ; return
      elseif (e(1, md) < lo .or. (e(1, md) == lo .and. e(2, md) < hi)) then
         l = md + 1
      else
         r = md - 1
      endif
   enddo
   endfunction edge_index

   subroutine apply_split_pass(L, f_v, vcoord, facet_alive, nv, nf_alive, f_p, nsplit, rim)
   !< Walk every alive facet's edges; for each edge longer than 4*L/3, split
   !< by inserting a midpoint vertex and replacing the (up to 2) incident
   !< facets with sub-facets.
   !<
   !< Implementation strategy: rebuild the edge list at the start of each
   !< call (we don't maintain it across calls); iterate edges in order; for
   !< each over-length edge that hasn't already been "consumed" by an earlier
   !< split (i.e., both incident facets must still be alive), apply the
   !< split. After the pass, the working state has more facets and more
   !< vertices but is fully self-consistent for the next pass to consume.
   !<
   !< Growth: when more facets need to be added than the current capacity
   !< allows, we reallocate with 2× growth via `move_alloc`. Same for vertex
   !< arrays.
   real(R8P),                 intent(in)    :: L
   integer(I4P), allocatable, intent(inout) :: f_v(:, :)
   real(R8P),    allocatable, intent(inout) :: vcoord(:, :)
   logical,      allocatable, intent(inout) :: facet_alive(:)
   integer(I4P),              intent(inout) :: nv
   integer(I4P),              intent(inout) :: nf_alive
   integer(I4P), allocatable, intent(inout), optional :: f_p(:) !< Patch per facet slot (issue #66).
   integer(I4P),              intent(out),   optional :: nsplit       !< Splits made.
   type(rim_t),               intent(inout), optional :: rim          !< Rim of an open surface (issue #129).
   integer(I4P), allocatable                :: e_v(:, :), e_facets(:, :)
   integer(I4P)                             :: ne, e, va, vb, f1, f2, w1, w2, vm, used
   integer(I4P)                             :: run, left, right !< Run of a rim edge, its ends along it.
   real(R8P)                                :: thr, dx, dy, dz, len_e
   real(R8P)                                :: x(3), s   !< New vertex, its arc length on the rim.
   logical                                  :: on_rim    !< The edge is on the rim.

   thr = (4._R8P / 3._R8P) * L

   ! `used` is the high-water-mark slot index in f_v / facet_alive: the new
   ! facets go after the last slot used. Starting from the capacity doubled
   ! the arrays at every pass that split an edge (#128).
   used = high_water(f_v)
   if (present(nsplit)) nsplit = 0_I4P

   call build_edges_with_facets(f_v=f_v, facet_alive=facet_alive, &
                                 e_v=e_v, e_facets=e_facets, ne=ne)

   do e = 1, ne
      va = e_v(1, e) ; vb = e_v(2, e)
      f1 = e_facets(1, e) ; f2 = e_facets(2, e)
      if (f1 > 0_I4P) then
         if (.not. facet_alive(f1)) cycle
      endif
      if (f2 > 0_I4P) then
         if (.not. facet_alive(f2)) cycle
      endif
      dx = vcoord(1, va) - vcoord(1, vb)
      dy = vcoord(2, va) - vcoord(2, vb)
      dz = vcoord(3, va) - vcoord(3, vb)
      len_e = sqrt(dx*dx + dy*dy + dz*dz)
      if (len_e <= thr) cycle
      if (present(nsplit)) nsplit = nsplit + 1_I4P
      x = 0.5_R8P * (vcoord(:, va) + vcoord(:, vb))
      on_rim = .false.
      if (present(rim)) on_rim = rim%active .and. f2 == 0_I4P
      if (on_rim) then ! the new vertex goes onto the input rim, unless it would fold the facet
         call rim_split_plan(rim=rim, vcoord=vcoord, va=va, vb=vb, run=run, left=left, right=right, s=s, x=x)
         if (facet_shrinks(f_v=f_v, vcoord=vcoord, f=f1, va=va, vb=va, target=x, fraction=0.5_R8P * SLIVER_FRACTION) .or. &
             facet_shrinks(f_v=f_v, vcoord=vcoord, f=f1, va=vb, vb=vb, target=x, fraction=0.5_R8P * SLIVER_FRACTION)) &
            x = 0.5_R8P * (vcoord(:, va) + vcoord(:, vb))
      endif
      call append_vertex(vcoord=vcoord, nv=nv, x=x(1), y=x(2), z=x(3), v_idx=vm)
      if (on_rim) call rim_split_apply(rim=rim, vm=vm, run=run, left=left, right=right, s=s)
      if (f1 > 0_I4P) then
         w1 = facet_apex(f_v=f_v, f=f1, va=va, vb=vb)
         call replace_facet_with_split(f_v=f_v, facet_alive=facet_alive, nf_alive=nf_alive, &
                                       used=used, f_old=f1, va=va, vb=vb, vm=vm, w=w1, f_p=f_p)
      endif
      if (f2 > 0_I4P) then
         w2 = facet_apex(f_v=f_v, f=f2, va=va, vb=vb)
         call replace_facet_with_split(f_v=f_v, facet_alive=facet_alive, nf_alive=nf_alive, &
                                       used=used, f_old=f2, va=va, vb=vb, vm=vm, w=w2, f_p=f_p)
      endif
   enddo
   endsubroutine apply_split_pass

   ! ===========================================================================
   ! Step 4: collapse pass
   ! ===========================================================================

   subroutine apply_collapse_pass(L, f_v, vcoord, facet_alive, nf_alive, vertex_locked, reference_facet, reference_tree, &
                                  slide, redges, nre, rim)
   !< Walk every alive edge; for each edge shorter than 4*L/5, attempt the
   !< collapse with normal-flip / duplicate-vertex / non-manifold safety
   !< checks. Vertex `va` (lower id) is kept and moved to the collapse
   !< target; `vb` is removed.
   !<
   !< Locked-vertex handling: if BOTH endpoints are locked, skip (can't
   !< merge two distinct features). If ONE endpoint is locked, it is the one
   !< kept and the target is its position (so the feature stays put, and the
   !< lock stays with the vertex that carries it).
   !< Otherwise, target is the edge midpoint.
   !<
   !< With `slide`/`redges` (straight crease runs, issue #92 WP5 c), an edge of a straight run whose ends are both
   !< locked collapses too when one end may slide: onto the fixed end, or to the midpoint of two sliding ends (on the
   !< run's line), with every check below, and no facet of the new fan may keep less than SLIVER_FRACTION of its area
   !< vector (`facet_would_flip` alone let facets fold flat between three crease vertices).
   !<
   !< With the reference surface, a collapse whose new fan leaves it by more
   !< than REMESH_ERROR_TOL * L is refused (issue #91).
   !<
   !< With an active `rim` (open surface, issue #129) a rim edge collapses along the input rim (`rim_merge_plan`), and an
   !< edge with one end on the rim collapses onto that end; no facet around a rim vertex may keep less than
   !< SLIVER_FRACTION of its area vector (along a straight rim the facets would fold flat onto it).
   !<
   !< One collapse per vertex per pass (issue #79): a collapse leaves the
   !< incidence lists of its two endpoints stale (they are rebuilt by the
   !< next pass), so an edge with an endpoint already collapsed waits.
   real(R8P),                 intent(in)    :: L
   integer(I4P), allocatable, intent(inout) :: f_v(:, :)
   real(R8P),    allocatable, intent(inout) :: vcoord(:, :)
   logical,      allocatable, intent(inout) :: facet_alive(:)
   integer(I4P),              intent(inout) :: nf_alive
   logical,                   intent(in)    :: vertex_locked(:)
   type(facet_object),        intent(in), optional :: reference_facet(:) !< Input surface (error bound, issue #91).
   type(aabb_tree_object),    intent(in), optional :: reference_tree     !< Its AABB tree.
   logical,                   intent(in), optional :: slide(:)           !< Crease vertices sliding along a run.
   integer(I4P),              intent(in), optional :: redges(:, :)       !< Straight run edges, sorted.
   integer(I4P),              intent(in), optional :: nre                !< Their count.
   type(rim_t),               intent(inout), optional :: rim             !< Rim of an open surface (issue #129).
   integer(I4P), allocatable                :: e_v(:, :), e_facets(:, :)
   integer(I4P), allocatable                :: v2f_count(:), v2f(:, :)
   integer(I4P)                             :: kr, k2
   real(R8P), allocatable                   :: min_fraction !< Sliver bound, with preserve_features only (WP5 c).
   integer(I4P)                             :: ne, e, va, vb, f1, f2, nv
   real(R8P)                                :: thr, dx, dy, dz, len_e
   real(R8P)                                :: target(3)
   logical                                  :: lock_va, lock_vb, collapsed, slide_va, slide_vb
   logical                                  :: has_rim, possible !< Open surface, rim collapse allowed.
   real(R8P)                                :: s                 !< Arc length on the rim.
   logical,      allocatable                :: on_boundary(:), touched(:)

   thr = (4._R8P / 5._R8P) * L
   if (present(slide)) min_fraction = SLIVER_FRACTION ! an unallocated allocatable is an absent optional actual
   has_rim = .false. ; if (present(rim)) has_rim = rim%active

   nv = size(vcoord, dim=2)
   allocate(v2f_count(nv), source=0_I4P)
   allocate(v2f(MAX_VAL, nv), source=0_I4P)
   call build_v2f(f_v=f_v, facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count)

   call build_edges_with_facets(f_v=f_v, facet_alive=facet_alive, &
                                 e_v=e_v, e_facets=e_facets, ne=ne)
   allocate(on_boundary(nv), touched(nv), source=.false.)
   do e = 1, ne
      if (e_facets(2, e) == 0_I4P) then
         on_boundary(e_v(1, e)) = .true. ; on_boundary(e_v(2, e)) = .true.
      endif
   enddo

   if (has_rim) then ! the rim edges first: to their middle along the rim, or to either end (issue #129)
      do e = 1, ne
         if (e_facets(2, e) /= 0_I4P) cycle
         if (touched(e_v(1, e)) .or. touched(e_v(2, e))) cycle
         if (norm2(vcoord(:, e_v(1, e)) - vcoord(:, e_v(2, e))) >= thr) cycle
         do k2 = 1, 3
            call rim_merge_plan(rim=rim, vcoord=vcoord, va=e_v(1, e), vb=e_v(2, e), attempt=k2, keep=va, remove=vb, &
                                s=s, x=target, possible=possible)
            if (.not. possible) cycle
            call try_collapse_edge(va=va, vb=vb, f1=e_facets(1, e), f2=0_I4P, target=target, &
                                   f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                                   v2f=v2f, v2f_count=v2f_count, nf_alive=nf_alive, &
                                   on_boundary=on_boundary, high=(4._R8P / 3._R8P) * L, collapsed=collapsed, &
                                   reference_facet=reference_facet, reference_tree=reference_tree, &
                                   tolerance=REMESH_ERROR_TOL * L, min_fraction=SLIVER_FRACTION, along_rim=.true.)
            if (.not. collapsed) cycle
            call rim_merge_apply(rim=rim, keep=va, remove=vb, s=s)
            touched(va) = .true. ; touched(vb) = .true.
            exit
         enddo
      enddo
   endif

   do e = 1, ne
      va = e_v(1, e) ; vb = e_v(2, e)
      if (touched(va) .or. touched(vb)) cycle
      f1 = e_facets(1, e) ; f2 = e_facets(2, e)
      if (f1 > 0_I4P) then ; if (.not. facet_alive(f1)) cycle ; endif
      if (f2 > 0_I4P) then ; if (.not. facet_alive(f2)) cycle ; endif
      ! Length test.
      dx = vcoord(1, va) - vcoord(1, vb)
      dy = vcoord(2, va) - vcoord(2, vb)
      dz = vcoord(3, va) - vcoord(3, vb)
      len_e = sqrt(dx*dx + dy*dy + dz*dz)
      if (len_e >= thr) cycle
      if (has_rim) then
         if (f2 == 0_I4P) cycle ! done
         if (allocated(min_fraction)) deallocate(min_fraction)
         if (rim%on(va) .or. rim%on(vb)) min_fraction = SLIVER_FRACTION
      endif
      kr = 0_I4P ; if (present(redges)) kr = edge_index(redges, nre, va, vb)
      ! Lock-aware target choice.
      lock_va = (va <= size(vertex_locked))
      if (lock_va) lock_va = vertex_locked(va)
      lock_vb = (vb <= size(vertex_locked))
      if (lock_vb) lock_vb = vertex_locked(vb)
      if (has_rim) then ! an interior edge: its end on the rim stays
         lock_va = lock_va .or. rim%on(va) ; lock_vb = lock_vb .or. rim%on(vb)
      endif
      slide_va = .false. ; slide_vb = .false.
      if (lock_va .and. lock_vb .and. present(slide)) then ! along a straight crease run (issue #92 WP5 c)
         if (kr > 0_I4P) then
            if (va <= size(slide)) slide_va = slide(va)
            if (vb <= size(slide)) slide_vb = slide(vb)
         endif
      endif
      if (lock_va .and. lock_vb .and. .not. (slide_va .or. slide_vb)) cycle  ! can't merge two distinct features
      if (slide_va .and. slide_vb) then ! two crease vertices: the midpoint, on the run's line
         lock_va = .false. ; lock_vb = .false.
      elseif (slide_va) then            ! keep the fixed end
         lock_va = .false.
      elseif (slide_vb) then
         lock_vb = .false.
      endif
      if (lock_vb) then                 ! keep the locked endpoint
         va = e_v(2, e) ; vb = e_v(1, e)
         lock_va = .true.
      endif
      if (lock_va) then
         target = vcoord(:, va)
      else
         target(1) = 0.5_R8P * (vcoord(1, va) + vcoord(1, vb))
         target(2) = 0.5_R8P * (vcoord(2, va) + vcoord(2, vb))
         target(3) = 0.5_R8P * (vcoord(3, va) + vcoord(3, vb))
      endif
      call try_collapse_edge(va=va, vb=vb, f1=f1, f2=f2, target=target, &
                              f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                              v2f=v2f, v2f_count=v2f_count, nf_alive=nf_alive, &
                              on_boundary=on_boundary, high=(4._R8P / 3._R8P) * L, collapsed=collapsed, &
                              reference_facet=reference_facet, reference_tree=reference_tree, &
                              tolerance=REMESH_ERROR_TOL * L, min_fraction=min_fraction)
      if (.not. collapsed .and. slide_va .and. slide_vb) then ! two crease vertices: either end, if not the midpoint
         do k2 = 1, 2
            if (k2 == 2) then
               va = e_v(2, e) ; vb = e_v(1, e)
            endif
            call try_collapse_edge(va=va, vb=vb, f1=f1, f2=f2, target=vcoord(:, va), &
                                   f_v=f_v, vcoord=vcoord, facet_alive=facet_alive, &
                                   v2f=v2f, v2f_count=v2f_count, nf_alive=nf_alive, &
                                   on_boundary=on_boundary, high=(4._R8P / 3._R8P) * L, collapsed=collapsed, &
                                   reference_facet=reference_facet, reference_tree=reference_tree, &
                                   tolerance=REMESH_ERROR_TOL * L, min_fraction=min_fraction)
            if (collapsed) exit
         enddo
      endif
      if (collapsed) then
         touched(va) = .true. ; touched(vb) = .true.
      endif
   enddo
   endsubroutine apply_collapse_pass

   subroutine build_v2f(f_v, facet_alive, v2f, v2f_count)
   !< Populate the rectangular per-vertex facet incidence array. Caller has
   !< pre-allocated `v2f(MAX_VAL, nv)` and `v2f_count(nv)`.
   !<
   !< If a vertex's valence exceeds MAX_VAL, the overflow facets are
   !< silently dropped from the incidence list. This is acceptable for the
   !< MVP because (a) typical mesh valences are ≤ 12; (b) safety checks
   !< that consume v2f are conservative — missing an incidence means
   !< MISSING a normal-flip check on that facet, which biases toward
   !< over-rejection of safe collapses, not under-rejection of unsafe
   !< ones. Production code would grow MAX_VAL or use packed arrays.
   integer(I4P), intent(in)    :: f_v(:, :)
   logical,      intent(in)    :: facet_alive(:)
   integer(I4P), intent(inout) :: v2f(:, :), v2f_count(:)
   integer(I4P)                :: f, k, v, slot

   do f = 1, size(facet_alive)
      if (.not. facet_alive(f)) cycle
      do k = 1, 3
         v = f_v(k, f)
         if (v <= 0_I4P .or. v > size(v2f_count)) cycle
         if (v2f_count(v) >= MAX_VAL) cycle  ! overflow — drop silently
         slot = v2f_count(v) + 1
         v2f(slot, v) = f
         v2f_count(v) = slot
      enddo
   enddo
   endsubroutine build_v2f

   subroutine try_collapse_edge(va, vb, f1, f2, target, &
                                 f_v, vcoord, facet_alive, v2f, v2f_count, nf_alive, on_boundary, high, &
                                 collapsed, reference_facet, reference_tree, tolerance, min_fraction, along_rim)
   !< Attempt to collapse edge (va, vb) to position `target`. Runs the
   !< topological checks (the edge has exactly its facets f1, f2; not an
   !< interior edge between two boundary vertices; not a tetrahedron; the
   !< link condition), then the geometric ones (no edge longer than `high`
   !< at the target, Botsch & Kobbelt 2004; normal-flip on facets touching
   !< va or vb; duplicate-vertex) and applies the collapse if all pass.
   !<
   !< Convention: keep va (lower id), remove vb. The 2 shared facets get
   !< killed; all other vb-incident facets get their vb slot rewritten to
   !< va. Connectivity arrays (v2f, v2f_count) are NOT incrementally
   !< updated — the next pass (which rebuilds them) will see the new
   !< topology cleanly.
   integer(I4P), intent(in)            :: va, vb, f1, f2
   real(R8P),    intent(in)            :: target(3)
   integer(I4P), intent(inout)         :: f_v(:, :)
   real(R8P),    intent(inout)         :: vcoord(:, :)
   logical,      intent(inout)         :: facet_alive(:)
   integer(I4P), intent(in)            :: v2f(:, :), v2f_count(:)
   integer(I4P), intent(inout)         :: nf_alive
   logical,      intent(in)            :: on_boundary(:)  !< Vertex on a boundary edge.
   real(R8P),    intent(in)            :: high            !< Longest edge a collapse may create (4L/3).
   logical,      intent(out)           :: collapsed       !< The collapse was applied.
   type(facet_object),     intent(in), optional :: reference_facet(:) !< Input surface (error bound, issue #91).
   type(aabb_tree_object), intent(in), optional :: reference_tree     !< Its AABB tree.
   real(R8P),              intent(in), optional :: tolerance          !< Largest distance of the new fan from the input.
   real(R8P),              intent(in), optional :: min_fraction       !< A facet of the new fan must keep this fraction
                                                                      !< of its area vector (no slivers, WP5 c).
   logical,                intent(in), optional :: along_rim          !< A rim edge of an open surface (issue #129).
   logical                             :: closed_test                 !< Topology 3 applies.
   integer(I4P)                        :: i, f, j, k, w, w1, w2, na, nb
   logical                             :: would_flip, would_dup, would_nonmanifold

   collapsed = .false.
   if (vb < 1_I4P .or. vb > size(v2f_count)) return  ! defensive
   if (va < 1_I4P .or. va > size(v2f_count)) return  ! defensive
   if (f1 <= 0_I4P) return
   ! An incidence list at its cap may have dropped facets: the checks below would be incomplete.
   if (v2f_count(va) >= MAX_VAL .or. v2f_count(vb) >= MAX_VAL) return

   ! Topology 1: the edge is shared by f1 (and f2) only; a non-manifold edge is not collapsed.
   k = 0_I4P ; na = 0_I4P
   do i = 1, v2f_count(va)
      f = v2f(i, va)
      if (.not. facet_alive(f)) cycle
      na = na + 1
      if (any(f_v(:, f) == vb)) k = k + 1
   enddo
   if (k /= merge(2_I4P, 1_I4P, f2 > 0_I4P)) return
   ! Topology 2: an interior edge between two boundary vertices would pinch the surface.
   if (f2 > 0_I4P .and. on_boundary(va) .and. on_boundary(vb)) return
   ! Topology 3: both endpoints of valence 3 (a tetrahedron): the collapse leaves two coincident facets.
   nb = 0_I4P
   do i = 1, v2f_count(vb)
      if (facet_alive(v2f(i, vb))) nb = nb + 1
   enddo
   closed_test = .true. ; if (present(along_rim)) closed_test = .not. along_rim
   if (closed_test) then
      if (na <= 3_I4P .and. nb <= 3_I4P) return
   else ! a regular rim vertex has 3 facets: only a facet alone cannot lose its edge (issue #129)
      if (na <= 1_I4P .and. nb <= 1_I4P) return
   endif
   ! The apexes of the two collapsing facets: the only vertices va and vb may share (issue #79).
   w1 = facet_apex(f_v=f_v, f=f1, va=va, vb=vb)
   w2 = 0_I4P ; if (f2 > 0_I4P) w2 = facet_apex(f_v=f_v, f=f2, va=va, vb=vb)

   ! Safety check 0: no edge from the target to a neighbour of va or vb longer than `high`, or the next split pass
   ! undoes the collapse (Botsch & Kobbelt 2004).
   do i = 1, v2f_count(va) + v2f_count(vb)
      if (i <= v2f_count(va)) then
         f = v2f(i, va)
      else
         f = v2f(i - v2f_count(va), vb)
      endif
      if (.not. facet_alive(f)) cycle
      do j = 1, 3
         w = f_v(j, f)
         if (w == va .or. w == vb) cycle
         if (norm2(vcoord(:, w) - target) > high) return
      enddo
   enddo

   ! Safety check 1: normal-flip on every facet touching va or vb (other
   ! than the 2 shared ones which get deleted).
   would_flip = .false.
   do i = 1, v2f_count(vb)
      f = v2f(i, vb)
      if (f == f1 .or. f == f2) cycle
      if (.not. facet_alive(f)) cycle
      if (facet_would_flip(f_v=f_v, vcoord=vcoord, f=f, va=va, vb=vb, target=target)) then
         would_flip = .true. ; exit
      endif
      if (present(min_fraction)) then
         if (facet_shrinks(f_v=f_v, vcoord=vcoord, f=f, va=va, vb=vb, target=target, fraction=min_fraction)) then
            would_flip = .true. ; exit
         endif
      endif
   enddo
   if (would_flip) return
   do i = 1, v2f_count(va)
      f = v2f(i, va)
      if (f == f1 .or. f == f2) cycle
      if (.not. facet_alive(f)) cycle
      ! Skip facets that ALSO touch vb — already checked above.
      if (any(f_v(:, f) == vb)) cycle
      if (facet_would_flip(f_v=f_v, vcoord=vcoord, f=f, va=va, vb=vb, target=target)) then
         would_flip = .true. ; exit
      endif
      if (present(min_fraction)) then
         if (facet_shrinks(f_v=f_v, vcoord=vcoord, f=f, va=va, vb=vb, target=target, fraction=min_fraction)) then
            would_flip = .true. ; exit
         endif
      endif
   enddo
   if (would_flip) return

   ! Safety check 2: duplicate-vertex.
   would_dup = .false.
   do i = 1, v2f_count(vb)
      f = v2f(i, vb)
      if (f == f1 .or. f == f2) cycle
      if (.not. facet_alive(f)) cycle
      k = 0_I4P
      do j = 1, 3
         if (f_v(j, f) == va .or. f_v(j, f) == vb) k = k + 1
      enddo
      if (k >= 2_I4P) then ; would_dup = .true. ; exit ; endif
   enddo
   if (would_dup) return

   ! Safety check 3: non-manifold (1-ring intersection, the link condition).
   ! For each w that's a neighbor of vb (via shared facets in v2f) and that
   ! is NOT one of the shared apexes w1, w2, check if w is also a neighbor of va.
   ! If so, collapse would create duplicate edge (va, w). The apexes neighbour
   ! both va and vb through the other facets of the ring; before issue #79
   ! they were not skipped and almost every collapse was rejected.
   would_nonmanifold = .false.
   do i = 1, v2f_count(vb)
      f = v2f(i, vb)
      if (f == f1 .or. f == f2) cycle
      if (.not. facet_alive(f)) cycle
      do j = 1, 3
         w = f_v(j, f)
         if (w == va .or. w == vb .or. w == w1 .or. w == w2) cycle
         if (vertex_neighbor_of(va=va, w=w, f_v=f_v, v2f=v2f, v2f_count=v2f_count, &
                                facet_alive=facet_alive, exclude1=f1, exclude2=f2)) then
            would_nonmanifold = .true. ; exit
         endif
      enddo
      if (would_nonmanifold) exit
   enddo
   if (would_nonmanifold) return

   ! Safety check 4 (issue #91): the fan around the merged vertex stays within `tolerance` of the input surface.
   if (present(reference_facet) .and. present(reference_tree) .and. present(tolerance)) then
      if (fan_off_reference(va=va, vb=vb, f1=f1, f2=f2, target=target, f_v=f_v, vcoord=vcoord, &
                            facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count, &
                            reference_facet=reference_facet, reference_tree=reference_tree, &
                            tolerance=tolerance)) return
   endif

   ! All checks passed — apply.
   vcoord(:, va) = target
   do i = 1, v2f_count(vb)
      f = v2f(i, vb)
      if (f == f1 .or. f == f2) cycle
      if (.not. facet_alive(f)) cycle
      do j = 1, 3
         if (f_v(j, f) == vb) f_v(j, f) = va
      enddo
   enddo
   if (f1 > 0_I4P) then ; facet_alive(f1) = .false. ; nf_alive = nf_alive - 1 ; endif
   if (f2 > 0_I4P) then ; facet_alive(f2) = .false. ; nf_alive = nf_alive - 1 ; endif
   collapsed = .true.
   endsubroutine try_collapse_edge

   function fan_off_reference(va, vb, f1, f2, target, f_v, vcoord, facet_alive, v2f, v2f_count, &
                              reference_facet, reference_tree, tolerance) result(off)
   !< Whether the facets around the vertex merged at `target` move off the input surface by more than `tolerance`
   !< (issue #91, the approximation-error test of Dunyach et al. 2013). Each new facet is sampled at its centroid and at
   !< its three edge midpoints, the target itself too; a sample with no input facet within `tolerance` (the tree search
   !< is bounded by it) rejects the change. With vb = va and f1 = f2 = 0 it tests the fan of va moved to `target`.
   integer(I4P),           intent(in) :: va, vb, f1, f2         !< Edge, its facets.
   real(R8P),              intent(in) :: target(3)              !< Merged position.
   integer(I4P),           intent(in) :: f_v(:, :)              !< Facet vertices.
   real(R8P),              intent(in) :: vcoord(:, :)           !< Vertex coordinates.
   logical,                intent(in) :: facet_alive(:)         !< Live facets.
   integer(I4P),           intent(in) :: v2f(:, :), v2f_count(:) !< Vertex-facet incidence.
   type(facet_object),     intent(in) :: reference_facet(:)     !< Input surface.
   type(aabb_tree_object), intent(in) :: reference_tree         !< Its AABB tree.
   real(R8P),              intent(in) :: tolerance              !< Largest distance allowed.
   logical                            :: off                    !< A sample is farther than `tolerance`.
   real(R8P)                          :: p(3, 3)                !< New facet corners.
   integer(I4P)                       :: i, j, f, v             !< Counters.

   off = .not. near_reference(target, reference_facet, reference_tree, tolerance)
   if (off) return
   do i = 1, v2f_count(va) + merge(0_I4P, v2f_count(vb), vb == va)
      if (i <= v2f_count(va)) then
         f = v2f(i, va)
      else
         f = v2f(i - v2f_count(va), vb)
      endif
      if (f == f1 .or. f == f2 .or. .not. facet_alive(f)) cycle
      do j = 1, 3
         v = f_v(j, f)
         if (v == va .or. v == vb) then
            p(:, j) = target
         else
            p(:, j) = vcoord(:, v)
         endif
      enddo
      if (triangle_off_reference(p, reference_facet, reference_tree, tolerance)) then
         off = .true. ; return
      endif
   enddo
   endfunction fan_off_reference

   function triangle_off_reference(p, reference_facet, reference_tree, tolerance) result(off)
   !< Whether a sample of the triangle p (centroid, edge midpoints) is farther than `tolerance` from the input.
   real(R8P),              intent(in) :: p(3, 3)            !< Corners.
   type(facet_object),     intent(in) :: reference_facet(:) !< Input surface.
   type(aabb_tree_object), intent(in) :: reference_tree     !< Its AABB tree.
   real(R8P),              intent(in) :: tolerance          !< Distance bound.
   logical                            :: off                !< A sample is off.
   integer(I4P)                       :: j                  !< Counter.

   off = .not. near_reference((p(:, 1) + p(:, 2) + p(:, 3)) / 3._R8P, reference_facet, reference_tree, tolerance)
   do j = 1, 3
      if (off) return
      off = .not. near_reference(0.5_R8P * (p(:, j) + p(:, mod(j, 3) + 1)), reference_facet, reference_tree, tolerance)
   enddo
   endfunction triangle_off_reference

   function near_reference(q, reference_facet, reference_tree, tolerance) result(near)
   !< Whether the input surface has a facet within `tolerance` of q (tree search bounded by tolerance^2).
   real(R8P),              intent(in) :: q(3)               !< Point.
   type(facet_object),     intent(in) :: reference_facet(:) !< Input surface.
   type(aabb_tree_object), intent(in) :: reference_tree     !< Its AABB tree.
   real(R8P),              intent(in) :: tolerance          !< Distance bound.
   logical                            :: near               !< Within the bound.
   real(R8P)                          :: d2                 !< Squared distance found.
   integer(I4P)                       :: cf, cr             !< Closest facet, region.

   call reference_tree%distance_tree_with_region(facet=reference_facet, point=vector_R8P(q(1), q(2), q(3)), &
                                                 distance=d2, closest_facet=cf, closest_region=cr, &
                                                 max_distance2=tolerance**2)
   near = cf > 0_I4P
   endfunction near_reference

   pure function facet_would_flip(f_v, vcoord, f, va, vb, target) result(yes)
   !< True iff replacing va or vb with `target` in facet f would invert its
   !< face normal relative to the current orientation.
   integer(I4P), intent(in) :: f_v(:, :), f, va, vb
   real(R8P),    intent(in) :: vcoord(:, :), target(3)
   logical                  :: yes
   real(R8P)                :: p1(3), p2(3), p3(3), q1(3), q2(3), q3(3)
   real(R8P)                :: n_old(3), n_new(3)
   integer(I4P)             :: vrt(3), j
   real(R8P)                :: p_new(3)

   vrt = f_v(:, f)
   p1 = vcoord(:, vrt(1)) ; p2 = vcoord(:, vrt(2)) ; p3 = vcoord(:, vrt(3))
   n_old = cross(p2 - p1, p3 - p1)
   q1 = p1 ; q2 = p2 ; q3 = p3
   do j = 1, 3
      if (vrt(j) == va .or. vrt(j) == vb) then
         p_new = target
         if (j == 1) q1 = p_new
         if (j == 2) q2 = p_new
         if (j == 3) q3 = p_new
      endif
   enddo
   n_new = cross(q2 - q1, q3 - q1)
   yes = (n_old(1)*n_new(1) + n_old(2)*n_new(2) + n_old(3)*n_new(3) < 0._R8P)
   endfunction facet_would_flip

   pure function cross(a, b) result(c)
   real(R8P), intent(in) :: a(3), b(3)
   real(R8P)             :: c(3)
   c(1) = a(2)*b(3) - a(3)*b(2)
   c(2) = a(3)*b(1) - a(1)*b(3)
   c(3) = a(1)*b(2) - a(2)*b(1)
   endfunction cross

   pure function vertex_neighbor_of(va, w, f_v, v2f, v2f_count, facet_alive, exclude1, exclude2) result(yes)
   !< True iff vertex w shares a facet with vertex va (excluding facets
   !< exclude1 and exclude2). Used by the collapse non-manifold check.
   integer(I4P), intent(in) :: va, w, f_v(:, :), v2f(:, :), v2f_count(:), exclude1, exclude2
   logical,      intent(in) :: facet_alive(:)
   logical                  :: yes
   integer(I4P)             :: i, f

   yes = .false.
   if (va < 1_I4P .or. va > size(v2f_count)) return
   do i = 1, v2f_count(va)
      f = v2f(i, va)
      if (f == exclude1 .or. f == exclude2) cycle
      if (.not. facet_alive(f)) cycle
      if (any(f_v(:, f) == w)) then ; yes = .true. ; return ; endif
   enddo
   endfunction vertex_neighbor_of

   ! ===========================================================================
   ! Step 5: edge flip pass
   ! ===========================================================================

   subroutine apply_flip_pass(f_v, vcoord, facet_alive, vertex_locked, reference_facet, reference_tree, tolerance, rim)
   !< Walk every interior edge (one shared by exactly 2 facets); flip the
   !< diagonal of the resulting quad if doing so reduces the total deviation
   !< from the target valence (6 for interior vertices) AND the post-flip
   !< triangles are geometrically valid (no normal flip, no degenerate area)
   !< AND the new diagonal doesn't duplicate an existing edge AND none of
   !< the four involved vertices is locked (locked vertices anchor sharp
   !< features; flipping an edge incident to one risks moving a feature)
   !< AND, with the reference surface, the two new facets stay within
   !< `tolerance` of it, unless the old ones did not (issue #91: a flip across
   !< a crease cuts it).
   !<
   !< With an active `rim` (open surface, issue #129) the target valence of a rim vertex is 4, and no flip joins two rim
   !< vertices by an interior edge (a facet with all its vertices on the rim, flat on a straight one).
   !<
   !< Convention for the flip: edge `(va, vb)` shared by facets `f1` and
   !< `f2` with apexes `w1` and `w2` becomes edge `(w1, w2)`; the new facets
   !< are `(va, w2, w1)` and `(vb, w1, w2)`. CCW orientation is preserved
   !< when the original facets were CCW.
   !<
   !< Each flip changes valences by:
   !<   val(va) -= 1, val(vb) -= 1, val(w1) += 1, val(w2) += 1.
   !<
   !< Maintains a side `new_edges` list of (w1, w2) pairs created during
   !< this pass. The duplicate-edge check consults both `e_v` (initial) and
   !< the side list, preventing two flips in the same pass from creating
   !< two copies of the same diagonal (which would produce a non-manifold
   !< edge with 4+ incident facets after both flips applied).
   integer(I4P), intent(inout) :: f_v(:, :)
   real(R8P),    intent(in)    :: vcoord(:, :)
   logical,      intent(inout) :: facet_alive(:)
   logical,      intent(in)    :: vertex_locked(:)
   type(facet_object),     intent(in), optional :: reference_facet(:) !< Input surface (error bound, issue #91).
   type(aabb_tree_object), intent(in), optional :: reference_tree     !< Its AABB tree.
   real(R8P),              intent(in), optional :: tolerance          !< Error bound.
   type(rim_t),            intent(in), optional :: rim                !< Rim of an open surface (issue #129).
   integer(I4P), allocatable   :: e_v(:, :), e_facets(:, :), valence(:)
   integer(I4P), allocatable   :: want(:) !< Target valence of a vertex.
   integer(I4P), allocatable   :: new_edges(:, :)
   integer(I4P)                :: n_new
   integer(I4P)                :: ne, e, va, vb, f1, f2, w1, w2, nv
   integer(I4P)                :: dev_before, dev_after
   logical                     :: any_locked

   nv = size(vcoord, dim=2)
   call build_edges_with_facets(f_v=f_v, facet_alive=facet_alive, &
                                 e_v=e_v, e_facets=e_facets, ne=ne)
   call compute_valences(e_v=e_v, ne=ne, nv=nv, valence=valence)
   allocate(want(nv), source=6_I4P)
   if (present(rim)) then
      if (rim%active) then
         where (rim%on(1:nv)) want = 4_I4P
      endif
   endif
   ! Side list of edges created this pass. Worst case 1 per scanned edge.
   allocate(new_edges(2, ne), source=0_I4P)
   n_new = 0_I4P

   do e = 1, ne
      f1 = e_facets(1, e) ; f2 = e_facets(2, e)
      if (f1 == 0_I4P .or. f2 == 0_I4P) cycle
      if (.not. facet_alive(f1)) cycle
      if (.not. facet_alive(f2)) cycle
      va = e_v(1, e) ; vb = e_v(2, e)
      ! Validity: a previous flip in this pass may have mutated f1 or f2's
      ! vertex set such that (va, vb) is no longer their shared edge. Skip
      ! if so — `e_v`/`e_facets` are stale for this edge.
      if (.not. (any(f_v(:, f1) == va) .and. any(f_v(:, f1) == vb))) cycle
      if (.not. (any(f_v(:, f2) == va) .and. any(f_v(:, f2) == vb))) cycle
      w1 = facet_apex(f_v=f_v, f=f1, va=va, vb=vb)
      w2 = facet_apex(f_v=f_v, f=f2, va=va, vb=vb)
      if (w1 == 0_I4P .or. w2 == 0_I4P .or. w1 == w2) cycle
      ! Lock check: any of the 4 quad vertices locked → skip.
      any_locked = .false.
      if (va <= size(vertex_locked)) any_locked = any_locked .or. vertex_locked(va)
      if (vb <= size(vertex_locked)) any_locked = any_locked .or. vertex_locked(vb)
      if (w1 <= size(vertex_locked)) any_locked = any_locked .or. vertex_locked(w1)
      if (w2 <= size(vertex_locked)) any_locked = any_locked .or. vertex_locked(w2)
      if (any_locked) cycle
      if (want(w1) == 4_I4P .and. want(w2) == 4_I4P) cycle ! two rim vertices
      if (edge_exists(e_v=e_v, ne=ne, va=w1, vb=w2)) cycle
      if (edge_exists(e_v=new_edges, ne=n_new, va=w1, vb=w2)) cycle

      dev_before = abs(valence(va) - want(va)) + abs(valence(vb) - want(vb)) + &
                   abs(valence(w1) - want(w1)) + abs(valence(w2) - want(w2))
      dev_after  = abs(valence(va) - 1 - want(va)) + abs(valence(vb) - 1 - want(vb)) + &
                   abs(valence(w1) + 1 - want(w1)) + abs(valence(w2) + 1 - want(w2))
      if (dev_after >= dev_before) cycle
      if (flip_would_break(va=va, vb=vb, w1=w1, w2=w2, f1=f1, f2=f2, &
                            f_v=f_v, vcoord=vcoord)) cycle
      ! error bound (issue #91): a flip that takes the quad off the input (across a crease) is refused, unless the
      ! quad is off already
      if (present(reference_facet) .and. present(reference_tree) .and. present(tolerance)) then
         if (triangle_off_reference(vcoord(:, [va, w2, w1]), reference_facet, reference_tree, tolerance) .or. &
             triangle_off_reference(vcoord(:, [vb, w1, w2]), reference_facet, reference_tree, tolerance)) then
            if (.not. (triangle_off_reference(vcoord(:, f_v(:, f1)), reference_facet, reference_tree, tolerance) .or. &
                       triangle_off_reference(vcoord(:, f_v(:, f2)), reference_facet, reference_tree, tolerance))) cycle
         endif
      endif
      f_v(:, f1) = [va, w2, w1]
      f_v(:, f2) = [vb, w1, w2]
      valence(va) = valence(va) - 1
      valence(vb) = valence(vb) - 1
      valence(w1) = valence(w1) + 1
      valence(w2) = valence(w2) + 1
      n_new = n_new + 1
      new_edges(1, n_new) = min(w1, w2)
      new_edges(2, n_new) = max(w1, w2)
   enddo
   endsubroutine apply_flip_pass

   subroutine compute_valences(e_v, ne, nv, valence)
   !< Per-vertex valence = number of incident edges. Computed by walking
   !< the unique-edge list (each edge contributes +1 to both endpoints).
   integer(I4P),              intent(in)  :: e_v(:, :), ne, nv
   integer(I4P), allocatable, intent(out) :: valence(:)
   integer(I4P)                           :: e

   allocate(valence(nv), source=0_I4P)
   do e = 1, ne
      valence(e_v(1, e)) = valence(e_v(1, e)) + 1
      valence(e_v(2, e)) = valence(e_v(2, e)) + 1
   enddo
   endsubroutine compute_valences

   pure function edge_exists(e_v, ne, va, vb) result(yes)
   !< True iff edge (va, vb) (canonical min-max) appears in the edge list.
   !< Linear scan; for typical pass sizes this is fine.
   integer(I4P), intent(in) :: e_v(:, :), ne, va, vb
   logical                  :: yes
   integer(I4P)             :: lo, hi, e

   lo = min(va, vb) ; hi = max(va, vb)
   yes = .false.
   do e = 1, ne
      if (e_v(1, e) == lo .and. e_v(2, e) == hi) then ; yes = .true. ; return ; endif
   enddo
   endfunction edge_exists

   pure function flip_would_break(va, vb, w1, w2, f1, f2, f_v, vcoord) result(yes)
   !< True iff flipping edge (va, vb) → (w1, w2) would invert one of the
   !< two new triangles' normals relative to the current pre-flip facets,
   !< or produce a degenerate (zero-area) triangle.
   integer(I4P), intent(in) :: va, vb, w1, w2, f1, f2
   integer(I4P), intent(in) :: f_v(:, :)
   real(R8P),    intent(in) :: vcoord(:, :)
   logical                  :: yes
   real(R8P)                :: pa(3), pb(3), pw1(3), pw2(3)
   real(R8P)                :: n_old1(3), n_old2(3), n_new1(3), n_new2(3)
   real(R8P)                :: len2_1, len2_2

   pa  = vcoord(:, va)  ; pb  = vcoord(:, vb)
   pw1 = vcoord(:, w1)  ; pw2 = vcoord(:, w2)
   n_old1 = facet_normal_uv(f_v=f_v, vcoord=vcoord, f=f1)
   n_old2 = facet_normal_uv(f_v=f_v, vcoord=vcoord, f=f2)
   ! New triangles: (va, w2, w1) and (vb, w1, w2).
   n_new1 = cross(pw2 - pa, pw1 - pa)
   n_new2 = cross(pw1 - pb, pw2 - pb)
   len2_1 = n_new1(1)**2 + n_new1(2)**2 + n_new1(3)**2
   len2_2 = n_new2(1)**2 + n_new2(2)**2 + n_new2(3)**2
   if (len2_1 < tiny(1._R8P) .or. len2_2 < tiny(1._R8P)) then
      yes = .true. ; return  ! degenerate
   endif
   yes = (n_old1(1)*n_new1(1) + n_old1(2)*n_new1(2) + n_old1(3)*n_new1(3) < 0._R8P) .or. &
         (n_old2(1)*n_new2(1) + n_old2(2)*n_new2(2) + n_old2(3)*n_new2(3) < 0._R8P)
   endfunction flip_would_break

   pure function facet_normal_uv(f_v, vcoord, f) result(n)
   !< Compute the unnormalized face normal of facet `f` from the current
   !< vcoord positions. (Unnormalized is sufficient because the only use
   !< downstream is a sign test via dot product.)
   integer(I4P), intent(in) :: f_v(:, :), f
   real(R8P),    intent(in) :: vcoord(:, :)
   real(R8P)                :: n(3)
   real(R8P)                :: e12(3), e13(3)

   e12 = vcoord(:, f_v(2, f)) - vcoord(:, f_v(1, f))
   e13 = vcoord(:, f_v(3, f)) - vcoord(:, f_v(1, f))
   n = cross(e12, e13)
   endfunction facet_normal_uv

   ! ===========================================================================
   ! Step 6: tangential relaxation + projection
   ! ===========================================================================

   subroutine apply_relax_pass(f_v, vcoord, facet_alive, reference_facet, reference_tree, vertex_locked, tolerance, rim)
   !< For each non-locked vertex: the area-weighted centroid of its incident-facet centroids,
   !<   c = sum_f area(f) * centroid(f) / sum_f area(f),
   !< gives the update c - v; its component along the vertex normal n (sum of the incident area vectors) is dropped
   !< (tangential relaxation, Botsch & Kobbelt 2004, issue #91: the full update pulled every vertex inward), and the
   !< new position v + (I - n n^T)(c - v) is projected onto the reference surface by the closest-point query on
   !< `reference_tree`. With `tolerance`, a move whose fan leaves the reference by more than it is refused (unless the
   !< fan is off already): a vertex at a corner or on a crease does not slide off it. The vertices of an active `rim` are
   !< left to `apply_rim_relax`.
   integer(I4P),                  intent(in)            :: f_v(:, :)
   real(R8P),                     intent(inout)         :: vcoord(:, :)
   logical,                       intent(in)            :: facet_alive(:)
   type(facet_object),            intent(in)            :: reference_facet(:)
   type(aabb_tree_object),        intent(in)            :: reference_tree
   logical,                       intent(in)            :: vertex_locked(:)
   real(R8P),                     intent(in), optional  :: tolerance     !< Error bound (issue #91).
   type(rim_t),                   intent(in), optional  :: rim           !< Rim of an open surface (issue #129).
   integer(I4P), allocatable                            :: v2f_count(:), v2f(:, :)
   integer(I4P)                                         :: nv, v, i, f
   real(R8P)                                            :: total_area, area_f, centroid_f(3)
   real(R8P)                                            :: target(3)
   real(R8P)                                            :: nrm(3), delta(3), nn
   type(vector_R8P)                                     :: probe, closest
   real(R8P)                                            :: dummy_d
   integer(I4P)                                         :: closest_facet, closest_region
   logical, allocatable                                 :: vertex_alive(:)

   nv = size(vcoord, dim=2)
   allocate(v2f_count(nv), source=0_I4P)
   allocate(v2f(MAX_VAL, nv), source=0_I4P)
   call build_v2f(f_v=f_v, facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count)

   ! A vertex is "alive" if it has any incident alive facet.
   allocate(vertex_alive(nv), source=.false.)
   do v = 1, nv
      if (v2f_count(v) > 0_I4P) vertex_alive(v) = .true.
   enddo

   do v = 1, nv
      if (.not. vertex_alive(v)) cycle
      if (v <= size(vertex_locked)) then
         if (vertex_locked(v)) cycle
      endif
      if (present(rim)) then
         if (rim%active) then
            if (rim%on(v)) cycle
         endif
      endif
      total_area = 0._R8P ; target = 0._R8P
      do i = 1, v2f_count(v)
         f = v2f(i, v)
         if (.not. facet_alive(f)) cycle
         area_f = facet_area(f_v=f_v, vcoord=vcoord, f=f)
         centroid_f(1) = (vcoord(1, f_v(1, f)) + vcoord(1, f_v(2, f)) + vcoord(1, f_v(3, f))) / 3._R8P
         centroid_f(2) = (vcoord(2, f_v(1, f)) + vcoord(2, f_v(2, f)) + vcoord(2, f_v(3, f))) / 3._R8P
         centroid_f(3) = (vcoord(3, f_v(1, f)) + vcoord(3, f_v(2, f)) + vcoord(3, f_v(3, f))) / 3._R8P
         target = target + area_f * centroid_f
         total_area = total_area + area_f
      enddo
      if (total_area <= tiny(1._R8P)) cycle
      target = target / total_area
      ! tangential update (issue #91): drop the component of target - v along the vertex normal (sum of the incident
      ! facets' area vectors), so the relaxation slides the vertex on its tangent plane and does not pull it inward
      nrm = 0._R8P
      do i = 1, v2f_count(v)
         f = v2f(i, v)
         if (.not. facet_alive(f)) cycle
         nrm = nrm + cross(vcoord(:, f_v(2, f)) - vcoord(:, f_v(1, f)), vcoord(:, f_v(3, f)) - vcoord(:, f_v(1, f)))
      enddo
      nn = norm2(nrm)
      if (nn > 0._R8P) then
         nrm = nrm / nn
         delta = target - vcoord(:, v)
         target = vcoord(:, v) + delta - dot_product(delta, nrm) * nrm
      endif
      ! Project onto reference surface.
      probe = vector_R8P(target(1), target(2), target(3))
      closest_facet = 0_I4P ; closest_region = 0_I4P ; dummy_d = 0._R8P
      call reference_tree%distance_tree_with_region(facet=reference_facet, point=probe, &
                                                     distance=dummy_d, &
                                                     closest_facet=closest_facet, &
                                                     closest_region=closest_region)
      if (closest_facet > 0_I4P .and. closest_facet <= size(reference_facet)) then
         call reference_facet(closest_facet)%compute_distance_with_region( &
            point=probe, distance=dummy_d, closest=closest, region=closest_region)
         target = [closest%x, closest%y, closest%z]
      endif
      ! error bound (issue #91): a move that takes the vertex's fan off the input by more than `tolerance` is refused
      ! (unless the fan is off already), so a vertex at a corner or on a crease does not slide off it
      if (present(tolerance)) then
         if (fan_off_reference(va=v, vb=v, f1=0_I4P, f2=0_I4P, target=target, f_v=f_v, vcoord=vcoord, &
                               facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count, reference_facet=reference_facet, &
                               reference_tree=reference_tree, tolerance=tolerance)) then
            if (.not. fan_off_reference(va=v, vb=v, f1=0_I4P, f2=0_I4P, target=vcoord(:, v), f_v=f_v, vcoord=vcoord, &
                                        facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count, &
                                        reference_facet=reference_facet, reference_tree=reference_tree, &
                                        tolerance=tolerance)) cycle
         endif
      endif
      vcoord(:, v) = target
   enddo
   endsubroutine apply_relax_pass

   subroutine apply_rim_relax(f_v, vcoord, facet_alive, rim, reference_facet, reference_tree, tolerance)
   !< Relaxation of the rim of an open surface (issue #129): every sliding rim vertex moves to the point of the input rim
   !< halfway between its neighbours, unless the new rim edges leave the input rim (`rim_relax_plan`), a facet around the
   !< vertex would flip or keep less than SLIVER_FRACTION of its area vector, or its fan would leave the input surface.
   integer(I4P),           intent(in)    :: f_v(:, :)          !< Facet vertices.
   real(R8P),              intent(inout) :: vcoord(:, :)       !< Vertex coordinates.
   logical,                intent(in)    :: facet_alive(:)     !< Live facets.
   type(rim_t),            intent(inout) :: rim                !< Rim.
   type(facet_object),     intent(in)    :: reference_facet(:) !< Input surface.
   type(aabb_tree_object), intent(in)    :: reference_tree     !< Its AABB tree.
   real(R8P),              intent(in)    :: tolerance          !< Error bound.
   integer(I4P), allocatable             :: v2f(:, :), v2f_count(:) !< Incidence.
   integer(I4P)                          :: nv, v, i           !< Counters.
   real(R8P)                             :: s, x(3)            !< New arc length, position.
   logical                               :: possible           !< Move allowed.

   nv = size(vcoord, dim=2)
   allocate(v2f_count(nv), source=0_I4P)
   allocate(v2f(MAX_VAL, nv), source=0_I4P)
   call build_v2f(f_v=f_v, facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count)
   do v = 1, min(nv, size(rim%on))
      if (.not. rim%on(v)) cycle
      if (rim_is_fixed(rim, v)) cycle
      if (v2f_count(v) == 0_I4P .or. v2f_count(v) >= MAX_VAL) cycle
      call rim_relax_plan(rim=rim, vcoord=vcoord, v=v, s=s, x=x, possible=possible)
      if (.not. possible) cycle
      do i = 1, v2f_count(v)
         possible = .not. facet_shrinks(f_v=f_v, vcoord=vcoord, f=v2f(i, v), va=v, vb=v, target=x, fraction=SLIVER_FRACTION)
         if (.not. possible) exit
      enddo
      if (.not. possible) cycle
      if (fan_off_reference(va=v, vb=v, f1=0_I4P, f2=0_I4P, target=x, f_v=f_v, vcoord=vcoord, &
                            facet_alive=facet_alive, v2f=v2f, v2f_count=v2f_count, reference_facet=reference_facet, &
                            reference_tree=reference_tree, tolerance=tolerance)) cycle
      vcoord(:, v) = x
      rim%s(v) = s
   enddo
   endsubroutine apply_rim_relax

   pure function facet_area(f_v, vcoord, f) result(area)
   !< 1/2 |E12 × E13| — the standard triangle area formula.
   integer(I4P), intent(in) :: f_v(:, :), f
   real(R8P),    intent(in) :: vcoord(:, :)
   real(R8P)                :: area
   real(R8P)                :: e12(3), e13(3), n(3)

   e12 = vcoord(:, f_v(2, f)) - vcoord(:, f_v(1, f))
   e13 = vcoord(:, f_v(3, f)) - vcoord(:, f_v(1, f))
   n = cross(e12, e13)
   area = 0.5_R8P * sqrt(n(1)**2 + n(2)**2 + n(3)**2)
   endfunction facet_area

   subroutine build_edges_with_facets(f_v, facet_alive, e_v, e_facets, ne)
   !< Build the unique-edge list AND per-edge incident-facet pairs (the up
   !< to 2 facets sharing each edge). For boundary edges the second facet
   !< is reported as 0; for non-manifold edges (>2 incidents) we report the
   !< first 2 only.
   !<
   !< This is a thin extension of `build_edge_list` with an extra back-pointer
   !< pass: for each (lo, hi) run in the sorted half-edge array, the run
   !< members (up to 2) are the facets that own that edge.
   integer(I4P),              intent(in)  :: f_v(:, :)
   logical,                   intent(in)  :: facet_alive(:)
   integer(I4P), allocatable, intent(out) :: e_v(:, :), e_facets(:, :)
   integer(I4P),              intent(out) :: ne
   integer(I4P)                           :: f, k, h, va, vb, total_he
   integer(I4P), allocatable              :: he_lo(:), he_hi(:), he_facet(:), order(:)
   integer(I4P)                           :: prev_lo, prev_hi, run_count, run_pos
   integer(I4P), allocatable              :: e_lo(:), e_hi(:)
   integer(I4P), allocatable              :: e_f1(:), e_f2(:)

   total_he = 3 * size(f_v, dim=2)
   allocate(he_lo(total_he), he_hi(total_he), he_facet(total_he))
   h = 0_I4P
   do f = 1, size(f_v, dim=2)
      if (.not. facet_alive(f)) then
         ! Still emit dead-facet half-edges with facet=0 so the offsets line up;
         ! the scan below will skip them.
         do k = 1, 3
            h = h + 1
            he_lo(h) = -1_I4P ; he_hi(h) = -1_I4P ; he_facet(h) = 0_I4P
         enddo
         cycle
      endif
      do k = 1, 3
         va = f_v(k, f) ; vb = f_v(mod(k, 3) + 1, f)
         h = h + 1
         he_lo(h) = min(va, vb)
         he_hi(h) = max(va, vb)
         he_facet(h) = f
      enddo
   enddo
   allocate(order(total_he))
   do h = 1, total_he ; order(h) = h ; enddo
   call qsort_he(he_lo=he_lo, he_hi=he_hi, order=order, lo=1_I4P, hi=total_he)
   ! Scan for unique runs, recording first 2 facets per run.
   allocate(e_lo(total_he), e_hi(total_he), e_f1(total_he), e_f2(total_he))
   ne = 0_I4P
   prev_lo = -2_I4P ; prev_hi = -2_I4P  ! distinct from the dead-facet sentinel -1
   run_count = 0_I4P ; run_pos = 0_I4P
   do h = 1, total_he
      if (he_lo(order(h)) == -1_I4P) cycle  ! dead-facet half-edge
      if (he_lo(order(h)) /= prev_lo .or. he_hi(order(h)) /= prev_hi) then
         ne = ne + 1
         e_lo(ne) = he_lo(order(h)) ; e_hi(ne) = he_hi(order(h))
         e_f1(ne) = he_facet(order(h)) ; e_f2(ne) = 0_I4P
         prev_lo = e_lo(ne) ; prev_hi = e_hi(ne)
      else
         if (e_f2(ne) == 0_I4P) e_f2(ne) = he_facet(order(h))
      endif
   enddo
   allocate(e_v(2, ne), e_facets(2, ne))
   e_v(1, 1:ne) = e_lo(1:ne) ; e_v(2, 1:ne) = e_hi(1:ne)
   e_facets(1, 1:ne) = e_f1(1:ne) ; e_facets(2, 1:ne) = e_f2(1:ne)
   ! Suppress unused-var warning on run_count, run_pos.
   if (run_count + run_pos > 0) ne = ne
   endsubroutine build_edges_with_facets

   pure function facet_apex(f_v, f, va, vb) result(w)
   !< Return the third vertex of facet `f` (the one that's not va or vb).
   !< Returns 0 if neither va nor vb is in the facet (defensive — shouldn't
   !< happen if the caller correctly identified `f` as edge-incident).
   integer(I4P), intent(in) :: f_v(:, :), f, va, vb
   integer(I4P)             :: w
   integer(I4P)             :: k

   w = 0_I4P
   do k = 1, 3
      if (f_v(k, f) /= va .and. f_v(k, f) /= vb) then
         w = f_v(k, f) ; return
      endif
   enddo
   endfunction facet_apex

   subroutine append_vertex(vcoord, nv, x, y, z, v_idx)
   !< Append a new vertex with coordinates (x, y, z) at the end of `vcoord`,
   !< growing the array if needed (geometric 2× growth via move_alloc).
   real(R8P), allocatable, intent(inout) :: vcoord(:, :)
   integer(I4P),           intent(inout) :: nv
   real(R8P),              intent(in)    :: x, y, z
   integer(I4P),           intent(out)   :: v_idx
   real(R8P), allocatable                :: new_vc(:, :)
   integer(I4P)                          :: cap

   cap = size(vcoord, dim=2)
   if (nv + 1 > cap) then
      allocate(new_vc(3, max(2 * cap, 1_I4P)), source=0._R8P)
      new_vc(:, 1:cap) = vcoord(:, 1:cap)
      call move_alloc(from=new_vc, to=vcoord)
   endif
   nv = nv + 1
   vcoord(1, nv) = x ; vcoord(2, nv) = y ; vcoord(3, nv) = z
   v_idx = nv
   endsubroutine append_vertex

   subroutine replace_facet_with_split(f_v, facet_alive, nf_alive, used, f_old, va, vb, vm, w, f_p)
   !< Replace facet `f_old` (with vertices va, vb, w in some CCW order) by
   !< two new facets that share the apex `w` and the new midpoint `vm`:
   !<   sub_a = orig with vb-slot replaced by vm
   !<   sub_b = orig with va-slot replaced by vm
   !<
   !< Both sub-triangles inherit f_old's vertex ORDER (only one slot changes
   !< per sub), which preserves the CCW winding direction.
   integer(I4P), allocatable, intent(inout) :: f_v(:, :)
   logical,      allocatable, intent(inout) :: facet_alive(:)
   integer(I4P),              intent(inout) :: nf_alive
   integer(I4P),              intent(inout) :: used
   integer(I4P),              intent(in)    :: f_old, va, vb, vm, w
   integer(I4P), allocatable, intent(inout), optional :: f_p(:) !< Patch per facet slot: the halves inherit f_old's.
   integer(I4P)                             :: orig(3), new_a(3), new_b(3), k, slot_va, slot_vb
   integer(I4P)                             :: f_a, f_b

   orig = f_v(:, f_old)
   slot_va = 0_I4P ; slot_vb = 0_I4P
   do k = 1, 3
      if (orig(k) == va) slot_va = k
      if (orig(k) == vb) slot_vb = k
   enddo
   if (slot_va == 0_I4P .or. slot_vb == 0_I4P) return  ! defensive
   new_a = orig ; new_a(slot_vb) = vm
   new_b = orig ; new_b(slot_va) = vm
   if (w == 0_I4P .and. .false.) return  ! suppress unused-variable warning
   call append_facet(f_v=f_v, facet_alive=facet_alive, used=used, vrt=new_a, f_idx=f_a, f_p=f_p, f_from=f_old)
   call append_facet(f_v=f_v, facet_alive=facet_alive, used=used, vrt=new_b, f_idx=f_b, f_p=f_p, f_from=f_old)
   facet_alive(f_old) = .false.
   nf_alive = nf_alive + 1
   endsubroutine replace_facet_with_split

   subroutine append_facet(f_v, facet_alive, used, vrt, f_idx, f_p, f_from)
   !< Append a new facet (vertex IDs `vrt`) at slot `used + 1`. Grows the
   !< arrays geometrically when needed via `ensure_facet_capacity`.
   !< `used` is the current high-water mark of slot usage (NOT the count
   !< of alive facets — slots can be dead but still counted).
   integer(I4P), allocatable, intent(inout) :: f_v(:, :)
   logical,      allocatable, intent(inout) :: facet_alive(:)
   integer(I4P),              intent(inout) :: used
   integer(I4P),              intent(in)    :: vrt(3)
   integer(I4P),              intent(out)   :: f_idx
   integer(I4P), allocatable, intent(inout), optional :: f_p(:)  !< Patch per facet slot.
   integer(I4P),              intent(in),    optional :: f_from  !< Facet whose patch the new one takes.

   call ensure_facet_capacity(f_v=f_v, facet_alive=facet_alive, used=used, needed=used + 1, f_p=f_p)
   used = used + 1
   f_idx = used
   f_v(:, f_idx) = vrt
   if (present(f_p) .and. present(f_from)) then
      if (allocated(f_p)) f_p(f_idx) = f_p(f_from)
   endif
   facet_alive(f_idx) = .true.
   endsubroutine append_facet

   recursive subroutine qsort_real(a, lo, hi)
   real(R8P),    intent(inout) :: a(:)
   integer(I4P), intent(in)    :: lo, hi
   integer(I4P)                :: i, j
   real(R8P)                   :: pivot, tmp

   if (hi - lo < 1) return
   pivot = a((lo + hi) / 2)
   i = lo ; j = hi
   do
      do while (a(i) < pivot) ; i = i + 1 ; enddo
      do while (a(j) > pivot) ; j = j - 1 ; enddo
      if (i >= j) exit
      tmp = a(i) ; a(i) = a(j) ; a(j) = tmp
      i = i + 1 ; j = j - 1
   enddo
   call qsort_real(a, lo, j)
   call qsort_real(a, j + 1, hi)
   endsubroutine qsort_real

endmodule fossil_remesh
