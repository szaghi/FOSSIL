!< FOSSIL benchmark: signed/unsigned distance-query throughput on a regular
!< grid of probe points — the Adam/Xall embedded-boundary access pattern
!< (one `surface%distance` call per Cartesian grid point against a static
!< surface). Establishes the baseline for the issue #19 distance hot-path
!< memory-layout overhaul; every optimization step in that issue is measured
!< against the numbers this harness prints.
!<
!< What it does:
!<   1. Loads the STL (default `src/tests/dragon-fine.stl`, ~24k facets).
!<   2. Builds a deterministic `N x N x N` probe grid spanning 1.5x the
!<      surface bounding box, so probes fall inside, outside, and near the
!<      surface. `N` is the second optional argument (default 40 -> 64000
!<      queries).
!<   3. Times the `SIGN_PSEUDO_NORMAL` signed query (the Xall path) and the
!<      unsigned query, reporting total wall-clock, queries/sec, and mean
!<      us/query. `cpu_time` is used for consistency with the other FOSSIL
!<      bench tests (`fossil_test_refactor_bench`, `fossil_test_pool_speedup`).
!<   4. Asserts a correctness invariant: on a small deterministic sub-sample
!<      the BVH-accelerated signed distance must be bit-exact against the
!<      brute-force scan (`aabb%set_use_index(.false.)`). This makes the
!<      harness double as a regression guard while the issue #19 layout
!<      changes land — any step that perturbs a distance value fails here.
!<
!<   5. Device lines (issues #20, #37, #38): `device`, `rich` and `box device vs serial mismatches`
!<      (box_classify_many_device on a box of half-size diagonal/64 around every probe) and
!<      `sign bench device vs serial mismatches` (the issue #39 benchmark points) and
!<      `line crossings device vs serial mismatches` (issue #40) must be 0, and so must every later device line
!<      (`orient3d device vs serial mismatches`, issue #100 step 3c, among them; `swept cells 3-D device vs serial
!<      mismatches`, issue #100 step 4; `cut cells 3-D link inputs device vs serial mismatches` and `cut links 3-D
!<      device vs serial mismatches`, step 5; `cut walls 3-D device vs serial mismatches`, the labelled wall terms of
!<      #109 WP2 step 05; `cut bodies device vs serial mismatches`, the cut cells of several posed bodies of #109 WP3
!<      step 03; `piece map 3-D device vs serial mismatches`, issue #105 step 3;
!<      `probe device vs serial mismatches`, the probes and images of WP1 step 01; `segments visible device vs serial
!<      mismatches`, `segments_visible` of the bench points to the far corner of the grown box, unposed and posed, #127;
!<      `curvature device vs serial
!<      mismatches`, the principal curvatures and directions at the feet of WP1 step 03; `closure device vs serial
!<      mismatches`, the closure table of `fd_closure_3d`, WP1 step 04, every field by bits, copied back and resident,
!<      posed with velocities and ILW crossings too; `closure bodies device vs serial mismatches`, the table of
!<      `fd_closure_3d_bodies` over two posed copies of the surface, #109 WP3 step 01, copied back and resident;
!<      `deformed closure device vs serial mismatches`, a copy of the surface deformed by update_vertices while mapped,
!<      its closure and the wall velocity of its vertices by transfer_to_closure, #125 step 2.2 (with the timing tables
!<      also a row per 64^3 / 128^3 lines: update, resident closure, device transfer; FOSSIL_DEFORMED_TIMING=1 prints
!<      those rows without the other tables);
!<      `load samples device vs serial mismatches`, the load samples of
!<      `load_samples_3d`, #109 WP2 step 01, order 3 with three probes on the closure lines, copied back and resident,
!<      posed too; `load samples bodies device vs serial mismatches`, the samples of `load_samples_3d_bodies` over the
!<      two posed bodies of the closure-bodies case, #109 WP3 step 02, copied back and resident; `loads device vs serial
!<      mismatches`, `integrate_loads` of WP2 step 02 on those samples, copied in,
!<      resident and with p, tau mapped by the caller, every output by bits; `field transfer device vs serial
!<      mismatches`, the field transfer of WP2 step 04: a vertex and a facet field at the feet and ILW crossings of the
!<      posed closure table (host and resident table, the field mapped by the caller) and at the load samples (host and
!<      resident), `samples_to_vertices` (host and resident samples, values and field mapped by the caller), by bits).
!<
!<   6. Timing tables of the 3-D device kernels (sections, cut cells, link inputs, links, wall terms, swept; best / median of 5;
!<      the piece map, best of 2; the closure table at the bench's grid size, unposed and posed, best of 5 after a
!<      warm-up, CPU / device copied back / device resident):
!<      only when built with OpenACC, where they compare the CPU with the GPU. Built without it the `device` routines
!<      are host twins, so the tables would time the CPU twice (gfortran -O2, dragon-fine 40^3: 1375 s with them,
!<      384 s without); the environment variable FOSSIL_BENCH_TIMING=1 prints them anyway, FOSSIL_BENCH_TIMING=0
!<      skips them. Every mismatch check runs either way.
!<      The sections of the cut cells, link inputs, links, wall terms, swept cells and piece map also compare and time
!<      fixed bodies (marching-cubes sphere, cone, cube-02), whatever the bench body: most of a GPU run (issue #131).
!<      FOSSIL_BENCH_FIXED=0 skips that part, for the second and later bodies of a GPU gate; the first one runs in full.
!<      Such a run says so at its start and on the lines concerned.
!<   7. FOSSIL_CLOSURE_TIMING=N1[,N2...] (#109 WP1 step 06): only the closure-table timing, on N^3 lines for each N
!<      (unposed and posed, the tables compared by bits), then `closure device vs serial mismatches` and the verdict.
!<
!< Usage: fossil_test_distance_bench [<stl_path> [<grid_n>]]
!<        default <stl_path> = src/tests/dragon-fine.stl
!<        default <grid_n>   = 40, at least 4 (and every FOSSIL_CLOSURE_TIMING size). The closure lines (`closure_lines`)
!<        inflate the surface box by max(1.1, (N + 1) / (N - 1)), so the outermost centres stay outside a body that
!<        fills its box (#123); at N = 3 the posed pass (shift of two spacings) puts the body between the centres
!<
!< `perf stat` companion (baseline cache-miss / IPC capture for issue #19):
!<   perf stat -e cache-references,cache-misses,instructions,cycles \
!<       ./exe/fossil_test_distance_bench src/tests/dragon-fine.stl 40

program fossil_test_distance_bench

use fossil,              only : surface_stl_object, SIGN_PSEUDO_NORMAL, SIGN_FAST_WINDING_NUMBER, &
                               SIGN_SOLID_ANGLE, STATUS_OK, STATUS_INVALID_INPUT
use fossil_facet_object, only : facet_object
use penf,                only : I4P, I8P, R8P
use vecfor,              only : vector_R8P
use fossil_distance_field, only : distance_field_object
use fossil_sign_bench_bodies, only : body_t, bench_bodies, device_sign_mismatches_3d, device_line_mismatches_3d, to_surface
use fossil,              only : rigid_pose_t, pose_from_axis_angle, to_world
use fossil,              only : curvilinear_block_t, detect_topology, topo_record_t, TOPO_BOUNDARY, wall_cutter
use fossil_overset,      only : hole_flags, block_logical_t, donor_set_t, donor_candidates
use fossil,              only : ib_closure_t, fd_closure_3d, ib_closure_reset, ib_closure_mismatches, fd_closure_3d_bodies
use fossil,              only : load_samples_t, load_samples_3d, load_samples_reset, load_samples_mismatches, &
                               integrate_loads, load_samples_3d_bodies
use fossil,              only : transfer_to_closure, transfer_to_samples, samples_to_vertices
use fossil_vertex_pool_object, only : vertex_pool_object
use fossil,              only : curve_object, slice_surface, cut_cells_3d_t, cut_cells_3d, cut_cells_3d_device
use fossil_boolean_bodies, only : BODY_SPHERE, mc_body
use fossil_cut_cells_3d, only : cut_cells_3d_sections, cut_cells_3d_nodes_device
use fossil_cut_cells_3d, only : cut_link_inputs_3d_t, cut_cells_3d_link_inputs_device, cut_cells_3d_link_inputs
use fossil,              only : cut_links_t
use fossil,              only : cut_cells_2d_t
use fossil_cut_cells_compare, only : cut_cells_many_mismatches, cut_cells_3d_face_mismatches, cut_cells_3d_mismatches, &
                                     cut_cells_3d_alpha_mismatches, link_inputs_mismatches, cut_links_mismatches
use fossil_cut_cells_compare, only : cut_walls_mismatches
use fossil,              only : cut_walls_3d_t
use fossil,              only : piece_bodies_t, merge_posed_bodies, cut_cells_3d_bodies
use fossil_cut_cells_compare, only : piece_bodies_mismatches
use fossil_orient3d_cases, only : orient3d_quadruples, lcb_cases, orient3d_many, lcb_many
use fossil_predicates,   only : orient3d_xyz
use fossil_line_query,   only : line_crossing_before
use fossil,              only : swept_cells_3d_t, swept_cells_3d, swept_cells_3d_device, pose_identity, pose_interpolate, &
                               gauss_legendre_01
use fossil_swept_3d_compare, only : swept_cells_3d_mismatches
use fossil,              only : piece_map_3d_t
use fossil_piece_map_compare, only : piece_map_3d_mismatches

use fossil_band_bench, only : band_bench
implicit none

type(surface_stl_object)      :: surface
type(vector_R8P)              :: bmin, bmax, span, probe
type(vector_R8P), allocatable :: points(:)
real(R8P),        allocatable :: d_signed(:), d_unsigned(:), d_batch(:), d_device(:)
real(R8P),        allocatable :: d_fwn(:), d_fwn_device(:)   !< FWN-signed serial / device results (issue #30).
real(R8P)                     :: t0, t1, t_signed, t_unsigned
real(R8P)                     :: lo(3), hi(3), frac
real(R8P)                     :: d_tree, d_brute, max_abs_err, batch_abs_err
real(R8P)                     :: t_serial_wall, t_batch_wall, t_device_wall
real(R8P)                     :: device_abs_err
real(R8P)                     :: t_fwn_serial_wall, t_fwn_device_wall, fwn_device_abs_err
integer(I4P)                  :: fwn_sign_mismatch, fwn_inside, refuse_status
real(R8P)                     :: d_probe(1)                !< Output of the refused call (must stay untouched).
integer(I8P)                  :: clk0, clk1, clk_rate
integer(I4P)                  :: grid_n, n_queries, nf
integer(I4P)                  :: i, j, k, q
integer(I4P)                  :: argc, n_sample, s, stride
integer(I4P)                  :: n_threads
character(len=512)            :: stl_path, arg2
character(len=64)             :: env_value                 !< FOSSIL_BENCH_TIMING, _FIXED, FOSSIL_CLOSURE_TIMING.
integer                       :: env_status                !< Its status (0: set).
logical                       :: timing                    !< Print the timing tables of the 3-D device kernels.
logical                       :: fixed                     !< Run the parts on fixed bodies too (FOSSIL_BENCH_FIXED).
character(len=48)             :: fixed_note                !< Note on the lines of the sections that have such a part.
logical                       :: correctness_ok, batch_ok, device_ok, fwn_ok, refuse_ok, holed_ok, field_ok
logical                       :: rich_ok                   !< Rich queries: device equals CPU (issue #37).
real(R8P)                     :: rich_err                  !< Rich queries: max |device - CPU| over distance, closest point, normal.
integer(I4P)                  :: rich_id_mismatch          !< Rich queries: facet/feature/index/body mismatches.
integer(I4P)                  :: patch_mismatch            !< Rich queries: patch mismatches (issue #66).
integer(I4P)                  :: box_mismatch              !< Box classification: device vs CPU code/inside mismatches (issue #38).
integer                       :: sign_mismatch             !< Sign benchmark: device vs CPU signed-distance mismatches (issue #39).
integer                       :: line_mismatch             !< Grid-line crossings: device vs CPU mismatches (issue #40).
integer                       :: posed_mismatch            !< Posed queries: device vs CPU mismatches (issue #41).
integer                       :: probe_mismatch            !< Probes and images: device vs CPU mismatches (WP1 step 01).
integer                       :: segvis_mismatch           !< Visibility of arbitrary segments: device vs CPU (#127).
integer                       :: copies_mismatch           !< Copies and assignments of a mapped surface (#130).
integer                       :: arrays_mismatch           !< Surfaces assigned into arrays (#130).
integer                       :: curvature_mismatch        !< Shape operator at the feet: device vs CPU mismatches (step 03).
integer                       :: closure_mismatch          !< Closure table: device vs CPU mismatches (WP1 step 04).
integer                       :: closure_ghosts            !< Ghosts of the closure-table case.
integer                       :: bodies_mismatch           !< Closure table of two bodies: device vs CPU (WP3 step 01).
integer                       :: bodies_ghosts             !< Ghosts of the two-bodies case.
integer                       :: deformed_mismatch         !< Closure of a deforming body: device vs CPU (#125 step 2.2).
integer                       :: deformed_ghosts           !< Ghosts of the deforming-body case.
integer                       :: loads_mismatch            !< Load samples: device vs CPU mismatches (WP2 step 01).
integer                       :: lbodies_mismatch          !< Load samples of two bodies: device vs CPU (WP3 step 02).
integer                       :: lbodies_samples           !< Load samples of two bodies.
integer                       :: loads_samples             !< Samples of the load-samples case.
integer                       :: iloads_mismatch           !< Loads (integrate_loads): device vs CPU mismatches (step 02).
integer                       :: transfer_mismatch         !< Field transfer: device vs CPU mismatches (WP2 step 04).
integer                       :: transfer_points           !< Points of the field-transfer case.
integer(I4P)                  :: n_sz                      !< Closure timing size (FOSSIL_CLOSURE_TIMING).
integer                       :: deviation_mismatch        !< Surface deviation: device vs CPU mismatches (issue #60).
integer                       :: feature_mismatch          !< Feature-edge boxes: device vs CPU mismatches (issue #61).
integer                       :: thin_mismatch             !< Thin-facet boxes: device vs CPU mismatches (issue #62).
integer                       :: block_mismatch            !< Block location: device vs CPU mismatches (issue #71).
integer                       :: hole_mismatch             !< Hole flags: device vs CPU mismatches (issue #72).
integer                       :: donor_mismatch            !< Donor candidates: device vs CPU mismatches (issue #72).
integer                       :: sections_mismatch         !< 3-D cut-cell sections: device vs CPU mismatches (issue #100).
integer                       :: orient3d_mismatch         !< orient3d, line_crossing_before: device vs CPU (#100 step 3c).
integer                       :: nodes_mismatch            !< 3-D cut-cell node states, edge fractions: device vs CPU (3c).
integer                       :: cells_mismatch            !< 3-D cut cells: device vs CPU mismatches (#100 step 3c).
integer                       :: swept_mismatch            !< 3-D swept cells: device vs CPU mismatches (#100 step 4).
integer                       :: map_mismatch              !< 3-D piece map: device vs CPU mismatches (#105 step 3).
integer                       :: link_inputs_mismatch      !< 3-D link inputs: device vs CPU mismatches (#100 step 5).
integer                       :: links_mismatch            !< 3-D piece links: device vs CPU mismatches (#100 step 5).
integer                       :: walls_mismatch            !< 3-D wall terms: device vs CPU mismatches (#109 WP2 step 05).
integer                       :: cbodies_mismatch          !< Cut cells of several bodies: device vs CPU (#109 WP3 step 03).
type(body_t), allocatable     :: sign_bodies(:)            !< Sign-benchmark bodies (issue #39).
real(R8P), parameter          :: BBOX_INFLATE = 1.5_R8P    !< Probe grid spans 1.5x the surface bbox.
integer(I4P), parameter       :: N_SAMPLE_MAX = 200_I4P    !< Sub-sample size for the brute-force correctness check.
!$ integer, external          :: omp_get_max_threads       !< OpenMP runtime thread-count query (only declared under -fopenmp).

! ---- arguments ---------------------------------------------------------------
call get_environment_variable("FOSSIL_BAND_TIMING",env_value,status=env_status)
if (env_status==0 .and. trim(env_value)=="1") then
   call surface%load_from_file(file_name="src/tests/cube-02.stl",guess_format=.true.)
   call band_bench(surface=surface)
   call surface%load_from_file(file_name="src/tests/dragon.stl",guess_format=.true.)
   call band_bench(surface=surface)
   stop
endif
argc = command_argument_count()
if (argc >= 1) then
   call get_command_argument(1, stl_path)
else
   stl_path = 'src/tests/dragon-fine.stl'
endif
grid_n = 40_I4P
if (argc >= 2) then
   call get_command_argument(2, arg2)
   read(arg2, *) grid_n
endif
if (grid_n < 4_I4P) then ! the closure lines need solid and fluid centres, the posed body too (#123)
   print '(A,I0)', 'fossil_test_distance_bench: <grid_n> must be >= 4, got ', grid_n
   error stop 2
endif
#ifdef _OPENACC
timing = .true.
#else
timing = .false.
#endif
call get_environment_variable('FOSSIL_BENCH_TIMING', env_value, status=env_status)
if (env_status == 0) timing = trim(env_value) == '1'
print '(A,L1)', 'timing tables of the 3-D device kernels (OpenACC builds; FOSSIL_BENCH_TIMING=0/1 overrides): ', timing
fixed = .true.
call get_environment_variable('FOSSIL_BENCH_FIXED', env_value, status=env_status)
if (env_status == 0) fixed = trim(env_value) /= '0'
fixed_note = ''
if (.not. fixed) then
   fixed_note = '  (bench body only, FOSSIL_BENCH_FIXED=0)'
   print '(A)', 'PARTIAL RUN, FOSSIL_BENCH_FIXED=0: the sphere, cone and cube-02 of the cut, links, walls, swept and map '// &
                'sections are skipped'
endif

! ---- load --------------------------------------------------------------------
call surface%load_from_file(file_name=trim(stl_path), guess_format=.true.)
nf = surface%get_facets_number()

! ---- closure-table timing only (#109 WP1 step 06): FOSSIL_CLOSURE_TIMING=N1[,N2...] -------------------------------
call get_environment_variable('FOSSIL_CLOSURE_TIMING', env_value, status=env_status)
if (env_status == 0 .and. len_trim(env_value) > 0) then
   call surface%build_curvature
   closure_mismatch = 0
   do
      k = index(env_value, ',')
      if (k == 0) then
         read(env_value, *) n_sz
      else
         read(env_value(1:k - 1), *) n_sz ; env_value = env_value(k + 1:)
      endif
      if (n_sz < 4_I4P) then ! as <grid_n> (#123)
         print '(A,I0)', 'fossil_test_distance_bench: FOSSIL_CLOSURE_TIMING sizes must be >= 4, got ', n_sz
         error stop 2
      endif
      call closure_timing(n_sz, closure_mismatch)
      if (k == 0) exit
   enddo
   print '(A,I0)', '   closure device vs serial mismatches: ', closure_mismatch
   print '(A,L1)', 'Are all tests passed? ', closure_mismatch == 0
   stop
endif

! ---- build the deterministic probe grid -------------------------------------
bmin = surface%get_bmin()
bmax = surface%get_bmax()
span = bmax - bmin
! Inflate about the bbox centre so probes straddle the surface.
lo(1) = bmin%x - 0.5_R8P * (BBOX_INFLATE - 1._R8P) * span%x
lo(2) = bmin%y - 0.5_R8P * (BBOX_INFLATE - 1._R8P) * span%y
lo(3) = bmin%z - 0.5_R8P * (BBOX_INFLATE - 1._R8P) * span%z
hi(1) = bmax%x + 0.5_R8P * (BBOX_INFLATE - 1._R8P) * span%x
hi(2) = bmax%y + 0.5_R8P * (BBOX_INFLATE - 1._R8P) * span%y
hi(3) = bmax%z + 0.5_R8P * (BBOX_INFLATE - 1._R8P) * span%z

n_queries = grid_n * grid_n * grid_n
allocate(points(n_queries))
allocate(d_signed(n_queries))
allocate(d_unsigned(n_queries))
allocate(d_batch(n_queries))
allocate(d_device(n_queries))
allocate(d_fwn(n_queries))
allocate(d_fwn_device(n_queries))

q = 0_I4P
do k = 1_I4P, grid_n
   do j = 1_I4P, grid_n
      do i = 1_I4P, grid_n
         q = q + 1_I4P
         frac = real(i - 1_I4P, R8P) / real(grid_n - 1_I4P, R8P)
         probe%x = lo(1) + frac * (hi(1) - lo(1))
         frac = real(j - 1_I4P, R8P) / real(grid_n - 1_I4P, R8P)
         probe%y = lo(2) + frac * (hi(2) - lo(2))
         frac = real(k - 1_I4P, R8P) / real(grid_n - 1_I4P, R8P)
         probe%z = lo(3) + frac * (hi(3) - lo(3))
         points(q) = probe
      enddo
   enddo
enddo

! ---- timed: signed distance (SIGN_PSEUDO_NORMAL — the Xall path) -------------
call cpu_time(t0)
do q = 1_I4P, n_queries
   d_signed(q) = surface%distance(point=points(q), is_signed=.true., &
                                  sign_algorithm=SIGN_PSEUDO_NORMAL, is_square_root=.true.)
enddo
call cpu_time(t1)
t_signed = t1 - t0

! ---- timed: unsigned distance -----------------------------------------------
call cpu_time(t0)
do q = 1_I4P, n_queries
   d_unsigned(q) = surface%distance(point=points(q), is_square_root=.true.)
enddo
call cpu_time(t1)
t_unsigned = t1 - t0

! ---- timed: serial loop vs distance_many batch (issue #19 §B3) --------------
! Both timed with system_clock (wall time): cpu_time would sum across OpenMP
! threads and hide any parallel speedup. The serial loop here is the apples-to-
! apples baseline for the batch call below — same query, same options.
n_threads = 1_I4P
!$ n_threads = omp_get_max_threads()

call system_clock(count=clk0, count_rate=clk_rate)
do q = 1_I4P, n_queries
   d_signed(q) = surface%distance(point=points(q), is_signed=.true., &
                                  sign_algorithm=SIGN_PSEUDO_NORMAL, is_square_root=.true.)
enddo
call system_clock(count=clk1)
t_serial_wall = real(clk1 - clk0, R8P) / real(clk_rate, R8P)

call system_clock(count=clk0, count_rate=clk_rate)
call surface%distance_many(points=points, distances=d_batch, is_signed=.true., &
                           sign_algorithm=SIGN_PSEUDO_NORMAL, is_square_root=.true.)
call system_clock(count=clk1)
t_batch_wall = real(clk1 - clk0, R8P) / real(clk_rate, R8P)

! distance_many must be bit-exact against the serial loop — it is semantically a
! loop of the same `distance` calls, just OpenMP-parallel over disjoint outputs.
batch_abs_err = 0._R8P
do q = 1_I4P, n_queries
   batch_abs_err = max(batch_abs_err, abs(d_batch(q) - d_signed(q)))
enddo
batch_ok = (batch_abs_err == 0._R8P)

! ---- timed: distance_many_device (issue #20 §Step 5) -------------------------
! GPU-offloadable path: enter_device once, distance_many_device queries the BVH
! on-accelerator via `!$acc parallel loop`, exit_device releases. Under
! `tests-gnu` (no OpenACC compiler), the directives are inert comments and the
! loop runs sequentially in the host process — that gives us a CPU-side
! regression on the new code path. Under `tests-nvidia`, the same source runs
! on the GPU. Correctness gate: bit-exact vs the serial signed result, exactly
! like distance_many.
call surface%enter_device
call system_clock(count=clk0, count_rate=clk_rate)
call surface%distance_many_device(points=points, distances=d_device, is_signed=.true., &
                                  is_square_root=.true.)
call system_clock(count=clk1)
t_device_wall = real(clk1 - clk0, R8P) / real(clk_rate, R8P)

! ---- FWN sign on the device (issue #30) --------------------------------------
! Serial CPU reference first (one `distance` call per point, the FWN sign of
! `is_point_inside`), then the device run with SIGN_FAST_WINDING_NUMBER. Gate:
! bit-exact, like the pseudo-normal run above. The sign mismatch count is
! reported separately so a magnitude-only difference is told apart from a
! wrong inside/outside decision.
call system_clock(count=clk0, count_rate=clk_rate)
do q = 1_I4P, n_queries
   d_fwn(q) = surface%distance(point=points(q), is_signed=.true., &
                               sign_algorithm=SIGN_FAST_WINDING_NUMBER, is_square_root=.true.)
enddo
call system_clock(count=clk1)
t_fwn_serial_wall = real(clk1 - clk0, R8P) / real(clk_rate, R8P)

call system_clock(count=clk0, count_rate=clk_rate)
call surface%distance_many_device(points=points, distances=d_fwn_device, is_signed=.true., &
                                  sign_algorithm=SIGN_FAST_WINDING_NUMBER, is_square_root=.true.)
call system_clock(count=clk1)
t_fwn_device_wall = real(clk1 - clk0, R8P) / real(clk_rate, R8P)

! An unsupported sign algorithm is refused, not run: STATUS_INVALID_INPUT and
! the output left untouched (sentinel check).
d_probe(1) = -12345._R8P
call surface%distance_many_device(points=points(1:1), distances=d_probe, is_signed=.true., &
                                  sign_algorithm=SIGN_SOLID_ANGLE, status=refuse_status)
refuse_ok = (refuse_status == STATUS_INVALID_INPUT .and. d_probe(1) == -12345._R8P)
call rich_device_case(err=rich_err, id_mismatch=rich_id_mismatch, patch_mismatch=patch_mismatch)
rich_ok = rich_err == 0._R8P .and. rich_id_mismatch == 0_I4P .and. patch_mismatch == 0_I4P
call box_device_case(mismatch=box_mismatch)
rich_ok = rich_ok .and. box_mismatch == 0_I4P
call surface%exit_device
call bench_bodies(sign_bodies)
sign_mismatch = device_sign_mismatches_3d(sign_bodies)
rich_ok = rich_ok .and. sign_mismatch == 0
line_mismatch = device_line_mismatches_3d(sign_bodies)
rich_ok = rich_ok .and. line_mismatch == 0
call posed_case(mismatch=posed_mismatch)
rich_ok = rich_ok .and. posed_mismatch == 0
call probe_case(mismatch=probe_mismatch)
rich_ok = rich_ok .and. probe_mismatch == 0
call segvis_case(mismatch=segvis_mismatch)
rich_ok = rich_ok .and. segvis_mismatch == 0
call copies_case(mismatch=copies_mismatch)
arrays_mismatch = arrays_case()
rich_ok = rich_ok .and. arrays_mismatch == 0
rich_ok = rich_ok .and. copies_mismatch == 0
call curvature_case(mismatch=curvature_mismatch)
rich_ok = rich_ok .and. curvature_mismatch == 0
call closure_case(mismatch=closure_mismatch, ghosts=closure_ghosts)
rich_ok = rich_ok .and. closure_mismatch == 0
call closure_bodies_case(mismatch=bodies_mismatch, ghosts=bodies_ghosts)
rich_ok = rich_ok .and. bodies_mismatch == 0
call deformed_closure_case(mismatch=deformed_mismatch, ghosts=deformed_ghosts)
rich_ok = rich_ok .and. deformed_mismatch == 0
call loads_case(mismatch=loads_mismatch, samples=loads_samples, lmismatch=iloads_mismatch)
rich_ok = rich_ok .and. loads_mismatch == 0 .and. iloads_mismatch == 0
call loads_bodies_case(mismatch=lbodies_mismatch, samples=lbodies_samples)
rich_ok = rich_ok .and. lbodies_mismatch == 0
call transfer_case(mismatch=transfer_mismatch, points=transfer_points)
rich_ok = rich_ok .and. transfer_mismatch == 0
call deviation_case(mismatch=deviation_mismatch)
rich_ok = rich_ok .and. deviation_mismatch == 0
call feature_case(mismatch=feature_mismatch)
rich_ok = rich_ok .and. feature_mismatch == 0
call thin_case(mismatch=thin_mismatch)
rich_ok = rich_ok .and. thin_mismatch == 0
call block_case(mismatch=block_mismatch, hole_mismatch=hole_mismatch, donor_mismatch=donor_mismatch)
rich_ok = rich_ok .and. block_mismatch == 0 .and. hole_mismatch == 0 .and. donor_mismatch == 0
call sections_case(mismatch=sections_mismatch)
rich_ok = rich_ok .and. sections_mismatch == 0
call orient3d_case(mismatch=orient3d_mismatch)
rich_ok = rich_ok .and. orient3d_mismatch == 0
call nodes_case(mismatch=nodes_mismatch)
rich_ok = rich_ok .and. nodes_mismatch == 0
call cells_case(mismatch=cells_mismatch)
rich_ok = rich_ok .and. cells_mismatch == 0
call link_inputs_case(mismatch=link_inputs_mismatch)
rich_ok = rich_ok .and. link_inputs_mismatch == 0
call links_case(mismatch=links_mismatch)
rich_ok = rich_ok .and. links_mismatch == 0
call walls_case(mismatch=walls_mismatch)
rich_ok = rich_ok .and. walls_mismatch == 0
call bodies_case(mismatch=cbodies_mismatch)
rich_ok = rich_ok .and. cbodies_mismatch == 0
call swept_case(mismatch=swept_mismatch)
rich_ok = rich_ok .and. swept_mismatch == 0
call map_case(mismatch=map_mismatch)
rich_ok = rich_ok .and. map_mismatch == 0

fwn_device_abs_err = 0._R8P
fwn_sign_mismatch  = 0_I4P
fwn_inside         = 0_I4P
do q = 1_I4P, n_queries
   fwn_device_abs_err = max(fwn_device_abs_err, abs(d_fwn_device(q) - d_fwn(q)))
   if ((d_fwn_device(q) < 0._R8P) .neqv. (d_fwn(q) < 0._R8P)) fwn_sign_mismatch = fwn_sign_mismatch + 1_I4P
   if (d_fwn(q) < 0._R8P) fwn_inside = fwn_inside + 1_I4P
enddo
fwn_ok = (fwn_device_abs_err == 0._R8P)

device_abs_err = 0._R8P
do q = 1_I4P, n_queries
   device_abs_err = max(device_abs_err, abs(d_device(q) - d_signed(q)))
enddo
device_ok = (device_abs_err == 0._R8P)

! ---- correctness invariant: BVH vs brute force on a sub-sample --------------
! Force the brute-force scan, recompute signed distance on a strided
! sub-sample, and require bit-exact agreement with the BVH result. Both tree
! kinds are documented to produce identical output; this guards that property
! through the issue #19 layout changes.
n_sample = min(N_SAMPLE_MAX, n_queries)
stride   = max(1_I4P, n_queries / n_sample)
max_abs_err = 0._R8P
call surface%aabb%set_use_index(.false.)   ! brute-force path
s = 0_I4P
do q = 1_I4P, n_queries, stride
   s = s + 1_I4P
   d_brute = surface%distance(point=points(q), is_signed=.true., &
                              sign_algorithm=SIGN_PSEUDO_NORMAL, is_square_root=.true.)
   d_tree  = d_signed(q)
   max_abs_err = max(max_abs_err, abs(d_tree - d_brute))
enddo
call surface%aabb%set_use_index(.true.)    ! restore
correctness_ok = (max_abs_err == 0._R8P)

! ---- holed mesh on the device (issue #30) -----------------------------------
call holed_device_case(ok=holed_ok)

! ---- distance-field band on the device (issue #32) ---------------------------
call field_band_case(ok=field_ok)

! ---- report ------------------------------------------------------------------
print '(A,A)',       '--- FOSSIL distance benchmark: ', trim(stl_path)
print '(A,I0)',      'facets:                       ', nf
print '(A,I0,A,I0)', 'probe grid:                   ', grid_n, ' ^3  ->  queries = ', n_queries
print '(A)',         ''
print '(A)',         'signed distance (SIGN_PSEUDO_NORMAL — the Xall path):'
print '(A,F12.4,A)', '   total wall-clock:        ', 1000._R8P * t_signed, ' ms'
print '(A,F12.2,A)', '   throughput:             ', real(n_queries, R8P) / max(t_signed, tiny(1._R8P)), ' queries/s'
print '(A,F12.4,A)', '   mean per query:         ', 1.0e6_R8P * t_signed / real(n_queries, R8P), ' us'
print '(A)',         ''
print '(A)',         'unsigned distance:'
print '(A,F12.4,A)', '   total wall-clock:        ', 1000._R8P * t_unsigned, ' ms'
print '(A,F12.2,A)', '   throughput:             ', real(n_queries, R8P) / max(t_unsigned, tiny(1._R8P)), ' queries/s'
print '(A,F12.4,A)', '   mean per query:         ', 1.0e6_R8P * t_unsigned / real(n_queries, R8P), ' us'
print '(A)',         ''
print '(A,I0,A)',    'distance_many batch (signed, OpenMP — ', n_threads, ' thread(s)):'
print '(A,F12.4,A)', '   serial loop wall-clock: ', 1000._R8P * t_serial_wall, ' ms'
print '(A,F12.4,A)', '   distance_many wall-clock:', 1000._R8P * t_batch_wall, ' ms'
print '(A,F12.4,A)', '   batch mean per query:   ', 1.0e6_R8P * t_batch_wall / real(n_queries, R8P), ' us'
print '(A,F12.2,A)', '   speedup vs serial:      ', t_serial_wall / max(t_batch_wall, tiny(1._R8P)), ' x'
print '(A,ES10.3)',  '   batch vs serial max |d| err: ', batch_abs_err
print '(A)',         ''
print '(A)',         'distance_many_device (signed, !$acc parallel loop -- inert under tests-gnu):'
print '(A,F12.4,A)', '   wall-clock:             ', 1000._R8P * t_device_wall, ' ms'
print '(A,F12.4,A)', '   mean per query:         ', 1.0e6_R8P * t_device_wall / real(n_queries, R8P), ' us'
print '(A,F12.2,A)', '   speedup vs serial:      ', t_serial_wall / max(t_device_wall, tiny(1._R8P)), ' x'
print '(A,ES10.3)',  '   device vs serial max |d| err: ', device_abs_err
print '(A)',         ''
print '(A)',         'distance_many_device (SIGN_FAST_WINDING_NUMBER, issue #30):'
print '(A,F12.4,A)', '   serial FWN wall-clock:  ', 1000._R8P * t_fwn_serial_wall, ' ms'
print '(A,F12.4,A)', '   device FWN wall-clock:  ', 1000._R8P * t_fwn_device_wall, ' ms'
print '(A,F12.4,A)', '   mean per query:         ', 1.0e6_R8P * t_fwn_device_wall / real(n_queries, R8P), ' us'
print '(A,F12.2,A)', '   speedup vs serial FWN:  ', t_fwn_serial_wall / max(t_fwn_device_wall, tiny(1._R8P)), ' x'
print '(A,I0,A,I0)', '   inside (serial FWN):    ', fwn_inside, ' of ', n_queries
print '(A,I0)',      '   sign mismatches:        ', fwn_sign_mismatch
print '(A,ES10.3)',  '   fwn device vs serial max |d| err: ', fwn_device_abs_err
print '(A,L1)',      '   unsupported sign refused:  ', refuse_ok
print '(A)',         ''
print '(A)',         'query_many_device vs query_many (issue #37: distance, closest point, normal, ids; both signs):'
print '(A,ES10.3)',  '   rich device vs serial max err: ', rich_err
print '(A,I0)',      '   rich id mismatches:      ', rich_id_mismatch
print '(A,I0)',      '   patch device vs serial mismatches: ', patch_mismatch
print '(A,I0)',      '   box device vs serial mismatches: ', box_mismatch
print '(A,I0)',      '   sign bench device vs serial mismatches: ', sign_mismatch
print '(A,I0)',      '   line crossings device vs serial mismatches: ', line_mismatch
print '(A,I0)',      '   posed device vs serial mismatches: ', posed_mismatch
print '(A,I0)',      '   probe device vs serial mismatches: ', probe_mismatch
print '(A,I0)',      '   segments visible device vs serial mismatches: ', segvis_mismatch
print '(A,I0)',      '   copies device vs serial mismatches: ', copies_mismatch
print '(A,I0)',      '   surfaces assigned into arrays, mismatches: ', arrays_mismatch
print '(A,I0)',      '   curvature device vs serial mismatches: ', curvature_mismatch
print '(A,I0,A,I0,A)', '   closure device vs serial mismatches: ', closure_mismatch, '  (', closure_ghosts, ' ghosts)'
print '(A,I0,A,I0,A)', '   deformed closure device vs serial mismatches: ', deformed_mismatch, '  (', deformed_ghosts, &
                       ' ghosts)'
print '(A,I0,A,I0,A)', '   closure bodies device vs serial mismatches: ', bodies_mismatch, '  (', bodies_ghosts, ' ghosts)'
print '(A,I0,A,I0,A)', '   load samples device vs serial mismatches: ', loads_mismatch, '  (', loads_samples, ' samples)'
print '(A,I0,A,I0,A)', '   load samples bodies device vs serial mismatches: ', lbodies_mismatch, '  (', lbodies_samples, &
                       ' samples)'
print '(A,I0,A)',      '   loads device vs serial mismatches: ', iloads_mismatch, '  (3 device paths)'
print '(A,I0,A,I0,A)', '   field transfer device vs serial mismatches: ', transfer_mismatch, '  (', transfer_points, &
                       ' points)'
print '(A,I0)',      '   deviation device vs serial mismatches: ', deviation_mismatch
print '(A,I0)',      '   feature device vs serial mismatches: ', feature_mismatch
print '(A,I0)',      '   thin device vs serial mismatches: ', thin_mismatch
print '(A,I0)',      '   block location device vs serial mismatches: ', block_mismatch
print '(A,I0)',      '   hole flags device vs serial mismatches: ', hole_mismatch
print '(A,I0)',      '   donor candidates device vs serial mismatches: ', donor_mismatch
print '(A,I0)',      '   cut cells 3-D sections device vs serial mismatches: ', sections_mismatch
print '(A,I0)',      '   orient3d device vs serial mismatches: ', orient3d_mismatch
print '(A,I0)',      '   cut cells 3-D nodes device vs serial mismatches: ', nodes_mismatch
print '(A,I0,A)',    '   cut cells 3-D device vs serial mismatches: ', cells_mismatch, trim(fixed_note)
print '(A,I0,A)',    '   cut cells 3-D link inputs device vs serial mismatches: ', link_inputs_mismatch, trim(fixed_note)
print '(A,I0,A)',    '   cut links 3-D device vs serial mismatches: ', links_mismatch, trim(fixed_note)
print '(A,I0,A)',    '   cut walls 3-D device vs serial mismatches: ', walls_mismatch, trim(fixed_note)
print '(A,I0)',      '   cut bodies device vs serial mismatches: ', cbodies_mismatch
print '(A,I0,A)',    '   swept cells 3-D device vs serial mismatches: ', swept_mismatch, trim(fixed_note)
if (fixed) then
   print '(A,I0)',   '   piece map 3-D device vs serial mismatches: ', map_mismatch
else
   print '(A)',      '   piece map 3-D device vs serial mismatches: not run (FOSSIL_BENCH_FIXED=0)'
endif
print '(A)',         ''
print '(A,I0,A,ES10.3)', 'correctness (BVH vs brute force, ', s, ' samples): max |d_tree - d_brute| = ', max_abs_err
print '(A)',         ''
print '(A,L1)',      'Are all tests passed? ', (correctness_ok .and. batch_ok .and. device_ok .and. fwn_ok .and. refuse_ok &
                                                .and. holed_ok .and. field_ok .and. rich_ok)
if (.not. (correctness_ok .and. batch_ok .and. device_ok .and. fwn_ok .and. refuse_ok .and. holed_ok .and. field_ok &
           .and. rich_ok)) &
   error stop 1

contains
   subroutine rich_device_case(err, id_mismatch, patch_mismatch)
   !< query_many_device against query_many on the bench points (surface entered), both signs.
   real(R8P),    intent(out) :: err         !< Max |device - CPU| over distance, closest point, normal.
   integer(I4P), intent(out) :: id_mismatch !< Facet, feature, index, body mismatches.
   integer(I4P), intent(out) :: patch_mismatch !< Patch mismatches (issue #66; a third of the facets in a 2nd patch).
   integer(I4P), allocatable :: p1(:), p2(:) !< Patches.
   integer(I4P)              :: k !< Counter.
   real(R8P),    allocatable :: d1(:), d2(:), c1(:,:), c2(:,:), n1(:,:), n2(:,:) !< Outputs.
   integer(I4P), allocatable :: f1(:), f2(:), t1(:), t2(:), i1(:), i2(:), b1(:), b2(:) !< Outputs.
   integer(I4P)              :: a, nq !< Work.
   integer(I4P), parameter   :: ALGO(2) = [SIGN_PSEUDO_NORMAL, SIGN_FAST_WINDING_NUMBER] !< Signs.

   nq = size(points, kind=I4P)
   allocate(d1(nq), d2(nq), c1(3, nq), c2(3, nq), n1(3, nq), n2(3, nq))
   allocate(f1(nq), f2(nq), t1(nq), t2(nq), i1(nq), i2(nq), b1(nq), b2(nq))
   err = 0._R8P ; id_mismatch = 0_I4P ; patch_mismatch = 0_I4P
   allocate(p1(nq), p2(nq))
   call surface%set_patch([(k, k = 1_I4P, surface%get_facets_number(), 3_I4P)], 'third')
   do a = 1, 2
      call surface%query_many(points=points, distances=d1, closest_points=c1, facets=f1, features=t1, feature_indexes=i1, &
                              normals=n1, bodies=b1, sign_algorithm=ALGO(a))
      call surface%query_many_device(points=points, distances=d2, closest_points=c2, facets=f2, features=t2, &
                                     feature_indexes=i2, normals=n2, bodies=b2, sign_algorithm=ALGO(a))
      err = max(err, maxval(abs(d1 - d2)), maxval(abs(c1 - c2)), maxval(abs(n1 - n2)))
      id_mismatch = id_mismatch + count(f1 /= f2 .or. t1 /= t2 .or. i1 /= i2 .or. b1 /= b2, kind=I4P)
      call surface%query_many(points=points, distances=d1, patches=p1, sign_algorithm=ALGO(a))
      call surface%query_many_device(points=points, distances=d2, patches=p2, sign_algorithm=ALGO(a))
      patch_mismatch = patch_mismatch + count(p1 /= p2, kind=I4P)
   enddo
   endsubroutine rich_device_case

   subroutine posed_case(mismatch)
   !< query_many_device vs query_many with a pose (issue #41) on the bench points moved by that pose.
   integer, intent(out)          :: mismatch !< Mismatches over distance, closest point, normal, facet.
   type(rigid_pose_t)            :: pose     !< Pose.
   type(vector_R8P), allocatable :: q(:)     !< Moved points.
   real(R8P),        allocatable :: d1(:), d2(:), c1(:,:), c2(:,:), n1(:,:), n2(:,:) !< Outputs.
   integer(I4P),     allocatable :: f1(:), f2(:) !< Outputs.
   real(R8P)                     :: w(3)     !< Work.
   integer(I4P)                  :: m, nq    !< Work.

   pose = pose_from_axis_angle([1._R8P, -2._R8P, 0.5_R8P], 1.1_R8P, [20._R8P, 3._R8P, -7._R8P])
   nq = size(points, kind=I4P)
   allocate(q(nq), d1(nq), d2(nq), c1(3, nq), c2(3, nq), n1(3, nq), n2(3, nq), f1(nq), f2(nq))
   do m = 1, nq
      w = to_world(pose, [points(m)%x, points(m)%y, points(m)%z]) ; q(m) = vector_R8P(w(1), w(2), w(3))
   enddo
   call surface%enter_device
   call surface%query_many(points=q, distances=d1, closest_points=c1, normals=n1, facets=f1, pose=pose)
   call surface%query_many_device(points=q, distances=d2, closest_points=c2, normals=n2, facets=f2, pose=pose)
   call surface%exit_device
   mismatch = count(d1 /= d2) + count(c1 /= c2) + count(n1 /= n2) + count(f1 /= f2)
   endsubroutine posed_case

   subroutine copies_case(mismatch)
   !< Copies and assignments of a mapped surface (issue #130), on the bench body and on cube-01 (48 facets, so smaller and
   !< larger arrays overwrite the mapped ones): a copy, a mapped surface overwritten by another and back, restored after a
   !< `move`, overwritten by its moved copy, rebuilt. After each `enter_device`, the device distances against the host's,
   !< bitwise.
   integer, intent(out)     :: mismatch   !< Mismatches.
   type(surface_stl_object) :: a, b, cube !< Mapped surface, copy, the other body.
   type(rigid_pose_t)       :: q          !< Motion.

   mismatch = 0
   q = pose_from_axis_angle([0.2_R8P, -0.3_R8P, 1._R8P], 0.7_R8P, [0.1_R8P, 0.2_R8P, -0.3_R8P])
   call cube%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
   a = surface
   call a%enter_device ; mismatch = mismatch + compare(a)
   b = a                                          ! a copy is not mapped, its exit leaves the original
   if (b%get_is_on_device()) mismatch = mismatch + 1
   call b%exit_device ; mismatch = mismatch + compare(a)
   b = a
   call b%enter_device ; mismatch = mismatch + compare(b) + compare(a)
   call b%exit_device ; mismatch = mismatch + compare(a)
   a = cube                                       ! overwritten by another body, then by the first one
   call a%enter_device ; mismatch = mismatch + compare(a)
   a = surface
   call a%enter_device ; mismatch = mismatch + compare(a)
   b = a                                          ! saved, moved, restored
   call a%move(q) ; mismatch = mismatch + compare(a)
   a = b
   call a%enter_device ; mismatch = mismatch + compare(a)
   b = a                                          ! overwritten by its moved copy
   call b%move(q)
   a = b
   call a%enter_device ; mismatch = mismatch + compare(a)
   call a%resize(x=1.5_R8P, y=1.5_R8P, z=1.5_R8P) ! rebuilt while mapped
   call a%analyze
   call a%enter_device ; mismatch = mismatch + compare(a)
   call a%exit_device
   endsubroutine copies_case

   function compare(s) result(bad)
   !< Device against host distances of a mapped surface at up to 500 of the query points.
   type(surface_stl_object), intent(inout) :: s           !< Surface.
   integer                                 :: bad         !< Mismatches (every point if not mapped).
   real(R8P), allocatable                  :: dh(:), dd(:) !< Host, device.
   integer(I4P)                            :: n, st       !< Points, status.

   n = min(500_I4P, size(points, kind=I4P))
   allocate(dh(n), dd(n))
   dd = -1._R8P
   call s%distance_many(points=points(1:n), distances=dh, is_signed=.true.)
   call s%distance_many_device(points=points(1:n), distances=dd, is_signed=.true., status=st)
   bad = count(dh /= dd) + abs(st)
   endfunction compare

   function arrays_case() result(bad)
   !< Surfaces assigned into the elements of a local and of an allocatable array (issue #130, 2.1): each element answers as
   !< the original, on the host. nvfortran 26.9 damaged the first one when the second was assigned, before the fix of #122
   !< (a fixed-size array component of the facets, issue #101 item 15): the program crashed.
   integer                               :: bad                  !< Mismatches.
   type(surface_stl_object)              :: fixed(2)             !< Local array.
   type(surface_stl_object), allocatable :: dynamic(:)           !< Allocatable array.
   real(R8P), allocatable                :: d0(:), d1(:)         !< Distances.
   integer(I4P)                          :: n, m                 !< Counters.

   n = min(500_I4P, size(points, kind=I4P))
   allocate(d0(n), d1(n), dynamic(2))
   call surface%distance_many(points=points(1:n), distances=d0, is_signed=.true.)
   do m = 1, 2
      fixed(m) = surface
      dynamic(m) = surface
   enddo
   bad = 0
   do m = 1, 2
      call fixed(m)%distance_many(points=points(1:n), distances=d1, is_signed=.true.)
      bad = bad + count(d0 /= d1)
      call dynamic(m)%distance_many(points=points(1:n), distances=d1, is_signed=.true.)
      bad = bad + count(d0 /= d1)
   enddo
   endfunction arrays_case

   subroutine segvis_case(mismatch)
   !< segments_visible(device=.true.) vs the host (#127): segments from every bench point to the far corner of the box
   !< grown by 10 % and to its mirror point through the box centre, unposed and placed with the body's pose; visibility
   !< equal.
   integer, intent(out)      :: mismatch !< Mismatches.
   type(rigid_pose_t)        :: pose     !< Pose.
   type(vector_R8P)          :: lo, hi   !< Bounding box.
   real(R8P),    allocatable :: a(:,:), b(:,:), aw(:,:), bw(:,:) !< Segments, in the world frame.
   logical,      allocatable :: v1(:), v2(:)   !< Visibility.
   real(R8P)                 :: c(3), e(3)     !< Centre, half extent.
   integer(I4P)              :: nq, m, k, st1, st2 !< Work.

   nq = size(points, kind=I4P)
   lo = surface%get_bmin() ; hi = surface%get_bmax()
   c = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z] ; e = 0.55_R8P * [hi%x - lo%x, hi%y - lo%y, hi%z - lo%z]
   allocate(a(3, 2 * nq), b(3, 2 * nq), aw(3, 2 * nq), bw(3, 2 * nq), v1(2 * nq), v2(2 * nq))
   do m = 1, nq
      a(:, m) = [points(m)%x, points(m)%y, points(m)%z] ; b(:, m) = c + e
      a(:, nq + m) = a(:, m) ; b(:, nq + m) = 2._R8P * c - a(:, m)
   enddo
   pose = pose_from_axis_angle([1._R8P, -2._R8P, 0.5_R8P], 1.1_R8P, [20._R8P, 3._R8P, -7._R8P])
   do m = 1, 2 * nq ! the same segments placed with the body
      aw(:, m) = to_world(pose, a(:, m)) ; bw(:, m) = to_world(pose, b(:, m))
   enddo
   mismatch = 0
   call surface%enter_device
   do k = 1, 2
      if (k == 1) then
         call surface%segments_visible(a, b, v1, status=st1)
         call surface%segments_visible(a, b, v2, status=st2, device=.true.)
      else
         call surface%segments_visible(aw, bw, v1, status=st1, pose=pose)
         call surface%segments_visible(aw, bw, v2, status=st2, pose=pose, device=.true.)
      endif
      mismatch = mismatch + count(v1 .neqv. v2) + merge(0, 1, st1 == 0 .and. st2 == 0)
   enddo
   if (timing) call segvis_timing(a, c, e, nq)
   call surface%exit_device
   endsubroutine segvis_case

   subroutine segvis_timing(a, c, e, nq)
   !< 10^6 segments (the bench points to random points of the grown box, repeated): host, device copied, device
   !< resident (a, b, visible mapped by the caller); best of 5 after a warm-up. The surface is entered.
   real(R8P),    intent(in) :: a(:,:) !< Segment starts [3, nq].
   real(R8P),    intent(in) :: c(3)   !< Box centre.
   real(R8P),    intent(in) :: e(3)   !< Box half extent.
   integer(I4P), intent(in) :: nq     !< Starts.
   integer(I4P), parameter :: NS = 1000000_I4P !< Segments.
   real(R8P), allocatable  :: sa(:,:), sb(:,:) !< Segments.
   logical,   allocatable  :: sv(:)            !< Visibility.
   real(R8P)               :: t(3), rr(3)      !< Times, work.
   integer(I8P)            :: c0, c1, rate     !< Clock.
   integer(I4P)            :: i, w, rep        !< Counters.

   allocate(sa(3, NS), sb(3, NS), sv(NS))
   do i = 1, NS
      call random_number(rr)
      sa(:, i) = a(:, mod(i - 1, nq) + 1) ; sb(:, i) = c - e + 2._R8P * e * rr
   enddo
   call system_clock(count_rate=rate)
   t = huge(1._R8P)
   do w = 1, 3 ! path by path, so a device call follows a device call (a GPU left idle clocks down)
      do rep = 0, 5
         !$acc wait
         select case (w)
         case (1)
            call system_clock(c0) ; call surface%segments_visible(sa, sb, sv) ; call system_clock(c1)
         case (2)
            call system_clock(c0) ; call surface%segments_visible(sa, sb, sv, device=.true.) ; call system_clock(c1)
         case (3)
            !$acc data copyin(sa, sb) create(sv)
            call system_clock(c0) ; call surface%segments_visible(sa, sb, sv, device=.true.) ; call system_clock(c1)
            !$acc end data
         endselect
         if (rep > 0) t(w) = min(t(w), real(c1 - c0, R8P) / real(rate, R8P))
      enddo
   enddo
   print '(A,3F11.5)', '   segments visible timing [s] (10^6 segments, best of 5): host, device copied, resident ', t
   endsubroutine segvis_timing

   subroutine probe_case(mismatch)
   !< probe_many_device / image_points_device vs probe_many / image_points (WP1 step 01) on the bench points: three
   !< lengths per point (sqrt(2) h, -h, 0.2 diagonal; h = diagonal / 64), unposed and posed; probe points, foot points,
   !< normals, images bit for bit, visibility and patches equal.
   integer, intent(out)          :: mismatch !< Mismatches.
   type(rigid_pose_t)            :: pose     !< Pose.
   type(vector_R8P), allocatable :: q(:)     !< Moved points.
   type(vector_R8P)              :: lo, hi   !< Bounding box.
   real(R8P),        allocatable :: ll(:,:), p1(:,:,:), p2(:,:,:), c1(:,:), c2(:,:), n1(:,:), n2(:,:), i1(:,:), i2(:,:) !< Work.
   logical,          allocatable :: v1(:,:), v2(:,:), w1(:), w2(:) !< Visibility.
   integer(I4P),     allocatable :: a1(:), a2(:) !< Patches.
   real(R8P)                     :: w(3), h  !< Work.
   integer(I4P)                  :: m, nq, k !< Work.

   nq = size(points, kind=I4P)
   lo = surface%get_bmin() ; hi = surface%get_bmax()
   h = norm2([hi%x - lo%x, hi%y - lo%y, hi%z - lo%z]) / 64._R8P
   allocate(ll(3, nq), p1(3, 3, nq), p2(3, 3, nq), c1(3, nq), c2(3, nq), n1(3, nq), n2(3, nq), i1(3, nq), i2(3, nq))
   allocate(v1(3, nq), v2(3, nq), w1(nq), w2(nq), a1(nq), a2(nq), q(nq))
   do m = 1, nq
      ll(:, m) = [sqrt(2._R8P) * h, -h, 12.8_R8P * h]
   enddo
   pose = pose_from_axis_angle([1._R8P, -2._R8P, 0.5_R8P], 1.1_R8P, [20._R8P, 3._R8P, -7._R8P])
   do m = 1, nq
      w = to_world(pose, [points(m)%x, points(m)%y, points(m)%z]) ; q(m) = vector_R8P(w(1), w(2), w(3))
   enddo
   mismatch = 0
   call surface%enter_device
   do k = 1, 2
      if (k == 1) then
         call surface%probe_many(points=points, lengths=ll, probe_points=p1, visible=v1, foot_points=c1, normals=n1, &
                                 patches=a1)
         call surface%probe_many_device(points=points, lengths=ll, probe_points=p2, visible=v2, foot_points=c2, &
                                        normals=n2, patches=a2)
         call surface%image_points(points=points, images=i1, visible=w1)
         call surface%image_points_device(points=points, images=i2, visible=w2)
      else
         call surface%probe_many(points=q, lengths=ll, probe_points=p1, visible=v1, foot_points=c1, normals=n1, &
                                 patches=a1, pose=pose)
         call surface%probe_many_device(points=q, lengths=ll, probe_points=p2, visible=v2, foot_points=c2, &
                                        normals=n2, patches=a2, pose=pose)
         call surface%image_points(points=q, images=i1, visible=w1, pose=pose)
         call surface%image_points_device(points=q, images=i2, visible=w2, pose=pose)
      endif
      mismatch = mismatch + count(p1 /= p2) + count(v1 .neqv. v2) + count(c1 /= c2) + count(n1 /= n2) + count(a1 /= a2) + &
                 count(i1 /= i2) + count(w1 .neqv. w2)
   enddo
   call surface%exit_device
   endsubroutine probe_case

   subroutine curvature_case(mismatch)
   !< query_many_device vs query_many (WP1 step 03): principal_curvatures and principal_directions at the feet of the bench
   !< points, unposed and posed, bit for bit (build_curvature, then enter_device).
   integer, intent(out)          :: mismatch !< Mismatches.
   type(rigid_pose_t)            :: pose     !< Pose.
   type(vector_R8P), allocatable :: q(:)     !< Moved points.
   real(R8P),        allocatable :: d(:), k1(:,:), k2(:,:), t1(:,:,:), t2(:,:,:) !< Work.
   real(R8P)                     :: w(3)     !< Work.
   integer(I4P)                  :: m, nq, k !< Work.

   nq = size(points, kind=I4P)
   allocate(d(nq), k1(2, nq), k2(2, nq), t1(3, 2, nq), t2(3, 2, nq), q(nq))
   pose = pose_from_axis_angle([-1._R8P, 0.5_R8P, 2._R8P], 0.6_R8P, [-4._R8P, 1._R8P, 9._R8P])
   do m = 1, nq
      w = to_world(pose, [points(m)%x, points(m)%y, points(m)%z]) ; q(m) = vector_R8P(w(1), w(2), w(3))
   enddo
   mismatch = 0
   call surface%build_curvature
   call surface%enter_device
   do k = 1, 2
      if (k == 1) then
         call surface%query_many(points=points, distances=d, principal_curvatures=k1, principal_directions=t1)
         call surface%query_many_device(points=points, distances=d, principal_curvatures=k2, principal_directions=t2)
      else
         call surface%query_many(points=q, distances=d, principal_curvatures=k1, principal_directions=t1, pose=pose)
         call surface%query_many_device(points=q, distances=d, principal_curvatures=k2, principal_directions=t2, pose=pose)
      endif
      mismatch = mismatch + count(k1 /= k2) + count(t1 /= t2)
   enddo
   call surface%exit_device
   endsubroutine curvature_case

   subroutine closure_case(mismatch, ghosts)
   !< fd_closure_3d on the device, copied back and resident (then update_host), against the host (WP1 step 04): cell-centre
   !< lines of grid_n points per axis over the surface box inflated by 10 %, reach 3, three probes, the curvature (built by
   !< `curvature_case`), ILW crossings; unposed, then posed (a rotation of 0.2 rad about the box centre and a shift of
   !< two spacings) with velocities. Every field by bits (`ib_closure_mismatches`). With the timing tables:
   !< `closure_timing` at the bench's grid size.
   integer, intent(out)     :: mismatch !< Mismatches.
   integer, intent(out)     :: ghosts   !< Ghosts of the unposed table.
   type(ib_closure_t)       :: ch, cd, cr !< Host, device, resident tables.
   type(rigid_pose_t)       :: pose     !< Pose.
   real(R8P), allocatable   :: x(:), y(:), z(:) !< Lines.
   real(R8P)                :: h        !< Spacing.
   integer(I4P)             :: k        !< Counter.

   call closure_lines(grid_n, x, y, z, h, pose)
   mismatch = 0 ; ghosts = 0
   call surface%enter_device
   do k = 1, 2
      if (k == 1) then
         call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
         call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], ilw=.true., &
                            device=.true.)
         call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true., &
                            resident=.true.)
         ghosts = ch%n
      else
         call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], pose=pose, &
                            linear_velocity=[0.1_R8P, 0._R8P, -0.2_R8P], angular_velocity=[0._R8P, 1._R8P, 0.5_R8P], ilw=.true.)
         call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], pose=pose, &
                            linear_velocity=[0.1_R8P, 0._R8P, -0.2_R8P], angular_velocity=[0._R8P, 1._R8P, 0.5_R8P], ilw=.true., &
                            device=.true.)
         call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], pose=pose, &
                            linear_velocity=[0.1_R8P, 0._R8P, -0.2_R8P], angular_velocity=[0._R8P, 1._R8P, 0.5_R8P], ilw=.true., &
                            resident=.true.)
      endif
      call cr%update_host
      mismatch = mismatch + ib_closure_mismatches(ch, cd) + ib_closure_mismatches(ch, cr)
      if (ch%n == 0 .or. .not. cr%on_device .or. .not. ch%with_curvature) mismatch = mismatch + 1
      if (ch%n == 0) print '(A,I0,A)', '   closure lines (pass ', k, ') hold no ghost: the grid misses this body'
      call ib_closure_reset(cr)
   enddo
   call surface%exit_device
   if (timing) call closure_timing(grid_n, mismatch, x, y, z, h, pose)
   endsubroutine closure_case

   subroutine deformed_closure_case(mismatch, ghosts)
   !< The closure of a deforming body on the device (#125 step 2.2): a copy of the surface loaded from the file, its shape
   !< operator built, mapped by enter_device, then update_vertices on the mapped body (a non-uniform radial pulsation
   !< about the box centre: x -> c + (1 + 0.06 (x - c)_z / L) (x - c), L the largest box side), then fd_closure_3d copied
   !< back and resident against the host on the lines of `closure_lines` (reach 3, three probes, ILW), and the vertex
   !< velocities 0.06 (x - c)_z / L (x - c) at the feet and the ILW crossings by transfer_to_closure on the resident table
   !< (device) against the host table; every field by bits. With the timing tables: update_vertices of the mapped body,
   !< the resident closure and the device transfer on 64^3 and 128^3 lines (best of 5 after a warm-up), and the share
   !< of the update in a stage (#125 D5: a device-side update only if update / closure > 0.25 at 128^3).
   !< Four stages since #126 step 2.1, each compared as above: the update (tree refitted: the mapped copy refreshed in
   !< place), an update to a second shape with rebuild_ratio = 0 (tree rebuilt while mapped: mapped afresh), the first
   !< shape again (in place after a rebuild), a rigid `move` about the box centre (in place, directions rotated); the
   !< ghosts summed over the stages.
   integer, intent(out)              :: mismatch !< Mismatches.
   integer, intent(out)              :: ghosts   !< Ghosts.
   type(surface_stl_object)          :: sf, sh   !< The deforming body, an unmapped twin (timing).
   type(vertex_pool_object), pointer :: pool     !< Its vertex pool.
   type(ib_closure_t)                :: ch, cd, cr !< Host, device, resident tables.
   type(rigid_pose_t)                :: pose     !< Pose of closure_lines (unused).
   type(vector_R8P)                  :: lo, hi, cc !< Box, a vertex.
   real(R8P), allocatable            :: x(:), y(:), z(:), pos(:,:), vel(:,:), fh(:,:), fd(:,:), ih(:,:,:), id(:,:,:)
   real(R8P), allocatable            :: pos2(:,:) !< A second shape (stage 2).
   real(R8P)                         :: h, c(3), el, s, t(4), t0, rc(3)
   type(rigid_pose_t)                :: pm       !< Rigid move of stage 4.
   integer(I4P)                      :: i, k, nn, stage

   call sf%load_from_file(file_name=trim(stl_path), guess_format=.true.)
   call sf%build_curvature
   call sf%enter_device
   pool => sf%get_vertex_pool()
   lo = sf%get_bmin() ; hi = sf%get_bmax()
   c = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z] ; el = max(hi%x - lo%x, hi%y - lo%y, hi%z - lo%z)
   allocate(pos(3, pool%vertex_count()), vel(3, pool%vertex_count()))
   do i = 1, pool%vertex_count()
      cc = pool%coord(i)
      s = 0.06_R8P * (cc%z - c(3)) / el
      pos(:, i) = c + (1._R8P + s) * ([cc%x, cc%y, cc%z] - c)
      vel(:, i) = s * ([cc%x, cc%y, cc%z] - c)
   enddo
   call closure_lines(grid_n, x, y, z, h, pose)
   allocate(pos2(3, pool%vertex_count()))
   do i = 1, pool%vertex_count()
      cc = pool%coord(i)
      pos2(:, i) = c + (1._R8P - 0.04_R8P * (cc%x - c(1)) / el) * ([cc%x, cc%y, cc%z] - c)
   enddo
   rc = to_world(pose_from_axis_angle([0.3_R8P, -0.2_R8P, 1._R8P], 0.2_R8P, [0._R8P, 0._R8P, 0._R8P]), c)
   pm = pose_from_axis_angle([0.3_R8P, -0.2_R8P, 1._R8P], 0.2_R8P, c - rc) ! about the box centre
   mismatch = 0 ; ghosts = 0
   do stage = 1, 4 ! the mapped copy refreshed in place, or mapped afresh after a rebuild (#126 step 2.1)
      select case (stage)
      case (1) ; call sf%update_vertices(pos)                         ! tree refitted: in place
      case (2) ; call sf%update_vertices(pos2, rebuild_ratio=0._R8P)  ! tree rebuilt while mapped: mapped afresh
      case (3) ; call sf%update_vertices(pos)                         ! in place after a rebuild
      case (4) ; call sf%move(pm)                                     ! rigid: in place, directions rotated
      endselect
      call fd_closure_3d(sf, x, y, z, [3_I4P, 3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
      call fd_closure_3d(sf, x, y, z, [3_I4P, 3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], ilw=.true., device=.true.)
      call fd_closure_3d(sf, x, y, z, [3_I4P, 3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true., resident=.true.)
      if (allocated(fh)) deallocate(fh, fd, ih, id)
      allocate(fh(3, ch%n), fd(3, ch%n), ih(3, 6, ch%n), id(3, 6, ch%n))
      call transfer_to_closure(sf, ch, fh, vertex_field=vel, ilw_values=ih)
      call transfer_to_closure(sf, cr, fd, vertex_field=vel, ilw_values=id, device=.true.)
      call cr%update_host
      mismatch = mismatch + ib_closure_mismatches(ch, cd) + ib_closure_mismatches(ch, cr) + count(fh /= fd) + count(ih /= id)
      if (ch%n == 0 .or. .not. cr%on_device .or. .not. ch%with_curvature) mismatch = mismatch + 1
      ghosts = ghosts + ch%n
      call ib_closure_reset(cr)
   enddo
   call sf%update_vertices(pos) ! the timing below starts from the first stage's shape
   call get_environment_variable('FOSSIL_DEFORMED_TIMING', env_value, status=env_status)
   if (timing .or. (env_status == 0 .and. trim(env_value) == '1')) then
      call sh%load_from_file(file_name=trim(stl_path), guess_format=.true.) ! an unmapped twin: the host part
      call sh%build_curvature
      print '(A)', 'deformed closure timing [s] (best of 5): lines, update_vertices (mapped), closure resident, '// &
                   'transfer device, update / closure, update unmapped (host part), refresh (mapped - unmapped)'
      do k = 1, 2
         nn = merge(64_I4P, 128_I4P, k == 1)
         call closure_lines(nn, x, y, z, h, pose)
         t = huge(1._R8P)
         do i = 1, 6 ! the first call warms up
            t0 = wall_clock() ; call sf%update_vertices(pos) ; if (i > 1) t(1) = min(t(1), wall_clock() - t0)
            t0 = wall_clock() ; call sh%update_vertices(pos) ; if (i > 1) t(4) = min(t(4), wall_clock() - t0)
            t0 = wall_clock()
            call fd_closure_3d(sf, x, y, z, [3_I4P, 3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true., resident=.true.)
            if (i > 1) t(2) = min(t(2), wall_clock() - t0)
            if (allocated(fd)) deallocate(fd, id)
            allocate(fd(3, cr%n), id(3, 6, cr%n))
            t0 = wall_clock() ; call transfer_to_closure(sf, cr, fd, vertex_field=vel, ilw_values=id, device=.true.)
            if (i > 1) t(3) = min(t(3), wall_clock() - t0)
            call ib_closure_reset(cr)
         enddo
         print '(I6,A,3F11.5,F9.3,2F11.5)', nn, '^3', t(1:3), t(1) / t(2), t(4), t(1) - t(4)
      enddo
   endif
   call sf%exit_device
   endsubroutine deformed_closure_case

   function wall_clock() result(t)
   !< Wall clock [s], after the device's queue is drained.
   real(R8P)      :: t
   integer(I8P)   :: c, r

   !$acc wait
   call system_clock(c, r) ; t = real(c, R8P) / real(r, R8P)
   endfunction wall_clock

   subroutine closure_bodies_case(mismatch, ghosts)
   !< fd_closure_3d_bodies on the device, copied back and resident (then update_host), against the host (#109 WP3 step 01):
   !< two copies of the surface, the second rotated and shifted by 0.55 of the box width along x (a narrow gap or an
   !< overlap, depending on the body), grid_n cell-centre points per axis over the union box, reach 3, three probes, the
   !< curvature, ILW, velocities per body. Every field by bits. The two bodies are copies of `surface`, mapped
   !< themselves.
   integer, intent(out)     :: mismatch !< Mismatches.
   integer, intent(out)     :: ghosts   !< Ghosts.
   type(surface_stl_object) :: sf(2)    !< The two bodies.
   type(ib_closure_t)       :: ch, cd, cr !< Host, device, resident tables.
   type(rigid_pose_t)       :: pp(2)    !< Poses.
   type(vector_R8P)         :: lo, hi   !< Surface box.
   real(R8P), allocatable   :: x(:), y(:), z(:) !< Lines.
   real(R8P)                :: c(3), ext(3), sh, h, lv(3, 2), av(3, 2) !< Box, shift, spacing, velocities.
   integer(I4P)             :: m        !< Counter.

   lo = surface%get_bmin() ; hi = surface%get_bmax()
   c = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z] ; ext = 1.1_R8P * [hi%x - lo%x, hi%y - lo%y, hi%z - lo%z]
   sh = 0.55_R8P * (hi%x - lo%x) ; c(1) = c(1) + 0.5_R8P * sh ; ext(1) = ext(1) + sh
   allocate(x(grid_n), y(grid_n), z(grid_n))
   do m = 1, grid_n
      x(m) = c(1) + ext(1) * ((m - 0.5_R8P) / grid_n - 0.5_R8P)
      y(m) = c(2) + ext(2) * ((m - 0.5_R8P) / grid_n - 0.5_R8P)
      z(m) = c(3) + ext(3) * ((m - 0.5_R8P) / grid_n - 0.5_R8P)
   enddo
   h = maxval(ext) / grid_n
   pp(1) = pose_from_axis_angle([0._R8P, 0._R8P, 1._R8P], 0._R8P, [0._R8P, 0._R8P, 0._R8P])
   pp(2) = pose_from_axis_angle([0.2_R8P, 1._R8P, -0.3_R8P], 0.1_R8P)
   c = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z]
   pp(2) = pose_from_axis_angle([0.2_R8P, 1._R8P, -0.3_R8P], 0.1_R8P, c - matmul(pp(2)%r, c) + [sh, 0.5_R8P * h, 0._R8P])
   lv = reshape([0.1_R8P, 0._R8P, -0.2_R8P, -0.05_R8P, 0.1_R8P, 0._R8P], [3, 2])
   av = reshape([0._R8P, 1._R8P, 0.5_R8P, 0.3_R8P, 0._R8P, -0.2_R8P], [3, 2])
   do m = 1, 2
      sf(m) = surface
      call sf(m)%enter_device
   enddo
   call fd_closure_3d_bodies(sf, x, y, z, [3_I4P, 3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], poses=pp, &
                             linear_velocities=lv, angular_velocities=av, ilw=.true.)
   call fd_closure_3d_bodies(sf, x, y, z, [3_I4P, 3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], poses=pp, &
                             linear_velocities=lv, angular_velocities=av, ilw=.true., device=.true.)
   call fd_closure_3d_bodies(sf, x, y, z, [3_I4P, 3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], poses=pp, &
                             linear_velocities=lv, angular_velocities=av, ilw=.true., resident=.true.)
   call cr%update_host
   if (allocated(ch%points) .and. allocated(cd%points) .and. allocated(cr%points)) then ! a refused call resets a table
      mismatch = ib_closure_mismatches(ch, cd) + ib_closure_mismatches(ch, cr)
   else
      mismatch = 1
   endif
   if (ch%n == 0 .or. .not. cr%on_device .or. .not. ch%with_bodies) mismatch = mismatch + 1
   ghosts = ch%n
   print '(A,I0,A,I0,A,I0,A)', '   closure bodies: ', ch%n, ' ghosts, ', count(ch%shared), ' shared, ', &
         count(ch%overlap), ' overlapping'
   call ib_closure_reset(cr)
   call sf(1)%exit_device ; call sf(2)%exit_device
   endsubroutine closure_bodies_case

   subroutine loads_bodies_case(mismatch, samples)
   !< load_samples_3d_bodies on the device, copied back and resident (then update_host), against the host (#109 WP3 step
   !< 02): the two posed bodies of `closure_bodies_case` (copies of `surface`, mapped themselves), its lines, order 3,
   !< probes h, 2h, 3h. Every field by bits.
   integer, intent(out)     :: mismatch   !< Mismatches.
   integer, intent(out)     :: samples    !< Samples.
   type(surface_stl_object) :: sf(2)      !< The two bodies.
   type(load_samples_t)     :: sh, sd, sr !< Host, device, resident samples.
   type(rigid_pose_t)       :: pp(2)      !< Poses.
   type(vector_R8P)         :: lo, hi     !< Surface box.
   real(R8P), allocatable   :: x(:), y(:), z(:) !< Lines.
   real(R8P)                :: c(3), ext(3), shx, h !< Box, shift, spacing.
   integer(I4P)             :: m          !< Counter.

   lo = surface%get_bmin() ; hi = surface%get_bmax()
   c = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z] ; ext = 1.1_R8P * [hi%x - lo%x, hi%y - lo%y, hi%z - lo%z]
   shx = 0.55_R8P * (hi%x - lo%x) ; c(1) = c(1) + 0.5_R8P * shx ; ext(1) = ext(1) + shx
   allocate(x(grid_n), y(grid_n), z(grid_n))
   do m = 1, grid_n
      x(m) = c(1) + ext(1) * ((m - 0.5_R8P) / grid_n - 0.5_R8P)
      y(m) = c(2) + ext(2) * ((m - 0.5_R8P) / grid_n - 0.5_R8P)
      z(m) = c(3) + ext(3) * ((m - 0.5_R8P) / grid_n - 0.5_R8P)
   enddo
   h = maxval(ext) / grid_n
   pp(1) = pose_from_axis_angle([0._R8P, 0._R8P, 1._R8P], 0._R8P, [0._R8P, 0._R8P, 0._R8P])
   c = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z]
   pp(2) = pose_from_axis_angle([0.2_R8P, 1._R8P, -0.3_R8P], 0.1_R8P)
   pp(2) = pose_from_axis_angle([0.2_R8P, 1._R8P, -0.3_R8P], 0.1_R8P, c - matmul(pp(2)%r, c) + [shx, 0.5_R8P * h, 0._R8P])
   do m = 1, 2
      sf(m) = surface
      call sf(m)%enter_device
   enddo
   call load_samples_3d_bodies(sf, x, y, z, sh, poses=pp, order=3_I4P, lengths=[h, 2 * h, 3 * h])
   call load_samples_3d_bodies(sf, x, y, z, sd, poses=pp, order=3_I4P, lengths=[h, 2 * h, 3 * h], device=.true.)
   call load_samples_3d_bodies(sf, x, y, z, sr, poses=pp, order=3_I4P, lengths=[h, 2 * h, 3 * h], resident=.true.)
   call sr%update_host
   if (allocated(sh%points) .and. allocated(sd%points) .and. allocated(sr%points)) then ! a refused call resets the set
      mismatch = load_samples_mismatches(sh, sd) + load_samples_mismatches(sh, sr)
   else
      mismatch = 1
   endif
   if (sh%n == 0 .or. .not. sr%on_device .or. .not. sh%with_bodies) mismatch = mismatch + 1
   samples = sh%n
   if (sh%n > 0) then
      print '(A,I0,A,I0,A,ES10.3)', '   load samples bodies: ', sh%n, ' samples, ', count(.not. sh%visible), &
            ' probes not visible, least clearance ', minval(sh%clearance)
   endif
   call load_samples_reset(sr)
   call sf(1)%exit_device ; call sf(2)%exit_device
   endsubroutine loads_bodies_case

   subroutine loads_case(mismatch, samples, lmismatch)
   !< load_samples_3d on the device, copied back and resident (then update_host), against the host (#109 WP2 step 01):
   !< order 3, three probes h, 2h, -h on the lines of the closure-table case; unposed, then posed (its pose). Every field
   !< by bits (`load_samples_mismatches`). Then integrate_loads (step 02) of a pressure and a shear at the samples about
   !< the box centre, per patch and per body: the device path on the host samples (copied in), on the resident samples
   !< before update_host (read on the device) and with p, tau mapped by the caller, against the host path, by bits.
   integer, intent(out)   :: mismatch  !< Mismatches.
   integer, intent(out)   :: samples   !< Samples.
   integer, intent(out)   :: lmismatch !< Loads mismatches.
   type(load_samples_t)   :: sh, sd, sr !< Host, device, resident samples.
   type(rigid_pose_t)     :: pose     !< Pose.
   real(R8P), allocatable :: x(:), y(:), z(:) !< Lines.
   real(R8P), allocatable :: p(:), t(:,:), hpf(:,:), hpm(:,:), hbf(:,:), hbm(:,:), dpf(:,:), dpm(:,:), dbf(:,:), &
                             dbm(:,:)  !< Loads.
   real(R8P)              :: h, fh(3), mh(3), ah, fd(3), md(3), ad, ab(3) !< Spacing, loads.
   type(vector_R8P)       :: lo, hi   !< Surface box.
   integer(I4P)           :: k, i, j  !< Counters.

   call closure_lines(grid_n, x, y, z, h, pose)
   mismatch = 0 ; samples = 0 ; lmismatch = 0
   lo = surface%get_bmin() ; hi = surface%get_bmax() ; ab = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z]
   call surface%enter_device
   do k = 1, 2
      if (k == 1) then
         call load_samples_3d(surface, x, y, z, sh, order=3_I4P, lengths=[h, 2 * h, -h])
         call load_samples_3d(surface, x, y, z, sd, order=3_I4P, lengths=[h, 2 * h, -h], device=.true.)
         call load_samples_3d(surface, x, y, z, sr, order=3_I4P, lengths=[h, 2 * h, -h], resident=.true.)
         samples = sh%n
      else
         call load_samples_3d(surface, x, y, z, sh, order=3_I4P, lengths=[h, 2 * h, -h], pose=pose)
         call load_samples_3d(surface, x, y, z, sd, order=3_I4P, lengths=[h, 2 * h, -h], pose=pose, device=.true.)
         call load_samples_3d(surface, x, y, z, sr, order=3_I4P, lengths=[h, 2 * h, -h], pose=pose, resident=.true.)
      endif
      if (allocated(p)) deallocate(p, t)
      allocate(p(sh%n), t(3, sh%n))
      do i = 1, sh%n
         p(i) = 1._R8P - sh%points(3, i) + 0.1_R8P * sin(7 * sh%points(1, i))
         t(1, i) = 0.05_R8P * cos(5 * sh%points(2, i)) ; t(2, i) = 0.02_R8P * sh%points(3, i)
         t(3, i) = 0.03_R8P * sh%points(1, i)
      enddo
      call integrate_loads(sh, fh, mh, pressure=p, shear=t, about=ab, per_patch_force=hpf, per_patch_moment=hpm, &
                           per_body_force=hbf, per_body_moment=hbm, area=ah)
      do j = 1, 3
         select case (j)
         case (1) ! host samples, copied in
            call integrate_loads(sh, fd, md, pressure=p, shear=t, about=ab, per_patch_force=dpf, per_patch_moment=dpm, &
                                 per_body_force=dbf, per_body_moment=dbm, area=ad, device=.true.)
         case (2) ! resident samples, read on the device (before update_host)
            call integrate_loads(sr, fd, md, pressure=p, shear=t, about=ab, per_patch_force=dpf, per_patch_moment=dpm, &
                                 per_body_force=dbf, per_body_moment=dbm, area=ad, device=.true.)
         case default ! p and tau mapped by the caller too
            !$acc enter data copyin(p, t)
            call integrate_loads(sr, fd, md, pressure=p, shear=t, about=ab, per_patch_force=dpf, per_patch_moment=dpm, &
                                 per_body_force=dbf, per_body_moment=dbm, area=ad, device=.true.)
            !$acc exit data delete(p, t)
         endselect
         lmismatch = lmismatch + bits_diff([fd, md, ad], [fh, mh, ah])
         lmismatch = lmismatch + bits_diff(reshape(dpf, [size(dpf)]), reshape(hpf, [size(hpf)]))
         lmismatch = lmismatch + bits_diff(reshape(dpm, [size(dpm)]), reshape(hpm, [size(hpm)]))
         lmismatch = lmismatch + bits_diff(reshape(dbf, [size(dbf)]), reshape(hbf, [size(hbf)]))
         lmismatch = lmismatch + bits_diff(reshape(dbm, [size(dbm)]), reshape(hbm, [size(hbm)]))
      enddo
      call sr%update_host
      mismatch = mismatch + load_samples_mismatches(sh, sd) + load_samples_mismatches(sh, sr)
      if (sh%n == 0 .or. .not. sr%on_device) mismatch = mismatch + 1
      call load_samples_reset(sr)
   enddo
   call surface%exit_device
   endsubroutine loads_case

   subroutine transfer_case(mismatch, points)
   !< The field transfer (#109 WP2 step 04) on the device against the host, by bits: a two-component vertex field and a
   !< three-component facet field at the feet and ILW crossings of the posed closure table (the host table copied in; the
   !< resident table with the field mapped by the caller), at the order-3 load samples (host and resident samples), and
   !< `samples_to_vertices` of a field at the samples (host samples; resident samples with the values and the field
   !< mapped by the caller, then `update host`).
   integer, intent(out)   :: mismatch !< Mismatches.
   integer, intent(out)   :: points   !< Points (feet, crossings, samples).
   type(ib_closure_t)     :: ch, cr   !< Host, resident tables.
   type(load_samples_t)   :: sh, sr   !< Host, resident samples.
   type(rigid_pose_t)     :: pose     !< Pose.
   type(vertex_pool_object), pointer :: pool !< Vertex pool.
   real(R8P), allocatable :: x(:), y(:), z(:), vf(:,:), ff(:,:), hv(:,:), dv(:,:), hi(:,:,:), di(:,:,:), hf(:,:), &
                             df(:,:), sv(:,:), fh(:,:), fd(:,:) !< Lines, fields, values.
   type(vector_R8P)       :: c        !< A vertex.
   real(R8P)              :: h        !< Spacing.
   integer(I4P)           :: v, f, nv, nf, k !< Counters.

   call closure_lines(grid_n, x, y, z, h, pose)
   mismatch = 0
   call surface%enter_device
   pool => surface%get_vertex_pool()
   nv = pool%vertex_count() ; nf = surface%get_facets_number()
   allocate(vf(2, nv), ff(3, nf))
   do v = 1, nv
      c = pool%coord(v) ; vf(1, v) = sin(3 * c%x) + c%y * c%z ; vf(2, v) = c%x - 2 * c%z
   enddo
   do f = 1, nf
      ff(:, f) = [real(f, R8P), -real(f, R8P), 0.5_R8P * f]
   enddo
   ! closure feet and ILW crossings
   call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], ch, pose=pose, ilw=.true.)
   call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cr, pose=pose, ilw=.true., resident=.true.)
   allocate(hv(2, ch%n), dv(2, ch%n), hi(2, 6, ch%n), di(2, 6, ch%n), hf(3, ch%n), df(3, ch%n))
   call transfer_to_closure(surface, ch, hv, vertex_field=vf, ilw_values=hi, pose=pose)
   call transfer_to_closure(surface, ch, dv, vertex_field=vf, ilw_values=di, pose=pose, device=.true.)
   mismatch = mismatch + bits_diff(reshape(hv, [size(hv)]), reshape(dv, [size(dv)])) + &
              bits_diff(reshape(hi, [size(hi)]), reshape(di, [size(di)]))
   !$acc enter data copyin(vf)
   call transfer_to_closure(surface, cr, dv, vertex_field=vf, ilw_values=di, pose=pose, device=.true.)
   !$acc exit data delete(vf)
   mismatch = mismatch + bits_diff(reshape(hv, [size(hv)]), reshape(dv, [size(dv)])) + &
              bits_diff(reshape(hi, [size(hi)]), reshape(di, [size(di)]))
   call transfer_to_closure(surface, ch, hf, facet_field=ff, pose=pose)
   call transfer_to_closure(surface, cr, df, facet_field=ff, pose=pose, device=.true.)
   mismatch = mismatch + bits_diff(reshape(hf, [size(hf)]), reshape(df, [size(df)]))
   if (ch%n == 0 .or. .not. cr%on_device) mismatch = mismatch + 1
   points = 7 * ch%n
   call ib_closure_reset(cr)
   ! load samples
   call load_samples_3d(surface, samples=sh, order=3_I4P)
   call load_samples_3d(surface, samples=sr, order=3_I4P, resident=.true.)
   deallocate(hv, dv) ; allocate(hv(2, sh%n), dv(2, sh%n), sv(2, sh%n), fh(2, nv), fd(2, nv))
   call transfer_to_samples(surface, sh, hv, vertex_field=vf)
   call transfer_to_samples(surface, sh, dv, vertex_field=vf, device=.true.)
   mismatch = mismatch + bits_diff(reshape(hv, [size(hv)]), reshape(dv, [size(dv)]))
   call transfer_to_samples(surface, sr, dv, vertex_field=vf, device=.true.)
   mismatch = mismatch + bits_diff(reshape(hv, [size(hv)]), reshape(dv, [size(dv)]))
   ! samples to vertices
   do k = 1, sh%n
      sv(1, k) = cos(2 * sh%points(1, k)) * sh%points(2, k) ; sv(2, k) = sh%points(3, k) ** 2
   enddo
   call samples_to_vertices(surface, sh, sv, fh)
   call samples_to_vertices(surface, sh, sv, fd, device=.true.)
   mismatch = mismatch + bits_diff(reshape(fh, [size(fh)]), reshape(fd, [size(fd)]))
   fd = 0._R8P
   !$acc enter data copyin(sv) create(fd)
   call samples_to_vertices(surface, sr, sv, fd, device=.true.)
   !$acc update host(fd)
   !$acc exit data delete(sv, fd)
   mismatch = mismatch + bits_diff(reshape(fh, [size(fh)]), reshape(fd, [size(fd)]))
   if (sh%n == 0 .or. .not. sr%on_device) mismatch = mismatch + 1
   points = points + 2 * sh%n
   call load_samples_reset(sr)
   call surface%exit_device
   endsubroutine transfer_case

   integer function bits_diff(a, b) result(c)
   !< Entries of two real arrays with different bits (sizes differ: the larger size).
   real(R8P), intent(in) :: a(:), b(:) !< Reals.

   if (size(a) /= size(b)) then
      c = max(size(a), size(b))
   else
      c = count(transfer(a, 0_I8P, size(a)) /= transfer(b, 0_I8P, size(b)))
   endif
   endfunction bits_diff

   subroutine closure_lines(nn, x, y, z, h, pose)
   !< The lines of the closure-table cases: nn >= 4 cell-centre points per axis over the surface box inflated by
   !< f = max(1.1, (nn + 1) / (nn - 1)), their spacing h (largest), the pose (0.2 rad about the box centre, a shift of two
   !< spacings). The outermost centres lie W (f (nn - 1) / nn - 1) / 2 >= W / (2 nn) beyond the faces of a box of width W,
   !< so a body that fills its box keeps fluid points around it (#123: with 1.1 alone, nn <= 10 put every centre inside
   !< the box, all solid for a cube, and the table was empty; nn = 11 put the outermost ones on its faces). f = 1.1 for
   !< nn >= 21: those lines are unchanged.
   integer(I4P),           intent(in)  :: nn               !< Points per axis.
   real(R8P), allocatable, intent(out) :: x(:), y(:), z(:) !< Lines.
   real(R8P),              intent(out) :: h                !< Spacing.
   type(rigid_pose_t),     intent(out) :: pose             !< Pose.
   type(vector_R8P) :: lo, hi            !< Surface box.
   real(R8P)        :: c(3), ext(3), ax(3), f !< Box centre, extents, axis, inflation.
   integer(I4P)     :: m                 !< Counter.

   lo = surface%get_bmin() ; hi = surface%get_bmax()
   f = max(1.1_R8P, real(nn + 1, R8P) / real(nn - 1, R8P)) ! 22 / 20 rounds to 1.1_R8P: nn >= 21 bit for bit
   c = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z] ; ext = f * [hi%x - lo%x, hi%y - lo%y, hi%z - lo%z]
   allocate(x(nn), y(nn), z(nn))
   do m = 1, nn
      x(m) = c(1) + ext(1) * ((m - 0.5_R8P) / nn - 0.5_R8P)
      y(m) = c(2) + ext(2) * ((m - 0.5_R8P) / nn - 0.5_R8P)
      z(m) = c(3) + ext(3) * ((m - 0.5_R8P) / nn - 0.5_R8P)
   enddo
   h = maxval(ext) / nn
   ax = [0.3_R8P, -1._R8P, 0.5_R8P]
   pose = pose_from_axis_angle(ax, 0.2_R8P)
   pose = pose_from_axis_angle(ax, 0.2_R8P, c - matmul(pose%r, c) + [2._R8P * h, -h, 0._R8P])
   endsubroutine closure_lines

   subroutine closure_timing(nn, mismatch, xi, yi, zi, hi, posei)
   !< Closure-table timing (#109 WP1 step 06) on nn^3 cell-centre lines (`closure_lines`, or the given ones), reach 3, three
   !< probes, the curvature, ILW: unposed, then posed with velocities; per row CPU / device copied back / device resident,
   !< best of 5 after one warm-up call, path by path (wall clock, `!$acc wait` before each clock read). The tables of the timed
   !< calls are compared by bits (added to mismatch). The surface is mapped for the call (curvature built first).
   integer(I4P),       intent(in)           :: nn       !< Points per axis.
   integer,            intent(inout)        :: mismatch !< Mismatches (added).
   real(R8P),          intent(in), optional :: xi(:), yi(:), zi(:), hi !< Lines and spacing (else closure_lines).
   type(rigid_pose_t), intent(in), optional :: posei    !< Pose (with the lines).
   type(ib_closure_t)     :: ch, cd, cr !< Host, device, resident tables.
   type(rigid_pose_t)     :: pose     !< Pose.
   real(R8P), allocatable :: x(:), y(:), z(:) !< Lines.
   real(R8P)              :: h, t(3, 5) !< Spacing, times.
   integer(I8P)           :: c0, c1, rate !< Clock.
   integer(I4P)           :: k, r, w, ng !< Counters.
   character(8)           :: label  !< Row label.

   if (present(xi)) then
      x = xi ; y = yi ; z = zi ; h = hi ; pose = posei
   else
      call closure_lines(nn, x, y, z, h, pose)
   endif
   call system_clock(count_rate=rate)
   call surface%enter_device
   do k = 1, 2
      do w = 1, 3 ! path by path, so a device call follows a device call (a GPU left idle clocks down)
         do r = 0, 5
            !$acc wait
            call system_clock(c0)
            if (k == 1) then
               select case (w)
               case (1) ; call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
               case (2) ; call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], &
                                             ilw=.true., device=.true.)
               case (3) ; call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], &
                                             ilw=.true., resident=.true.)
               endselect
            else
               select case (w)
               case (1) ; call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], &
                                             pose=pose, linear_velocity=[0.1_R8P, 0._R8P, -0.2_R8P], &
                                             angular_velocity=[0._R8P, 1._R8P, 0.5_R8P], ilw=.true.)
               case (2) ; call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], &
                                             pose=pose, linear_velocity=[0.1_R8P, 0._R8P, -0.2_R8P], &
                                             angular_velocity=[0._R8P, 1._R8P, 0.5_R8P], ilw=.true., device=.true.)
               case (3) ; call fd_closure_3d(surface, x, y, z, [3_I4P, 3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], &
                                             pose=pose, linear_velocity=[0.1_R8P, 0._R8P, -0.2_R8P], &
                                             angular_velocity=[0._R8P, 1._R8P, 0.5_R8P], ilw=.true., resident=.true.)
               endselect
            endif
            !$acc wait
            call system_clock(c1)
            if (r > 0) t(w, r) = real(c1 - c0, R8P) / rate
         enddo
      enddo
      call cr%update_host
      mismatch = mismatch + ib_closure_mismatches(ch, cd) + ib_closure_mismatches(ch, cr)
      if (ch%n == 0 .or. .not. cr%on_device) mismatch = mismatch + 1
      ng = ch%n
      call ib_closure_reset(cr)
      label = 'unposed' ; if (k == 2) label = 'posed'
      print '(A,I0,A,A,A,I0,A)', 'closure table timing (fd_closure_3d, ', nn, '^3 lines, ', trim(label), ', ', ng, &
                                 ' ghosts, reach 3, 3 probes, curvature, ILW; best of 5 after a warm-up) [s]:'
      print '(A,3ES11.3,A,F6.2,A,F6.2,A)', '   CPU / device copied back / device resident: ', minval(t(1, :)), &
            minval(t(2, :)), minval(t(3, :)), '  (', minval(t(1, :)) / minval(t(2, :)), 'x, ', &
            minval(t(1, :)) / minval(t(3, :)), 'x)'
   enddo
   call surface%exit_device
   endsubroutine closure_timing

   subroutine deviation_case(mismatch)
   !< surface%deviation with device=.true. vs the CPU path (issue #60): a copy of the surface rotated by 2 degrees about
   !< its centre against the surface (entered), certified bounds at 1e-2 of the diagonal, work capped at 200 000
   !< triangles; lower, upper, status and per_vertex compared bit for bit.
   integer, intent(out)     :: mismatch     !< Mismatches.
   type(surface_stl_object) :: moved        !< The rotated copy.
   type(rigid_pose_t)       :: pose         !< Rotation about the centre.
   type(vector_R8P)         :: lo, hi       !< Bounding box.
   real(R8P), allocatable   :: pv1(:), pv2(:) !< Per-vertex distances.
   real(R8P)                :: l1, u1, l2, u2, c(3), tol !< Bounds, centre, tolerance.
   integer(I4P)             :: s1, s2       !< Statuses.

   lo = surface%get_bmin() ; hi = surface%get_bmax()
   c = 0.5_R8P * [lo%x + hi%x, lo%y + hi%y, lo%z + hi%z]
   tol = 1.e-2_R8P * norm2([hi%x - lo%x, hi%y - lo%y, hi%z - lo%z])
   pose = pose_from_axis_angle([1._R8P, 1._R8P, 1._R8P], 2._R8P * acos(-1._R8P) / 180._R8P)
   pose%t = c - matmul(pose%r, c)
   moved = surface
   call moved%move(pose)
   call moved%deviation(surface, lower=l1, upper=u1, per_vertex=pv1, tolerance=tol, max_triangles=200000_I4P, status=s1)
   call surface%enter_device
   call moved%deviation(surface, lower=l2, upper=u2, per_vertex=pv2, tolerance=tol, max_triangles=200000_I4P, &
                        device=.true., status=s2)
   call surface%exit_device
   mismatch = merge(0, 1, l1 == l2) + merge(0, 1, u1 == u2) + merge(0, 1, s1 == s2) + count(pv1 /= pv2)
   print '(A,2ES12.4,A,I0)', '   deviation of a 2-degree rotated copy: ', l1, u1, ', status ', s1
   endsubroutine deviation_case

   subroutine feature_case(mismatch)
   !< box_feature_many_device vs box_feature_many and query_many_device vs query_many feature distances (issue #61): the
   !< bench surface's feature edges (default 30 degrees), a 24^3 block of cells over its bounding box and their centres.
   integer, intent(out)     :: mismatch     !< Mismatches.
   integer(I4P), parameter  :: NC = 24      !< Cells per direction.
   type(vector_R8P)         :: lo_, hi_     !< Bounding box.
   real(R8P), allocatable   :: blo(:,:), bhi(:,:) !< Cell boxes.
   logical,   allocatable   :: t1(:), t2(:) !< Touched.
   type(vector_R8P), allocatable :: cq(:)   !< Cell centres.
   real(R8P), allocatable   :: fd1(:), fd2(:), dq(:) !< Feature distances, distances.
   real(R8P)                :: h(3)         !< Cell size.
   integer(I4P)             :: i, j, k, c, st !< Counters.

   lo_ = surface%get_bmin() ; hi_ = surface%get_bmax()
   h = [hi_%x - lo_%x, hi_%y - lo_%y, hi_%z - lo_%z] / NC
   allocate(blo(3, NC**3), bhi(3, NC**3), t1(NC**3), t2(NC**3))
   c = 0
   do k = 1, NC ; do j = 1, NC ; do i = 1, NC
      c = c + 1 ; blo(:, c) = [lo_%x, lo_%y, lo_%z] + h * [i - 1, j - 1, k - 1] ; bhi(:, c) = blo(:, c) + h
   enddo ; enddo ; enddo
   call surface%build_features(status=st)
   call surface%box_feature_many(blo, bhi, t1)
   allocate(cq(NC**3), fd1(NC**3), fd2(NC**3), dq(NC**3))
   do c = 1, NC**3                                   ! feature distances at the cell centres (step 3)
      cq(c) = vector_R8P(0.5_R8P * (blo(1, c) + bhi(1, c)), 0.5_R8P * (blo(2, c) + bhi(2, c)), 0.5_R8P * (blo(3, c) + bhi(3, c)))
   enddo
   call surface%query_many(points=cq, distances=dq, feature_distances=fd1)
   call surface%enter_device
   call surface%box_feature_many_device(blo, bhi, t2)
   call surface%query_many_device(points=cq, distances=dq, feature_distances=fd2)
   call surface%exit_device
   mismatch = count(t1 .neqv. t2) + count(fd1 /= fd2)
   print '(A,I0,A,I0)', '   feature cells touched: ', count(t1), ' of ', NC**3
   endsubroutine feature_case

   subroutine thin_case(mismatch)
   !< box_thin_many_device vs box_thin_many (issue #62): the axial-ray thickness of the bench surface (rays=1; open
   !< surfaces leave huge values, never thin), build_thin, a 24^3 block of cells over its bounding box, the factor set so
   !< the threshold is the mean finite thickness on the largest cell side.
   integer, intent(out)     :: mismatch     !< Mismatches.
   integer(I4P), parameter  :: NC = 24      !< Cells per direction.
   type(vector_R8P)         :: lo_, hi_     !< Bounding box.
   real(R8P), allocatable   :: blo(:,:), bhi(:,:), th(:) !< Cell boxes, thickness.
   logical,   allocatable   :: t1(:), t2(:) !< Touched.
   real(R8P)                :: h(3), factor !< Cell size, threshold factor.
   integer(I4P)             :: i, j, k, c, st !< Counters.

   lo_ = surface%get_bmin() ; hi_ = surface%get_bmax()
   h = [hi_%x - lo_%x, hi_%y - lo_%y, hi_%z - lo_%z] / NC
   allocate(blo(3, NC**3), bhi(3, NC**3), t1(NC**3), t2(NC**3))
   c = 0
   do k = 1, NC ; do j = 1, NC ; do i = 1, NC
      c = c + 1 ; blo(:, c) = [lo_%x, lo_%y, lo_%z] + h * [i - 1, j - 1, k - 1] ; bhi(:, c) = blo(:, c) + h
   enddo ; enddo ; enddo
   call surface%thickness(thickness=th, rays=1_I4P, status=st)
   factor = sum(th, th < huge(1._R8P)) / max(1, count(th < huge(1._R8P))) / maxval(h)
   call surface%build_thin(thickness=th, status=st)
   call surface%box_thin_many(blo, bhi, factor, t1)
   call surface%enter_device
   call surface%box_thin_many_device(blo, bhi, factor, t2)
   call surface%exit_device
   mismatch = count(t1 .neqv. t2)
   print '(A,I0,A,I0)', '   thin cells touched: ', count(t1), ' of ', NC**3
   endsubroutine thin_case

   subroutine block_case(mismatch, hole_mismatch, donor_mismatch)
   !< Point location in a curvilinear block on the device against the CPU (issue #71): a wavy 3-D O-grid of
   !< 65 x 17 x 17 vertices with its seam, 50000 points in its box; cells, xi (bit for bit) and statuses. Timed.
   integer, intent(out)      :: mismatch               !< Mismatches.
   integer, intent(out)      :: hole_mismatch          !< Hole flag mismatches (issue #72).
   integer, intent(out)      :: donor_mismatch         !< Donor candidate mismatches (issue #72).
   type(donor_set_t), allocatable :: d1(:), d2(:)      !< Donor candidates.
   type(curvilinear_block_t) :: blk(1)                 !< Block.
   type(curvilinear_block_t) :: hb(2)                  !< O-grid with its inner wall, background.
   type(surface_stl_object)  :: cut                    !< Cutter.
   type(topo_record_t)       :: rec                    !< Wall record.
   type(block_logical_t), allocatable :: h1(:), h2(:)  !< Hole flags.
   real(R8P),    allocatable :: gx(:,:,:), gy(:,:,:), gz(:,:,:) !< Background.
   real(R8P),    allocatable :: bx(:,:,:), by(:,:,:), bz(:,:,:), pu(:), pv(:), pw(:), x1(:,:), x2(:,:) !< Data.
   integer(I4P), allocatable :: c1(:,:), c2(:,:), s1(:), s2(:) !< Results.
   integer(I4P)              :: i, j, k, n             !< Counters.
   integer(I8P)              :: t0, t1, t2, rate       !< Clock.
   real(R8P)                 :: r, rr(3), pi2          !< Work.

   pi2 = 2 * acos(-1._R8P)
   allocate(bx(65, 17, 17), by(65, 17, 17), bz(65, 17, 17))
   do k = 1, 17
      do j = 1, 17
         do i = 1, 65
            r = (1._R8P + 0.12_R8P * (j - 1)) * (1._R8P + 0.05_R8P * sin(3 * pi2 * (i - 1) / 64 + 0.4_R8P * k))
            bx(i, j, k) = r * cos(pi2 * (i - 1) / 64) ; by(i, j, k) = r * sin(pi2 * (i - 1) / 64)
            bz(i, j, k) = 0.1_R8P * (k - 1) + 0.03_R8P * cos(pi2 * (i - 1) / 64) * j
         enddo
      enddo
   enddo
   bx(65,:,:) = bx(1,:,:) ; by(65,:,:) = by(1,:,:) ; bz(65,:,:) = bz(1,:,:)
   call blk(1)%initialize(bx, by, bz) ; call detect_topology(blk) ; call blk(1)%build_search
   allocate(pu(50000), pv(50000), pw(50000))
   do n = 1, 50000
      call random_number(rr) ; pu(n) = 6.4_R8P * rr(1) - 3.2_R8P ; pv(n) = 6.4_R8P * rr(2) - 3.2_R8P
      pw(n) = 2.1_R8P * rr(3)
   enddo
   call system_clock(t0, rate)
   call blk(1)%locate_many(pu, pv, pw, c1, x1, s1)
   call system_clock(t1)
   call blk(1)%locate_many_device(pu, pv, pw, c2, x2, s2)
   call system_clock(t2)
   mismatch = count(any(c1 /= c2, dim=1) .or. any(x1 /= x2, dim=1) .or. s1 /= s2)
   print '(A,I0,A,I0,A,F9.2,A,F9.2,A)', 'block location: inside ', count(s1 == 1), ' of ', size(s1), ', serial ', &
         1e3_R8P * (t1 - t0) / rate, ' ms, device ', 1e3_R8P * (t2 - t1) / rate, ' ms (with copies)'
   if (count(s1 == 1) < 10000) mismatch = mismatch + 1
   ! a copy of the mapped block, then the mapped block overwritten by a smaller one and restored (issue #130)
   call blk(1)%enter_device
   hb(1) = blk(1)
   if (hb(1)%get_is_on_device()) mismatch = mismatch + 1
   call hb(1)%enter_device
   call hb(1)%locate_many_device(pu, pv, pw, c2, x2, s2)
   mismatch = mismatch + count(any(c1 /= c2, dim=1) .or. any(x1 /= x2, dim=1) .or. s1 /= s2)
   call hb(2)%initialize(bx(1:9, 1:5, 1:5), by(1:9, 1:5, 1:5), bz(1:9, 1:5, 1:5)) ; call hb(2)%build_search
   hb(1) = hb(2)
   call hb(1)%enter_device
   hb(1) = blk(1)
   if (hb(1)%get_is_on_device()) mismatch = mismatch + 1
   call hb(1)%enter_device
   call hb(1)%locate_many_device(pu, pv, pw, c2, x2, s2)
   mismatch = mismatch + count(any(c1 /= c2, dim=1) .or. any(x1 /= x2, dim=1) .or. s1 /= s2)
   call hb(1)%exit_device ; call blk(1)%exit_device
   ! hole flags (issue #72): the inner wavy wall of the O-grid (an open tube) cuts a 41^3 background block
   hb(1) = blk(1)
   rec%kind = TOPO_BOUNDARY ; rec%face = 3 ; rec%lo = [1, 1, 1] ; rec%hi = [65, 1, 17] ; rec%name = 'wall'
   call hb(1)%add_record(rec)
   allocate(gx(41, 41, 41), gy(41, 41, 41), gz(41, 41, 41))
   do k = 1, 41
      do j = 1, 41
         do i = 1, 41
            gx(i, j, k) = -3.2_R8P + 0.16_R8P * (i - 1) ; gy(i, j, k) = -3.2_R8P + 0.16_R8P * (j - 1)
            gz(i, j, k) = 0.05_R8P * (k - 1)
         enddo
      enddo
   enddo
   call hb(2)%initialize(gx, gy, gz)
   call wall_cutter(hb(1:1), cut)
   call hole_flags(hb, cut, h1)
   call hole_flags(hb, cut, h2, device=.true.)
   hole_mismatch = count(h1(2)%v .neqv. h2(2)%v) + count(h1(1)%v .neqv. h2(1)%v)
   print '(A,I0,A,I0)', 'hole flags: holes ', count(h1(2)%v), ' of ', size(h1(2)%v)
   if (count(h1(2)%v) < 1000) hole_mismatch = hole_mismatch + 1
   call hb(1)%build_search ; call hb(2)%build_search
   call donor_candidates(hb, d1)
   call hb(1)%enter_device ; call hb(2)%enter_device
   call donor_candidates(hb, d2, device=.true.)
   call hb(1)%exit_device ; call hb(2)%exit_device
   donor_mismatch = 0
   do i = 1, 2
      if (any(d1(i)%start /= d2(i)%start)) then
         donor_mismatch = donor_mismatch + 1 ; cycle
      endif
      donor_mismatch = donor_mismatch + count(any(d1(i)%cell /= d2(i)%cell, dim=1) .or. any(d1(i)%xi /= d2(i)%xi, dim=1) &
                                              .or. d1(i)%block /= d2(i)%block .or. d1(i)%status /= d2(i)%status)
   enddo
   print '(A,I0)', 'donor candidates: ', size(d1(1)%block) + size(d1(2)%block)
   if (size(d1(2)%block) < 1000) donor_mismatch = donor_mismatch + 1
   endsubroutine block_case

   subroutine orient3d_case(mismatch)
   !< The exact orient3d and line_crossing_before on the device (issue #100 step 3c) against the host, bit for bit: the
   !< cases of `fossil_orient3d_cases` (near-coplanar grids at 2^0 and 2^40, exact zeros on shared coordinate planes,
   !< coincident points, inexact near-coplanar points far from the origin, random quadruples; the perturbation cases of
   !< line_crossing_before) in one device loop each against the scalar host calls.
   integer, intent(out)      :: mismatch               !< Mismatches.
   real(R8P),    allocatable :: q(:,:), od(:), ltri(:,:), lab(:,:), lc(:) !< Cases, device results.
   integer(I4P), allocatable :: expect(:), lax(:)      !< Expected signs, line axes.
   logical,      allocatable :: len_(:), lexp(:), lbd(:) !< Entering flags, exact answers, device results.
   real(R8P)                 :: o                      !< Host result.
   integer(I4P)              :: c                      !< Counter.

   mismatch = 0
   call orient3d_quadruples(q, expect)
   allocate(od(size(expect)))
   call orient3d_many(size(expect, kind=I4P), q, od)
   do c = 1, size(expect, kind=I4P)
      o = orient3d_xyz(q(1:3, c), q(4:6, c), q(7:9, c), q(10:12, c))
      if (transfer(o, 0_I8P) /= transfer(od(c), 0_I8P)) mismatch = mismatch + 1
   enddo
   call lcb_cases(ltri, lax, lab, lc, len_, lexp)
   allocate(lbd(size(lexp)))
   call lcb_many(size(lexp, kind=I4P), ltri, lax, lab, lc, len_, lbd)
   do c = 1, size(lexp, kind=I4P)
      if (lbd(c) .neqv. line_crossing_before(reshape(ltri(:, c), [3, 3]), lax(c), lab(1, c), lab(2, c), lc(c), len_(c))) &
         mismatch = mismatch + 1
   enddo
   endsubroutine orient3d_case

   subroutine nodes_case(mismatch)
   !< The node states and cell-edge fractions of the 3-D cut cells on the device (issue #100 step 3c) against
   !< `cut_cells_3d(..., edges=.true.)`, bitwise: the bench body in its probe box cut into grid_n^3 cells, and into
   !< (grid_n + 3)^3 cells of a box with corners at the body's bounding box (grid lines through its extreme vertices);
   !< node_in and edge_x/_y/_z, and node_in alone without the edges.
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(cut_cells_3d_t)      :: ch                     !< Host cut cells.
   logical,   allocatable    :: nd(:,:,:)              !< Device node flags.
   real(R8P), allocatable    :: gx(:), gy(:), gz(:), ex(:,:,:), ey(:,:,:), ez(:,:,:) !< Cell edges, device fractions.
   type(vector_R8P)          :: b0, b1                 !< Bounding box.
   integer(I4P)              :: g, q, st, st2, nc      !< Work.

   mismatch = 0
   do g = 1, 2
      if (g == 1) then
         call section_grid(grid_n, gx, gy, gz)
      else
         b0 = surface%get_bmin() ; b1 = surface%get_bmax() ; nc = grid_n + 3_I4P
         allocate(gx(nc + 1), gy(nc + 1), gz(nc + 1))
         do q = 1, nc + 1
            gx(q) = b0%x + (b1%x - b0%x) * real(q - 1, R8P) / real(nc, R8P)
            gy(q) = b0%y + (b1%y - b0%y) * real(q - 1, R8P) / real(nc, R8P)
            gz(q) = b0%z + (b1%z - b0%z) * real(q - 1, R8P) / real(nc, R8P)
         enddo
      endif
      call cut_cells_3d(surface, gx, gy, gz, ch, status=st, edges=.true.)
      call cut_cells_3d_nodes_device(surface, gx, gy, gz, nd, ex, ey, ez, edges=.true., status=st2)
      mismatch = mismatch + abs(st - st2) + count(ch%node_in .neqv. nd)
      mismatch = mismatch + count(transfer(ch%edge_x, 0_I8P, size(ch%edge_x)) /= transfer(ex, 0_I8P, size(ex)))
      mismatch = mismatch + count(transfer(ch%edge_y, 0_I8P, size(ch%edge_y)) /= transfer(ey, 0_I8P, size(ey)))
      mismatch = mismatch + count(transfer(ch%edge_z, 0_I8P, size(ch%edge_z)) /= transfer(ez, 0_I8P, size(ez)))
      call cut_cells_3d_nodes_device(surface, gx, gy, gz, nd, ex, ey, ez, status=st2)
      mismatch = mismatch + abs(st - st2) + count(ch%node_in .neqv. nd)
      deallocate(gx, gy, gz)
   enddo
   endsubroutine nodes_case

   subroutine cells_case(mismatch)
   !< `cut_cells_3d_device` (issue #100 step 3c) against `cut_cells_3d` without links, every output bitwise
   !< (`cut_cells_3d_mismatches`), with and without the edges, copied back and resident (`update_host`; since step 4
   !< the resident faces too come back only so), and the alpha-only mode (step 4, `cut_cells_3d_alpha_mismatches`:
   !< alpha bitwise, nothing else allocated), copied back and resident: the bench body
   !< in its probe box at grid_n^3; with grid_n >= 32 also the bodies of step 0 (the marching-cubes sphere, the cone,
   !< cube-02.stl) on m^3 cells over their box grown by 10 % at m = 64 and 128, and a timing table: best and median of
   !< 5 calls after a warm-up, the CPU (`cut_cells_3d`) against the device copied back and resident, and the alpha-only
   !< mode resident (the surface mapped by `enter_device`; the resident call releases the previous one).
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(surface_stl_object)  :: sb(3)                  !< Step-0 bodies.
   type(body_t), allocatable :: bb(:)                  !< Bench bodies.
   character(12), parameter  :: NAMES(3) = [character(12) :: 'mc sphere', 'cone', 'cube-02'] !< Their names.
   real(R8P),    allocatable :: gx(:), gy(:), gz(:)    !< Cell edges.
   integer(I4P)              :: b, g, m                !< Work.

   mismatch = 0
   call section_grid(grid_n, gx, gy, gz)
   mismatch = mismatch + cells_compare(surface, gx, gy, gz)
   if (grid_n < 32_I4P) return
   call mc_body(BODY_SPHERE, 24_I4P, sb(1))
   call bench_bodies(bb) ; call to_surface_bench(bb(7), sb(2))
   call sb(3)%load_from_file(file_name='src/tests/cube-02.stl', guess_format=.true.)
   do b = 1, merge(3_I4P, 0_I4P, fixed)
      do g = 1, 2
         m = 64_I4P * g
         call box_grid(sb(b), m, gx, gy, gz)
         mismatch = mismatch + cells_compare(sb(b), gx, gy, gz)
      enddo
   enddo
   if (.not. timing) return
   print '(A)', 'cut cells 3-D timing (no links; best / median of 5) [s]: body, cells, CPU, device copied back, '// &
                'device resident, device alpha-only resident, speed-ups of the best'
   call section_grid(grid_n, gx, gy, gz)
   call cells_timing('bench body', surface, grid_n, gx, gy, gz)
   do b = 1, merge(3_I4P, 0_I4P, fixed)
      do g = 1, 2
         m = 64_I4P * g
         call box_grid(sb(b), m, gx, gy, gz)
         call cells_timing(NAMES(b), sb(b), m, gx, gy, gz)
      enddo
   enddo
   endsubroutine cells_case

   function cells_compare(s, gx, gy, gz) result(mismatch)
   !< `cut_cells_3d_device` against `cut_cells_3d` on s and the grid gx, gy, gz: with and without the edges, copied back
   !< and resident (then `update_host`; the resident cut overwritten by the next call); alpha alone, copied back and
   !< resident (then `update_host`).
   type(surface_stl_object), intent(in) :: s            !< Body.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer                              :: mismatch     !< Mismatches.
   type(cut_cells_3d_t)                 :: ch, ce, cd   !< Host with and without edges, device.
   integer(I4P)                         :: st, st2      !< Status.

   call cut_cells_3d(s, gx, gy, gz, ch, status=st, edges=.true.)
   call cut_cells_3d(s, gx, gy, gz, ce, status=st)
   call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2, edges=.true.)
   mismatch = abs(st - st2) + cut_cells_3d_mismatches(ch, cd)
   call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2)
   mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(ce, cd)
   call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2, resident=.true.)
   call cd%update_host
   mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(ce, cd)
   call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2, edges=.true., resident=.true.)
   call cd%update_host
   mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(ch, cd)
   call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2, alpha_only=.true.)
   mismatch = mismatch + abs(st - st2) + cut_cells_3d_alpha_mismatches(ce, cd)
   call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2, resident=.true., alpha_only=.true.)
   call cd%update_host
   mismatch = mismatch + abs(st - st2) + cut_cells_3d_alpha_mismatches(ce, cd)
   call cd%exit_device
   endfunction cells_compare

   subroutine cells_timing(label, s, m, gx, gy, gz)
   !< One row of the timing table of `cells_case`.
   character(*),             intent(in)    :: label        !< Body.
   type(surface_stl_object), intent(inout) :: s            !< Body (mapped for the device runs, then released).
   integer(I4P),             intent(in)    :: m            !< Cells per axis.
   real(R8P),                intent(in)    :: gx(:), gy(:), gz(:) !< Cell edges.
   type(cut_cells_3d_t)                    :: ch, cd       !< Host, device.
   real(R8P)                               :: t(4, 5)      !< Times.
   integer(I8P)                            :: c0, c1, rate !< Clock.
   integer(I4P)                            :: r            !< Counter.

   call system_clock(count_rate=rate)
   call s%enter_device
   do r = 1, 3 ! warm-up (issue #100 step 6a: slow pageable copies after a host-heavy phase)
      call cut_cells_3d_device(s, gx, gy, gz, cd)
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d(s, gx, gy, gz, ch) ; call system_clock(c1)
      t(1, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd) ; call system_clock(c1)
      t(2, r) = real(c1 - c0, R8P) / rate
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, resident=.true.) ; call system_clock(c1)
      t(3, r) = real(c1 - c0, R8P) / rate
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, resident=.true., alpha_only=.true.)
      call system_clock(c1)
      t(4, r) = real(c1 - c0, R8P) / rate
   enddo
   call cd%exit_device
   call s%exit_device
   print '(3X,A12,I4,A,4(2X,ES9.2,A,ES9.2),A,F6.2,A,F6.2,A,F6.2,A)', label, m, '^3', minval(t(1, :)), ' /', &
         median_of5(t(1, :)), minval(t(2, :)), ' /', median_of5(t(2, :)), minval(t(3, :)), ' /', median_of5(t(3, :)), &
         minval(t(4, :)), ' /', median_of5(t(4, :)), '  (', minval(t(1, :)) / minval(t(2, :)), 'x, ', &
         minval(t(1, :)) / minval(t(3, :)), 'x, ', minval(t(1, :)) / minval(t(4, :)), 'x)'
   endsubroutine cells_timing

   subroutine link_inputs_case(mismatch)
   !< The inputs of the piece links on the device (issue #100 step 5): `cut_cells_3d_link_inputs_device` against the host
   !< twin `cut_cells_3d_link_inputs` (the steps of `cut_cells_3d(..., links=)` before its links), the intervals, the
   !< first interval of every cell and every section block bitwise (`link_inputs_mismatches`), and the cut against
   !< `cut_cells_3d` without links, copied back and resident (`update_host`), with and without the edges: the bench body
   !< in its probe box at grid_n^3; with grid_n >= 32 also the sphere, the cone and cube-02 at 64^3 and 128^3 (the
   !< grids of `cells_case`) and a timing table of the extra work: best and median of 5 after a warm-up, the CPU cut
   !< without links against the host twin, the device cut resident without and with the link inputs (resident).
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(surface_stl_object)  :: sb(3)                  !< Step-0 bodies.
   type(body_t), allocatable :: bb(:)                  !< Bench bodies.
   character(12), parameter  :: NAMES(3) = [character(12) :: 'mc sphere', 'cone', 'cube-02'] !< Their names.
   real(R8P),    allocatable :: gx(:), gy(:), gz(:)    !< Cell edges.
   integer(I4P)              :: b, g, m                !< Work.

   mismatch = 0
   call section_grid(grid_n, gx, gy, gz)
   mismatch = mismatch + link_inputs_compare(surface, gx, gy, gz)
   if (grid_n < 32_I4P) return
   call mc_body(BODY_SPHERE, 24_I4P, sb(1))
   call bench_bodies(bb) ; call to_surface_bench(bb(7), sb(2))
   call sb(3)%load_from_file(file_name='src/tests/cube-02.stl', guess_format=.true.)
   do b = 1, merge(3_I4P, 0_I4P, fixed)
      do g = 1, 2
         m = 64_I4P * g
         call box_grid(sb(b), m, gx, gy, gz)
         mismatch = mismatch + link_inputs_compare(sb(b), gx, gy, gz)
      enddo
   enddo
   if (.not. timing) return
   print '(A)', 'cut cells 3-D link inputs timing (best / median of 5) [s]: body, cells, CPU cut, CPU cut + inputs, '// &
                'device resident cut, device resident cut + inputs, extra of the inputs (CPU, device; best)'
   call section_grid(grid_n, gx, gy, gz)
   call link_inputs_timing('bench body', surface, grid_n, gx, gy, gz)
   do b = 1, merge(3_I4P, 0_I4P, fixed)
      do g = 1, 2
         m = 64_I4P * g
         call box_grid(sb(b), m, gx, gy, gz)
         call link_inputs_timing(NAMES(b), sb(b), m, gx, gy, gz)
      enddo
   enddo
   endsubroutine link_inputs_case

   function link_inputs_compare(s, gx, gy, gz) result(mismatch)
   !< `cut_cells_3d_link_inputs_device` against `cut_cells_3d_link_inputs` and `cut_cells_3d` on s and the grid gx, gy,
   !< gz: with and without the edges, copied back and resident (then `update_host`; the next call releases it).
   type(surface_stl_object), intent(in) :: s            !< Body.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer                              :: mismatch     !< Mismatches.
   type(cut_cells_3d_t)                 :: ce, ch, cd   !< `cut_cells_3d`, host twin, device.
   type(cut_cells_2d_t), allocatable    :: px(:), py(:), pz(:) !< Host sections.
   integer(I4P),         allocatable    :: ivp(:), ive(:)      !< Host intervals: piece, edge.
   real(R8P),            allocatable    :: ivl(:), ivh(:)      !< Host intervals: range.
   type(cut_link_inputs_3d_t)           :: li           !< Device link inputs.
   integer(I4P)                         :: st, st2, e, r !< Work.

   mismatch = 0
   do e = 1, 2
      call cut_cells_3d(s, gx, gy, gz, ce, status=st, edges=e == 2)
      call cut_cells_3d_link_inputs(s, gx, gy, gz, ch, px, py, pz, ivp, ive, ivl, ivh, status=st2, edges=e == 2)
      mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(ce, ch)
      do r = 1, 2
         call cut_cells_3d_link_inputs_device(s, gx, gy, gz, cd, li, status=st2, edges=e == 2, resident=r == 2)
         if (r == 2) then
            if (.not. (li%on_device .and. cd%on_device)) mismatch = mismatch + 1
            call cd%update_host ; call li%update_host
         endif
         mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(ce, cd) + &
                    link_inputs_mismatches(ch, px, py, pz, ivp, ive, ivl, ivh, li)
      enddo
   enddo
   call li%exit_device ; call cd%exit_device
   endfunction link_inputs_compare

   subroutine link_inputs_timing(label, s, m, gx, gy, gz)
   !< One row of the timing table of `link_inputs_case`.
   character(*),             intent(in)    :: label        !< Body.
   type(surface_stl_object), intent(inout) :: s            !< Body (mapped for the device runs, then released).
   integer(I4P),             intent(in)    :: m            !< Cells per axis.
   real(R8P),                intent(in)    :: gx(:), gy(:), gz(:) !< Cell edges.
   type(cut_cells_3d_t)                    :: ch, cd       !< Host, device.
   type(cut_cells_2d_t), allocatable       :: px(:), py(:), pz(:) !< Host sections.
   integer(I4P),         allocatable       :: ivp(:), ive(:)      !< Host intervals: piece, edge.
   real(R8P),            allocatable       :: ivl(:), ivh(:)      !< Host intervals: range.
   type(cut_link_inputs_3d_t)              :: li           !< Device link inputs.
   real(R8P)                               :: t(4, 5)      !< Times.
   integer(I8P)                            :: c0, c1, rate !< Clock.
   integer(I4P)                            :: r            !< Counter.

   call system_clock(count_rate=rate)
   call s%enter_device
   do r = 1, 3 ! warm-up
      call cut_cells_3d_link_inputs_device(s, gx, gy, gz, cd, li, resident=.true.)
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d(s, gx, gy, gz, ch) ; call system_clock(c1)
      t(1, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d_link_inputs(s, gx, gy, gz, ch, px, py, pz, ivp, ive, ivl, ivh)
      call system_clock(c1)
      t(2, r) = real(c1 - c0, R8P) / rate
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, resident=.true.) ; call system_clock(c1)
      t(3, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d_link_inputs_device(s, gx, gy, gz, cd, li, resident=.true.)
      call system_clock(c1)
      t(4, r) = real(c1 - c0, R8P) / rate
   enddo
   call li%exit_device ; call cd%exit_device
   call s%exit_device
   print '(3X,A12,I4,A,4(2X,ES9.2,A,ES9.2),A,ES9.2,A,ES9.2,A)', label, m, '^3', minval(t(1, :)), ' /', &
         median_of5(t(1, :)), minval(t(2, :)), ' /', median_of5(t(2, :)), minval(t(3, :)), ' /', median_of5(t(3, :)), &
         minval(t(4, :)), ' /', median_of5(t(4, :)), '  (', minval(t(2, :)) - minval(t(1, :)), ', ', &
         minval(t(4, :)) - minval(t(3, :)), ')'
   endsubroutine link_inputs_timing

   subroutine links_case(mismatch)
   !< The piece links on the device (issue #100 step 5): `cut_cells_3d_device(..., links=)` against `cut_cells_3d(...,
   !< links=)`, the cut (`cut_cells_3d_mismatches`) and every field of the links (`cut_links_mismatches`: np, unmatched,
   !< start, piece, face, area bitwise), copied back and resident (`update_host`), with and without the edges: the bench
   !< body in its probe box at grid_n^3; with grid_n >= 32 also the sphere and the cone at 64^3 (the grids of
   !< `cells_case`), and a timing table at 64^3 and 128^3: best and median of 5 after a warm-up, the CPU cut without and
   !< with links, the device cut resident without and with links (links resident), the device cut and links copied back.
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(surface_stl_object)  :: sb(2)                  !< Sphere, cone.
   type(body_t), allocatable :: bb(:)                  !< Bench bodies.
   character(12), parameter  :: NAMES(2) = [character(12) :: 'mc sphere', 'cone'] !< Their names.
   real(R8P),    allocatable :: gx(:), gy(:), gz(:)    !< Cell edges.
   integer(I4P)              :: b, g, m                !< Work.

   mismatch = 0
   call section_grid(grid_n, gx, gy, gz)
   mismatch = mismatch + links_compare('bench body', surface, gx, gy, gz)
   if (grid_n < 32_I4P) return
   call mc_body(BODY_SPHERE, 24_I4P, sb(1))
   call bench_bodies(bb) ; call to_surface_bench(bb(7), sb(2))
   do b = 1, merge(2_I4P, 0_I4P, fixed)
      call box_grid(sb(b), 64_I4P, gx, gy, gz)
      mismatch = mismatch + links_compare(NAMES(b), sb(b), gx, gy, gz)
   enddo
   if (.not. timing) return
   print '(A)', 'cut links 3-D timing (best / median of 5) [s]: body, cells, CPU cut, CPU cut + links, device resident '// &
                'cut, device resident cut + links, device cut + links copied back; links extra (CPU, device resident), '// &
                'speed-up of cut + links (copied back, resident; best)'
   call section_grid(grid_n, gx, gy, gz)
   call links_timing('bench body', surface, grid_n, gx, gy, gz)
   do b = 1, merge(2_I4P, 0_I4P, fixed)
      do g = 1, 2
         m = 64_I4P * g
         call box_grid(sb(b), m, gx, gy, gz)
         call links_timing(NAMES(b), sb(b), m, gx, gy, gz)
      enddo
   enddo
   endsubroutine links_case

   function links_compare(label, s, gx, gy, gz) result(mismatch)
   !< `cut_cells_3d_device(..., links=)` against `cut_cells_3d(..., links=)` on s and the grid gx, gy, gz: with and without
   !< the edges, copied back and resident (then `update_host`; the next call releases them). Prints the case.
   character(*),             intent(in) :: label        !< Case.
   type(surface_stl_object), intent(in) :: s            !< Body.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer                              :: mismatch     !< Mismatches.
   type(cut_cells_3d_t)                 :: ch, cd       !< Host, device cut.
   type(cut_links_t)                    :: lh, ld       !< Host, device links.
   integer(I4P)                         :: st, st2, e, r !< Work.

   mismatch = 0
   do e = 1, 2
      call cut_cells_3d(s, gx, gy, gz, ch, status=st, edges=e == 2, links=lh)
      do r = 1, 2
         call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2, edges=e == 2, resident=r == 2, links=ld)
         if (r == 2) then
            if (.not. (ld%on_device .and. cd%on_device)) mismatch = mismatch + 1
            call cd%update_host ; call ld%update_host
         endif
         mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(ch, cd) + cut_links_mismatches(lh, ld)
      enddo
   enddo
   call ld%exit_device ; call cd%exit_device
   print '(3X,A,A,I0,A,I0,A,I0,A,I0,A,I0)', label, ': cells ', size(ch%alpha), ', pieces ', ch%np, ', links ', &
         size(lh%piece), ', unmatched ', lh%unmatched, ', cut links 3-D mismatches ', mismatch
   endfunction links_compare

   subroutine walls_case(mismatch)
   !< The labelled wall terms on the device (#109 WP2 step 05): `cut_cells_3d_device(..., walls=)` against
   !< `cut_cells_3d(..., walls=)`, the cut (`cut_cells_3d_mismatches`) and every field of the terms (`cut_walls_mismatches`:
   !< n, cell_start, piece, facet, area, wet_area, centroid bitwise), copied back and resident (`update_host`), without
   !< and with links: the bench body in its probe box at grid_n^3; with grid_n >= 32 also the sphere and the cone at 64^3
   !< (the grids of `cells_case`), and a timing table at 64^3 and 128^3: best and median of 5 after a warm-up, the CPU cut
   !< without and with the terms, the device cut resident without and with them (terms resident), copied back with them.
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(surface_stl_object)  :: sb(2)                  !< Sphere, cone.
   type(body_t), allocatable :: bb(:)                  !< Bench bodies.
   character(12), parameter  :: NAMES(2) = [character(12) :: 'mc sphere', 'cone'] !< Their names.
   real(R8P),    allocatable :: gx(:), gy(:), gz(:)    !< Cell edges.
   integer(I4P)              :: b, g, m                !< Work.

   mismatch = 0
   call section_grid(grid_n, gx, gy, gz)
   mismatch = mismatch + walls_compare('bench body', surface, gx, gy, gz)
   if (grid_n < 32_I4P) return
   call mc_body(BODY_SPHERE, 24_I4P, sb(1))
   call bench_bodies(bb) ; call to_surface_bench(bb(7), sb(2))
   do b = 1, merge(2_I4P, 0_I4P, fixed)
      call box_grid(sb(b), 64_I4P, gx, gy, gz)
      mismatch = mismatch + walls_compare(NAMES(b), sb(b), gx, gy, gz)
   enddo
   if (.not. timing) return
   print '(A)', 'cut walls 3-D timing (best / median of 5) [s]: body, cells, CPU cut, CPU cut + walls, device resident '// &
                'cut, device resident cut + walls, device cut + walls copied back; walls extra (CPU, device resident), '// &
                'speed-up of cut + walls (copied back, resident; best)'
   call section_grid(grid_n, gx, gy, gz)
   call walls_timing('bench body', surface, grid_n, gx, gy, gz)
   do b = 1, merge(2_I4P, 0_I4P, fixed)
      do g = 1, 2
         m = 64_I4P * g
         call box_grid(sb(b), m, gx, gy, gz)
         call walls_timing(NAMES(b), sb(b), m, gx, gy, gz)
      enddo
   enddo
   endsubroutine walls_case

   function walls_compare(label, s, gx, gy, gz) result(mismatch)
   !< `cut_cells_3d_device(..., walls=)` against `cut_cells_3d(..., walls=)` on s and the grid gx, gy, gz: without and with
   !< links, copied back and resident (then `update_host`; the next call releases them). Prints the case.
   character(*),             intent(in) :: label        !< Case.
   type(surface_stl_object), intent(in) :: s            !< Body.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer                              :: mismatch     !< Mismatches.
   type(cut_cells_3d_t)                 :: ch, cd       !< Host, device cut.
   type(cut_walls_3d_t)                 :: wh, wd       !< Host, device wall terms.
   type(cut_links_t)                    :: ld           !< Device links.
   integer(I4P)                         :: st, st2, l, r !< Work.

   mismatch = 0
   call cut_cells_3d(s, gx, gy, gz, ch, status=st, walls=wh)
   do l = 1, 2
      do r = 1, 2
         if (l == 1) then
            call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2, resident=r == 2, walls=wd)
         else
            call cut_cells_3d_device(s, gx, gy, gz, cd, status=st2, resident=r == 2, links=ld, walls=wd)
         endif
         if (r == 2) then
            if (.not. (wd%on_device .and. cd%on_device)) mismatch = mismatch + 1
            call cd%update_host ; call wd%update_host
         endif
         mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(ch, cd) + cut_walls_mismatches(wh, wd)
      enddo
   enddo
   call wd%exit_device ; call ld%exit_device ; call cd%exit_device
   print '(3X,A,A,I0,A,I0,A,I0,A,I0,A,I0)', label, ': cells ', size(ch%alpha), ', pieces ', ch%np, ', wall terms ', &
         wh%n, ' (', count(wh%piece == 0), ' without piece), cut walls 3-D mismatches ', mismatch
   endfunction walls_compare

   subroutine bodies_case(mismatch)
   !< The cut cells of several posed bodies (#109 WP3 step 03): `cut_cells_3d_bodies` on the host against the cut of the
   !< copies moved by `move` and merged by `merge_solids` (the cut, links and wall terms bitwise), and the device path
   !< (`device=.true.`) against the host path (the cut, links, wall terms and body labels bitwise), copied back and
   !< resident: two posed copies of the bench body side by side at grid_n^3 over their union's box, and two posed
   !< marching-cubes spheres about 0.03 apart (pieces bounded by both) at 7^3, at 63^3 with grid_n >= 32.
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(surface_stl_object)  :: sb(2), mg              !< Bodies, merged.
   type(rigid_pose_t)        :: q(2)                   !< Poses.
   integer(I4P), allocatable :: fb(:), fs(:)           !< Facet map.
   real(R8P),    allocatable :: gx(:), gy(:), gz(:)    !< Cell edges.
   type(vector_R8P)          :: b0, b1                 !< Box.
   real(R8P)                 :: ext                    !< Box size.
   integer(I4P)              :: st                     !< Status.

   mismatch = 0
   sb(1) = surface ! a copy: not mapped
   sb(2) = sb(1)
   b0 = surface%get_bmin() ; b1 = surface%get_bmax()
   ext = (b1%x - b0%x) + (b1%y - b0%y) + (b1%z - b0%z)
   q(1) = pose_from_axis_angle([0.3_R8P, 0.2_R8P, 1._R8P], 0.25_R8P, [-0.6_R8P * ext, 0._R8P, 0._R8P])
   q(2) = pose_from_axis_angle([1._R8P, 0.1_R8P, 0.4_R8P], -0.5_R8P, [0.6_R8P * ext, 0.01_R8P * ext, 0._R8P])
   call merge_posed_bodies(sb, q, mg, fb, fs, status=st)
   call box_grid(mg, grid_n, gx, gy, gz)
   mismatch = mismatch + abs(st) + bodies_compare('bench body x 2', sb, q, gx, gy, gz)
   call mc_body(BODY_SPHERE, 24_I4P, sb(1)) ; sb(2) = sb(1)
   q(1) = pose_from_axis_angle([1._R8P, 2._R8P, 3._R8P], 0.4_R8P, [-0.515_R8P, 0.02_R8P, 0.01_R8P])
   q(2) = pose_from_axis_angle([0._R8P, 1._R8P, 1._R8P], -0.7_R8P, [0.515_R8P, -0.01_R8P, 0._R8P])
   call merge_posed_bodies(sb, q, mg, fb, fs, status=st)
   call box_grid(mg, merge(63_I4P, 7_I4P, grid_n >= 32_I4P), gx, gy, gz) ! odd: a middle cell holds the gap
   mismatch = mismatch + abs(st) + bodies_compare('two mc spheres', sb, q, gx, gy, gz)
   endsubroutine bodies_case

   function bodies_compare(label, s, q, gx, gy, gz) result(mismatch)
   !< `cut_cells_3d_bodies` on s posed by q, host against the moved + merged copy and device against host (see
   !< `bodies_case`). Prints the case.
   character(*),             intent(in) :: label        !< Case.
   type(surface_stl_object), intent(in) :: s(:)         !< Bodies (host only).
   type(rigid_pose_t),       intent(in) :: q(:)         !< Poses.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer                              :: mismatch     !< Mismatches.
   type(surface_stl_object)             :: a, b         !< Moved copies.
   type(cut_cells_3d_t)                 :: ch, cb, cd   !< Reference, host, device cut.
   type(cut_walls_3d_t)                 :: wh, wb, wd   !< Their wall terms.
   type(cut_links_t)                    :: lh, lb, ld   !< Their links.
   type(piece_bodies_t)                 :: pb, pd       !< Host, device labels.
   integer(I4P)                         :: st, st2, r, p, nboth !< Work.

   mismatch = 0
   a = s(1) ; call a%move(q(1)) ; b = s(2) ; call b%move(q(2)) ; call a%merge_solids(b)
   call cut_cells_3d(a, gx, gy, gz, ch, status=st, links=lh, walls=wh)
   call cut_cells_3d_bodies(s, q, gx, gy, gz, cb, status=st2, links=lb, walls=wb, piece_bodies=pb)
   mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(ch, cb) + cut_links_mismatches(lh, lb) + &
              cut_walls_mismatches(wh, wb)
   do r = 1, 2
      call cut_cells_3d_bodies(s, q, gx, gy, gz, cd, status=st2, links=ld, walls=wd, piece_bodies=pd, device=.true., &
                               resident=r == 2)
      if (r == 2) then
         if (.not. (cd%on_device .and. ld%on_device .and. wd%on_device)) mismatch = mismatch + 1
         call cd%update_host ; call ld%update_host ; call wd%update_host
      endif
      mismatch = mismatch + abs(st - st2) + cut_cells_3d_mismatches(cb, cd) + cut_links_mismatches(lb, ld) + &
                 cut_walls_mismatches(wb, wd) + piece_bodies_mismatches(pb, pd)
   enddo
   call wd%exit_device ; call ld%exit_device ; call cd%exit_device
   nboth = 0_I4P
   do p = 1, pb%np
      if (pb%start(p + 1) - pb%start(p) > 1_I4P) nboth = nboth + 1_I4P
   enddo
   print '(3X,A,A,I0,A,I0,A,I0,A,I0,A,I0)', label, ': cells ', size(cb%alpha), ', pieces ', cb%np, ', wall terms ', &
         wb%n, ', pieces of two bodies ', nboth, ', cut bodies mismatches ', mismatch
   endfunction bodies_compare

   subroutine walls_timing(label, s, m, gx, gy, gz)
   !< One row of the timing table of `walls_case`.
   character(*),             intent(in)    :: label        !< Body.
   type(surface_stl_object), intent(inout) :: s            !< Body (mapped for the device runs, then released).
   integer(I4P),             intent(in)    :: m            !< Cells per axis.
   real(R8P),                intent(in)    :: gx(:), gy(:), gz(:) !< Cell edges.
   type(cut_cells_3d_t)                    :: ch, cd       !< Host, device cut.
   type(cut_walls_3d_t)                    :: wh, wd       !< Host, device wall terms.
   real(R8P)                               :: t(5, 5)      !< Times.
   integer(I8P)                            :: c0, c1, rate !< Clock.
   integer(I4P)                            :: r            !< Counter.

   call system_clock(count_rate=rate)
   call s%enter_device
   do r = 1, 3 ! warm-up
      call cut_cells_3d_device(s, gx, gy, gz, cd, walls=wd)
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d(s, gx, gy, gz, ch) ; call system_clock(c1)
      t(1, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d(s, gx, gy, gz, ch, walls=wh) ; call system_clock(c1)
      t(2, r) = real(c1 - c0, R8P) / rate
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, resident=.true.) ; call system_clock(c1)
      t(3, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, resident=.true., walls=wd) ; call system_clock(c1)
      t(4, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, walls=wd) ; call system_clock(c1)
      t(5, r) = real(c1 - c0, R8P) / rate
   enddo
   call wd%exit_device ; call cd%exit_device
   call s%exit_device
   print '(3X,A12,I4,A,5(2X,ES9.2,A,ES9.2),A,ES9.2,A,ES9.2,A,F6.2,A,F6.2,A)', label, m, '^3', &
         minval(t(1, :)), ' /', median_of5(t(1, :)), minval(t(2, :)), ' /', median_of5(t(2, :)), &
         minval(t(3, :)), ' /', median_of5(t(3, :)), minval(t(4, :)), ' /', median_of5(t(4, :)), &
         minval(t(5, :)), ' /', median_of5(t(5, :)), '  (', minval(t(2, :)) - minval(t(1, :)), ', ', &
         minval(t(4, :)) - minval(t(3, :)), '; ', minval(t(2, :)) / minval(t(5, :)), 'x, ', &
         minval(t(2, :)) / minval(t(4, :)), 'x)'
   endsubroutine walls_timing

   subroutine links_timing(label, s, m, gx, gy, gz)
   !< One row of the timing table of `links_case`.
   character(*),             intent(in)    :: label        !< Body.
   type(surface_stl_object), intent(inout) :: s            !< Body (mapped for the device runs, then released).
   integer(I4P),             intent(in)    :: m            !< Cells per axis.
   real(R8P),                intent(in)    :: gx(:), gy(:), gz(:) !< Cell edges.
   type(cut_cells_3d_t)                    :: ch, cd       !< Host, device cut.
   type(cut_links_t)                       :: lh, ld       !< Host, device links.
   real(R8P)                               :: t(5, 5)      !< Times.
   integer(I8P)                            :: c0, c1, rate !< Clock.
   integer(I4P)                            :: r            !< Counter.

   call system_clock(count_rate=rate)
   call s%enter_device
   do r = 1, 3 ! warm-up
      call cut_cells_3d_device(s, gx, gy, gz, cd, links=ld)
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d(s, gx, gy, gz, ch) ; call system_clock(c1)
      t(1, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d(s, gx, gy, gz, ch, links=lh) ; call system_clock(c1)
      t(2, r) = real(c1 - c0, R8P) / rate
   enddo
   do r = 1, 5
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, resident=.true.) ; call system_clock(c1)
      t(3, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, resident=.true., links=ld) ; call system_clock(c1)
      t(4, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call cut_cells_3d_device(s, gx, gy, gz, cd, links=ld) ; call system_clock(c1)
      t(5, r) = real(c1 - c0, R8P) / rate
   enddo
   call ld%exit_device ; call cd%exit_device
   call s%exit_device
   print '(3X,A12,I4,A,5(2X,ES9.2,A,ES9.2),A,ES9.2,A,ES9.2,A,F6.2,A,F6.2,A)', label, m, '^3', &
         minval(t(1, :)), ' /', median_of5(t(1, :)), minval(t(2, :)), ' /', median_of5(t(2, :)), &
         minval(t(3, :)), ' /', median_of5(t(3, :)), minval(t(4, :)), ' /', median_of5(t(4, :)), &
         minval(t(5, :)), ' /', median_of5(t(5, :)), '  (', minval(t(2, :)) - minval(t(1, :)), ', ', &
         minval(t(4, :)) - minval(t(3, :)), '; ', minval(t(2, :)) / minval(t(5, :)), 'x, ', &
         minval(t(2, :)) / minval(t(4, :)), 'x)'
   endsubroutine links_timing

   subroutine swept_case(mismatch)
   !< `swept_cells_3d_device` (issue #100 step 4) against `swept_cells_3d`, every output of `swept_cells_3d_t` bitwise
   !< (`swept_cells_3d_mismatches`), on four paths (`swept_compare`): the exact translation, the exact rotation, Gauss
   !< (exact = .false., nq = 4, with the 8-node estimate) and explicit poses (nq = 3). The bench body: Gauss and poses
   !< in its probe box at grid_n^3, the exact paths at min(grid_n, 6)^3 if it has at most 30000 facets (the host
   !< sections scan every facet per (plane, node): about 5 min for the bunny even at 6^3, hours at 32^3). With
   !< grid_n >= 32 also the marching-cubes sphere and the cone of step 0
   !< over their box grown by 10 %: every path at 32^3, the translation and Gauss at 64^3 (the exact rotation is
   !< 250-600 s per host call there), and a timing table (best / median of 5 after a warm-up, CPU against device).
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(surface_stl_object)  :: sb(2)                  !< Step-0 bodies.
   type(body_t), allocatable :: bb(:)                  !< Bench bodies.
   character(12), parameter  :: NAMES(2) = [character(12) :: 'mc sphere', 'cone'] !< Their names.
   real(R8P),    allocatable :: gx(:), gy(:), gz(:)    !< Cell edges.
   integer(I4P)              :: b, k                   !< Work.

   mismatch = 0
   call section_grid(grid_n, gx, gy, gz)
   mismatch = mismatch + swept_compare(surface, gx, gy, gz, 3_I4P) + swept_compare(surface, gx, gy, gz, 4_I4P)
   if (surface%get_facets_number() <= 30000_I4P) then
      call section_grid(min(grid_n, 6_I4P), gx, gy, gz)
      mismatch = mismatch + swept_compare(surface, gx, gy, gz, 1_I4P) + swept_compare(surface, gx, gy, gz, 2_I4P)
   else
      print '(A)', 'swept cells 3-D: the exact paths of the bench body skipped (more than 30000 facets)'
   endif
   if (grid_n < 32_I4P .or. .not. fixed) return
   call mc_body(BODY_SPHERE, 24_I4P, sb(1))
   call bench_bodies(bb) ; call to_surface_bench(bb(7), sb(2))
   do b = 1, 2
      call box_grid(sb(b), 32_I4P, gx, gy, gz)
      do k = 1, 4
         mismatch = mismatch + swept_compare(sb(b), gx, gy, gz, k)
      enddo
      mismatch = mismatch + swept_compare(sb(b), gx, gy, gz, 5_I4P) ! issue #104: Gauss with refine
      call box_grid(sb(b), 64_I4P, gx, gy, gz)
      mismatch = mismatch + swept_compare(sb(b), gx, gy, gz, 1_I4P) + swept_compare(sb(b), gx, gy, gz, 3_I4P)
   enddo
   if (.not. timing) return
   print '(A)', 'swept cells 3-D timing (best / median of 5) [s]: body, cells, path, CPU, device, speed-up of the best'
   do b = 1, 2
      call box_grid(sb(b), 32_I4P, gx, gy, gz)
      do k = 1, 3
         call swept_timing(NAMES(b), sb(b), 32_I4P, gx, gy, gz, k)
      enddo
      call box_grid(sb(b), 64_I4P, gx, gy, gz)
      call swept_timing(NAMES(b), sb(b), 64_I4P, gx, gy, gz, 1_I4P)
      call swept_timing(NAMES(b), sb(b), 64_I4P, gx, gy, gz, 3_I4P)
   enddo
   endsubroutine swept_case

   subroutine swept_motion(s, gx, gy, gz, path, p0, p1)
   !< The step-0 motions on the grid gx, gy, gz: path 1 a translation by (1.7, 0.6, -0.4) cells; paths 2-4 a rotation
   !< by 2 degrees about the axis (0.2, 1, 0.3) through the box centre + (0.2 X, 0.1 Y, 0) (X, Y: box extents).
   type(surface_stl_object), intent(in)  :: s            !< Body.
   real(R8P),                intent(in)  :: gx(:), gy(:), gz(:) !< Cell edges.
   integer(I4P),             intent(in)  :: path         !< Path.
   type(rigid_pose_t),       intent(out) :: p0, p1       !< End poses.
   type(vector_R8P)                      :: b0, b1       !< Box.
   real(R8P)                             :: c(3)         !< Axis point.

   p0 = pose_identity()
   if (path == 1_I4P) then
      p1 = pose_identity()
      p1%t = [1.7_R8P * (gx(2) - gx(1)), 0.6_R8P * (gy(2) - gy(1)), -0.4_R8P * (gz(2) - gz(1))]
   else
      b0 = s%get_bmin() ; b1 = s%get_bmax()
      c = [0.5_R8P * (b0%x + b1%x) + 0.2_R8P * (b1%x - b0%x), 0.5_R8P * (b0%y + b1%y) + 0.1_R8P * (b1%y - b0%y), &
           0.5_R8P * (b0%z + b1%z)]
      p1 = pose_from_axis_angle([0.2_R8P, 1._R8P, 0.3_R8P], 2._R8P * acos(-1._R8P) / 180._R8P)
      p1%t = c - matmul(p1%r, c)
   endif
   endsubroutine swept_motion

   function swept_compare(s, gx, gy, gz, path) result(mismatch)
   !< `swept_cells_3d_device` against `swept_cells_3d` on one path (1 exact translation, 2 exact rotation, 3 Gauss
   !< nq = 4, 4 explicit poses nq = 3, 5 Gauss nq = 4 with `refine`, issue #104), every output bitwise, statuses equal.
   type(surface_stl_object), intent(in) :: s            !< Body.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer(I4P),             intent(in) :: path         !< Path.
   integer                              :: mismatch     !< Mismatches.
   type(swept_cells_3d_t)               :: sh, sd       !< Host, device.
   type(rigid_pose_t)                   :: p0, p1       !< End poses.
   type(rigid_pose_t), allocatable      :: pq(:)        !< Node poses.
   real(R8P), allocatable               :: sq(:), wq(:) !< Gauss rule.
   integer(I4P)                         :: st, st2, q   !< Work.

   call swept_motion(s, gx, gy, gz, path, p0, p1)
   select case (path)
   case (1_I4P, 2_I4P)
      call swept_cells_3d(s, p0, p1, gx, gy, gz, sh, status=st)
      call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sd, status=st2)
   case (3_I4P)
      call swept_cells_3d(s, p0, p1, gx, gy, gz, sh, nq=4_I4P, exact=.false., status=st)
      call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sd, nq=4_I4P, exact=.false., status=st2)
   case (5_I4P)
      call swept_cells_3d(s, p0, p1, gx, gy, gz, sh, nq=4_I4P, exact=.false., status=st, refine=.true.)
      call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sd, nq=4_I4P, exact=.false., status=st2, refine=.true.)
   case default
      call gauss_legendre_01(3_I4P, sq, wq)
      allocate(pq(3))
      do q = 1, 3
         pq(q) = pose_interpolate(p0, p1, sq(q))
      enddo
      call swept_cells_3d(s, p0, p1, gx, gy, gz, sh, nq=3_I4P, poses=pq, status=st)
      call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sd, nq=3_I4P, poses=pq, status=st2)
   endselect
   mismatch = swept_cells_3d_mismatches(sh, sd) + abs(st - st2) + abs(st)
   endfunction swept_compare

   subroutine swept_timing(label, s, m, gx, gy, gz, path)
   !< One row of the timing table of `swept_case`: one device warm-up call, then 5 CPU and 5 device calls.
   character(*),             intent(in) :: label        !< Body.
   type(surface_stl_object), intent(in) :: s            !< Body.
   integer(I4P),             intent(in) :: m            !< Cells per axis.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer(I4P),             intent(in) :: path         !< Path (1-3 of `swept_compare`).
   character(11), parameter             :: PATHS(3) = [character(11) :: 'translation', 'rotation', 'Gauss nq=4'] !< Paths.
   type(swept_cells_3d_t)               :: sw           !< Swept geometry.
   type(rigid_pose_t)                   :: p0, p1       !< End poses.
   real(R8P)                            :: t(2, 5)      !< Times.
   integer(I8P)                         :: c0, c1, rate !< Clock.
   integer(I4P)                         :: r            !< Counter.
   logical                              :: ex           !< Exact paths.

   call system_clock(count_rate=rate)
   call swept_motion(s, gx, gy, gz, path, p0, p1)
   ex = path /= 3_I4P
   call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sw, exact=ex)
   do r = 1, 5
      call system_clock(c0) ; call swept_cells_3d(s, p0, p1, gx, gy, gz, sw, exact=ex) ; call system_clock(c1)
      t(1, r) = real(c1 - c0, R8P) / rate
      call system_clock(c0) ; call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sw, exact=ex) ; call system_clock(c1)
      t(2, r) = real(c1 - c0, R8P) / rate
   enddo
   print '(3X,A12,I4,A,2X,A11,2(2X,ES9.2,A,ES9.2),A,F6.2,A)', label, m, '^3', PATHS(path), minval(t(1, :)), ' /', &
         median_of5(t(1, :)), minval(t(2, :)), ' /', median_of5(t(2, :)), '  (', minval(t(1, :)) / minval(t(2, :)), 'x)'
   endsubroutine swept_timing

   subroutine map_case(mismatch)
   !< The 3-D piece map on the device (issue #105 step 3): `swept_cells_3d_device(map=)` against `swept_cells_3d(map=)`,
   !< the map, the swept geometry and the status bitwise (`piece map 3-D device vs serial mismatches`), on the step-0
   !< bodies (marching-cubes sphere, cone) at 32^3 (8^3 with grid_n < 32) on four paths of `swept_motion`: the exact
   !< translation, the exact rotation, Gauss (nq = 4) and Gauss with `refine`. With timing and grid_n >= 32 a table
   !< (3 repetitions, the six calls interleaved in each, reversed in the second) per body at 32^3 and 64^3: the best host
   !< and device Gauss calls
   !< without the map, with it and with `refine` (the map machinery inside); the map's share of each Gauss call and the
   !< refine machinery (refine - Gauss), each the median of the differences paired within a repetition (slow drift of a
   !< shared machine cancels; the reversal turns a first-call penalty into spread, not bias), with their spread
   !< (`pair_spread`); the device speed-up of each, or which side is not resolved (a difference of two calls cannot
   !< resolve a share not above its spread).
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(surface_stl_object)  :: sb(2)                  !< Step-0 bodies.
   type(body_t), allocatable :: bb(:)                  !< Bench bodies.
   character(12), parameter  :: NAMES(2) = [character(12) :: 'mc sphere', 'cone'] !< Their names.
   real(R8P),    allocatable :: gx(:), gy(:), gz(:)    !< Cell edges.
   integer(I4P)              :: b, k, m                !< Work.

   mismatch = 0
   if (.not. fixed) return
   m = merge(32_I4P, 8_I4P, grid_n >= 32_I4P)
   call mc_body(BODY_SPHERE, 24_I4P, sb(1))
   call bench_bodies(bb) ; call to_surface_bench(bb(7), sb(2))
   do b = 1, 2
      call box_grid(sb(b), m, gx, gy, gz)
      do k = 1, 5
         if (k == 4) cycle
         mismatch = mismatch + map_compare(sb(b), gx, gy, gz, k)
      enddo
   enddo
   if (.not. timing .or. grid_n < 32_I4P) return
   print '(A)', 'piece map 3-D timing (best of 3) [s]: body, cells; host Gauss, + map, refine; device Gauss, + map, '// &
                'refine; map host, map device, their spreads (speed-up); refine machinery host, device, their spreads '// &
                '(speed-up); shares = medians of paired differences, spread = 2 MAD'
   do b = 1, 2
      do k = 1, 2
         call box_grid(sb(b), 32_I4P * k, gx, gy, gz)
         call map_timing(NAMES(b), sb(b), 32_I4P * k, gx, gy, gz)
      enddo
   enddo
   endsubroutine map_case

   function map_compare(s, gx, gy, gz, path) result(mismatch)
   !< `swept_cells_3d_device(map=)` against `swept_cells_3d(map=)` on one path of `swept_compare` (1, 2, 3, 5): map,
   !< swept geometry, statuses.
   type(surface_stl_object), intent(in) :: s            !< Body.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer(I4P),             intent(in) :: path         !< Path.
   integer                              :: mismatch     !< Mismatches.
   type(swept_cells_3d_t)               :: sh, sd       !< Host, device.
   type(piece_map_3d_t)                 :: mh, md       !< Maps.
   type(rigid_pose_t)                   :: p0, p1       !< End poses.
   integer(I4P)                         :: st, st2      !< Statuses.

   call swept_motion(s, gx, gy, gz, path, p0, p1)
   select case (path)
   case (1_I4P, 2_I4P)
      call swept_cells_3d(s, p0, p1, gx, gy, gz, sh, status=st, map=mh)
      call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sd, status=st2, map=md)
   case (3_I4P)
      call swept_cells_3d(s, p0, p1, gx, gy, gz, sh, nq=4_I4P, exact=.false., status=st, map=mh)
      call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sd, nq=4_I4P, exact=.false., status=st2, map=md)
   case default
      call swept_cells_3d(s, p0, p1, gx, gy, gz, sh, nq=4_I4P, exact=.false., status=st, refine=.true., map=mh)
      call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sd, nq=4_I4P, exact=.false., status=st2, refine=.true., map=md)
   endselect
   mismatch = piece_map_3d_mismatches(mh, md) + swept_cells_3d_mismatches(sh, sd) + abs(st - st2) + abs(st)
   endfunction map_compare

   subroutine map_timing(label, s, m, gx, gy, gz)
   !< One row of the timing table of `map_case` (the Gauss motion of `swept_motion`): one device warm-up call, then
   !< NREP times the six calls (in reverse order in the even repetitions).
   character(*),             intent(in) :: label        !< Body.
   type(surface_stl_object), intent(in) :: s            !< Body.
   integer(I4P),             intent(in) :: m            !< Cells per axis.
   real(R8P),                intent(in) :: gx(:), gy(:), gz(:) !< Cell edges.
   type(swept_cells_3d_t)               :: sw           !< Swept geometry.
   type(piece_map_3d_t)                 :: mp           !< Map.
   type(rigid_pose_t)                   :: p0, p1       !< End poses.
   integer(I4P), parameter              :: NREP = 3_I4P !< Repetitions.
   real(R8P)                            :: t(6, NREP), tb(6), dm(4), dn(4) !< Times, paired medians, spreads.
   integer(I8P)                         :: c0, c1, rate !< Clock.
   integer(I4P)                         :: r, q, qq     !< Counters.

   call system_clock(count_rate=rate)
   call swept_motion(s, gx, gy, gz, 3_I4P, p0, p1)
   call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sw, exact=.false., map=mp)
   do r = 1, NREP
      do qq = 1, 6
         q = merge(qq, 7_I4P - qq, mod(r, 2_I4P) == 1_I4P) ! reversed in even repetitions
         call system_clock(c0)
         select case (q)
         case (1)
            call swept_cells_3d(s, p0, p1, gx, gy, gz, sw, exact=.false.)
         case (2)
            call swept_cells_3d(s, p0, p1, gx, gy, gz, sw, exact=.false., map=mp)
         case (3)
            call swept_cells_3d(s, p0, p1, gx, gy, gz, sw, exact=.false., refine=.true.)
         case (4)
            call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sw, exact=.false.)
         case (5)
            call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sw, exact=.false., map=mp)
         case default
            call swept_cells_3d_device(s, p0, p1, gx, gy, gz, sw, exact=.false., refine=.true.)
         endselect
         call system_clock(c1)
         t(q, r) = real(c1 - c0, R8P) / rate
      enddo
   enddo
   tb = minval(t, dim=2)
   dm = [pair_median(t(2, :) - t(1, :)), pair_median(t(5, :) - t(4, :)), pair_median(t(3, :) - t(1, :)), &
         pair_median(t(6, :) - t(4, :))]
   dn = [pair_spread(t(2, :) - t(1, :)), pair_spread(t(5, :) - t(4, :)), pair_spread(t(3, :) - t(1, :)), &
         pair_spread(t(6, :) - t(4, :))]
   print '(3X,A12,I4,A,6(1X,ES9.2),A,4(1X,ES9.2),1X,A,A,4(1X,ES9.2),1X,A)', label, m, '^3', tb, ' ;', dm(1:2), dn(1:2), &
         trim(share_note(dm(1:2), dn(1:2))), ' ;', dm(3:4), dn(3:4), trim(share_note(dm(3:4), dn(3:4)))
   endsubroutine map_timing

   pure function pair_median(d) result(w)
   !< The median of paired timing differences (the lower middle value for an even size).
   real(R8P), intent(in) :: d(:) !< Differences.
   real(R8P)             :: w    !< Median.
   real(R8P)             :: b(size(d)) !< Sorted copy.

   call sort_times(d, b)
   w = b((size(d) + 1_I4P) / 2_I4P)
   endfunction pair_median

   pure function pair_spread(d) result(w)
   !< The spread of paired timing differences: twice their median absolute deviation from the median (about the
   !< interquartile range for normal noise; one stalled repetition of 3 cannot inflate it).
   real(R8P), intent(in) :: d(:) !< Differences.
   real(R8P)             :: w    !< Spread.
   real(R8P)             :: b(size(d)) !< Sorted copy.

   call sort_times(abs(d - pair_median(d)), b)
   w = 2._R8P * b((size(d) + 1_I4P) / 2_I4P)
   endfunction pair_spread

   pure subroutine sort_times(a, b)
   !< b = a sorted increasingly (insertion sort).
   real(R8P), intent(in)  :: a(:) !< Values.
   real(R8P), intent(out) :: b(:) !< Sorted values.
   real(R8P)              :: z    !< Work.
   integer(I4P)           :: i, j !< Counters.

   b = a
   do i = 2, size(b)
      z = b(i) ; j = i - 1
      do while (j >= 1)
         if (b(j) <= z) exit
         b(j + 1) = b(j) ; j = j - 1
      enddo
      b(j + 1) = z
   enddo
   endsubroutine sort_times

   pure function share_note(dm, dn) result(note)
   !< `(r.rrx)`, the host share over the device share, when both shares exceed their spreads; else which is not resolved.
   real(R8P), intent(in) :: dm(2) !< Shares: host, device.
   real(R8P), intent(in) :: dn(2) !< Spreads: host, device.
   character(32)         :: note  !< Note.

   if (all(dm > dn)) then
      write(note, '(A,F6.2,A)') '(', dm(1) / dm(2), 'x)'
   elseif (all(dm <= dn)) then
      note = '(host and device not resolved)'
   elseif (dm(1) <= dn(1)) then
      note = '(host not resolved)'
   else
      note = '(device not resolved)'
   endif
   endfunction share_note

   subroutine box_grid(s, m, gx, gy, gz)
   !< m^3 uniform cells over the box of s grown by 10 % (the grid of the perf bench's 3-D cut cells).
   type(surface_stl_object), intent(in)  :: s              !< Body.
   integer(I4P),             intent(in)  :: m              !< Cells per axis.
   real(R8P), allocatable,   intent(out) :: gx(:), gy(:), gz(:) !< Cell edges.
   type(vector_R8P)                      :: b0, b1         !< Box.
   integer(I4P)                          :: q              !< Counter.

   b0 = s%get_bmin() ; b1 = s%get_bmax()
   gx = [(b0%x - 0.1_R8P * (b1%x - b0%x) + 1.2_R8P * (b1%x - b0%x) * q / m, q = 0, m)]
   gy = [(b0%y - 0.1_R8P * (b1%y - b0%y) + 1.2_R8P * (b1%y - b0%y) * q / m, q = 0, m)]
   gz = [(b0%z - 0.1_R8P * (b1%z - b0%z) + 1.2_R8P * (b1%z - b0%z) * q / m, q = 0, m)]
   endsubroutine box_grid

   subroutine to_surface_bench(b, s)
   !< The bench body b as a surface, centred on its box (the perf bench's cone).
   type(body_t),             intent(in)    :: b      !< Body.
   type(surface_stl_object), intent(inout) :: s      !< Surface.
   type(vector_R8P)                        :: b0, b1 !< Box.

   call to_surface(b%soup, s)
   b0 = s%get_bmin() ; b1 = s%get_bmax()
   call s%translate(delta=-0.5_R8P * (b0 + b1)) ; call s%analyze
   endsubroutine to_surface_bench

   subroutine sections_case(mismatch)
   !< The plane sections of `cut_cells_3d` on the device (issue #100 step 3b) against the host path, bitwise, on the
   !< bench body and its probe box cut into grid_n^3 cells: `cut_cells_3d(..., device_sections=.true.)` against
   !< `cut_cells_3d` (face arrays, cell fractions, pieces), and the z sections as the blocks of `cut_cells_device_many`
   !< with pieces and intervals against `curve%cut_cells` per section (`cut_cells_many_mismatches`, copied back and
   !< resident). With grid_n >= 32 also the faces alone (`cut_cells_3d_sections`) at 64^3 and 128^3, and a timing table
   !< of the sections: best and median of 5 calls after a warm-up, host vs device (copies included).
   integer, intent(out)      :: mismatch               !< Mismatches.
   type(cut_cells_3d_t)      :: ch, cd                 !< Host, device sections.
   type(curve_object), allocatable :: secs(:)          !< z sections.
   real(R8P),    allocatable :: gx(:), gy(:), gz(:)    !< Cell edges.
   real(R8P)                 :: t(2, 5)                !< Times.
   integer(I4P)              :: ng(3), g, m, r, st, st2 !< Work.
   integer(I8P)              :: c0, c1, rate           !< Clock.

   mismatch = 0
   call section_grid(grid_n, gx, gy, gz)
   call cut_cells_3d(surface, gx, gy, gz, ch, status=st)
   call cut_cells_3d(surface, gx, gy, gz, cd, status=st2, device_sections=.true.)
   mismatch = mismatch + cut_cells_3d_face_mismatches(ch, cd) + abs(st - st2)
   mismatch = mismatch + count(transfer(ch%alpha, 0_I8P, size(ch%alpha)) /= transfer(cd%alpha, 0_I8P, size(cd%alpha)))
   mismatch = mismatch + count(ch%pieces /= cd%pieces)
   if (ch%np /= cd%np) mismatch = mismatch + 1
   allocate(secs(size(gz)))
   do g = 1, size(gz)
      call slice_surface(surface=surface, normal_axis=3_I4P, level=gz(g), curve=secs(g), on_plane_low=.true.)
   enddo
   mismatch = mismatch + cut_cells_many_mismatches(secs, gx, gy, st) + abs(st)
   deallocate(secs)
   if (grid_n < 32_I4P) return
   ng = [grid_n, 64_I4P, 128_I4P]
   do g = 2, 3
      call section_grid(ng(g), gx, gy, gz)
      call cut_cells_3d_sections(surface, gx, gy, gz, ch, status=st)
      call cut_cells_3d_sections(surface, gx, gy, gz, cd, device=.true., status=st2)
      mismatch = mismatch + cut_cells_3d_face_mismatches(ch, cd) + abs(st - st2)
   enddo
   if (.not. timing) return
   print '(A)', 'cut cells 3-D sections timing (3(N+1) planes, faces copied back; best / median of 5) [s]: cells, host, '// &
                'device, speed-up of the best'
   call system_clock(count_rate=rate)
   do r = 1, 5 ! warm-up (issue #100 step 6a: slow pageable copies after a host-heavy phase)
      call cut_cells_3d_sections(surface, gx, gy, gz, cd, device=.true.)
   enddo
   do g = 1, 3
      if (g > 1 .and. ng(g) == ng(1)) cycle
      call section_grid(ng(g), gx, gy, gz)
      do r = 1, 5
         call system_clock(c0) ; call cut_cells_3d_sections(surface, gx, gy, gz, ch) ; call system_clock(c1)
         t(1, r) = real(c1 - c0, R8P) / rate
         call system_clock(c0) ; call cut_cells_3d_sections(surface, gx, gy, gz, cd, device=.true.) ; call system_clock(c1)
         t(2, r) = real(c1 - c0, R8P) / rate
      enddo
      m = ng(g)
      print '(3X,I4,A,2(2X,ES9.2,A,ES9.2),A,F6.2,A)', m, '^3', minval(t(1, :)), ' /', median_of5(t(1, :)), &
            minval(t(2, :)), ' /', median_of5(t(2, :)), '  (', minval(t(1, :)) / minval(t(2, :)), 'x)'
   enddo
   endsubroutine sections_case

   subroutine section_grid(nc, gx, gy, gz)
   !< The probe box [lo, hi] cut into nc^3 uniform cells.
   integer(I4P),           intent(in)  :: nc             !< Cells per axis.
   real(R8P), allocatable, intent(out) :: gx(:), gy(:), gz(:) !< Cell edges.
   integer(I4P)                        :: q              !< Counter.

   allocate(gx(nc + 1), gy(nc + 1), gz(nc + 1))
   do q = 1, nc + 1
      gx(q) = lo(1) + (hi(1) - lo(1)) * real(q - 1, R8P) / real(nc, R8P)
      gy(q) = lo(2) + (hi(2) - lo(2)) * real(q - 1, R8P) / real(nc, R8P)
      gz(q) = lo(3) + (hi(3) - lo(3)) * real(q - 1, R8P) / real(nc, R8P)
   enddo
   endsubroutine section_grid

   pure function median_of5(a) result(m)
   !< Median of five values.
   real(R8P), intent(in) :: a(5) !< Values.
   real(R8P)             :: m    !< Median.
   real(R8P)             :: b(5), w !< Sorted copy, swap.
   integer               :: i, j !< Counters.

   b = a
   do i = 2, 5
      w = b(i) ; j = i - 1
      do while (j >= 1)
         if (b(j) <= w) exit
         b(j + 1) = b(j) ; j = j - 1
      enddo
      b(j + 1) = w
   enddo
   m = b(3)
   endfunction median_of5

   subroutine box_device_case(mismatch)
   !< box_classify_many_device against box_classify_many (issue #38): a box of half-size 1/64 of the
   !< surface diagonal around every bench point, near radius of the same size, both signs.
   integer(I4P), intent(out) :: mismatch !< Code or inside-flag mismatches.
   real(R8P),    allocatable :: lo(:,:), hi(:,:) !< Boxes.
   integer(I4P), allocatable :: c1(:), c2(:) !< Codes.
   logical,      allocatable :: i1(:), i2(:) !< Inside flags.
   type(vector_R8P)          :: bmin, bmax   !< Surface box.
   real(R8P)                 :: h            !< Half-size.
   integer(I4P)              :: a, nq, m     !< Work.
   integer(I4P), parameter   :: ALGO(2) = [SIGN_PSEUDO_NORMAL, SIGN_FAST_WINDING_NUMBER] !< Signs.

   nq = size(points, kind=I4P)
   allocate(lo(3, nq), hi(3, nq), c1(nq), c2(nq), i1(nq), i2(nq))
   bmin = surface%get_bmin() ; bmax = surface%get_bmax()
   h = sqrt((bmax%x - bmin%x)**2 + (bmax%y - bmin%y)**2 + (bmax%z - bmin%z)**2) / 64._R8P
   do m = 1, nq
      lo(:, m) = [points(m)%x, points(m)%y, points(m)%z] - h
      hi(:, m) = [points(m)%x, points(m)%y, points(m)%z] + h
   enddo
   mismatch = 0_I4P
   do a = 1, 2
      call surface%box_classify_many(lo=lo, hi=hi, codes=c1, radius=h, sign_algorithm=ALGO(a), inside=i1)
      call surface%box_classify_many_device(lo=lo, hi=hi, codes=c2, radius=h, sign_algorithm=ALGO(a), inside=i2)
      mismatch = mismatch + count(c1 /= c2 .or. (i1 .neqv. i2), kind=I4P)
   enddo
   endsubroutine box_device_case
   subroutine field_band_case(ok)
   !< Narrow band and signs of a distance field over the probe box (grid_n^3 points, PN sign):
   !< band and sign point queries through distance_many_device must equal the host ones bit for
   !< bit (issue #32). Timings printed (host: distance_many, OpenMP if enabled).
   logical, intent(out)        :: ok              !< Pass flag.
   type(distance_field_object) :: host, dev       !< Host and device fields.
   real(R8P),    allocatable   :: gx(:), gy(:), gz(:)
   integer(I4P)                :: m, st_h, st_d, fb_h, fb_d
   integer(I8P)                :: c0, c1, rate
   real(R8P)                   :: t_host, t_dev, ts_host, ts_dev
   logical                     :: band_ok

   allocate(gx(grid_n), gy(grid_n), gz(grid_n))
   do m = 1_I4P, grid_n
      frac  = real(m - 1_I4P, R8P) / real(grid_n - 1_I4P, R8P)
      gx(m) = lo(1) + frac * (hi(1) - lo(1))
      gy(m) = lo(2) + frac * (hi(2) - lo(2))
      gz(m) = lo(3) + frac * (hi(3) - lo(3))
   enddo
   call host%initialize(x=gx, y=gy, z=gz)
   call dev%initialize(x=gx, y=gy, z=gz)
   call system_clock(c0, rate)
   call host%compute_band(surface=surface, sign_algorithm=SIGN_PSEUDO_NORMAL, status=st_h)
   call system_clock(c1)
   t_host = real(c1 - c0, R8P) / real(rate, R8P)
   call system_clock(c0, rate)
   call dev%compute_band(surface=surface, sign_algorithm=SIGN_PSEUDO_NORMAL, use_device=.true., status=st_d)
   call system_clock(c1)
   t_dev = real(c1 - c0, R8P) / real(rate, R8P)
   band_ok = st_h == STATUS_OK .and. st_d == STATUS_OK .and. host%get_band_cells() > 0_I4P .and. &
        all(host%phi == dev%phi) .and. all(host%in_band .eqv. dev%in_band)
   ! signs: the point queries follow the band's device flag (open meshes query most cells)
   call system_clock(c0, rate)
   call host%compute_signs(surface=surface, fallback_cells=fb_h, status=st_h)
   call system_clock(c1)
   ts_host = real(c1 - c0, R8P) / real(rate, R8P)
   call system_clock(c0, rate)
   call dev%compute_signs(surface=surface, fallback_cells=fb_d, status=st_d)
   call system_clock(c1)
   ts_dev = real(c1 - c0, R8P) / real(rate, R8P)
   ok = band_ok .and. st_h == STATUS_OK .and. st_d == STATUS_OK .and. fb_h == fb_d .and. all(host%phi == dev%phi)
   print '(A)',          'distance-field band (issue #32, PN sign, probe box):'
   print '(A,I0,A,ES10.3)', '   band cells:             ', host%get_band_cells(), '   band ', host%get_band_width()
   print '(A,F12.4,A)',  '   host band wall-clock:   ', 1000._R8P * t_host, ' ms'
   print '(A,F12.4,A)',  '   device band wall-clock: ', 1000._R8P * t_dev, ' ms (incl. enter/exit_device)'
   print '(A,L1)',       '   device band == host band: ', band_ok
   print '(A,I0)',       '   sign fallback cells:    ', fb_h
   print '(A,F12.4,A)',  '   host signs wall-clock:  ', 1000._R8P * ts_host, ' ms'
   print '(A,F12.4,A)',  '   device signs wall-clock:', 1000._R8P * ts_dev, ' ms (incl. enter/exit_device)'
   print '(A,L1)',       '   device field == host field (band + signs): ', ok
   print '(A)',          ''
   endsubroutine field_band_case

   subroutine holed_device_case(ok)
   !< FWN sign on the device for a surface with a hole (issue #30): cube-02 with
   !< its first facet removed, probed on a 16^3 grid spanning 1.5x its bbox.
   !< Pass when the device FWN result is bit-exact against the serial CPU FWN
   !< result and the case is not vacuous (some probes inside, the centroid
   !< among them: seen from the centre the missing facet removes far less than
   !< half of the 4 pi solid angle). The pseudo-normal sign mismatch count
   !< against FWN is printed only as context, since PN is undefined on a hole.
   logical, intent(out)            :: ok                  !< Pass flag.
   type(surface_stl_object)        :: cube, holed         !< Source and holed surfaces.
   type(facet_object), allocatable :: facets(:)           !< Facets minus the first.
   type(facet_object), pointer     :: f                   !< Facet cursor.
   type(vector_R8P), allocatable   :: pts(:)              !< Probe points (centroid first).
   real(R8P),        allocatable   :: d_cpu(:), d_dev(:)  !< FWN serial / device.
   real(R8P),        allocatable   :: d_pn(:)             !< PN device (context only).
   type(vector_R8P)                :: c, lo_v, hi_v       !< Centroid and grid corners.
   real(R8P)                       :: err                 !< Max |device - serial|.
   integer(I4P), parameter         :: NG = 16_I4P         !< Grid size per axis.
   integer(I4P)                    :: ii, jj, kk, m, n_in, n_pn_mis, st

   call cube%load_from_file(file_name='src/tests/cube-02.stl', guess_format=.true.)
   allocate(facets(cube%get_facets_number() - 1_I4P))
   do ii = 2_I4P, cube%get_facets_number()
      f => cube%facet_at(ii)
      facets(ii - 1_I4P) = f
   enddo
   call holed%adopt_facets(facets=facets)

   lo_v = holed%get_bmin() ; hi_v = holed%get_bmax()
   c%x = 0.5_R8P * (lo_v%x + hi_v%x) ; c%y = 0.5_R8P * (lo_v%y + hi_v%y) ; c%z = 0.5_R8P * (lo_v%z + hi_v%z)
   allocate(pts(1_I4P + NG * NG * NG), d_cpu(1_I4P + NG * NG * NG), d_dev(1_I4P + NG * NG * NG), d_pn(1_I4P + NG * NG * NG))
   pts(1) = c
   m = 1_I4P
   do kk = 0_I4P, NG - 1_I4P
      do jj = 0_I4P, NG - 1_I4P
         do ii = 0_I4P, NG - 1_I4P
            m = m + 1_I4P
            pts(m)%x = c%x + 1.5_R8P * (hi_v%x - lo_v%x) * (real(ii, R8P) / real(NG - 1_I4P, R8P) - 0.5_R8P)
            pts(m)%y = c%y + 1.5_R8P * (hi_v%y - lo_v%y) * (real(jj, R8P) / real(NG - 1_I4P, R8P) - 0.5_R8P)
            pts(m)%z = c%z + 1.5_R8P * (hi_v%z - lo_v%z) * (real(kk, R8P) / real(NG - 1_I4P, R8P) - 0.5_R8P)
         enddo
      enddo
   enddo

   do m = 1_I4P, size(pts, kind=I4P)
      d_cpu(m) = holed%distance(point=pts(m), is_signed=.true., sign_algorithm=SIGN_FAST_WINDING_NUMBER, &
                                is_square_root=.true.)
   enddo
   call holed%enter_device
   call holed%distance_many_device(points=pts, distances=d_dev, is_signed=.true., &
                                   sign_algorithm=SIGN_FAST_WINDING_NUMBER, is_square_root=.true., status=st)
   call holed%distance_many_device(points=pts, distances=d_pn, is_signed=.true., is_square_root=.true.)
   call holed%exit_device

   err = maxval(abs(d_dev - d_cpu))
   n_in = count(d_cpu < 0._R8P)
   n_pn_mis = count((d_pn < 0._R8P) .neqv. (d_cpu < 0._R8P))
   ok = (st == STATUS_OK .and. err == 0._R8P .and. n_in > 0_I4P .and. d_cpu(1) < 0._R8P .and. d_dev(1) < 0._R8P)

   print '(A)',         'holed mesh on the device (cube-02 minus one facet, FWN sign, issue #30):'
   print '(A,L1)',      '   watertight:             ', holed%is_watertight()
   print '(A,I0,A,I0)', '   inside (serial FWN):    ', n_in, ' of ', size(pts)
   print '(A,L1)',      '   centroid inside:        ', d_dev(1) < 0._R8P
   print '(A,ES10.3)',  '   fwn device vs serial max |d| err: ', err
   print '(A,I0)',      '   PN sign mismatches vs FWN (context): ', n_pn_mis
   print '(A,L1)',      '   holed case ok:          ', ok
   print '(A)',         ''
   endsubroutine holed_device_case
endprogram fossil_test_distance_bench
