!< FOSSIL test/bench: 2-D batched distances, device against serial (issue #36 step 7).
program fossil_test_curve_bench
!< FOSSIL test/bench: 2-D batched distances, device against serial (issue #36 step 7).
!<
!< Usage: fossil_test_curve_bench [n]   (n x n query grid, default 64)
!<        FOSSIL_CLOSURE_TIMING=N1[,N2...] fossil_test_curve_bench: only the closure-table timing on N^2 lines (#109 WP1
!<        step 06; NACA 0012 and the disc with a hole, unposed and posed, the tables compared by bits).
!<
!< A procedural NACA 0012 (2000 vertices) and a 1000-gon circle with a clockwise hole, queried on
!< an n x n grid around them: serial `compute_distance`, `distance_many` (CPU) and
!< `distance_many_device` (after `enter_device`), with the pseudo-normal and the fast-winding-
!< number signs. Prints the timings and `device vs serial max |d| err` (the manual GPU gate of
!< #20 / #36 requires 0.000E+00). Built by `tests-gnu` it runs the device routine's loop on the
!< host (no OpenACC); built by the `tests-nvidia-curve` mode it runs on the GPU.
!< Also `rich ... id mismatches` (query_many_device, issue #37) and `box device vs serial mismatches`
!< (box_classify_many_device on a box around every grid point, issue #38), and `sign bench device vs
!< serial mismatches` (sections of the issue #39 benchmark bodies), `deviation device vs serial mismatches` (issue #60:
!< the last curve rotated by 2 degrees against itself, on the device and on the CPU) and `line crossings device vs serial
!< mismatches` (issue #40) and `thin device vs serial mismatches` (issue #62: box_thin_many_device on the cells of a
!< 64^2 block, medial thickness and gap), `cut cells 2-D blocks grids device vs serial mismatches` (issue #100 step 4.1:
!< the multi-block cut cells with a grid per block, the translated planes of the swept geometry among them): all must
!< be 0; `swept cells 2-D device vs serial mismatches` (issue #100 step 4: `swept_cells_2d_device` against
!< `swept_cells_2d`, exact translation, exact rotation, Gauss and explicit node poses; the exact rotation by the local
!< integration of issue #104, its map passes on the device, outflows compared too) too, and `cut links 2-D device
!< vs serial mismatches` (issue #100 step 5: `cut_links_2d_device` against `cut_links_2d`), and `piece map 2-D device vs
!< serial mismatches` (issue #105 step 2: the map of `swept_cells_2d_device(map=)` against `swept_cells_2d(map=)`; the
!< exact rotation's map from the local integration since issue #104), `segments visible device vs serial mismatches`
!< (#127), and `probe device vs serial mismatches` (WP1
!< step 01: `probe_many_device` / `image_points_device` against the host, three lengths per point, posed too), and
!< `curvature device vs serial mismatches` (WP1 step 03: `principal_curvatures=` / `principal_directions=` of
!< `query_many_device` against `query_many`, posed too), and `closure device vs serial mismatches` (WP1 step 04: the
!< closure table of `fd_closure_2d`, device and resident against the host, every field by bits, posed with velocities
!< and ILW crossings too), `deformed closure device vs serial mismatches` (#125 step 2.2: a NACA 0012 deformed by
!< update_vertices while mapped, its closure and the wall velocity of its vertices by transfer_to_closure, device and
!< resident against the host; with n >= 256 a timing row at 1024^2), and `closure bodies device vs serial mismatches` (#109 WP3 step 01: `fd_closure_2d_bodies`
!< over two posed copies of the curve, 0.55 of the box width apart, device and resident against the host, every field by
!< bits), and `load samples device vs serial mismatches` (#109 WP2 step 01: `load_samples_2d`, device
!< and resident against the host, every field by bits, posed too), and `load samples bodies device vs serial mismatches`
!< (#109 WP3 step 02: `load_samples_2d_bodies` over the two posed curves of the closure-bodies case, device and resident
!< against the host, every field by bits), and `loads device vs serial mismatches` (step 02:
!< `integrate_loads` on the device, copied-in, resident and caller-mapped p and tau, against the host, every output by
!< bits), and `field transfer device vs serial mismatches` (step 04: a vertex and a segment field at the feet and ILW
!< crossings of the posed closure table and at the load samples, `samples_to_vertices`; host and resident inputs, a
!< caller-mapped field and output, by bits), and `cut bodies device vs serial mismatches` (#109 WP3 step 03:
!< `cut_cells_2d_bodies` of a posed NACA 0012 and a posed ellipse, host against the curve of the moved copies and device
!< against host, with the body labels, copied back and resident).

use fossil, only : curve_object, SIGN_PSEUDO_NORMAL, SIGN_FAST_WINDING_NUMBER, THICKNESS_MEDIAL
use penf,   only : I4P, I8P, R8P
use fossil_sign_bench_bodies, only : body_t, bench_bodies, device_sign_mismatches_2d, device_line_mismatches_2d, to_surface
use fossil, only : surface_stl_object, slice_surface, cut_cells_2d_t, cut_links_t, cut_links_2d, cut_links_2d_device
use fossil_cut_cells_compare, only : cut_cells_twin_mismatches, cut_cells_2d_mismatches, cut_cells_many_grids_mismatches, &
                                     cut_links_mismatches
use fossil, only : rigid_pose_2d_t, pose_2d, to_world
use fossil, only : curvilinear_block_2d_t, detect_topology_2d, topo_record_t, TOPO_BOUNDARY, wall_cutter_2d
use fossil_overset, only : hole_flags_2d, block_logical_t, donor_set_t, donor_candidates_2d
use vecfor, only : vector_R8P
use fossil, only : pose_interpolate, gauss_legendre_01, swept_cells_2d_t, swept_cells_2d, swept_cells_2d_device
use fossil_swept_compare, only : swept_twin_mismatches, swept_cells_2d_mismatches
use fossil, only : piece_map_2d_t
use fossil_piece_map_compare, only : piece_map_2d_mismatches
use fossil, only : ib_closure_t, fd_closure_2d, ib_closure_reset, ib_closure_mismatches, fd_closure_2d_bodies
use fossil, only : load_samples_t, load_samples_2d, load_samples_reset, load_samples_mismatches, integrate_loads
use fossil, only : load_samples_2d_bodies
use fossil, only : transfer_to_closure, transfer_to_samples, samples_to_vertices
use fossil, only : piece_bodies_t, merge_posed_bodies, cut_cells_2d_bodies
use fossil_cut_cells_compare, only : piece_bodies_mismatches

use fossil_band_bench, only : band_bench
implicit none

real(R8P), parameter      :: PI = acos(-1._R8P)
type(curve_object)        :: c
real(R8P), allocatable    :: u(:), v(:)
character(32)             :: arg
character(64)             :: env_value
integer(I4P)              :: n, k, env_status, nt, kc
logical                   :: ok

call get_environment_variable("FOSSIL_BAND_TIMING",env_value,status=env_status)
if (env_status==0 .and. trim(env_value)=="1") then
   call c%adopt_loops(u=[0._R8P,1._R8P,1._R8P,0._R8P],v=[0._R8P,0._R8P,1._R8P,1._R8P],loop_sizes=[4_I4P])
   call band_bench(curve=c)
   allocate(u(2000),v(2000))
   call naca0012(1000_I4P,u,v)
   call c%adopt_loops(u=u,v=v,loop_sizes=[2000_I4P])
   call band_bench(curve=c)
   stop
endif
n = 64
if (command_argument_count() >= 1) then
   call get_command_argument(1, arg)
   read(arg, *) n
endif
ok = .true.

call get_environment_variable('FOSSIL_CLOSURE_TIMING', env_value, status=env_status)
if (env_status == 0 .and. len_trim(env_value) > 0) then ! closure-table timing only (#109 WP1 step 06)
   do
      kc = index(env_value, ',')
      if (kc == 0) then
         read(env_value, *) nt
      else
         read(env_value(1:kc - 1), *) nt ; env_value = env_value(kc + 1:)
      endif
      allocate(u(2000), v(2000))
      call naca0012(1000_I4P, u, v)
      call c%adopt_loops(u=u, v=v, loop_sizes=[2000_I4P])
      call closure_timing(c, [-0.5_R8P, -0.5_R8P], [1.5_R8P, 0.5_R8P], nt, 'NACA 0012')
      deallocate(u, v) ; allocate(u(1100), v(1100))
      do k = 1, 1000
         u(k) = cos(2._R8P * PI * (k - 1) / 1000) ; v(k) = sin(2._R8P * PI * (k - 1) / 1000)
      enddo
      do k = 1, 100
         u(1000 + k) = 0.3_R8P * cos(-2._R8P * PI * (k - 1) / 100) ; v(1000 + k) = 0.3_R8P * sin(-2._R8P * PI * (k - 1) / 100)
      enddo
      call c%adopt_loops(u=u, v=v, loop_sizes=[1000_I4P, 100_I4P])
      call closure_timing(c, [-1.5_R8P, -1.5_R8P], [1.5_R8P, 1.5_R8P], nt, 'disc with a hole')
      deallocate(u, v)
      if (kc == 0) exit
   enddo
   print '(A,L1)', 'Are all tests passed? ', ok
   if (.not. ok) error stop 1
   stop
endif

allocate(u(2000), v(2000))
call naca0012(1000_I4P, u, v)
call c%adopt_loops(u=u, v=v, loop_sizes=[2000_I4P])
call bench(c, [-0.5_R8P, -0.5_R8P], [1.5_R8P, 0.5_R8P], 'NACA 0012 (2000 vertices)')

deallocate(u, v) ; allocate(u(1100), v(1100))
do k = 1, 1000 ! outer circle, counter-clockwise
   u(k) = cos(2._R8P * PI * (k - 1) / 1000) ; v(k) = sin(2._R8P * PI * (k - 1) / 1000)
enddo
do k = 1, 100  ! hole, clockwise
   u(1000 + k) = 0.3_R8P * cos(-2._R8P * PI * (k - 1) / 100) ; v(1000 + k) = 0.3_R8P * sin(-2._R8P * PI * (k - 1) / 100)
enddo
call c%adopt_loops(u=u, v=v, loop_sizes=[1000_I4P, 100_I4P])
call bench(c, [-1.5_R8P, -1.5_R8P], [1.5_R8P, 1.5_R8P], 'disc with a hole (1100 vertices)')

call sign_bench
call deviation_case(c)
call feature_case(c)
call thin_case(c)
call block_case
call cut_cells_case
call bodies_2d_case
call chain_case
call swept_case
call map_case
call deformed_closure_case
print '(A,L1)', 'Are all tests passed? ', ok
if (.not. ok) error stop 1

contains
   subroutine bench(cur, lo, hi, label)
   !< Serial, CPU-batched and device-path distances on an n x n grid; errors and timings.
   type(curve_object), intent(inout) :: cur   !< Curve.
   real(R8P),          intent(in)    :: lo(2) !< Grid minimum.
   real(R8P),          intent(in)    :: hi(2) !< Grid maximum.
   character(*),       intent(in)    :: label !< Label.
   real(R8P), allocatable            :: p(:,:), ds(:), dm(:), dd(:) !< Points, distances.
   real(R8P)                         :: err_cpu, err_dev, t_ser, t_cpu, t_dev !< Errors, timings.
   integer(I8P)                      :: t0, t1, rate !< Clock.
   integer(I4P)                      :: i, j, m, a   !< Counters.
   integer(I4P), parameter           :: ALGO(2) = [SIGN_PSEUDO_NORMAL, SIGN_FAST_WINDING_NUMBER] !< Signs.
   character(4), parameter           :: NAME(2) = ['pn  ', 'fwn '] !< Sign names.

   allocate(p(2, n * n), ds(n * n), dm(n * n), dd(n * n))
   m = 0
   do j = 1, n
      do i = 1, n
         m = m + 1
         p(:, m) = lo + (hi - lo) * [real(i - 1, R8P), real(j - 1, R8P)] / real(max(n - 1, 1), R8P)
      enddo
   enddo
   print '(A,A,I0,A,I0)', label, ', grid ', n, ' x ', n
   call cur%enter_device
   do a = 1, 2
      call system_clock(t0, rate)
      do m = 1, n * n
         call cur%compute_distance(p=p(:, m), distance=ds(m), sign_algorithm=ALGO(a))
      enddo
      call system_clock(t1) ; t_ser = real(t1 - t0, R8P) / rate
      call system_clock(t0)
      call cur%distance_many(points=p, distances=dm, sign_algorithm=ALGO(a))
      call system_clock(t1) ; t_cpu = real(t1 - t0, R8P) / rate
      call system_clock(t0)
      call cur%distance_many_device(points=p, distances=dd, sign_algorithm=ALGO(a))
      call system_clock(t1) ; t_dev = real(t1 - t0, R8P) / rate
      err_cpu = maxval(abs(dm - ds)) ; err_dev = maxval(abs(dd - ds))
      print '(A,A,A,3F10.4)', '   ', NAME(a), 'time serial / cpu batch / device [s]: ', t_ser, t_cpu, t_dev
      print '(A,A,A,ES10.3)', '   ', NAME(a), 'cpu batch vs serial max |d| err: ', err_cpu
      print '(A,A,A,ES10.3)', '   ', NAME(a), 'device vs serial max |d| err: ', err_dev
      ok = ok .and. err_cpu == 0._R8P .and. err_dev == 0._R8P
      call rich(cur, p, ALGO(a), NAME(a))
      call box(cur, p, (hi - lo) / real(max(n, 1), R8P), ALGO(a), NAME(a))
      call posed(cur, p, ALGO(a), NAME(a))
      if (a == 1) call probe(cur, p(:, 1::3), maxval(hi - lo) / real(max(n, 1), R8P)) ! every third point: the test budget
      if (a == 1) call segvis(cur, p(:, 1::30)) ! every 30th point: the long segments cost the test budget
      if (a == 1) call copies(cur, p(:, 1::100))
      if (a == 1) call curvature(cur, p)
      if (a == 1) call closure(cur, lo, hi)
      if (a == 1) call closure_bodies(cur, lo, hi)
      if (a == 1) call loads(cur, lo, hi)
      if (a == 1) call load_samples_bodies(cur, lo, hi)
      if (a == 1) call field_transfer(cur, lo, hi)
   enddo
   call cur%exit_device
   endsubroutine bench

   subroutine probe(cur, p, h)
   !< probe_many_device / image_points_device vs probe_many / image_points (WP1 step 01) on every third grid point: three
   !< lengths per point (sqrt(2) h, -h, 12.8 h), unposed and posed; probe points, foot points, normals, images bit for
   !< bit, visibility and patches equal.
   type(curve_object), intent(inout) :: cur    !< Curve (on device).
   real(R8P),          intent(in)    :: p(:,:) !< Points [2, n].
   real(R8P),          intent(in)    :: h      !< Grid spacing.
   type(rigid_pose_2d_t)     :: pose !< Pose.
   real(R8P),    allocatable :: q(:,:), ll(:,:), p1(:,:,:), p2(:,:,:), c1(:,:), c2(:,:), n1(:,:), n2(:,:), i1(:,:), i2(:,:) !< Work.
   logical,      allocatable :: v1(:,:), v2(:,:), w1(:), w2(:) !< Visibility.
   integer(I4P), allocatable :: a1(:), a2(:) !< Patches.
   integer(I4P)              :: nq, m, k, bad !< Work.

   pose = pose_2d(0.9_R8P, [5._R8P, -2._R8P])
   nq = size(p, 2)
   allocate(q(2, nq), ll(3, nq), p1(2, 3, nq), p2(2, 3, nq), c1(2, nq), c2(2, nq), n1(2, nq), n2(2, nq), i1(2, nq), &
            i2(2, nq), v1(3, nq), v2(3, nq), w1(nq), w2(nq), a1(nq), a2(nq))
   do m = 1, nq
      q(:, m) = to_world(pose, p(:, m))
      ll(:, m) = [sqrt(2._R8P) * h, -h, 12.8_R8P * h]
   enddo
   bad = 0
   do k = 1, 2
      if (k == 1) then
         call cur%probe_many(points=p, lengths=ll, probe_points=p1, visible=v1, foot_points=c1, normals=n1, patches=a1)
         call cur%probe_many_device(points=p, lengths=ll, probe_points=p2, visible=v2, foot_points=c2, normals=n2, &
                                    patches=a2)
         call cur%image_points(points=p, images=i1, visible=w1)
         call cur%image_points_device(points=p, images=i2, visible=w2)
      else
         call cur%probe_many(points=q, lengths=ll, probe_points=p1, visible=v1, foot_points=c1, normals=n1, patches=a1, &
                             pose=pose)
         call cur%probe_many_device(points=q, lengths=ll, probe_points=p2, visible=v2, foot_points=c2, normals=n2, &
                                    patches=a2, pose=pose)
         call cur%image_points(points=q, images=i1, visible=w1, pose=pose)
         call cur%image_points_device(points=q, images=i2, visible=w2, pose=pose)
      endif
      bad = bad + count(p1 /= p2) + count(v1 .neqv. v2) + count(c1 /= c2) + count(n1 /= n2) + count(a1 /= a2) + &
            count(i1 /= i2) + count(w1 .neqv. w2)
   enddo
   print '(A,I0,A,I0,A)', '   probe device vs serial mismatches: ', bad, '  (', count(.not. v1), ' blocked)'
   ok = ok .and. bad == 0
   endsubroutine probe

   subroutine segvis(cur, p)
   !< segments_visible(device=.true.) vs the host (#127): segments from every point to the far corner of its bounding
   !< box and to its mirror point through the centre, unposed and placed with the curve's pose; visibility equal.
   type(curve_object), intent(inout) :: cur    !< Curve (on device).
   real(R8P),          intent(in)    :: p(:,:) !< Points [2, n].
   type(rigid_pose_2d_t)  :: pose        !< Pose.
   real(R8P), allocatable :: a(:,:), b(:,:), aw(:,:), bw(:,:) !< Segments, in the world frame.
   logical,   allocatable :: v1(:), v2(:)   !< Visibility.
   real(R8P)              :: c(2), e(2)     !< Centre, corner.
   integer(I4P)           :: nq, m, k, bad, st1, st2, nb(2) !< Work.

   pose = pose_2d(0.9_R8P, [5._R8P, -2._R8P])
   nq = size(p, 2)
   c = 0.5_R8P * (minval(p, 2) + maxval(p, 2)) ; e = maxval(p, 2)
   allocate(a(2, 2 * nq), b(2, 2 * nq), aw(2, 2 * nq), bw(2, 2 * nq), v1(2 * nq), v2(2 * nq))
   do m = 1, nq
      a(:, m) = p(:, m) ; b(:, m) = e
      a(:, nq + m) = p(:, m) ; b(:, nq + m) = 2._R8P * c - p(:, m)
   enddo
   do m = 1, 2 * nq ! the same segments placed with the curve
      aw(:, m) = to_world(pose, a(:, m)) ; bw(:, m) = to_world(pose, b(:, m))
   enddo
   bad = 0
   do k = 1, 2
      if (k == 1) then
         call cur%segments_visible(a, b, v1, status=st1)
         call cur%segments_visible(a, b, v2, status=st2, device=.true.)
      else
         call cur%segments_visible(aw, bw, v1, status=st1, pose=pose)
         call cur%segments_visible(aw, bw, v2, status=st2, pose=pose, device=.true.)
      endif
      bad = bad + count(v1 .neqv. v2) + merge(0, 1, st1 == 0 .and. st2 == 0)
      nb(k) = count(.not. v1)
   enddo
   print '(A,I0,A,I0,A,I0,A)', '   segments visible device vs serial mismatches: ', bad, '  (', nb(1), ' blocked, posed ', &
         nb(2), ')'
   ok = ok .and. bad == 0
   endsubroutine segvis

   subroutine copies(cur, p)
   !< Copies and assignments of a mapped curve (issue #130): a copy, a mapped curve overwritten by a smaller one and back,
   !< restored after a `move`, overwritten by its moved copy; after each `enter_device` the device distances against the
   !< host's, bitwise.
   type(curve_object), intent(in) :: cur     !< Curve (on device).
   real(R8P),          intent(in) :: p(:,:)  !< Points [2, n].
   type(curve_object)             :: a, b, t !< Mapped curve, copy, a triangle.
   type(rigid_pose_2d_t)          :: q       !< Motion.
   integer(I4P)                   :: bad     !< Mismatches.

   q = pose_2d(0.7_R8P, [0.1_R8P, -0.2_R8P])
   call t%adopt_loops(u=[0._R8P, 1._R8P, 0._R8P], v=[0._R8P, 0._R8P, 1._R8P], loop_sizes=[3_I4P])
   a = cur
   bad = merge(1_I4P, 0_I4P, a%get_is_on_device() .or. .not. cur%get_is_on_device())
   call a%enter_device ; bad = bad + compare(a, p)
   b = a
   call b%exit_device ; bad = bad + compare(a, p)
   a = t
   call a%enter_device ; bad = bad + compare(a, p)
   a = cur
   call a%enter_device ; bad = bad + compare(a, p)
   b = a
   call a%move(q) ; bad = bad + compare(a, p)
   a = b
   call a%enter_device ; bad = bad + compare(a, p)
   b = a
   call b%move(q)
   a = b
   call a%enter_device ; bad = bad + compare(a, p)
   call a%exit_device
   if (.not. cur%get_is_on_device()) bad = bad + 1
   print '(A,I0)', '   copies device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   endsubroutine copies

   function compare(s, p) result(bad)
   !< Device against host distances of a mapped curve.
   type(curve_object), intent(inout) :: s            !< Curve.
   real(R8P),          intent(in)    :: p(:,:)       !< Points [2, n].
   integer(I4P)                      :: bad          !< Mismatches.
   real(R8P), allocatable            :: dh(:), dd(:) !< Host, device.
   integer(I4P)                      :: st           !< Status.

   allocate(dh(size(p, 2)), dd(size(p, 2)))
   dd = -1.e9_R8P
   call s%distance_many(points=p, distances=dh)
   call s%distance_many_device(points=p, distances=dd, status=st)
   bad = count(dh /= dd, kind=I4P) + abs(st)
   endfunction compare

   subroutine curvature(cur, p)
   !< query_many_device vs query_many (WP1 step 03): principal_curvatures and principal_directions (the tangent) at the
   !< feet, unposed and posed, bit for bit. Builds the vertex curvatures and maps them (exit_device, build, enter_device).
   type(curve_object), intent(inout) :: cur    !< Curve (on device).
   real(R8P),          intent(in)    :: p(:,:) !< Points [2, n].
   type(rigid_pose_2d_t)     :: pose !< Pose.
   real(R8P),    allocatable :: q(:,:), d(:), k1(:,:), k2(:,:), t1(:,:,:), t2(:,:,:) !< Work.
   integer(I4P)              :: nq, m, k, bad !< Work.

   call cur%exit_device ; call cur%build_curvature ; call cur%enter_device
   pose = pose_2d(-0.4_R8P, [1._R8P, 3._R8P])
   nq = size(p, 2)
   allocate(q(2, nq), d(nq), k1(1, nq), k2(1, nq), t1(2, 1, nq), t2(2, 1, nq))
   do m = 1, nq
      q(:, m) = to_world(pose, p(:, m))
   enddo
   bad = 0
   do k = 1, 2
      if (k == 1) then
         call cur%query_many(points=p, distances=d, principal_curvatures=k1, principal_directions=t1)
         call cur%query_many_device(points=p, distances=d, principal_curvatures=k2, principal_directions=t2)
      else
         call cur%query_many(points=q, distances=d, principal_curvatures=k1, principal_directions=t1, pose=pose)
         call cur%query_many_device(points=q, distances=d, principal_curvatures=k2, principal_directions=t2, pose=pose)
      endif
      bad = bad + count(k1 /= k2) + count(t1 /= t2)
   enddo
   print '(A,I0)', '   curvature device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   endsubroutine curvature

   subroutine closure_timing(cur, lo, hi, nn, label)
   !< Closure-table timing (#109 WP1 step 06): fd_closure_2d on nn^2 cell-centre lines over the box, reach 3, three probes,
   !< the curvature (built and mapped here), ILW; unposed, then posed with velocities; per row CPU / device copied back /
   !< device resident, best of 5 after one warm-up call, path by path (wall clock, `!$acc wait` before each clock read). The
   !< tables of the timed calls are compared by bits (`closure device vs serial mismatches`).
   type(curve_object), intent(inout) :: cur          !< Curve.
   real(R8P),          intent(in)    :: lo(2), hi(2) !< Box.
   integer(I4P),       intent(in)    :: nn           !< Points per axis.
   character(*),       intent(in)    :: label        !< Label.
   type(rigid_pose_2d_t)     :: pose     !< Pose.
   type(ib_closure_t)        :: ch, cd, cr !< Host, device, resident tables.
   real(R8P),    allocatable :: x(:), y(:) !< Lines.
   real(R8P)                 :: h, t(3, 5) !< Spacing, times.
   integer(I8P)              :: c0, c1, rate !< Clock.
   integer(I4P)              :: i, k, r, w, bad !< Work.

   call cur%build_curvature ; call cur%enter_device
   h = maxval(hi - lo) / real(max(nn, 1), R8P)
   allocate(x(nn), y(nn))
   do i = 1, nn
      x(i) = lo(1) + (hi(1) - lo(1)) * (i - 0.5_R8P) / nn ; y(i) = lo(2) + (hi(2) - lo(2)) * (i - 0.5_R8P) / nn
   enddo
   pose = pose_2d(0.3_R8P, [0.02_R8P, -0.01_R8P])
   call system_clock(count_rate=rate)
   bad = 0
   do k = 1, 2
      do w = 1, 3 ! path by path, so a device call follows a device call (a GPU left idle clocks down)
         do r = 0, 5
            !$acc wait
            call system_clock(c0)
            if (k == 1) then
               select case (w)
               case (1) ; call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
               case (2) ; call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], ilw=.true., &
                                             device=.true.)
               case (3) ; call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true., &
                                             resident=.true.)
               endselect
            else
               select case (w)
               case (1) ; call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], pose=pose, &
                                             linear_velocity=[0.1_R8P, 0.2_R8P], angular_velocity=1.5_R8P, ilw=.true.)
               case (2) ; call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], pose=pose, &
                                             linear_velocity=[0.1_R8P, 0.2_R8P], angular_velocity=1.5_R8P, ilw=.true., &
                                             device=.true.)
               case (3) ; call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], pose=pose, &
                                             linear_velocity=[0.1_R8P, 0.2_R8P], angular_velocity=1.5_R8P, ilw=.true., &
                                             resident=.true.)
               endselect
            endif
            !$acc wait
            call system_clock(c1)
            if (r > 0) t(w, r) = real(c1 - c0, R8P) / rate
         enddo
      enddo
      call cr%update_host
      bad = bad + ib_closure_mismatches(ch, cd) + ib_closure_mismatches(ch, cr)
      if (ch%n == 0 .or. .not. cr%on_device) bad = bad + 1
      print '(A,A,I0,A,A,A,I0,A)', label, ': closure table timing (fd_closure_2d, ', nn, '^2 lines, ', &
            trim(merge('unposed', 'posed  ', k == 1)), ', ', ch%n, ' ghosts, reach 3, 3 probes, curvature, ILW; best of 5) [s]:'
      print '(A,3ES11.3,A,F6.2,A,F6.2,A)', '   CPU / device copied back / device resident: ', minval(t(1, :)), &
            minval(t(2, :)), minval(t(3, :)), '  (', minval(t(1, :)) / minval(t(2, :)), 'x, ', &
            minval(t(1, :)) / minval(t(3, :)), 'x)'
      call ib_closure_reset(cr)
   enddo
   call cur%exit_device
   print '(A,I0)', '   closure device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   endsubroutine closure_timing

   subroutine closure_bodies(cur, lo, hi)
   !< fd_closure_2d_bodies on the device (copied back, and resident then update_host) vs the host (#109 WP3 step 01): two
   !< copies of the curve, the second rotated and shifted by 0.55 of the box width along u (a narrow gap, or an overlap,
   !< depending on the curve), cell-centre lines of max(16, n/2) points per axis over both boxes, reach 3, three probes, velocities
   !< and ILW crossings; every field of the table by bits. The curve is unmapped for the call and mapped again after (a
   !< copy of a mapped curve is not mapped: the copies are mapped themselves).
   type(curve_object), intent(inout) :: cur          !< Curve (on device).
   real(R8P),          intent(in)    :: lo(2), hi(2) !< Grid box.
   type(curve_object)        :: cv(2)      !< The two bodies.
   type(rigid_pose_2d_t)     :: pp(2)      !< Poses.
   type(ib_closure_t)        :: ch, cd, cr !< Host, device, resident tables.
   real(R8P),    allocatable :: x(:), y(:) !< Lines.
   real(R8P)                 :: h, sh      !< Spacing, shift.
   integer(I4P)              :: i, bad, nb !< Work, points per axis.

   nb = max(16_I4P, n / 2_I4P) ! half the lines: the regression run's 2 s budget
   sh = 0.55_R8P * (hi(1) - lo(1))
   h = max(hi(1) - lo(1) + sh, hi(2) - lo(2)) / real(nb, R8P)
   allocate(x(nb), y(nb))
   do i = 1, nb
      x(i) = lo(1) + (hi(1) - lo(1) + sh) * (i - 0.5_R8P) / nb ; y(i) = lo(2) + (hi(2) - lo(2)) * (i - 0.5_R8P) / nb
   enddo
   pp(1) = pose_2d(0.05_R8P, [0.01_R8P, -0.01_R8P]) ; pp(2) = pose_2d(-0.1_R8P, [sh, 0.02_R8P])
   call cur%exit_device
   cv(1) = cur ; cv(2) = cur
   call cv(1)%enter_device ; call cv(2)%enter_device
   call fd_closure_2d_bodies(cv, x, y, [3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], poses=pp, &
                             linear_velocities=reshape([0.1_R8P, 0.2_R8P, -0.1_R8P, 0._R8P], [2, 2]), &
                             angular_velocities=[1.5_R8P, -0.5_R8P], ilw=.true.)
   call fd_closure_2d_bodies(cv, x, y, [3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], poses=pp, &
                             linear_velocities=reshape([0.1_R8P, 0.2_R8P, -0.1_R8P, 0._R8P], [2, 2]), &
                             angular_velocities=[1.5_R8P, -0.5_R8P], ilw=.true., device=.true.)
   call fd_closure_2d_bodies(cv, x, y, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], poses=pp, &
                             linear_velocities=reshape([0.1_R8P, 0.2_R8P, -0.1_R8P, 0._R8P], [2, 2]), &
                             angular_velocities=[1.5_R8P, -0.5_R8P], ilw=.true., resident=.true.)
   call cr%update_host
   if (allocated(ch%points) .and. allocated(cd%points) .and. allocated(cr%points)) then ! a refused call resets a table
      bad = ib_closure_mismatches(ch, cd) + ib_closure_mismatches(ch, cr)
   else
      bad = 1
   endif
   if (ch%n == 0 .or. .not. cr%on_device .or. .not. ch%with_bodies) bad = bad + 1
   print '(A,I0,A,I0,A,I0,A,I0,A)', '   closure bodies device vs serial mismatches: ', bad, '  (', ch%n, ' ghosts, ', &
         count(ch%shared), ' shared, ', count(ch%overlap), ' overlapping)'
   ok = ok .and. bad == 0
   call ib_closure_reset(cr)
   call cv(1)%exit_device ; call cv(2)%exit_device
   call cur%enter_device
   endsubroutine closure_bodies

   subroutine load_samples_bodies(cur, lo, hi)
   !< load_samples_2d_bodies on the device (copied back, and resident then update_host) vs the host (#109 WP3 step 02):
   !< the two posed curves of `closure_bodies` on its lines, order 2, probes h, 3h (the 2 s budget: `loads` has order 3);
   !< every field by bits. The curve is unmapped for the call and mapped again after (the copies are mapped themselves).
   type(curve_object), intent(inout) :: cur          !< Curve (on device).
   real(R8P),          intent(in)    :: lo(2), hi(2) !< Grid box.
   type(curve_object)        :: cv(2)      !< The two bodies.
   type(rigid_pose_2d_t)     :: pp(2)      !< Poses.
   type(load_samples_t)      :: sh, sd, sr !< Host, device, resident samples.
   real(R8P),    allocatable :: x(:), y(:) !< Lines.
   real(R8P)                 :: h, shx     !< Spacing, shift.
   integer(I4P)              :: i, bad, nb !< Work, points per axis.

   nb = max(16_I4P, n / 2_I4P)
   shx = 0.55_R8P * (hi(1) - lo(1))
   h = max(hi(1) - lo(1) + shx, hi(2) - lo(2)) / real(nb, R8P)
   allocate(x(nb), y(nb))
   do i = 1, nb
      x(i) = lo(1) + (hi(1) - lo(1) + shx) * (i - 0.5_R8P) / nb ; y(i) = lo(2) + (hi(2) - lo(2)) * (i - 0.5_R8P) / nb
   enddo
   pp(1) = pose_2d(0.05_R8P, [0.01_R8P, -0.01_R8P]) ; pp(2) = pose_2d(-0.1_R8P, [shx, 0.02_R8P])
   call cur%exit_device
   cv(1) = cur ; cv(2) = cur
   call cv(1)%enter_device ; call cv(2)%enter_device
   call load_samples_2d_bodies(cv, x, y, sh, poses=pp, order=2_I4P, lengths=[h, 3 * h])
   call load_samples_2d_bodies(cv, x, y, sd, poses=pp, order=2_I4P, lengths=[h, 3 * h], device=.true.)
   call load_samples_2d_bodies(cv, x, y, sr, poses=pp, order=2_I4P, lengths=[h, 3 * h], resident=.true.)
   call sr%update_host
   if (allocated(sh%points) .and. allocated(sd%points) .and. allocated(sr%points)) then ! a refused call resets the set
      bad = load_samples_mismatches(sh, sd) + load_samples_mismatches(sh, sr)
   else
      bad = 1
   endif
   if (sh%n == 0 .or. .not. sr%on_device .or. .not. sh%with_bodies) bad = bad + 1
   print '(A,I0,A,I0,A,I0,A)', '   load samples bodies device vs serial mismatches: ', bad, '  (', sh%n, ' samples, ', &
         count(.not. sh%visible), ' probes not visible)'
   ok = ok .and. bad == 0
   call load_samples_reset(sr)
   call cv(1)%exit_device ; call cv(2)%exit_device
   call cur%enter_device
   endsubroutine load_samples_bodies

   subroutine closure(cur, lo, hi)
   !< fd_closure_2d on the device (copied back, and resident then update_host) vs the host (WP1 step 04): cell-centre lines
   !< of n points per axis over the grid box, reach 3, three probes, unposed and posed with velocities and ILW crossings;
   !< every field of the table by bits (`ib_closure_mismatches`). The curvature is built and mapped (`curvature` ran).
   type(curve_object), intent(inout) :: cur          !< Curve (on device).
   real(R8P),          intent(in)    :: lo(2), hi(2) !< Grid box.
   type(rigid_pose_2d_t)     :: pose     !< Pose.
   type(ib_closure_t)        :: ch, cd, cr !< Host, device, resident tables.
   real(R8P),    allocatable :: x(:), y(:) !< Lines.
   real(R8P)                 :: h        !< Spacing.
   integer(I4P)              :: i, k, bad, ng !< Work.

   h = maxval(hi - lo) / real(max(n, 1), R8P)
   allocate(x(n), y(n))
   do i = 1, n
      x(i) = lo(1) + (hi(1) - lo(1)) * (i - 0.5_R8P) / n ; y(i) = lo(2) + (hi(2) - lo(2)) * (i - 0.5_R8P) / n
   enddo
   pose = pose_2d(0.3_R8P, [0.02_R8P, -0.01_R8P])
   bad = 0 ; ng = 0
   do k = 1, 2
      if (k == 1) then
         call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
         call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], ilw=.true., device=.true.)
         call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true., resident=.true.)
      else
         call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], pose=pose, &
                            linear_velocity=[0.1_R8P, 0.2_R8P], angular_velocity=1.5_R8P, ilw=.true.)
         call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], pose=pose, &
                            linear_velocity=[0.1_R8P, 0.2_R8P], angular_velocity=1.5_R8P, ilw=.true., device=.true.)
         call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], pose=pose, &
                            linear_velocity=[0.1_R8P, 0.2_R8P], angular_velocity=1.5_R8P, ilw=.true., resident=.true.)
      endif
      call cr%update_host
      bad = bad + ib_closure_mismatches(ch, cd) + ib_closure_mismatches(ch, cr)
      if (ch%n == 0 .or. .not. cr%on_device) bad = bad + 1
      ng = ng + ch%n
      call ib_closure_reset(cr)
   enddo
   print '(A,I0,A,I0,A)', '   closure device vs serial mismatches: ', bad, '  (', ng, ' ghosts)'
   ok = ok .and. bad == 0
   endsubroutine closure

   subroutine loads(cur, lo, hi)
   !< load_samples_2d on the device (copied back, and resident then update_host) vs the host (#109 WP2 step 01): order 3,
   !< three probes h, 2h, -h, the cell-centre lines of `closure`, unposed and posed; every field by bits. Then
   !< integrate_loads (step 02) of a pressure and a shear at the samples, about the box centre, per patch and per body:
   !< the device path on host samples (copied in), on the resident samples before update_host (read on the device), and
   !< with p and tau mapped by the caller, against the host path; every output by bits (`loads device vs serial`).
   type(curve_object), intent(inout) :: cur          !< Curve (on device).
   real(R8P),          intent(in)    :: lo(2), hi(2) !< Grid box.
   type(rigid_pose_2d_t)     :: pose       !< Pose.
   type(load_samples_t)      :: sh, sd, sr !< Host, device, resident samples.
   real(R8P),    allocatable :: x(:), y(:) !< Lines.
   real(R8P),    allocatable :: p(:), t(:,:), hpf(:,:), hpm(:), hbf(:,:), hbm(:), dpf(:,:), dpm(:), dbf(:,:), dbm(:) !< Loads.
   real(R8P)                 :: h, fh(2), mh, ah, fd(2), md, ad, ab(2) !< Spacing, loads.
   integer(I4P)              :: i, k, bad, ns, badl, j !< Work.

   h = maxval(hi - lo) / real(max(n, 1), R8P)
   allocate(x(n), y(n))
   do i = 1, n
      x(i) = lo(1) + (hi(1) - lo(1)) * (i - 0.5_R8P) / n ; y(i) = lo(2) + (hi(2) - lo(2)) * (i - 0.5_R8P) / n
   enddo
   pose = pose_2d(0.3_R8P, [0.02_R8P, -0.01_R8P])
   bad = 0 ; ns = 0 ; badl = 0 ; ab = 0.5_R8P * (lo + hi)
   do k = 1, 2
      if (k == 1) then
         call load_samples_2d(cur, x, y, sh, order=3_I4P, lengths=[h, 2 * h, -h])
         call load_samples_2d(cur, x, y, sd, order=3_I4P, lengths=[h, 2 * h, -h], device=.true.)
         call load_samples_2d(cur, x, y, sr, order=3_I4P, lengths=[h, 2 * h, -h], resident=.true.)
      else
         call load_samples_2d(cur, x, y, sh, order=3_I4P, lengths=[h, 2 * h, -h], pose=pose)
         call load_samples_2d(cur, x, y, sd, order=3_I4P, lengths=[h, 2 * h, -h], pose=pose, device=.true.)
         call load_samples_2d(cur, x, y, sr, order=3_I4P, lengths=[h, 2 * h, -h], pose=pose, resident=.true.)
      endif
      if (allocated(p)) deallocate(p, t)
      allocate(p(sh%n), t(2, sh%n))
      do i = 1, sh%n
         p(i) = 1._R8P - sh%points(2, i) + 0.1_R8P * sin(7 * sh%points(1, i))
         t(1, i) = 0.05_R8P * cos(5 * sh%points(2, i)) ; t(2, i) = 0.02_R8P * sh%points(1, i)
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
         badl = badl + count(bits_r([fd, md, ad]) /= bits_r([fh, mh, ah]))
         badl = badl + count_bits(reshape(dpf, [size(dpf)]), reshape(hpf, [size(hpf)])) + count_bits(dpm, hpm)
         badl = badl + count_bits(reshape(dbf, [size(dbf)]), reshape(hbf, [size(hbf)])) + count_bits(dbm, hbm)
      enddo
      call sr%update_host
      bad = bad + load_samples_mismatches(sh, sd) + load_samples_mismatches(sh, sr)
      if (sh%n == 0 .or. .not. sr%on_device) bad = bad + 1
      ns = ns + sh%n
      call load_samples_reset(sr)
   enddo
   print '(A,I0,A,I0,A)', '   load samples device vs serial mismatches: ', bad, '  (', ns, ' samples)'
   print '(A,I0,A,I0,A)', '   loads device vs serial mismatches: ', badl, '  (', ns, ' samples, 3 device paths)'
   ok = ok .and. bad == 0 .and. badl == 0
   endsubroutine loads

   subroutine field_transfer(cur, lo, hi)
   !< The field transfer (#109 WP2 step 04) on the device against the host, by bits: a two-component vertex field and a
   !< segment field at the feet and ILW crossings of the posed closure table (the host table copied in; the resident table
   !< with the field mapped by the caller), at the order-3 load samples (host and resident), `samples_to_vertices` of a
   !< field at the samples (host samples; resident samples with the values and the field mapped by the caller).
   type(curve_object), intent(inout) :: cur          !< Curve (on device).
   real(R8P),          intent(in)    :: lo(2), hi(2) !< Grid box.
   type(rigid_pose_2d_t)     :: pose     !< Pose.
   type(ib_closure_t)        :: ch, cr   !< Host, resident tables.
   type(load_samples_t)      :: sh, sr   !< Host, resident samples.
   real(R8P),    allocatable :: x(:), y(:), vf(:,:), sf(:,:), hv(:,:), dv(:,:), hi4(:,:,:), di4(:,:,:), sv(:,:), &
                                fh(:,:), fd(:,:) !< Lines, fields, values.
   real(R8P)                 :: q(2)     !< A vertex.
   integer(I4P)              :: i, nv, bad, np !< Work.

   allocate(x(n), y(n))
   do i = 1, n
      x(i) = lo(1) + (hi(1) - lo(1)) * (i - 0.5_R8P) / n ; y(i) = lo(2) + (hi(2) - lo(2)) * (i - 0.5_R8P) / n
   enddo
   pose = pose_2d(0.3_R8P, [0.02_R8P, -0.01_R8P])
   nv = cur%get_vertices_number()
   allocate(vf(2, nv), sf(2, nv))
   do i = 1, nv
      q = cur%get_vertex(i) ; vf(1, i) = sin(3 * q(1)) + q(2) ; vf(2, i) = q(1) * q(2) ; sf(:, i) = [real(i, R8P), -0.5_R8P * i]
   enddo
   bad = 0
   call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], ch, pose=pose, ilw=.true.)
   call fd_closure_2d(cur, x, y, [3_I4P, 3_I4P], cr, pose=pose, ilw=.true., resident=.true.)
   allocate(hv(2, ch%n), dv(2, ch%n), hi4(2, 4, ch%n), di4(2, 4, ch%n))
   call transfer_to_closure(cur, ch, hv, vertex_field=vf, ilw_values=hi4, pose=pose)
   call transfer_to_closure(cur, ch, dv, vertex_field=vf, ilw_values=di4, pose=pose, device=.true.)
   bad = bad + count_bits(reshape(hv, [size(hv)]), reshape(dv, [size(dv)])) + &
         count_bits(reshape(hi4, [size(hi4)]), reshape(di4, [size(di4)]))
   !$acc enter data copyin(vf)
   call transfer_to_closure(cur, cr, dv, vertex_field=vf, ilw_values=di4, pose=pose, device=.true.)
   !$acc exit data delete(vf)
   bad = bad + count_bits(reshape(hv, [size(hv)]), reshape(dv, [size(dv)])) + &
         count_bits(reshape(hi4, [size(hi4)]), reshape(di4, [size(di4)]))
   call transfer_to_closure(cur, ch, hv, segment_field=sf, ilw_values=hi4, pose=pose)
   call transfer_to_closure(cur, cr, dv, segment_field=sf, ilw_values=di4, pose=pose, device=.true.)
   bad = bad + count_bits(reshape(hv, [size(hv)]), reshape(dv, [size(dv)])) + &
         count_bits(reshape(hi4, [size(hi4)]), reshape(di4, [size(di4)]))
   if (ch%n == 0 .or. .not. cr%on_device) bad = bad + 1
   np = 5 * ch%n
   call ib_closure_reset(cr)
   call load_samples_2d(cur, samples=sh, order=3_I4P)
   call load_samples_2d(cur, samples=sr, order=3_I4P, resident=.true.)
   deallocate(hv, dv) ; allocate(hv(2, sh%n), dv(2, sh%n), sv(2, sh%n), fh(2, nv), fd(2, nv))
   call transfer_to_samples(cur, sh, hv, vertex_field=vf)
   call transfer_to_samples(cur, sh, dv, vertex_field=vf, device=.true.)
   bad = bad + count_bits(reshape(hv, [size(hv)]), reshape(dv, [size(dv)]))
   call transfer_to_samples(cur, sr, dv, vertex_field=vf, device=.true.)
   bad = bad + count_bits(reshape(hv, [size(hv)]), reshape(dv, [size(dv)]))
   do i = 1, sh%n
      sv(1, i) = cos(2 * sh%points(1, i)) * sh%points(2, i) ; sv(2, i) = sh%points(2, i) ** 2
   enddo
   call samples_to_vertices(cur, sh, sv, fh)
   call samples_to_vertices(cur, sh, sv, fd, device=.true.)
   bad = bad + count_bits(reshape(fh, [size(fh)]), reshape(fd, [size(fd)]))
   fd = 0._R8P
   !$acc enter data copyin(sv) create(fd)
   call samples_to_vertices(cur, sr, sv, fd, device=.true.)
   !$acc update host(fd)
   !$acc exit data delete(sv, fd)
   bad = bad + count_bits(reshape(fh, [size(fh)]), reshape(fd, [size(fd)]))
   if (sh%n == 0 .or. .not. sr%on_device) bad = bad + 1
   np = np + 2 * sh%n
   call load_samples_reset(sr)
   print '(A,I0,A,I0,A)', '   field transfer device vs serial mismatches: ', bad, '  (', np, ' points)'
   ok = ok .and. bad == 0
   endsubroutine field_transfer

   pure function bits_r(a) result(b)
   !< The bit patterns of reals.
   real(R8P), intent(in) :: a(:)       !< Reals.
   integer(I8P)          :: b(size(a)) !< Bits.

   b = transfer(a, 0_I8P, size(a))
   endfunction bits_r

   integer(I4P) function count_bits(a, b) result(c)
   !< Differing entries by bits (sizes differ: the larger size).
   real(R8P), intent(in) :: a(:), b(:) !< Reals.

   if (size(a) /= size(b)) then
      c = max(size(a), size(b))
   else
      c = count(bits_r(a) /= bits_r(b))
   endif
   endfunction count_bits

   subroutine rich(cur, p, algo, nm)
   !< query_many_device vs query_many (issue #37): distance, closest point, normal, ids.
   type(curve_object), intent(inout) :: cur     !< Curve (on device).
   real(R8P),          intent(in)    :: p(:,:)  !< Points [2, n].
   integer(I4P),       intent(in)    :: algo    !< Sign algorithm.
   character(*),       intent(in)    :: nm      !< Sign name.
   real(R8P),    allocatable :: d1(:), d2(:), c1(:,:), c2(:,:), n1(:,:), n2(:,:) !< Outputs.
   integer(I4P), allocatable :: s1(:), s2(:), x1(:), x2(:), b1(:), b2(:) !< Outputs.
   real(R8P)                 :: err   !< Max error.
   integer(I4P)              :: nq, ids !< Work.

   nq = size(p, 2)
   allocate(d1(nq), d2(nq), c1(2, nq), c2(2, nq), n1(2, nq), n2(2, nq), s1(nq), s2(nq), x1(nq), x2(nq), b1(nq), b2(nq))
   call cur%query_many(points=p, distances=d1, closest_points=c1, segments=s1, vertices=x1, normals=n1, bodies=b1, &
                       sign_algorithm=algo)
   call cur%query_many_device(points=p, distances=d2, closest_points=c2, segments=s2, vertices=x2, normals=n2, bodies=b2, &
                              sign_algorithm=algo)
   err = max(maxval(abs(d1 - d2)), maxval(abs(c1 - c2)), maxval(abs(n1 - n2)))
   ids = count(s1 /= s2 .or. x1 /= x2 .or. b1 /= b2)
   print '(A,A,A,ES10.3,A,I0)', '   ', nm, 'rich device vs serial max err: ', err, '  id mismatches ', ids
   ok = ok .and. err == 0._R8P .and. ids == 0
   ! patches (issue #66): a third of the segments in a second patch, the device's patches against the CPU's
   if (cur%get_patches_number() == 1_I4P) call cur%set_patch([(ids, ids = 1, cur%get_vertices_number(), 3)], 'third')
   call cur%query_many(points=p, distances=d1, segments=s1, patches=x1, sign_algorithm=algo)
   call cur%query_many_device(points=p, distances=d2, patches=x2, sign_algorithm=algo)
   ids = count(x1 /= x2)
   print '(A,A,A,I0)', '   ', nm, 'patch device vs serial mismatches: ', ids
   ok = ok .and. ids == 0
   endsubroutine rich

   subroutine sign_bench
   !< Device vs serial signed distances near the sections of the issue #39 benchmark bodies.
   type(body_t), allocatable :: bb(:) !< Bodies.
   integer                   :: nbad  !< Mismatches.

   call bench_bodies(bb)
   nbad = device_sign_mismatches_2d(bb)
   print '(A,I0)', 'sign bench device vs serial mismatches: ', nbad
   ok = ok .and. nbad == 0
   nbad = device_line_mismatches_2d(bb)
   print '(A,I0)', 'line crossings device vs serial mismatches: ', nbad
   ok = ok .and. nbad == 0
   endsubroutine sign_bench

   subroutine posed(cur, p, algo, nm)
   !< query_many_device vs query_many with an in-plane pose (issue #41), the grid points moved by it.
   type(curve_object), intent(inout) :: cur    !< Curve (on device).
   real(R8P),          intent(in)    :: p(:,:) !< Points [2, n].
   integer(I4P),       intent(in)    :: algo   !< Sign algorithm.
   character(*),       intent(in)    :: nm     !< Sign name.
   type(rigid_pose_2d_t)     :: pose !< Pose.
   real(R8P),    allocatable :: q(:,:), d1(:), d2(:), c1(:,:), c2(:,:) !< Work.
   integer(I4P)              :: nq, m, bad !< Work.

   pose = pose_2d(0.9_R8P, [5._R8P, -2._R8P])
   nq = size(p, 2)
   allocate(q(2, nq), d1(nq), d2(nq), c1(2, nq), c2(2, nq))
   do m = 1, nq
      q(:, m) = to_world(pose, p(:, m))
   enddo
   call cur%query_many(points=q, distances=d1, closest_points=c1, sign_algorithm=algo, pose=pose)
   call cur%query_many_device(points=q, distances=d2, closest_points=c2, sign_algorithm=algo, pose=pose)
   bad = count(d1 /= d2) + count(c1 /= c2)
   print '(A,A,A,I0)', '   ', nm, 'posed device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   endsubroutine posed

   subroutine deviation_case(cur)
   !< curve%deviation with device=.true. vs the CPU path (issue #60): the curve rotated by 2 degrees about the origin
   !< against the curve (entered), certified at 1e-4, lower, upper, status and per_vertex compared bit for bit.
   type(curve_object), intent(inout) :: cur        !< Curve B (entered here).
   type(curve_object)                :: moved      !< The rotated copy.
   real(R8P), allocatable            :: uu(:), vv(:), pv1(:), pv2(:) !< Coordinates, per-vertex distances.
   real(R8P)                         :: l1, u1, l2, u2, w(2), cs, sn !< Bounds, work.
   integer(I4P)                      :: s1, s2, i, nl, first, last, bad !< Statuses, counters.
   integer(I4P), allocatable         :: sizes(:)   !< Loop sizes.

   cs = cos(2._R8P * PI / 180._R8P) ; sn = sin(2._R8P * PI / 180._R8P)
   nl = cur%get_loops_number()
   allocate(uu(cur%get_vertices_number()), vv(cur%get_vertices_number()), sizes(nl))
   do i = 1, nl
      call cur%get_loop_range(i, first, last)
      sizes(i) = last - first + 1
   enddo
   do i = 1, cur%get_vertices_number()
      w = cur%get_vertex(i)
      uu(i) = cs * w(1) - sn * w(2) ; vv(i) = sn * w(1) + cs * w(2)
   enddo
   call moved%adopt_loops(u=uu, v=vv, loop_sizes=sizes)
   call moved%deviation(cur, lower=l1, upper=u1, per_vertex=pv1, tolerance=1.e-4_R8P, status=s1)
   call cur%enter_device
   call moved%deviation(cur, lower=l2, upper=u2, per_vertex=pv2, tolerance=1.e-4_R8P, device=.true., status=s2)
   call cur%exit_device
   bad = merge(0, 1, l1 == l2) + merge(0, 1, u1 == u2) + merge(0, 1, s1 == s2) + count(pv1 /= pv2)
   print '(A,2ES12.4,A,I0)', 'deviation of a 2-degree rotated copy: ', l1, u1, ', status ', s1
   print '(A,I0)', 'deviation device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   endsubroutine deviation_case

   subroutine feature_case(cur)
   !< Corner distances (issue #61): query_many_device vs query_many on a 64^2 grid over the curve, at 10 degrees.
   type(curve_object), intent(inout) :: cur  !< Curve (entered here).
   real(R8P), allocatable            :: p(:,:), d(:), f1(:), f2(:) !< Points, outputs.
   real(R8P)                         :: lo(2), hi(2) !< Box.
   integer(I4P)                      :: i, j, m, bad !< Counters.

   lo = cur%get_bmin() - 0.1_R8P ; hi = cur%get_bmax() + 0.1_R8P
   allocate(p(2, 64 * 64), d(64 * 64), f1(64 * 64), f2(64 * 64))
   m = 0
   do j = 1, 64 ; do i = 1, 64
      m = m + 1 ; p(:, m) = lo + (hi - lo) * [(i - 0.5_R8P) / 64, (j - 0.5_R8P) / 64]
   enddo ; enddo
   call cur%query_many(points=p, distances=d, feature_distances=f1, feature_angle=10._R8P)
   call cur%enter_device
   call cur%query_many_device(points=p, distances=d, feature_distances=f2, feature_angle=10._R8P)
   call cur%exit_device
   bad = count(f1 /= f2)
   print '(A,I0)', 'feature device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   endsubroutine feature_case

   subroutine thin_case(cur)
   !< Thin cells (issue #62): box_thin_many_device vs box_thin_many on the 64^2 cells of a block over the curve, the local
   !< sizes from the medial thickness and gap, factor 25 (the hole and the ring are 0.6 and 0.7 across, the cells 0.034).
   type(curve_object), intent(inout) :: cur  !< Curve (entered here).
   real(R8P), allocatable            :: lo(:,:), hi(:,:), th(:), gp(:) !< Cells, local sizes.
   logical,   allocatable            :: t1(:), t2(:) !< Touched.
   real(R8P)                         :: b0(2), b1(2) !< Box.
   integer(I4P)                      :: i, j, m, bad !< Counters.

   b0 = cur%get_bmin() - 0.1_R8P ; b1 = cur%get_bmax() + 0.1_R8P
   allocate(lo(2, 64 * 64), hi(2, 64 * 64), t1(64 * 64), t2(64 * 64))
   m = 0
   do j = 1, 64 ; do i = 1, 64
      m = m + 1 ; lo(:, m) = b0 + (b1 - b0) * [i - 1, j - 1] / 64._R8P ; hi(:, m) = b0 + (b1 - b0) * [i, j] / 64._R8P
   enddo ; enddo
   call cur%thickness(thickness=th, gap=gp, method=THICKNESS_MEDIAL)
   call cur%build_thin(thickness=th, gap=gp)
   call cur%box_thin_many(lo, hi, 25._R8P, t1)
   call cur%enter_device
   call cur%box_thin_many_device(lo, hi, 25._R8P, t2)
   call cur%exit_device
   bad = count(t1 .neqv. t2)
   print '(A,I0,A,I0)', 'thin cells touched: ', count(t1), ' of ', 64 * 64
   print '(A,I0)', 'thin device vs serial mismatches: ', bad
   ok = ok .and. bad == 0 .and. count(t1) > 0
   endsubroutine thin_case

   subroutine block_case
   !< Point location in a curvilinear block on the device against the CPU (issue #71): a 2-D O-grid of 129 x 33
   !< vertices around the unit cylinder, 20000 points in its box; cells, xi (bit for bit) and statuses.
   type(curvilinear_block_2d_t) :: blk(1)                 !< Block.
   real(R8P),    allocatable    :: bu(:,:), bv(:,:), pu(:), pv(:), x1(:,:), x2(:,:) !< Vertices, points, xi.
   integer(I4P), allocatable    :: c1(:,:), c2(:,:), s1(:), s2(:) !< Results.
   integer(I4P)                 :: i, j, n, bad          !< Counters.
   real(R8P)                    :: r, rr(2)              !< Work.

   allocate(bu(129, 33), bv(129, 33))
   do j = 1, 33
      r = 1._R8P + 2._R8P * ((j - 1._R8P) / 32) ** 1.4_R8P
      do i = 1, 129
         bu(i, j) = r * cos(2 * PI * (i - 1) / 128) ; bv(i, j) = r * sin(2 * PI * (i - 1) / 128)
      enddo
   enddo
   bu(129,:) = bu(1,:) ; bv(129,:) = bv(1,:)
   call blk(1)%initialize(bu, bv) ; call detect_topology_2d(blk) ; call blk(1)%build_search
   allocate(pu(20000), pv(20000))
   do n = 1, 20000
      call random_number(rr) ; pu(n) = 6.2_R8P * rr(1) - 3.1_R8P ; pv(n) = 6.2_R8P * rr(2) - 3.1_R8P
   enddo
   call blk(1)%locate_many(pu, pv, c1, x1, s1)
   call blk(1)%locate_many_device(pu, pv, c2, x2, s2)
   bad = count(any(c1 /= c2, dim=1) .or. any(x1 /= x2, dim=1) .or. s1 /= s2)
   print '(A,I0,A,I0)', 'block location: points inside ', count(s1 == 1), ' of ', size(s1)
   print '(A,I0)', 'block location device vs serial mismatches: ', bad
   ok = ok .and. bad == 0 .and. count(s1 == 1) > 10000
   call hole_case(blk(1))
   endsubroutine block_case

   subroutine hole_case(og)
   !< Hole flags on the device against the CPU (issue #72): the wall of the O-grid cuts a 129^2 background block.
   type(curvilinear_block_2d_t), intent(in) :: og        !< O-grid.
   type(curvilinear_block_2d_t)             :: blk(2)    !< O-grid with its wall, background.
   type(curve_object)                       :: cut       !< Cutter.
   type(topo_record_t)                      :: rec       !< Wall record.
   type(block_logical_t), allocatable       :: h1(:), h2(:) !< Flags.
   type(donor_set_t),     allocatable       :: d1(:), d2(:) !< Donor candidates.
   real(R8P)                                :: bu(129, 129), bv(129, 129) !< Background.
   integer(I4P)                             :: i, j, bad !< Counters.

   blk(1) = og
   rec%kind = TOPO_BOUNDARY ; rec%face = 3 ; rec%lo = [1, 1, 1] ; rec%hi = [og%ni, 1, 1] ; rec%name = 'wall'
   call blk(1)%add_record(rec)
   do j = 1, 129
      do i = 1, 129
         bu(i, j) = -3.1_R8P + 6.2_R8P * (i - 1) / 128 ; bv(i, j) = -3.1_R8P + 6.2_R8P * (j - 1) / 128
      enddo
   enddo
   call blk(2)%initialize(bu, bv)
   call wall_cutter_2d(blk(1:1), cut)
   call hole_flags_2d(blk, cut, h1)
   call hole_flags_2d(blk, cut, h2, device=.true.)
   bad = count(h1(2)%v .neqv. h2(2)%v) + count(h1(1)%v .neqv. h2(1)%v)
   print '(A,I0,A,I0)', 'hole flags: holes ', count(h1(2)%v), ' of ', size(h1(2)%v)
   print '(A,I0)', 'hole flags device vs serial mismatches: ', bad
   ok = ok .and. bad == 0 .and. count(h1(2)%v) > 1000
   call blk(1)%build_search ; call blk(2)%build_search
   call donor_candidates_2d(blk, d1)
   call blk(1)%enter_device ; call blk(2)%enter_device
   call donor_candidates_2d(blk, d2, device=.true.)
   call blk(1)%exit_device ; call blk(2)%exit_device
   bad = 0
   do i = 1, 2
      if (any(d1(i)%start /= d2(i)%start)) then
         bad = bad + 1 ; cycle
      endif
      bad = bad + count(any(d1(i)%cell /= d2(i)%cell, dim=1) .or. any(d1(i)%xi /= d2(i)%xi, dim=1) .or. &
                        d1(i)%block /= d2(i)%block .or. d1(i)%status /= d2(i)%status)
   enddo
   print '(A,I0)', 'donor candidates: ', size(d1(1)%block) + size(d1(2)%block)
   print '(A,I0)', 'donor candidates device vs serial mismatches: ', bad
   ok = ok .and. bad == 0 .and. size(d1(2)%block) > 1000
   endsubroutine hole_case

   subroutine box(cur, p, h, algo, nm)
   !< box_classify_many_device vs box_classify_many (issue #38): a box of half-size h around every
   !< grid point, near radius |h|.
   type(curve_object), intent(inout) :: cur    !< Curve (on device).
   real(R8P),          intent(in)    :: p(:,:) !< Points [2, n].
   real(R8P),          intent(in)    :: h(2)   !< Half-sizes.
   integer(I4P),       intent(in)    :: algo   !< Sign algorithm.
   character(*),       intent(in)    :: nm     !< Sign name.
   real(R8P),    allocatable :: lo(:,:), hi(:,:) !< Boxes.
   integer(I4P), allocatable :: c1(:), c2(:) !< Codes.
   logical,      allocatable :: i1(:), i2(:) !< Inside flags.
   integer(I4P)              :: nq, m, bad !< Work.

   nq = size(p, 2)
   allocate(lo(2, nq), hi(2, nq), c1(nq), c2(nq), i1(nq), i2(nq))
   do m = 1, nq
      lo(:, m) = p(:, m) - h ; hi(:, m) = p(:, m) + h
   enddo
   call cur%box_classify_many(lo=lo, hi=hi, codes=c1, radius=norm2(h), sign_algorithm=algo, inside=i1)
   call cur%box_classify_many_device(lo=lo, hi=hi, codes=c2, radius=norm2(h), sign_algorithm=algo, inside=i2)
   bad = count(c1 /= c2 .or. (i1 .neqv. i2))
   print '(A,A,A,I0)', '   ', nm, 'box device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   endsubroutine box

   subroutine cut_cells_case
   !< The 2-D cut cells on the device (issue #100 step 2): `cut_cells_device` against `cut_cells`, every output element
   !< bitwise, with the fluid edge intervals and without (`cut_cells_twin_mismatches`), on the mid-height sections of
   !< the benchmark bodies (n^2, n the bench size) and on four curves (n^2; with n >= 256 also (4n)^2, at most 1024^2, and
   !< a timing table: best of 5 calls, transfers included, intervals on). The regression run (n = 64) stays within its
   !< budget; the device validation runs `fossil_test_curve_bench 256`. `cut cells 2-D device vs serial mismatches` = 0.
   type(body_t), allocatable :: bb(:)                  !< Bodies.
   type(surface_stl_object)  :: s                      !< Surface.
   type(curve_object)        :: cc(4)                  !< Ellipse, NACA 0012, disc with a hole, 50 circles.
   type(cut_cells_2d_t)      :: cut_h, cut_d, cut_r    !< Cut cells (host, device, resident: each call refills its own).
   character(16)             :: cname(4)               !< Curve names.
   real(R8P),    allocatable :: uu(:), vv(:), x(:), y(:) !< Work.
   real(R8P)                 :: lo(2), hi(2), zmin, zmax, th, t(3, 5) !< Work.
   integer(I4P)              :: bad, st, sts, i, k, m, g, nn, r, ngrid(3), nl(50) !< Work.
   integer(I8P)              :: c0, c1, rate       !< Clock.

   ngrid = [n, min(4_I4P * n, 1024_I4P), 0_I4P]
   bad = 0_I4P ; sts = 0_I4P
   call bench_bodies(bb)
   do i = 1, size(bb)
      call to_surface(bb(i)%soup, s)
      zmin = minval(bb(i)%soup%v(3, :, :)) ; zmax = maxval(bb(i)%soup%v(3, :, :))
      call slice_surface(surface=s, normal_axis=3_I4P, level=0.5_R8P * (zmin + zmax), curve=cc(1))
      if (cc(1)%get_vertices_number() == 0) cycle
      lo = cc(1)%get_bmin() ; hi = cc(1)%get_bmax()
      call grid_edges(lo, hi, ngrid(1), x, y)
      bad = bad + cut_cells_twin_mismatches(cc(1), x, y, st) ; sts = sts + st
   enddo
   cname = [character(16) :: 'ellipse', 'NACA 0012', 'disc with a hole', '50 circles']
   allocate(uu(1024), vv(1024))
   do k = 1, 1024
      th = 2._R8P * PI * (k - 1) / 1024
      uu(k) = 0.5_R8P + 0.4_R8P * cos(th) ; vv(k) = 0.5_R8P + 0.25_R8P * sin(th)
   enddo
   call cc(1)%adopt_loops(u=uu, v=vv, loop_sizes=[1024_I4P])
   deallocate(uu, vv) ; allocate(uu(1022), vv(1022))
   call naca0012(511_I4P, uu, vv)
   uu = 0.15_R8P + 0.7_R8P * uu ; vv = 0.5_R8P + 0.7_R8P * vv
   call cc(2)%adopt_loops(u=uu, v=vv, loop_sizes=[1022_I4P])
   deallocate(uu, vv) ; allocate(uu(1100), vv(1100))
   do k = 1, 1000
      uu(k) = 0.5_R8P + 0.4_R8P * cos(2._R8P * PI * (k - 1) / 1000) ; vv(k) = 0.5_R8P + 0.4_R8P * sin(2._R8P * PI * (k - 1) / 1000)
   enddo
   do k = 1, 100
      uu(1000 + k) = 0.5_R8P + 0.12_R8P * cos(-2._R8P * PI * (k - 1) / 100)
      vv(1000 + k) = 0.5_R8P + 0.12_R8P * sin(-2._R8P * PI * (k - 1) / 100)
   enddo
   call cc(3)%adopt_loops(u=uu, v=vv, loop_sizes=[1000_I4P, 100_I4P])
   deallocate(uu, vv) ; allocate(uu(3200), vv(3200))
   do m = 1, 50
      do k = 1, 64
         uu(64 * (m - 1) + k) = 0.1_R8P + 0.8_R8P * mod(m - 1, 10) / 9._R8P + 0.03_R8P * cos(2._R8P * PI * (k - 1) / 64)
         vv(64 * (m - 1) + k) = 0.1_R8P + 0.8_R8P * ((m - 1) / 10) / 4._R8P + 0.03_R8P * sin(2._R8P * PI * (k - 1) / 64)
      enddo
   enddo
   nl = 64_I4P
   call cc(4)%adopt_loops(u=uu, v=vv, loop_sizes=nl)
   lo = [0.0031_R8P, 0.0031_R8P] ; hi = [0.9969_R8P, 0.9969_R8P]
   do i = 1, 4
      do g = 1, merge(2, 1, n >= 256_I4P)
         call grid_edges(lo, hi, ngrid(g), x, y)
         bad = bad + cut_cells_twin_mismatches(cc(i), x, y, st) ; sts = sts + st
      enddo
   enddo
   print '(A,I0)', 'cut cells 2-D device vs serial mismatches: ', bad
   ok = ok .and. bad == 0 .and. sts == 0
   call blocks_grids_case(s, cc)
   call links_2d_case(cc, cname, lo, hi, ngrid)
   if (n < 256_I4P) return
   print '(A)', 'cut cells 2-D timing (5 calls, intervals on, transfers included) [s]: curve, cells, host, device, '// &
                'device resident (best, median); speed-ups of the best'
   ! warm-up (issue #100 step 6a): after the host-heavy twin checks the first device calls copied back at ~3.6 GB/s
   ! instead of ~13.5 GB/s for about a second (RTX 4070, WSL), whatever the code path; ten untimed calls end that window
   call grid_edges(lo, hi, ngrid(2), x, y)
   do r = 1, 10
      call cc(1)%cut_cells_device(x=x, y=y, cut=cut_d, status=st)
   enddo
   call system_clock(count_rate=rate)
   do i = 1, 4
      if (i == 3) cycle
      do g = 1, 2
         call grid_edges(lo, hi, ngrid(g), x, y)
         do r = 1, 5
            call system_clock(c0) ; call cc(i)%cut_cells(x=x, y=y, cut=cut_h, status=st) ; call system_clock(c1)
            t(1, r) = real(c1 - c0, R8P) / rate
            call system_clock(c0) ; call cc(i)%cut_cells_device(x=x, y=y, cut=cut_d, status=st) ; call system_clock(c1)
            t(2, r) = real(c1 - c0, R8P) / rate
            call system_clock(c0) ; call cc(i)%cut_cells_device(x=x, y=y, cut=cut_r, status=st, resident=.true.)
            call system_clock(c1)
            t(3, r) = real(c1 - c0, R8P) / rate
         enddo
         call cut_r%exit_device
         nn = ngrid(g)
         print '(3X,A16,1X,I4,A,3(2X,ES9.2,1X,ES9.2),2(A,F6.2),A)', cname(i), nn, '^2', &
               (minval(t(k, :)), median5(t(k, :)), k = 1, 3), '  (', minval(t(1, :)) / minval(t(2, :)), 'x, ', &
               minval(t(1, :)) / minval(t(3, :)), 'x)'
      enddo
   enddo
   endsubroutine cut_cells_case

   subroutine bodies_2d_case
   !< The cut cells of several posed bodies (#109 WP3 step 03): `cut_cells_2d_bodies` of a posed NACA 0012 (510
   !< vertices) and a posed ellipse (512) on (n/2)^2 cells over their union's box, on the host against the cut of the curve
   !< of the copies moved by `curve%move` (every output bitwise), and with `device=.true.` against the host (the cut and
   !< the body labels bitwise), copied back and resident. `cut bodies device vs serial mismatches` = 0.
   type(curve_object)        :: cb(2), mg, w, a     !< Bodies, merged, moved copy, reference.
   type(rigid_pose_2d_t)     :: q(2)                !< Poses.
   type(cut_cells_2d_t)      :: ch, cu, cd          !< Reference, host, device cut.
   type(piece_bodies_t)      :: pb, pd              !< Host, device labels.
   integer(I4P), allocatable :: sb(:), ss(:), sz(:) !< Segment map, loop sizes.
   real(R8P),    allocatable :: uu(:), vv(:), x(:), y(:) !< Work.
   real(R8P)                 :: th, uv(2)           !< Work.
   integer(I4P)              :: bad, st, st2, k, r, i, f, e, nboth, ng !< Work.

   allocate(uu(510), vv(510))
   call naca0012(255_I4P, uu, vv)
   call cb(1)%adopt_loops(u=uu, v=vv, loop_sizes=[510_I4P])
   deallocate(uu, vv) ; allocate(uu(512), vv(512))
   do k = 1, 512
      th = 2._R8P * PI * (k - 1) / 512
      uu(k) = 0.4_R8P * cos(th) ; vv(k) = 0.25_R8P * sin(th)
   enddo
   call cb(2)%adopt_loops(u=uu, v=vv, loop_sizes=[512_I4P])
   q(1) = pose_2d(0.12_R8P, [-0.3_R8P, 0.05_R8P]) ; q(2) = pose_2d(-0.4_R8P, [1.25_R8P, -0.02_R8P])
   bad = 0_I4P
   call merge_posed_bodies(cb, q, mg, sb, ss, status=st)
   bad = bad + abs(st)
   ng = max(16_I4P, n / 2_I4P)
   call grid_edges(mg%get_bmin() - 0.05_R8P, mg%get_bmax() + 0.05_R8P, ng, x, y)
   ! the reference: the curve of the copies moved by `curve%move`
   allocate(sz(0)) ; deallocate(uu, vv) ; allocate(uu(0), vv(0))
   do k = 1, 2
      w = cb(k) ; call w%move(q(k))
      do i = 1, w%get_loops_number()
         call w%get_loop_range(i, f, e)
         sz = [sz, e - f + 1_I4P]
         do r = f, e
            uv = w%get_vertex(r) ; uu = [uu, uv(1)] ; vv = [vv, uv(2)]
         enddo
      enddo
   enddo
   call a%adopt_loops(u=uu, v=vv, loop_sizes=sz)
   call a%cut_cells(x, y, ch, status=st)
   call cut_cells_2d_bodies(cb, q, x, y, cu, status=st2)
   bad = bad + abs(st - st2) + cut_cells_2d_mismatches(ch, cu)
   call cut_cells_2d_bodies(cb, q, x, y, ch, status=st2, piece_bodies=pb)
   do r = 1, 2
      call cut_cells_2d_bodies(cb, q, x, y, cd, status=st2, piece_bodies=pd, device=.true., resident=r == 2)
      if (r == 2) then
         if (.not. cd%on_device) bad = bad + 1_I4P
         call cd%update_host
      endif
      bad = bad + abs(st - st2) + cut_cells_2d_mismatches(cu, cd) + piece_bodies_mismatches(pb, pd)
   enddo
   call cd%exit_device
   nboth = 0_I4P
   do k = 1, pb%np
      if (pb%start(k + 1) - pb%start(k) > 1_I4P) nboth = nboth + 1_I4P
   enddo
   print '(A,I0,A,I0,A,I0,A,I0)', 'cut bodies (NACA 0012 + ellipse, ', ng, '^2): pieces ', cu%np, ', wall segments ', pb%nw, &
         ', pieces of two bodies ', nboth
   print '(A,I0)', 'cut bodies device vs serial mismatches: ', bad
   ok = ok .and. bad == 0_I4P
   endsubroutine bodies_2d_case

   subroutine links_2d_case(cc, cname, lo, hi, ngrid)
   !< The 2-D piece links on the device (issue #100 step 5): `cut_links_2d_device` against `cut_links_2d`, every field
   !< bitwise (`cut_links_mismatches`), on a host cut (links copied back) and on a resident cut (links copied back and
   !< resident, then `update_host`): the four curves at n^2, with n >= 256 also at (4n)^2 (at most 1024^2). `cut links
   !< 2-D device vs serial mismatches` = 0. With n >= 256 a timing table (ellipse, NACA 0012, 50 circles; best / median
   !< of 5 after a warm-up): the CPU cut + links, the device cut + links (resident cut, links copied back, then the cut
   !< brought back by `update_host`), the device cut + links all resident, and the links alone (CPU, device resident).
   type(curve_object), intent(in) :: cc(4)       !< Ellipse, NACA 0012, disc with a hole, 50 circles.
   character(16),      intent(in) :: cname(4)    !< Their names.
   real(R8P),          intent(in) :: lo(2), hi(2) !< Box of the grids.
   integer(I4P),       intent(in) :: ngrid(:)    !< Grid sizes.
   type(cut_cells_2d_t)           :: ch, cr      !< Host cut, resident cut.
   type(cut_links_t)              :: lh, ld      !< Host, device links.
   real(R8P),    allocatable      :: x(:), y(:)  !< Cell edges.
   real(R8P)                      :: t(5, 5)     !< Times.
   integer(I4P)                   :: bad, st, sts, i, g, r, k !< Work.
   integer(I8P)                   :: c0, c1, rate !< Clock.

   bad = 0_I4P ; sts = 0_I4P
   do i = 1, 4
      do g = 1, merge(2, 1, n >= 256_I4P)
         call grid_edges(lo, hi, ngrid(g), x, y)
         call cc(i)%cut_cells(x=x, y=y, cut=ch, status=st) ; sts = sts + st
         call cut_links_2d(ch, lh)
         call cut_links_2d_device(ch, ld)
         bad = bad + cut_links_mismatches(lh, ld)
         call cc(i)%cut_cells_device(x=x, y=y, cut=cr, status=st, resident=.true.) ; sts = sts + st
         call cut_links_2d_device(cr, ld)
         bad = bad + cut_links_mismatches(lh, ld)
         call cut_links_2d_device(cr, ld, resident=.true.)
         if (.not. ld%on_device) bad = bad + 1_I4P
         call ld%update_host
         bad = bad + cut_links_mismatches(lh, ld)
         call ld%exit_device ; call cr%exit_device
      enddo
   enddo
   print '(A,I0)', 'cut links 2-D device vs serial mismatches: ', bad
   ok = ok .and. bad == 0 .and. sts == 0
   if (n < 256_I4P) return
   print '(A)', 'cut links 2-D timing (best / median of 5) [s]: curve, cells, CPU cut + links, device cut + links '// &
                'copied back, device cut + links resident, CPU links, device links (resident); speed-ups of the best'
   call grid_edges(lo, hi, ngrid(2), x, y) ! warm-up: see cut_cells_case
   do r = 1, 10
      call cc(1)%cut_cells_device(x=x, y=y, cut=cr, status=st, resident=.true.)
      call cut_links_2d_device(cr, ld)
   enddo
   call system_clock(count_rate=rate)
   do i = 1, 4
      if (i == 3) cycle
      do g = 1, 2
         call grid_edges(lo, hi, ngrid(g), x, y)
         do r = 1, 5
            call system_clock(c0)
            call cc(i)%cut_cells(x=x, y=y, cut=ch, status=st) ; call cut_links_2d(ch, lh)
            call system_clock(c1) ; t(1, r) = real(c1 - c0, R8P) / rate
            call system_clock(c0)
            call cc(i)%cut_cells_device(x=x, y=y, cut=cr, status=st, resident=.true.) ; call cut_links_2d_device(cr, ld)
            call cr%update_host
            call system_clock(c1) ; t(2, r) = real(c1 - c0, R8P) / rate
            call system_clock(c0)
            call cc(i)%cut_cells_device(x=x, y=y, cut=cr, status=st, resident=.true.)
            call cut_links_2d_device(cr, ld, resident=.true.)
            call system_clock(c1) ; t(3, r) = real(c1 - c0, R8P) / rate
            call system_clock(c0) ; call cut_links_2d(ch, lh) ; call system_clock(c1)
            t(4, r) = real(c1 - c0, R8P) / rate
            call system_clock(c0) ; call cut_links_2d_device(cr, ld, resident=.true.) ; call system_clock(c1)
            t(5, r) = real(c1 - c0, R8P) / rate
         enddo
         call ld%exit_device ; call cr%exit_device
         print '(3X,A16,1X,I4,A,5(2X,ES9.2,1X,ES9.2),3(A,F6.2),A)', cname(i), ngrid(g), '^2', &
               (minval(t(k, :)), median5(t(k, :)), k = 1, 5), '  (', minval(t(1, :)) / minval(t(2, :)), 'x, ', &
               minval(t(1, :)) / minval(t(3, :)), 'x; links ', minval(t(4, :)) / minval(t(5, :)), 'x)'
      enddo
   enddo
   endsubroutine links_2d_case

   subroutine blocks_grids_case(s, cc)
   !< The multi-block 2-D cut cells with a grid per block on the device (issue #100 step 4.1, `cut_cells_device_many` with
   !< x(:, b), y(:, b)) against `curve%cut_cells` on each block's grid, every output bitwise, copied back and resident
   !< (`cut_cells_many_grids_mismatches`): the four curves on n^2 grids shifted per block, and the translated planes of
   !< the swept geometry (`plane_average`: the sections of the surface s at 16 levels z_k - s d(3), two Gauss nodes s
   !< each, on the grids x - s d(1), y - s d(2)) as the 32 blocks of one call. `cut cells 2-D blocks grids device vs
   !< serial mismatches` = 0.
   type(surface_stl_object), intent(in) :: s       !< Surface (the last bench body).
   type(curve_object),       intent(in) :: cc(:)   !< Curves.
   real(R8P), parameter      :: G = 0.5_R8P / sqrt(3._R8P) !< Two-point Gauss offset.
   type(curve_object)        :: secs(32)           !< Sections.
   real(R8P),    allocatable :: x(:), y(:), gu(:,:), gv(:,:) !< Grids.
   real(R8P)                 :: lo(2), hi(2), h, d(3), zmin, zmax, sg, zk !< Work.
   integer(I4P)              :: bad, st, b, k, q   !< Work.

   lo = [0.0031_R8P, 0.0031_R8P] ; hi = [0.9969_R8P, 0.9969_R8P]
   call grid_edges(lo, hi, n, x, y)
   h = x(2) - x(1)
   allocate(gu(n + 1, size(cc)), gv(n + 1, size(cc)))
   do b = 1, size(cc)
      gu(:, b) = x - (b - 1) * 0.37_R8P * h ; gv(:, b) = y + (b - 1) * 0.21_R8P * h
   enddo
   bad = cut_cells_many_grids_mismatches(cc, gu, gv, st)
   call body_box(s, lo, hi, zmin, zmax)
   call grid_edges(lo, hi, n, x, y)
   d = [1.7_R8P, 0.6_R8P, -0.4_R8P] * (x(2) - x(1))
   deallocate(gu, gv) ; allocate(gu(n + 1, 32), gv(n + 1, 32))
   b = 0
   do k = 1, 16
      zk = zmin + (zmax - zmin) * (k - 0.5_R8P) / 16
      do q = -1, 1, 2
         b = b + 1 ; sg = 0.5_R8P + q * G
         call slice_surface(surface=s, normal_axis=3_I4P, level=zk - sg * d(3), curve=secs(b), on_plane_low=.true.)
         gu(:, b) = x - sg * d(1) ; gv(:, b) = y - sg * d(2)
      enddo
   enddo
   bad = bad + cut_cells_many_grids_mismatches(secs, gu, gv, b) ; st = st + b
   print '(A,I0)', 'cut cells 2-D blocks grids device vs serial mismatches: ', bad
   ok = ok .and. bad == 0 .and. st == 0
   endsubroutine blocks_grids_case

   subroutine body_box(s, lo, hi, zmin, zmax)
   !< The (x, y) box and the z range of the surface s.
   type(surface_stl_object), intent(in)  :: s            !< Surface.
   real(R8P),                intent(out) :: lo(2), hi(2), zmin, zmax !< Box.
   type(vector_R8P)                      :: b0, b1       !< Corners.

   b0 = s%get_bmin() ; b1 = s%get_bmax()
   lo = [b0%x, b0%y] ; hi = [b1%x, b1%y] ; zmin = b0%z ; zmax = b1%z
   endsubroutine body_box

   subroutine swept_case
   !< `swept_cells_2d_device` (issue #100 step 4: the end-pose cut cells on the device) against `swept_cells_2d`, every
   !< output bitwise (`swept_twin_mismatches`): with n >= 256 the 1024-gon ellipse of `chain_case` on n^2 cells,
   !< translated by (1.7, 0.6) cells (exact), rotated by 2 degrees about the block centre by the exact rotation (issue
   !< #104: the local integration, the map's per-item passes on the device; outflows compared too), by Gauss-Legendre
   !< (`exact=.false.`, nq = 4; also with `refine`, issue #104) and with the node poses given, and the NACA 0012 (1022
   !< vertices) rotated on (n/4)^2 cells (exact rotation); below (the regression run, within its budget) a 128-gon on
   !< (n/2)^2 cells and a 254-vertex NACA 0012 on 8^2. With n >= 256 a timing table: host and device calls, best of 3,
   !< translation, Gauss and exact rotation (2 degrees: 3.6 cells per step at the ellipse's tip on 256^2, 14 on
   !< 1024^2) at n^2 and (4n)^2 (at most 1024^2).
   type(curve_object)        :: ce, cn                  !< Ellipse, NACA 0012.
   type(rigid_pose_2d_t)     :: p0, pt, pr, rot, pq(4)  !< Poses.
   type(swept_cells_2d_t)    :: sw                      !< Result.
   real(R8P),    allocatable :: uu(:), vv(:), x(:), y(:) !< Work.
   real(R8P),    allocatable :: sq(:), wq(:)            !< Gauss nodes, weights.
   real(R8P)                 :: lo(2), hi(2), cen(2), th, h, t(2, 3) !< Work.
   integer(I4P)              :: bad, k, g, p, r, m, ngrid(2), ne, nn, me, mn !< Work.
   integer(I8P)              :: q0, q1, rate             !< Clock.
   character(12), parameter  :: SNAME(3) = [character(12) :: 'translation', 'Gauss nq=4', 'exact rot'] !< Paths.

   ne = merge(1024_I4P, 128_I4P, n >= 256_I4P) ; nn = merge(511_I4P, 127_I4P, n >= 256_I4P) ! vertices
   me = merge(n, max(8_I4P, n / 2_I4P), n >= 256_I4P) ; mn = merge(n / 4_I4P, 8_I4P, n >= 256_I4P) ! cells
   allocate(uu(ne), vv(ne))
   do k = 1, ne
      th = 2._R8P * PI * (k - 1) / ne
      uu(k) = 0.5_R8P + 0.4_R8P * cos(th) ; vv(k) = 0.5_R8P + 0.25_R8P * sin(th)
   enddo
   call ce%adopt_loops(u=uu, v=vv, loop_sizes=[ne])
   deallocate(uu, vv) ; allocate(uu(2 * nn), vv(2 * nn))
   call naca0012(nn, uu, vv)
   uu = 0.15_R8P + 0.7_R8P * uu ; vv = 0.5_R8P + 0.7_R8P * vv
   call cn%adopt_loops(u=uu, v=vv, loop_sizes=[2_I4P * nn])
   lo = [0.0031_R8P, 0.0031_R8P] ; hi = [0.9969_R8P, 0.9969_R8P] ; cen = [0.5_R8P, 0.5_R8P]
   p0 = pose_2d(0._R8P, [0._R8P, 0._R8P])
   rot = pose_2d(PI / 90._R8P, [0._R8P, 0._R8P]) ; pr = pose_2d(PI / 90._R8P, cen - matmul(rot%r, cen))
   call gauss_legendre_01(4_I4P, sq, wq)
   do k = 1, 4
      pq(k) = pose_interpolate(p0, pr, sq(k))
   enddo
   call grid_edges(lo, hi, me, x, y) ; h = x(2) - x(1)
   pt = pose_2d(0._R8P, [1.7_R8P * h, 0.6_R8P * h])
   bad = swept_twin_mismatches(ce, p0, pt, x, y)
   bad = bad + swept_twin_mismatches(ce, p0, pr, x, y, outflows=.true.)
   bad = bad + swept_twin_mismatches(ce, p0, pr, x, y, nq=4_I4P, exact=.false.)
   bad = bad + swept_twin_mismatches(ce, p0, pr, x, y, nq=4_I4P, exact=.false., refine=.true.)
   bad = bad + swept_twin_mismatches(ce, p0, pr, x, y, nq=4_I4P, poses=pq)
   call grid_edges(lo, hi, mn, x, y)
   bad = bad + swept_twin_mismatches(cn, p0, pr, x, y, outflows=.true.)
   print '(A,I0)', 'swept cells 2-D device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   if (n < 256_I4P) return
   print '(A)', 'swept cells 2-D timing (ellipse; best of 3) [s]: path, cells, host, device, speed-up'
   call system_clock(count_rate=rate)
   ngrid = [n, min(4_I4P * n, 1024_I4P)]
   do p = 1, 3
      do g = 1, 2
         call grid_edges(lo, hi, ngrid(g), x, y) ; h = x(2) - x(1)
         pt = pose_2d(0._R8P, [1.7_R8P * h, 0.6_R8P * h])
         t = huge(1._R8P)
         do r = 1, 3
            do m = 1, 2
               call system_clock(q0)
               if (p == 1 .and. m == 1) call swept_cells_2d(ce, p0, pt, x, y, sw)
               if (p == 1 .and. m == 2) call swept_cells_2d_device(ce, p0, pt, x, y, sw)
               if (p == 2 .and. m == 1) call swept_cells_2d(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false.)
               if (p == 2 .and. m == 2) call swept_cells_2d_device(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false.)
               if (p == 3 .and. m == 1) call swept_cells_2d(ce, p0, pr, x, y, sw)
               if (p == 3 .and. m == 2) call swept_cells_2d_device(ce, p0, pr, x, y, sw)
               call system_clock(q1)
               t(m, r) = real(q1 - q0, R8P) / rate
            enddo
         enddo
         print '(3X,A12,1X,I4,A,2(2X,ES9.2),A,F6.2,A)', SNAME(p), ngrid(g), '^2', &
               minval(t(1, :)), minval(t(2, :)), '  (', minval(t(1, :)) / minval(t(2, :)), 'x)'
      enddo
   enddo
   endsubroutine swept_case

   subroutine map_case
   !< The piece map on the device (issue #105 step 2): `swept_cells_2d_device(map=)` against `swept_cells_2d(map=)`, the
   !< map, the swept geometry and the status bitwise (`piece map 2-D device vs serial mismatches`), on the bodies and
   !< grids of `swept_case`: the ellipse translated by (1.7, 0.6) cells (exact), rotated by 2 degrees about the block
   !< centre by the exact rotation (issue #104: the local integration's map), by Gauss-Legendre (nq = 4) and with
   !< `refine`, the NACA 0012 rotated (exact rotation) on its smaller grid.
   !< With n >= 256 a timing table (ellipse; 5 repetitions, the four calls interleaved in each, in reverse order in the
   !< even ones): per path and grid the best host call without and with the map, the best device call without and with
   !< it, the map's share of each (the median over the repetitions of with - without, paired within a repetition so that
   !< slow drift of a shared machine cancels, and the reversal turns a first-call penalty into spread, not bias; with
   !< `refine` the map machinery is in both calls, so the share is the map's assembly only), the spread of each (twice
   !< the median absolute deviation of the paired differences, `pair_spread`) and the speed-up of the device map. A
   !< share not above its spread is printed as not resolved, with no speed-up: a difference of two calls cannot
   !< resolve it.
   type(curve_object)        :: ce, cn                  !< Ellipse, NACA 0012.
   type(rigid_pose_2d_t)     :: p0, pt, pr, rot         !< Poses.
   type(swept_cells_2d_t)    :: sw                      !< Result.
   type(piece_map_2d_t)      :: mp                      !< Map.
   real(R8P),    allocatable :: uu(:), vv(:), x(:), y(:) !< Work.
   integer(I4P), parameter   :: NREP = 5_I4P            !< Repetitions of the timing.
   real(R8P)                 :: lo(2), hi(2), cen(2), th, h, t(4, NREP), tb(4), dm(2), dn(2) !< Work.
   integer(I4P)              :: bad, k, g, p, r, m, mm, ngrid(2), ne, nn, me, mn !< Work.
   integer(I8P)              :: q0, q1, rate             !< Clock.
   character(12), parameter  :: PNAME(3) = [character(12) :: 'translation', 'Gauss nq=4', 'Gauss+refine'] !< Paths.

   ne = merge(1024_I4P, 128_I4P, n >= 256_I4P) ; nn = merge(511_I4P, 127_I4P, n >= 256_I4P) ! vertices
   me = merge(n, max(8_I4P, n / 2_I4P), n >= 256_I4P) ; mn = merge(n / 4_I4P, 8_I4P, n >= 256_I4P) ! cells
   allocate(uu(ne), vv(ne))
   do k = 1, ne
      th = 2._R8P * PI * (k - 1) / ne
      uu(k) = 0.5_R8P + 0.4_R8P * cos(th) ; vv(k) = 0.5_R8P + 0.25_R8P * sin(th)
   enddo
   call ce%adopt_loops(u=uu, v=vv, loop_sizes=[ne])
   deallocate(uu, vv) ; allocate(uu(2 * nn), vv(2 * nn))
   call naca0012(nn, uu, vv)
   uu = 0.15_R8P + 0.7_R8P * uu ; vv = 0.5_R8P + 0.7_R8P * vv
   call cn%adopt_loops(u=uu, v=vv, loop_sizes=[2_I4P * nn])
   lo = [0.0031_R8P, 0.0031_R8P] ; hi = [0.9969_R8P, 0.9969_R8P] ; cen = [0.5_R8P, 0.5_R8P]
   p0 = pose_2d(0._R8P, [0._R8P, 0._R8P])
   rot = pose_2d(PI / 90._R8P, [0._R8P, 0._R8P]) ; pr = pose_2d(PI / 90._R8P, cen - matmul(rot%r, cen))
   call grid_edges(lo, hi, me, x, y) ; h = x(2) - x(1)
   pt = pose_2d(0._R8P, [1.7_R8P * h, 0.6_R8P * h])
   bad = map_twin(ce, p0, pt, x, y, .true., .false.)
   bad = bad + map_twin(ce, p0, pr, x, y, .true., .false.)
   bad = bad + map_twin(ce, p0, pr, x, y, .false., .false.)
   bad = bad + map_twin(ce, p0, pr, x, y, .false., .true.)
   call grid_edges(lo, hi, mn, x, y)
   bad = bad + map_twin(cn, p0, pr, x, y, .true., .false.)
   print '(A,I0)', 'piece map 2-D device vs serial mismatches: ', bad
   ok = ok .and. bad == 0
   if (n < 256_I4P) return
   print '(A)', 'piece map 2-D timing (ellipse; best of 5) [s]: path, cells, host call, host + map, device call, '// &
                'device + map; map host, map device (median of paired differences); their spread (2 MAD); speed-up'
   call system_clock(count_rate=rate)
   ngrid = [n, min(4_I4P * n, 1024_I4P)]
   do p = 1, 3
      do g = 1, 2
         call grid_edges(lo, hi, ngrid(g), x, y) ; h = x(2) - x(1)
         pt = pose_2d(0._R8P, [1.7_R8P * h, 0.6_R8P * h])
         t = huge(1._R8P)
         do r = 1, NREP
            do mm = 1, 4
               m = merge(mm, 5_I4P - mm, mod(r, 2_I4P) == 1_I4P) ! reversed in even repetitions
               call system_clock(q0)
               select case (p)
               case (1)
                  if (m == 1) call swept_cells_2d(ce, p0, pt, x, y, sw)
                  if (m == 2) call swept_cells_2d(ce, p0, pt, x, y, sw, map=mp)
                  if (m == 3) call swept_cells_2d_device(ce, p0, pt, x, y, sw)
                  if (m == 4) call swept_cells_2d_device(ce, p0, pt, x, y, sw, map=mp)
               case (2)
                  if (m == 1) call swept_cells_2d(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false.)
                  if (m == 2) call swept_cells_2d(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false., map=mp)
                  if (m == 3) call swept_cells_2d_device(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false.)
                  if (m == 4) call swept_cells_2d_device(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false., map=mp)
               case default
                  if (m == 1) call swept_cells_2d(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false., refine=.true.)
                  if (m == 2) call swept_cells_2d(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false., refine=.true., map=mp)
                  if (m == 3) call swept_cells_2d_device(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false., refine=.true.)
                  if (m == 4) call swept_cells_2d_device(ce, p0, pr, x, y, sw, nq=4_I4P, exact=.false., refine=.true., &
                                                         map=mp)
               endselect
               call system_clock(q1)
               t(m, r) = real(q1 - q0, R8P) / rate
            enddo
         enddo
         tb = minval(t, dim=2)
         dm = [median5(t(2, :) - t(1, :)), median5(t(4, :) - t(3, :))]
         dn = [pair_spread(t(2, :) - t(1, :)), pair_spread(t(4, :) - t(3, :))]
         if (all(dm > dn)) then
            print '(3X,A12,1X,I4,A,4(2X,ES9.2),A,2(2X,ES9.2),A,2(2X,ES9.2),A,F6.2,A)', PNAME(p), ngrid(g), '^2', tb, ' ;', &
                  dm, ' ;', dn, '  (', dm(1) / dm(2), 'x)'
         else
            print '(3X,A12,1X,I4,A,4(2X,ES9.2),A,2(2X,ES9.2),A,2(2X,ES9.2),A,A,A)', PNAME(p), ngrid(g), '^2', tb, ' ;', &
                  dm, ' ;', dn, '  (', trim(merge('host and device', merge('host           ', 'device         ', &
                  dm(1) <= dn(1)), all(dm <= dn))), ' map not resolved)'
         endif
      enddo
   enddo
   endsubroutine map_case

   function map_twin(c, p0, p1, x, y, exact, refine) result(n)
   !< Mismatches of `swept_cells_2d_device(map=)` against `swept_cells_2d(map=)` (nq = 4): map, swept geometry, status.
   type(curve_object),    intent(in) :: c          !< Curve.
   type(rigid_pose_2d_t), intent(in) :: p0, p1     !< End poses.
   real(R8P),             intent(in) :: x(:), y(:) !< Cell edges.
   logical,               intent(in) :: exact      !< Exact paths.
   logical,               intent(in) :: refine     !< Gauss path refined per event interval.
   integer(I4P)                      :: n          !< Mismatches.
   type(piece_map_2d_t)              :: mh, md     !< Maps.
   type(swept_cells_2d_t)            :: wh, wd     !< Swept geometry.
   integer(I4P)                      :: sh, sd     !< Statuses.

   call swept_cells_2d(c, p0, p1, x, y, wh, nq=4_I4P, exact=exact, status=sh, map=mh, refine=refine)
   call swept_cells_2d_device(c, p0, p1, x, y, wd, nq=4_I4P, exact=exact, status=sd, map=md, refine=refine)
   n = piece_map_2d_mismatches(mh, md) + swept_cells_2d_mismatches(wh, wd) + abs(sh - sd)
   endfunction map_twin

   subroutine chain_case
   !< The 2-D per-step chain on the device (issue #100 step 6a): each time step moves the curve (`move`, a rotation about
   !< the block centre), tags the cells (`box_classify_many`, one box per cell) and computes the cut cells. Three runs
   !< over the same poses: the CPU, the device with the outputs copied back, the device with the outputs resident
   !< (`resident=.true.`). Check: at every step the device tags equal the CPU's and the resident cut, brought back by
   !< `update_host`, equals the CPU's bit for bit (`cut cells 2-D chain device vs serial mismatches`; n^2, 3 steps).
   !< With n >= 256 a timing table: ellipse and NACA 0012, 20 steps at 256^2 and 1024^2, per-step time of the CPU and of
   !< both device runs, best and median of 5 repetitions.
   integer(I4P), parameter   :: NSTEP = 20_I4P          !< Time steps of the timing.
   integer(I4P), parameter   :: NREP = 5_I4P            !< Repetitions of the timing.
   type(curve_object)        :: c0(2), cw               !< Curves (reference, moving work copy).
   type(cut_cells_2d_t)      :: cut_h, cut_d            !< Cut cells (CPU, device).
   type(rigid_pose_2d_t)     :: step_pose, rot          !< Pose of one time step, rotation.
   character(16)             :: cname(2)                !< Curve names.
   real(R8P),    allocatable :: uu(:), vv(:), x(:), y(:), blo(:,:), bhi(:,:) !< Work.
   real(R8P)                 :: lo(2), hi(2), th, cen(2), tt(NREP, 3), tmed(3), tbest(3) !< Work.
   integer(I4P), allocatable :: tag_h(:), tag_d(:)      !< Cell tags.
   integer(I4P)              :: bad, sts, st, i, k, g, r, v, nn, ngrid(2) !< Work.
   integer(I8P)              :: q0, q1, rate             !< Clock.

   allocate(uu(1024), vv(1024))
   do k = 1, 1024
      th = 2._R8P * PI * (k - 1) / 1024
      uu(k) = 0.5_R8P + 0.4_R8P * cos(th) ; vv(k) = 0.5_R8P + 0.25_R8P * sin(th)
   enddo
   call c0(1)%adopt_loops(u=uu, v=vv, loop_sizes=[1024_I4P])
   deallocate(uu, vv) ; allocate(uu(1022), vv(1022))
   call naca0012(511_I4P, uu, vv)
   uu = 0.15_R8P + 0.7_R8P * uu ; vv = 0.5_R8P + 0.7_R8P * vv
   call c0(2)%adopt_loops(u=uu, v=vv, loop_sizes=[1022_I4P])
   cname = [character(16) :: 'ellipse', 'NACA 0012']
   lo = [0.0031_R8P, 0.0031_R8P] ; hi = [0.9969_R8P, 0.9969_R8P] ; cen = [0.5_R8P, 0.5_R8P]
   rot = pose_2d(PI / 90._R8P, [0._R8P, 0._R8P])                          ! 2 degrees per step about the centre
   step_pose = pose_2d(PI / 90._R8P, cen - matmul(rot%r, cen))
   ngrid = [n, min(4_I4P * n, 1024_I4P)]
   bad = 0_I4P ; sts = 0_I4P
   do i = 1, 2                                                             ! check: 3 steps at n^2
      call grid_edges(lo, hi, ngrid(1), x, y)
      call cell_boxes(x, y, blo, bhi)
      allocate(tag_h(size(blo, 2)), tag_d(size(blo, 2)))
      cw = c0(i) ; call cw%enter_device
      do k = 1, 3
         call cw%move(step_pose)
         call cw%box_classify_many(lo=blo, hi=bhi, codes=tag_h)
         call cw%box_classify_many_device(lo=blo, hi=bhi, codes=tag_d, status=st) ; sts = sts + st
         bad = bad + count(tag_h /= tag_d)
         call cw%cut_cells(x=x, y=y, cut=cut_h, status=st) ; sts = sts + st
         call cw%cut_cells_device(x=x, y=y, cut=cut_d, status=st, resident=.true.) ; sts = sts + st
         call cut_d%update_host
         bad = bad + cut_cells_2d_mismatches(cut_h, cut_d)
         call cut_d%exit_device
      enddo
      call cw%exit_device
      deallocate(tag_h, tag_d)
   enddo
   print '(A,I0)', 'cut cells 2-D chain device vs serial mismatches: ', bad
   ok = ok .and. bad == 0 .and. sts == 0
   if (n < 256_I4P) return
   print '(A)', 'cut cells 2-D chain per step (move + tag + cut, 20 steps; best / median of 5) [s]: curve, cells, CPU, '// &
                'device copy back, device resident'
   call system_clock(count_rate=rate)
   cw = c0(1) ; call grid_edges(lo, hi, ngrid(2), x, y)                  ! warm-up: see cut_cells_case
   do k = 1, 5
      call cw%cut_cells_device(x=x, y=y, cut=cut_d, status=st)
   enddo
   do i = 1, 2
      do g = 1, 2
         call grid_edges(lo, hi, ngrid(g), x, y)
         call cell_boxes(x, y, blo, bhi)
         allocate(tag_h(size(blo, 2)))
         do r = 1, NREP
            do v = 1, 3
               cw = c0(i)
               if (v > 1) call cw%enter_device
               call system_clock(q0)
               do k = 1, NSTEP
                  call cw%move(step_pose)
                  select case (v)
                  case (1)
                     call cw%box_classify_many(lo=blo, hi=bhi, codes=tag_h)
                     call cw%cut_cells(x=x, y=y, cut=cut_h, status=st)
                  case (2)
                     call cw%box_classify_many_device(lo=blo, hi=bhi, codes=tag_h, status=st)
                     call cw%cut_cells_device(x=x, y=y, cut=cut_d, status=st)
                  case (3)
                     call cw%box_classify_many_device(lo=blo, hi=bhi, codes=tag_h, status=st)
                     call cw%cut_cells_device(x=x, y=y, cut=cut_d, status=st, resident=.true.)
                  endselect
               enddo
               call system_clock(q1)
               tt(r, v) = real(q1 - q0, R8P) / rate / NSTEP
               if (v == 3) call cut_d%exit_device
               if (v > 1) call cw%exit_device
            enddo
         enddo
         deallocate(tag_h)
         do v = 1, 3
            tbest(v) = minval(tt(:, v)) ; tmed(v) = median5(tt(:, v))
         enddo
         nn = ngrid(g)
         print '(3X,A16,1X,I4,A,3(1X,ES10.3,A,ES10.3),A,F6.2,A,F6.2,A)', cname(i), nn, '^2', &
               tbest(1), ' /', tmed(1), tbest(2), ' /', tmed(2), tbest(3), ' /', tmed(3), &
               '  (', tbest(1) / tbest(2), 'x, ', tbest(1) / tbest(3), 'x)'
      enddo
   enddo
   endsubroutine chain_case

   subroutine cell_boxes(x, y, blo, bhi)
   !< One box per cell of the grid x, y, cell (i, j) at i + (j - 1) nx.
   real(R8P),              intent(in)  :: x(:), y(:)    !< Cell edges.
   real(R8P), allocatable, intent(out) :: blo(:,:), bhi(:,:) !< Boxes [2, nx ny].
   integer(I4P)                        :: i, j, nx, ny   !< Work.

   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P
   allocate(blo(2, nx * ny), bhi(2, nx * ny))
   do j = 1, ny
      do i = 1, nx
         blo(:, i + (j - 1) * nx) = [x(i), y(j)] ; bhi(:, i + (j - 1) * nx) = [x(i + 1), y(j + 1)]
      enddo
   enddo
   endsubroutine cell_boxes

   pure function median5(t) result(m)
   !< Median of five timings.
   real(R8P), intent(in) :: t(5) !< Timings.
   real(R8P)             :: m    !< Median.
   real(R8P)             :: w(5), z !< Work.
   integer(I4P)          :: a, b !< Counters.

   w = t
   do a = 2, 5
      z = w(a) ; b = a - 1
      do while (b >= 1)
         if (w(b) <= z) exit
         w(b + 1) = w(b) ; b = b - 1
      enddo
      w(b + 1) = z
   enddo
   m = w(3)
   endfunction median5

   pure function pair_spread(d) result(w)
   !< The spread of paired timing differences: twice their median absolute deviation from the median (about the
   !< interquartile range for normal noise; one stalled repetition of 3, or two of 5, cannot inflate it).
   real(R8P), intent(in) :: d(:)        !< Differences.
   real(R8P)             :: w           !< Spread.
   real(R8P)             :: b(size(d)), z, m !< Sorted copy, work, median.
   integer(I4P)          :: a, c, n, k  !< Counters, size, pass.

   b = d ; n = size(d, kind=I4P)
   do k = 1, 2
      do a = 2, n
         z = b(a) ; c = a - 1
         do while (c >= 1)
            if (b(c) <= z) exit
            b(c + 1) = b(c) ; c = c - 1
         enddo
         b(c + 1) = z
      enddo
      if (k == 1) then
         m = b((n + 1) / 2) ; b = abs(b - m)
      endif
   enddo
   w = 2._R8P * b((n + 1) / 2)
   endfunction pair_spread

   subroutine grid_edges(lo, hi, n, x, y)
   !< n x n cells over the box [lo, hi] grown by 2 % (cell edges x(n+1), y(n+1)).
   real(R8P),              intent(in)  :: lo(2), hi(2) !< Box.
   integer(I4P),           intent(in)  :: n            !< Cells per axis.
   real(R8P), allocatable, intent(out) :: x(:), y(:)   !< Cell edges.
   real(R8P)                           :: a(2), b(2)   !< Grown box.
   integer(I4P)                        :: k            !< Counter.

   a = lo - 0.02_R8P * (hi - lo) ; b = hi + 0.02_R8P * (hi - lo)
   allocate(x(n + 1), y(n + 1))
   do k = 1, n + 1
      x(k) = a(1) + (b(1) - a(1)) * (k - 1) / real(n, R8P) ; y(k) = a(2) + (b(2) - a(2)) * (k - 1) / real(n, R8P)
   enddo
   endsubroutine grid_edges

   subroutine deformed_closure_case
   !< The closure of a deforming curve on the device (#125 step 2.2): a NACA 0012 (2000 vertices) mapped by enter_device,
   !< then update_vertices (a heave and a camber line: v + 0.03 + 0.04 sin(pi u)) on the mapped curve, then fd_closure_2d
   !< copied back and resident against the host (n^2 cell-centre lines, reach 3, three probes, ILW), and the wall velocity
   !< of its vertices (0.04 pi cos(pi u) per unit time along v) by transfer_to_closure on the resident table (device)
   !< against the host table; every field by bits (`deformed closure device vs serial mismatches`). With n >= 256 also a
   !< timing row at 1024^2: update_vertices of the mapped curve, the resident closure, the device transfer (best of 5).
   type(curve_object)        :: cv         !< Curve.
   type(ib_closure_t)        :: ch, cd, cr !< Host, device, resident tables.
   real(R8P), allocatable    :: u(:), v(:), du(:), dv(:), vel(:,:), x(:), y(:), fh(:,:), fd(:,:), ih(:,:,:), id(:,:,:)
   real(R8P)                 :: h, t(3), t0
   integer(I4P)              :: i, bad, nn, rep_

   allocate(u(2000), v(2000), du(2000), dv(2000), vel(2, 2000))
   call naca0012(1000_I4P, u, v)
   call cv%adopt_loops(u=u, v=v, loop_sizes=[2000_I4P])
   call cv%build_curvature
   call cv%enter_device
   do i = 1, 2000
      du(i) = u(i) ; dv(i) = v(i) + 0.03_R8P + 0.04_R8P * sin(PI * u(i))
      vel(:, i) = [0._R8P, 0.04_R8P * PI * cos(PI * u(i))]
   enddo
   call cv%update_vertices(du, dv)
   nn = n
   h = 2._R8P / nn
   x = [(-0.5_R8P + 2._R8P * (i - 0.5_R8P) / nn, i = 1, nn)] ; y = [(-0.5_R8P + (i - 0.5_R8P) / nn, i = 1, nn)]
   call fd_closure_2d(cv, x, y, [3_I4P, 3_I4P], ch, lengths=[h, 2 * h, 3 * h], ilw=.true.)
   call fd_closure_2d(cv, x, y, [3_I4P, 3_I4P], cd, lengths=[h, 2 * h, 3 * h], ilw=.true., device=.true.)
   call fd_closure_2d(cv, x, y, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true., resident=.true.)
   allocate(fh(2, ch%n), fd(2, ch%n), ih(2, 4, ch%n), id(2, 4, ch%n))
   call transfer_to_closure(cv, ch, fh, vertex_field=vel, ilw_values=ih)
   call transfer_to_closure(cv, cr, fd, vertex_field=vel, ilw_values=id, device=.true.)
   call cr%update_host
   bad = ib_closure_mismatches(ch, cd) + ib_closure_mismatches(ch, cr) + count(fh /= fd) + count(ih /= id)
   if (ch%n == 0 .or. .not. cr%on_device .or. .not. cv%is_curvature_built()) bad = bad + 1
   print '(A,I0,A,I0,A)', '   deformed closure device vs serial mismatches: ', bad, '  (', ch%n, ' ghosts)'
   ok = ok .and. bad == 0
   call ib_closure_reset(cr)
   if (n >= 256) then
      nn = 1024 ; h = 2._R8P / nn
      x = [(-0.5_R8P + 2._R8P * (i - 0.5_R8P) / nn, i = 1, nn)] ; y = [(-0.5_R8P + (i - 0.5_R8P) / nn, i = 1, nn)]
      t = huge(1._R8P)
      do rep_ = 1, 6 ! the first call warms up
         t0 = wall() ; call cv%update_vertices(du, dv) ; if (rep_ > 1) t(1) = min(t(1), wall() - t0)
         t0 = wall()
         call fd_closure_2d(cv, x, y, [3_I4P, 3_I4P], cr, lengths=[h, 2 * h, 3 * h], ilw=.true., resident=.true.)
         if (rep_ > 1) t(2) = min(t(2), wall() - t0)
         if (allocated(fd)) deallocate(fd, id)
         allocate(fd(2, cr%n), id(2, 4, cr%n))
         t0 = wall() ; call transfer_to_closure(cv, cr, fd, vertex_field=vel, ilw_values=id, device=.true.)
         if (rep_ > 1) t(3) = min(t(3), wall() - t0)
         call ib_closure_reset(cr)
      enddo
      print '(A,3F10.5,A,F6.3)', 'deformed closure timing 1024^2 [s]: update, closure resident, transfer device ', t, &
            '  update / closure ', t(1) / t(2)
   endif
   call cv%exit_device
   endsubroutine deformed_closure_case

   function wall() result(t)
   !< Wall clock [s], after the device's queue is drained.
   real(R8P)       :: t
   integer(I8P)    :: c, r

   !$acc wait
   call system_clock(c, r) ; t = real(c, R8P) / real(r, R8P)
   endfunction wall

   subroutine naca0012(m, x, y)
   !< NACA 0012 with a closed trailing edge, 2m vertices, cosine spacing, counter-clockwise.
   integer(I4P), intent(in)  :: m          !< Points per side.
   real(R8P),    intent(out) :: x(:), y(:) !< Vertices [2m].
   real(R8P)                 :: xi         !< Abscissa.
   integer(I4P)              :: kk, j      !< Counters.

   j = 0
   do kk = m, 0, -1
      xi = 0.5_R8P * (1._R8P - cos(PI * kk / m))
      j = j + 1 ; x(j) = xi ; y(j) = thickness(xi)
   enddo
   do kk = 1, m - 1
      xi = 0.5_R8P * (1._R8P - cos(PI * kk / m))
      j = j + 1 ; x(j) = xi ; y(j) = -thickness(xi)
   enddo
   endsubroutine naca0012

   pure function thickness(x) result(y)
   !< NACA 4-digit half thickness, 12 %, closed trailing edge.
   real(R8P), intent(in) :: x !< Abscissa.
   real(R8P)             :: y !< Half thickness.

   y = 0.6_R8P * (0.2969_R8P * sqrt(x) - 0.1260_R8P * x - 0.3516_R8P * x**2 + 0.2843_R8P * x**3 - 0.1036_R8P * x**4)
   endfunction thickness
endprogram fossil_test_curve_bench
