!< FOSSIL test: visibility of arbitrary segments against a curve, `curve%segments_visible` (issue #127).
!<
!< Curves: an ellipse with a square hole and a square island (three closed loops), and a regular 7-gon.
!< 1. probes: with the foot's segment and vertex from `query_many`, the segments foot -> probe give `probe_many`'s
!<    visibility bit for bit;
!< 2. random segments (4000 per curve, no exclusion): equal to brute force over every segment of the curve with the
!<    exact `segments_intersect_2d` (the closed segments meet);
!< 3. hand cases on the 7-gon: through a vertex (blocked), ending exactly on an edge (blocked), from an edge point
!<    outward with its segment excluded (visible) and without (blocked), along an edge's line outside (visible);
!< 4. posed: the call with `pose=` equals the call on the curve-frame points (`to_body`) bit for bit;
!< 5. the device twin (`enter_device`, `device=.true.`; the host twin under gfortran) equals the host bit for bit;
!< 6. refusals: wrong shapes, an index outside 0..nv, a non-finite coordinate, `device` on an unmapped curve.
program fossil_test_segments_visible_2d
use fossil,              only : curve_object, rigid_pose_2d_t, pose_2d, to_body, STATUS_OK, STATUS_INVALID_INPUT
use fossil_box_predicates, only : segments_intersect_2d
use penf,                only : I4P, R8P

implicit none

integer(I4P), parameter :: NR = 4000  !< Random segments per curve.
real(R8P),    parameter :: PI = acos(-1._R8P)
type(curve_object)      :: c          !< Curve.
real(R8P), allocatable  :: u(:), v(:) !< Vertices.
integer(I4P), allocatable :: sizes(:) !< Loop sizes.
logical                 :: ok(6)      !< Checks.
integer(I4P)            :: nd(5), k, i, ne

ok = .true. ; nd = 0
do k = 1, 2
   if (k == 1) then
      ne = 64
      allocate(u(ne + 8), v(ne + 8), sizes(3))
      u(1:ne) = [(0.5_R8P + 0.4_R8P * cos(2._R8P * PI * i / ne), i = 0, ne - 1)]
      v(1:ne) = [(0.5_R8P + 0.25_R8P * sin(2._R8P * PI * i / ne), i = 0, ne - 1)]
      u(ne + 1:ne + 4) = [0.4_R8P, 0.4_R8P, 0.6_R8P, 0.6_R8P] ; v(ne + 1:ne + 4) = [0.4_R8P, 0.6_R8P, 0.6_R8P, 0.4_R8P] ! hole (CW)
      u(ne + 5:ne + 8) = [1.1_R8P, 1.3_R8P, 1.3_R8P, 1.1_R8P] ; v(ne + 5:ne + 8) = [0.4_R8P, 0.4_R8P, 0.6_R8P, 0.6_R8P] ! island
      sizes = [ne, 4_I4P, 4_I4P]
   else
      allocate(u(7), v(7), sizes(1))
      u = [(0.5_R8P + 0.3_R8P * cos(2._R8P * PI * i / 7 + 0.1_R8P), i = 0, 6)]
      v = [(0.5_R8P + 0.3_R8P * sin(2._R8P * PI * i / 7 + 0.1_R8P), i = 0, 6)]
      sizes = [7_I4P]
   endif
   call c%destroy
   call c%adopt_loops(u=u, v=v, loop_sizes=sizes)
   call curve_checks(k)
   if (k == 2) call hand_cases
   if (k == 2) call refusals
   deallocate(u, v, sizes)
enddo
ok(1) = nd(1) == 0 ; ok(2) = nd(2) == 0 ; ok(4) = nd(4) == 0 ; ok(5) = nd(5) == 0
print '(A,5(1X,I0))', 'mismatches: probes, random, hand cases, posed, device:', nd
print '(A,6L2)', 'checks:', ok
print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1

contains
   logical function brute(a, b)
   !< True when the closed segment a-b meets no segment of the curve (u, v, sizes), by exact tests.
   real(R8P), intent(in) :: a(2), b(2) !< Segment.
   integer(I4P)          :: l, j, s0, j2 !< Counters.

   brute = .true. ; s0 = 0
   do l = 1, size(sizes)
      do j = 1, sizes(l)
         j2 = s0 + mod(j, sizes(l)) + 1
         if (segments_intersect_2d(a(1), a(2), b(1), b(2), u(s0 + j), v(s0 + j), u(j2), v(j2))) then
            brute = .false.
            return
         endif
      enddo
      s0 = s0 + sizes(l)
   enddo
   endfunction brute

   subroutine curve_checks(kc)
   !< Checks 1, 2, 4, 5 on the current curve.
   integer(I4P), intent(in) :: kc !< Curve.
   real(R8P)                :: q(2, 200), ln(2, 200), pp(2, 2, 200), fp(2, 200), d(200), r(4)
   real(R8P)                :: a(2, NR), b(2, NR), ab(2, NR), bb(2, NR)
   integer(I4P)             :: sg(200), vx(200), j, st
   logical                  :: vp(2, 200), v1(200), w1(NR), w2(NR)
   type(rigid_pose_2d_t)    :: pose

   do j = 1, 200
      call random_number(r)
      q(:, j) = [-0.1_R8P + 1.5_R8P * r(1), -0.1_R8P + 1.2_R8P * r(2)]
      ln(:, j) = [0.15_R8P, -0.15_R8P] * (0.3_R8P + r(3))
   enddo
   call c%query_many(points=q, distances=d, closest_points=fp, segments=sg, vertices=vx)
   call c%probe_many(points=q, lengths=ln, probe_points=pp, visible=vp)
   do j = 1, 2
      call c%segments_visible(fp, pp(:, j, :), v1, status=st, segments=sg, vertices=vx)
      nd(1) = nd(1) + count(v1 .neqv. vp(j, :)) + merge(0, 1, st == STATUS_OK)
   enddo
   do j = 1, NR
      call random_number(r)
      a(:, j) = [-0.1_R8P + 1.5_R8P * r(1), -0.1_R8P + 1.2_R8P * r(2)]
      b(:, j) = [-0.1_R8P + 1.5_R8P * r(3), -0.1_R8P + 1.2_R8P * r(4)]
   enddo
   call c%segments_visible(a, b, w1)
   do j = 1, NR
      if (w1(j) .neqv. brute(a(:, j), b(:, j))) nd(2) = nd(2) + 1
   enddo
   pose = pose_2d(0.8_R8P, [1.3_R8P, -0.6_R8P])
   do j = 1, NR
      ab(:, j) = to_body(pose, a(:, j)) ; bb(:, j) = to_body(pose, b(:, j))
   enddo
   call c%segments_visible(ab, bb, w2)
   call c%segments_visible(a, b, w1, pose=pose)
   nd(4) = nd(4) + count(w1 .neqv. w2)
   call c%enter_device
   call c%segments_visible(a, b, w2, device=.true., status=st)
   call c%segments_visible(a, b, w1)
   nd(5) = nd(5) + count(w1 .neqv. w2) + merge(0, 1, st == STATUS_OK)
   call c%exit_device
   print '(A,I0,A,I0,A,I0)', '  curve ', kc, ': random ', NR, ', visible ', count(w1)
   endsubroutine curve_checks

   subroutine hand_cases
   !< Check 3 on the 7-gon: vertex 1 -> 2 is segment 1.
   real(R8P) :: a(2, 5), b(2, 5), cc(2), p1(2), p2(2), m(2), nrm(2)
   integer(I4P) :: sg(5)
   logical   :: vs(5), expect(5)

   cc = [0.5_R8P, 0.5_R8P] ; p1 = [u(1), v(1)] ; p2 = [u(2), v(2)] ; m = 0.5_R8P * (p1 + p2)
   nrm = [p2(2) - p1(2), p1(1) - p2(1)] ; nrm = nrm / norm2(nrm)          ! outward (CCW loop)
   a(:, 1) = p1 + (p1 - cc) ; b(:, 1) = cc                                ! through vertex 1
   a(:, 2) = m + 0.2_R8P * nrm ; b(:, 2) = m                              ! ending exactly on segment 1
   a(:, 3) = m ; b(:, 3) = m + 0.2_R8P * nrm                              ! from segment 1 outward, excluded
   a(:, 4) = m ; b(:, 4) = m + 0.2_R8P * nrm                              ! the same, not excluded
   a(:, 5) = p2 + 0.5_R8P * (p2 - p1) ; b(:, 5) = p2 + 1.5_R8P * (p2 - p1) ! on segment 1's line, outside
   sg = [0, 0, 1, 0, 0]
   expect = [.false., .false., .true., .false., .true.]
   call c%segments_visible(a, b, vs, segments=sg)
   nd(3) = count(vs .neqv. expect)
   ok(3) = nd(3) == 0
   print '(A,5L2)', '  hand cases:', vs
   endsubroutine hand_cases

   subroutine refusals
   !< Check 6.
   real(R8P)    :: a(2, 2), b(2, 2), a3(3, 2)
   logical      :: w(2), w3(3)
   integer(I4P) :: st

   a = 0._R8P ; b = 1._R8P ; a3 = 0._R8P
   call c%segments_visible(a, b, w3, status=st) ; ok(6) = st == STATUS_INVALID_INPUT
   call c%segments_visible(a3, b, w, status=st) ; ok(6) = ok(6) .and. st == STATUS_INVALID_INPUT
   call c%segments_visible(a, b, w, status=st, segments=[0_I4P, 99_I4P]) ; ok(6) = ok(6) .and. st == STATUS_INVALID_INPUT
   a(1, 1) = huge(1._R8P) ; a(1, 1) = a(1, 1) * 10._R8P
   call c%segments_visible(a, b, w, status=st) ; ok(6) = ok(6) .and. st == STATUS_INVALID_INPUT
   a = 0._R8P
   call c%segments_visible(a, b, w, status=st, device=.true.) ; ok(6) = ok(6) .and. st == STATUS_INVALID_INPUT
   call c%segments_visible(a, b, w, status=st) ; ok(6) = ok(6) .and. st == STATUS_OK
   endsubroutine refusals
endprogram fossil_test_segments_visible_2d
