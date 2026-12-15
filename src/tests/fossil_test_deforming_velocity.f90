!< FOSSIL test: wall velocity of a deforming body at the closure (issue #125 step 2.1, decision D4 A).
!<
!< No new argument: the closure's rigid velocity, plus R * transfer_to_closure(vertex_field=) of the body-frame vertex
!< velocities (feet and ILW crossings). For an affine deformation x = A X + b with vertex velocities A' X, the velocity
!< is linear on every facet, so the barycentric interpolation is exact: at every foot and ILW crossing the result equals
!< A' A^-1 (x - b) to round-off.
!< 1. 3-D, unposed: feet and ILW crossings within 1e-14 of the velocity scale.
!< 2. 3-D, posed (rotation and shift, rigid velocity V + w x (x - t)): rigid part plus the rotated transfer within 1e-14.
!< 3. 3-D: the device path of the transfer on a resident table equals the host bit for bit (gfortran: host twins).
!< 4.-6. The same in 2-D (an ellipse, closure_2d with a scalar angular velocity).
program fossil_test_deforming_velocity

use fossil,                    only : surface_stl_object, curve_object, ib_closure_t, fd_closure_3d, fd_closure_2d, &
                                      ib_closure_reset, transfer_to_closure, rigid_pose_t, rigid_pose_2d_t, &
                                      pose_from_axis_angle, pose_2d, STATUS_OK
use fossil_vertex_pool_object, only : vertex_pool_object
use penf,                      only : I4P, R8P
use vecfor,                    only : vector_R8P

implicit none

real(R8P), parameter :: A3(3, 3) = reshape([1.2_R8P, 0._R8P, 0.02_R8P, 0.1_R8P, 0.9_R8P, 0._R8P, 0._R8P, 0.05_R8P, &
                                            1.1_R8P], [3, 3])                            !< Deformation gradient.
real(R8P), parameter :: D3(3, 3) = reshape([0.3_R8P, 0._R8P, 0.04_R8P, 0.05_R8P, -0.2_R8P, 0._R8P, 0._R8P, 0.1_R8P, &
                                            0.25_R8P], [3, 3])                           !< Its rate A'.
real(R8P), parameter :: B3(3) = [0.1_R8P, -0.05_R8P, 0.2_R8P]                            !< Shift.
real(R8P), parameter :: A2(2, 2) = reshape([1.3_R8P, 0.1_R8P, 0.2_R8P, 0.8_R8P], [2, 2])
real(R8P), parameter :: D2(2, 2) = reshape([0.4_R8P, -0.1_R8P, 0.05_R8P, -0.3_R8P], [2, 2])
real(R8P), parameter :: B2(2) = [0.2_R8P, -0.1_R8P]
real(R8P), parameter :: TOL = 1.e-14_R8P
logical              :: ok(6)

call case_3d(ok(1:3))
call case_2d(ok(4:6))
print '(A,L1)', 'Are all tests passed? ', all(ok)
if (.not. all(ok)) error stop 1
contains
   subroutine case_3d(ok)
   !< Cases 1-3 on cube-01 projected on a sphere, then deformed by A3, B3.
   logical, intent(out)              :: ok(3)
   type(surface_stl_object)          :: s
   type(vertex_pool_object), pointer :: pool
   type(ib_closure_t)                :: ch, cr
   type(rigid_pose_t)                :: pose
   type(vector_R8P)                  :: c
   real(R8P), allocatable            :: x0(:,:), pos(:,:), vel(:,:), vf(:,:), vi(:,:,:), wf(:,:), wi(:,:,:)
   real(R8P)                         :: lines(14), ai(3, 3), y(3), e, scale, w(3), v(3)
   integer(I4P)                      :: i, k, st, a, nslots

   call s%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
   pool => s%get_vertex_pool()
   allocate(x0(3, pool%vertex_count()), pos(3, pool%vertex_count()), vel(3, pool%vertex_count()))
   do i = 1, pool%vertex_count()
      c = pool%coord(i)
      x0(:, i) = 0.5_R8P + 0.6_R8P * ([c%x, c%y, c%z] - 0.5_R8P) / norm2([c%x, c%y, c%z] - 0.5_R8P)
      pos(:, i) = matmul(A3, x0(:, i)) + B3
      vel(:, i) = matmul(D3, x0(:, i))
   enddo
   call s%update_vertices(pos, status=st)
   ai = inv3(A3) ; scale = maxval(abs(D3)) * 2._R8P
   lines = [(-0.6_R8P + 0.17_R8P * i, i = 0, 13)]
   ! 1. unposed
   call fd_closure_3d(s, lines, lines, lines, [3_I4P, 3_I4P, 3_I4P], ch, status=st, ilw=.true.)
   allocate(vf(3, ch%n), vi(3, 6, ch%n))
   call transfer_to_closure(s, ch, vf, vertex_field=vel, ilw_values=vi)
   e = 0._R8P ; nslots = 0
   do i = 1, ch%n
      e = max(e, maxval(abs(vf(:, i) - matmul(D3, matmul(ai, ch%foot(:, i) - B3)))))
      do k = 1, 6
         if (ch%ilw_element(k, i) == 0) cycle
         y = ch%points(:, i) ; a = (k + 1) / 2 ; y(a) = ch%ilw_t(k, i) ; nslots = nslots + 1
         e = max(e, maxval(abs(vi(:, k, i) - matmul(D3, matmul(ai, y - B3)))))
      enddo
   enddo
   ok(1) = st == STATUS_OK .and. ch%n > 0 .and. nslots > 0 .and. e <= TOL * scale
   print '(A,L1,A,I0,A,I0,A,ES9.2)', '1. 3-D feet and ILW crossings: ', ok(1), '  ghosts ', ch%n, '  crossings ', &
         nslots, '  max error ', e
   ! 2. posed, with a rigid velocity
   pose = pose_from_axis_angle([0.2_R8P, 1._R8P, -0.4_R8P], 0.5_R8P, [0.3_R8P, -0.1_R8P, 0.15_R8P])
   call fd_closure_3d(s, lines, lines, lines, [3_I4P, 3_I4P, 3_I4P], ch, status=st, pose=pose, &
                      linear_velocity=[0.1_R8P, 0._R8P, -0.2_R8P], angular_velocity=[0._R8P, 0.7_R8P, 0.3_R8P])
   deallocate(vf) ; allocate(vf(3, ch%n))
   call transfer_to_closure(s, ch, vf, vertex_field=vel, pose=pose)
   e = 0._R8P
   do i = 1, ch%n
      y = matmul(transpose(pose%r), ch%foot(:, i) - pose%t)              ! the foot in the body frame
      w = ch%velocity(:, i) + matmul(pose%r, vf(:, i))                   ! rigid + rotated deformation velocity
      v = [0.1_R8P, 0._R8P, -0.2_R8P] + cross(([0._R8P, 0.7_R8P, 0.3_R8P]), ch%foot(:, i) - pose%t) + &
          matmul(pose%r, matmul(D3, matmul(ai, y - B3)))
      e = max(e, maxval(abs(w - v)))
   enddo
   ok(2) = st == STATUS_OK .and. ch%n > 0 .and. e <= TOL * scale
   print '(A,L1,A,I0,A,ES9.2)', '2. 3-D posed, rigid + deformation: ', ok(2), '  ghosts ', ch%n, '  max error ', e
   ! 3. device path of the transfer on a resident table
   call fd_closure_3d(s, lines, lines, lines, [3_I4P, 3_I4P, 3_I4P], ch, ilw=.true.)
   call s%enter_device
   call fd_closure_3d(s, lines, lines, lines, [3_I4P, 3_I4P, 3_I4P], cr, ilw=.true., resident=.true.)
   allocate(wf(3, ch%n), wi(3, 6, ch%n)) ; deallocate(vf, vi) ; allocate(vf(3, ch%n), vi(3, 6, ch%n))
   call transfer_to_closure(s, ch, vf, vertex_field=vel, ilw_values=vi)
   call transfer_to_closure(s, cr, wf, vertex_field=vel, ilw_values=wi, device=.true.)
   ok(3) = count(vf /= wf) + count(vi /= wi) == 0 .and. ch%n == cr%n
   print '(A,L1)', '3. 3-D device transfer on a resident table = host: ', ok(3)
   call ib_closure_reset(cr)
   call s%exit_device
   endsubroutine case_3d

   subroutine case_2d(ok)
   !< Cases 4-6 on an ellipse of semi-axes 0.6 and 0.4, deformed by A2, B2.
   logical, intent(out)   :: ok(3)
   integer(I4P), parameter :: NE = 48
   type(curve_object)     :: cv
   type(ib_closure_t)     :: ch, cr
   type(rigid_pose_2d_t)  :: pose
   real(R8P)              :: u(NE), v(NE), x0(2, NE), pu(NE), pv(NE), vel(2, NE), lines(16), ai(2, 2), y(2), e
   real(R8P)              :: scale, r(2, 2), w(2), q(2), om
   real(R8P), allocatable :: vf(:,:), vi(:,:,:), wf(:,:), wi(:,:,:)
   integer(I4P)           :: i, k, st, a, nslots

   do i = 1, NE
      x0(:, i) = [0.6_R8P * cos(2._R8P * acos(-1._R8P) * (i - 1) / NE), 0.4_R8P * sin(2._R8P * acos(-1._R8P) * (i - 1) / NE)]
      u(i) = x0(1, i) ; v(i) = x0(2, i)
      y = matmul(A2, x0(:, i)) + B2 ; pu(i) = y(1) ; pv(i) = y(2)
      vel(:, i) = matmul(D2, x0(:, i))
   enddo
   call cv%adopt_loops(u=u, v=v, loop_sizes=[NE])
   call cv%update_vertices(pu, pv, status=st)
   ai = reshape([A2(2, 2), -A2(2, 1), -A2(1, 2), A2(1, 1)], [2, 2]) / (A2(1, 1) * A2(2, 2) - A2(1, 2) * A2(2, 1))
   scale = maxval(abs(D2)) * 2._R8P
   lines = [(-1.2_R8P + 0.155_R8P * i, i = 0, 15)]
   ! 4. unposed
   call fd_closure_2d(cv, lines, lines, [3_I4P, 3_I4P], ch, status=st, ilw=.true.)
   allocate(vf(2, ch%n), vi(2, 4, ch%n))
   call transfer_to_closure(cv, ch, vf, vertex_field=vel, ilw_values=vi)
   e = 0._R8P ; nslots = 0
   do i = 1, ch%n
      e = max(e, maxval(abs(vf(:, i) - matmul(D2, matmul(ai, ch%foot(:, i) - B2)))))
      do k = 1, 4
         if (ch%ilw_element(k, i) == 0) cycle
         y = ch%points(:, i) ; a = (k + 1) / 2 ; y(a) = ch%ilw_t(k, i) ; nslots = nslots + 1
         e = max(e, maxval(abs(vi(:, k, i) - matmul(D2, matmul(ai, y - B2)))))
      enddo
   enddo
   ok(1) = st == STATUS_OK .and. ch%n > 0 .and. nslots > 0 .and. e <= TOL * scale
   print '(A,L1,A,I0,A,I0,A,ES9.2)', '4. 2-D feet and ILW crossings: ', ok(1), '  ghosts ', ch%n, '  crossings ', &
         nslots, '  max error ', e
   ! 5. posed
   pose = pose_2d(angle=0.4_R8P, translation=[0.15_R8P, -0.05_R8P]) ; om = 0.6_R8P
   call fd_closure_2d(cv, lines, lines, [3_I4P, 3_I4P], ch, status=st, pose=pose, linear_velocity=[0.1_R8P, -0.2_R8P], &
                      angular_velocity=om)
   deallocate(vf) ; allocate(vf(2, ch%n))
   call transfer_to_closure(cv, ch, vf, vertex_field=vel, pose=pose)
   r = pose%r ; e = 0._R8P
   do i = 1, ch%n
      y = matmul(transpose(r), ch%foot(:, i) - pose%t)
      w = ch%velocity(:, i) + matmul(r, vf(:, i))
      q = ch%foot(:, i) - pose%t
      e = max(e, maxval(abs(w - ([0.1_R8P, -0.2_R8P] + om * [-q(2), q(1)] + matmul(r, matmul(D2, matmul(ai, y - B2)))))))
   enddo
   ok(2) = st == STATUS_OK .and. ch%n > 0 .and. e <= TOL * scale
   print '(A,L1,A,I0,A,ES9.2)', '5. 2-D posed, rigid + deformation: ', ok(2), '  ghosts ', ch%n, '  max error ', e
   ! 6. device transfer on a resident table
   call fd_closure_2d(cv, lines, lines, [3_I4P, 3_I4P], ch, ilw=.true.)
   call cv%enter_device
   call fd_closure_2d(cv, lines, lines, [3_I4P, 3_I4P], cr, ilw=.true., resident=.true.)
   deallocate(vf, vi) ; allocate(vf(2, ch%n), vi(2, 4, ch%n), wf(2, ch%n), wi(2, 4, ch%n))
   call transfer_to_closure(cv, ch, vf, vertex_field=vel, ilw_values=vi)
   call transfer_to_closure(cv, cr, wf, vertex_field=vel, ilw_values=wi, device=.true.)
   ok(3) = count(vf /= wf) + count(vi /= wi) == 0 .and. ch%n == cr%n
   print '(A,L1)', '6. 2-D device transfer on a resident table = host: ', ok(3)
   call ib_closure_reset(cr)
   call cv%exit_device
   endsubroutine case_2d

   pure function inv3(m) result(r)
   !< Inverse of a 3x3 matrix by its adjugate.
   real(R8P), intent(in) :: m(3, 3)
   real(R8P)             :: r(3, 3)

   r(1, 1) = m(2, 2) * m(3, 3) - m(2, 3) * m(3, 2) ; r(1, 2) = m(1, 3) * m(3, 2) - m(1, 2) * m(3, 3)
   r(1, 3) = m(1, 2) * m(2, 3) - m(1, 3) * m(2, 2) ; r(2, 1) = m(2, 3) * m(3, 1) - m(2, 1) * m(3, 3)
   r(2, 2) = m(1, 1) * m(3, 3) - m(1, 3) * m(3, 1) ; r(2, 3) = m(1, 3) * m(2, 1) - m(1, 1) * m(2, 3)
   r(3, 1) = m(2, 1) * m(3, 2) - m(2, 2) * m(3, 1) ; r(3, 2) = m(1, 2) * m(3, 1) - m(1, 1) * m(3, 2)
   r(3, 3) = m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1)
   r = r / (m(1, 1) * r(1, 1) + m(1, 2) * r(2, 1) + m(1, 3) * r(3, 1))
   endfunction inv3

   pure function cross(a, b) result(c)
   !< a x b.
   real(R8P), intent(in) :: a(3), b(3)
   real(R8P)             :: c(3)

   c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
   endfunction cross
endprogram fossil_test_deforming_velocity
