!< FOSSIL validation & OpenACC GPU parity suite against AMOS analytical and Clenshaw-embedded PDE/geometry oracles.
module fossil_val_amos_kernels
!< Module-level (non-contained) OpenACC device and host parity kernels calling AMOS `!$acc routine seq` procedures.
use amos, only : amos_params_t, amos_levelset_ellipsoid, amos_mms_ns_ib_surface_traction, amos_ode_bl_primitive
use penf, only : I4P, R8P

implicit none
private
public :: eval_ellipsoid_feet_cpu, eval_ellipsoid_feet_gpu
public :: eval_ns_ib_traction_cpu, eval_ns_ib_traction_gpu
public :: eval_ode_bl_probes_cpu, eval_ode_bl_probes_gpu

contains
   subroutine eval_ellipsoid_feet_cpu(n, pts, a, b, c, phi_out, nrm_out)
   !< Host reference loop evaluating `amos_levelset_ellipsoid` at `n` body-frame foot points.
   integer(I4P), intent(in)  :: n
   real(R8P),    intent(in)  :: pts(3, n), a, b, c
   real(R8P),    intent(out) :: phi_out(n), nrm_out(3, n)
   real(R8P)                 :: gphi(3), nvec(3), gnorm
   integer(I4P)              :: i

   do i = 1_I4P, n
      call amos_levelset_ellipsoid(pts(1, i), pts(2, i), pts(3, i), 0.0_R8P, 0.0_R8P, 0.0_R8P, a, b, c, &
                                   phi_out(i), gphi, nvec, gnorm)
      nrm_out(1, i) = nvec(1)
      nrm_out(2, i) = nvec(2)
      nrm_out(3, i) = nvec(3)
   enddo
   endsubroutine eval_ellipsoid_feet_cpu

   subroutine eval_ellipsoid_feet_gpu(n, pts, a, b, c, phi_out, nrm_out)
   !< OpenACC device loop evaluating `amos_levelset_ellipsoid` (`!$acc routine seq`) at `n` body-frame foot points.
   integer(I4P), intent(in)  :: n
   real(R8P),    intent(in)  :: pts(3, n), a, b, c
   real(R8P),    intent(out) :: phi_out(n), nrm_out(3, n)
   real(R8P)                 :: px, py, pz, phi_v, gphi(3), nvec(3), gnorm
   integer(I4P)              :: i

   !$acc parallel loop gang vector copyin(pts) copyout(phi_out, nrm_out) private(px, py, pz, phi_v, gphi, nvec, gnorm)
   do i = 1_I4P, n
      px = pts(1, i)
      py = pts(2, i)
      pz = pts(3, i)
      call amos_levelset_ellipsoid(px, py, pz, 0.0_R8P, 0.0_R8P, 0.0_R8P, a, b, c, phi_v, gphi, nvec, gnorm)
      phi_out(i)    = phi_v
      nrm_out(1, i) = nvec(1)
      nrm_out(2, i) = nvec(2)
      nrm_out(3, i) = nvec(3)
   enddo
   !$acc end parallel loop
   endsubroutine eval_ellipsoid_feet_gpu

   subroutine eval_ns_ib_traction_cpu(n, pts, t_eval, params, p_out, tau_out, dtn_out)
   !< Host reference loop evaluating `amos_mms_ns_ib_surface_traction` at `n` load sample points.
   integer(I4P),        intent(in)  :: n
   real(R8P),           intent(in)  :: pts(3, n), t_eval
   type(amos_params_t), intent(in)  :: params
   real(R8P),           intent(out) :: p_out(n), tau_out(3, n), dtn_out(n)
   real(R8P)                        :: tau_loc(3)
   integer(I4P)                     :: i

   do i = 1_I4P, n
      call amos_mms_ns_ib_surface_traction(pts(1, i), pts(2, i), pts(3, i), t_eval, params, &
                                           p_out(i), tau_loc, dtn_out(i))
      tau_out(1, i) = tau_loc(1)
      tau_out(2, i) = tau_loc(2)
      tau_out(3, i) = tau_loc(3)
   enddo
   endsubroutine eval_ns_ib_traction_cpu

   subroutine eval_ns_ib_traction_gpu(n, pts, t_eval, params, p_out, tau_out, dtn_out)
   !< OpenACC device loop evaluating `amos_mms_ns_ib_surface_traction` (`!$acc routine seq`) at `n` load sample points.
   integer(I4P),        intent(in)  :: n
   real(R8P),           intent(in)  :: pts(3, n), t_eval
   type(amos_params_t), intent(in)  :: params
   real(R8P),           intent(out) :: p_out(n), tau_out(3, n), dtn_out(n)
   real(R8P)                        :: px, py, pz, p_loc, dtn_loc, tau_loc(3)
   integer(I4P)                     :: i

   !$acc parallel loop gang vector copyin(pts, params) copyout(p_out, tau_out, dtn_out) &
   !$acc& private(px, py, pz, p_loc, dtn_loc, tau_loc)
   do i = 1_I4P, n
      px = pts(1, i)
      py = pts(2, i)
      pz = pts(3, i)
      call amos_mms_ns_ib_surface_traction(px, py, pz, t_eval, params, p_loc, tau_loc, dtn_loc)
      p_out(i)      = p_loc
      tau_out(1, i) = tau_loc(1)
      tau_out(2, i) = tau_loc(2)
      tau_out(3, i) = tau_loc(3)
      dtn_out(i)    = dtn_loc
   enddo
   !$acc end parallel loop
   endsubroutine eval_ns_ib_traction_gpu

   subroutine eval_ode_bl_probes_cpu(n, probes, params, state_out)
   !< Host reference loop evaluating `amos_ode_bl_primitive` at `n` closure probe coordinates.
   integer(I4P),        intent(in)  :: n
   real(R8P),           intent(in)  :: probes(3, n)
   type(amos_params_t), intent(in)  :: params
   real(R8P),           intent(out) :: state_out(6, n)
   real(R8P)                        :: rho, u, v, w, pr, temp
   integer(I4P)                     :: i

   do i = 1_I4P, n
      call amos_ode_bl_primitive(probes(1, i), probes(2, i), probes(3, i), params, rho, u, v, w, pr, temp)
      state_out(1, i) = rho
      state_out(2, i) = u
      state_out(3, i) = v
      state_out(4, i) = w
      state_out(5, i) = pr
      state_out(6, i) = temp
   enddo
   endsubroutine eval_ode_bl_probes_cpu

   subroutine eval_ode_bl_probes_gpu(n, probes, params, state_out)
   !< OpenACC device loop evaluating `amos_ode_bl_primitive` (`!$acc routine seq`) at `n` closure probe coordinates.
   integer(I4P),        intent(in)  :: n
   real(R8P),           intent(in)  :: probes(3, n)
   type(amos_params_t), intent(in)  :: params
   real(R8P),           intent(out) :: state_out(6, n)
   real(R8P)                        :: px, py, pz, rho, u, v, w, pr, temp
   integer(I4P)                     :: i

   !$acc parallel loop gang vector copyin(probes, params) copyout(state_out) &
   !$acc& private(px, py, pz, rho, u, v, w, pr, temp)
   do i = 1_I4P, n
      px = probes(1, i)
      py = probes(2, i)
      pz = probes(3, i)
      call amos_ode_bl_primitive(px, py, pz, params, rho, u, v, w, pr, temp)
      state_out(1, i) = rho
      state_out(2, i) = u
      state_out(3, i) = v
      state_out(4, i) = w
      state_out(5, i) = pr
      state_out(6, i) = temp
   enddo
   !$acc end parallel loop
   endsubroutine eval_ode_bl_probes_gpu
endmodule fossil_val_amos_kernels

program fossil_val_amos
!< Tier-2 multi-grid Code Verification, 4-grid non-tautological Roache Solution Verification, internal invariant
!< synthesis, and OpenACC GPU parity suite pairing FOSSIL with AMOS (`amos_levelsets`, `amos_mms_ns_ib`, `amos_ode_bl`).
!<
!< When invoked with `<report_dir>` as the first CLI argument (or `FOSSIL_REPORT_DIR` in the environment), emits CSV
!< datasets consumed programmatically by `docs/scripts/make_vv_tables.py` and `docs/scripts/make_vv_figures.py`:
!<   - `<report_dir>/amos-geom-vv.csv`
!<   - `<report_dir>/amos-closure-vv.csv`
!<   - `<report_dir>/amos-loads-codevv.csv`
!<   - `<report_dir>/amos-loads-solvv.csv`
!<   - `<report_dir>/amos-gpu-parity.csv` (under `_OPENACC`) or `amos-cpu-parity.csv`
!<   - `<report_dir>/internal-vv.csv`
use amos,                    only : AMOS_PI, AMOS_TWO_PI, AMOS_VISC_SUTHERLAND, AMOS_WALL_ISOTHERMAL, AMOS_WALL_ADIABATIC, &
                                    AMOS_BL_M2P0_SUTH_ISO, amos_params_t, amos_default_params, amos_gl4_point, &
                                    amos_gl4_weight, amos_levelset_sphere, amos_levelset_ellipsoid, &
                                    amos_mms_ns_ib_primitive, amos_mms_ns_ib_surface_traction, &
                                    amos_mms_ns_ib_exact_sphere_loads, amos_ode_bl_frame, amos_ode_bl_primitive
use fossil,                  only : surface_stl_object, curve_object, facet_object, rigid_pose_t, pose_from_axis_angle, &
                                    to_body, to_world, rotate, ib_closure_t, fd_closure_3d, fd_closure_2d, &
                                    ib_closure_mismatches, ib_closure_reset, load_samples_t, load_samples_3d, &
                                    load_samples_mismatches, load_samples_reset, integrate_loads, cut_cells_3d_t, &
                                    cut_cells_3d, cut_cells_3d_device, cut_walls_3d_t, cut_walls_reset, cut_walls_gyration, &
                                    cut_loads_3d, STATUS_OK
use fossil_device_map,       only : device_map_size
use fossil_val_amos_kernels, only : eval_ellipsoid_feet_cpu, eval_ellipsoid_feet_gpu, &
                                    eval_ns_ib_traction_cpu, eval_ns_ib_traction_gpu, &
                                    eval_ode_bl_probes_cpu, eval_ode_bl_probes_gpu
use iso_fortran_env,         only : int64
use penf,                    only : I4P, R8P
use vecfor,                  only : vector_R8P

implicit none

real(R8P), parameter :: R_SPH = 0.45_R8P
real(R8P), parameter :: ELL_A = 0.55_R8P, ELL_B = 0.42_R8P, ELL_C = 0.33_R8P
character(len=512)   :: report_dir
logical              :: write_csv, ok

ok = .true.
call resolve_report_dir(report_dir, write_csv)

print '(A)', '=== FOSSIL x AMOS Multi-Grid V&V and OpenACC Parity Suite ==='
if (write_csv) print '(A)', 'CSV report directory: '//trim(report_dir)

call run_geometry_code_vv(report_dir, write_csv, ok)
call run_closure_code_vv(report_dir, write_csv, ok)
call run_loads_code_and_solution_vv(report_dir, write_csv, ok)
call run_internal_vv(report_dir, write_csv, ok)
call run_device_and_amos_gpu_parity(report_dir, write_csv, ok)
call check('device_map_size() == 0 at validation suite exit', device_map_size() == 0_I4P, ok)

print '(A,L1)', 'Are all tests passed? ', ok
if (.not. ok) error stop 1

contains
   subroutine resolve_report_dir(dir_out, enabled)
   !< Resolve optional CSV output directory from CLI arg 1 or `FOSSIL_REPORT_DIR`.
   character(len=*), intent(out) :: dir_out
   logical,          intent(out) :: enabled
   integer(I4P)                  :: n_args, l_val, st_env

   dir_out = ''
   enabled = .false.
   n_args  = command_argument_count()
   if (n_args >= 1_I4P) then
      call get_command_argument(1_I4P, dir_out, length=l_val)
      if (l_val > 0_I4P) enabled = .true.
   else
      call get_environment_variable('FOSSIL_REPORT_DIR', dir_out, length=l_val, status=st_env)
      if (st_env == 0_I4P .and. l_val > 0_I4P) enabled = .true.
   endif
   endsubroutine resolve_report_dir

   ! -------------------------------------------------------------------------
   ! 1. Multi-grid 3-D Level-Set Geometry, Curvature & Cut-Cell Code V&V
   ! -------------------------------------------------------------------------

   subroutine run_geometry_code_vv(rep_dir, do_csv, ok_all)
   !< 4-level refinement (`r = 2`) on sphere & posed triaxial ellipsoid: SDF, normal, Weingarten curvatures, cut-cells.
   character(len=*), intent(in)    :: rep_dir
   logical,          intent(in)    :: do_csv
   logical,          intent(inout) :: ok_all
   integer(I4P), parameter         :: NL = 4_I4P, NQ = 384_I4P
   real(R8P),    parameter         :: GOLDEN = 2.39996322972865332_R8P
   type(surface_stl_object)        :: sph, ell, ell_cut
   type(facet_object), allocatable :: fc(:)
   type(rigid_pose_t)              :: pose
   type(cut_cells_3d_t)            :: cut
   type(cut_walls_3d_t)            :: walls
   type(vector_R8P)                :: pts_s(NQ), pts_e(NQ)
   real(R8P)                       :: dist(NQ), foot(3, NQ), nrm(3, NQ), pk(2, NQ), pd(3, 2, NQ)
   real(R8P), allocatable          :: x(:), y(:), z(:)
   real(R8P)                       :: h_sph(NL), h_ell(NL), e_sd_s(NL), e_nr_s(NL), e_kv_s(NL)
   real(R8P)                       :: e_sd_e(NL), e_nr_e(NL), e_kv_e(NL), e_vol(NL), e_area(NL), h_cut(NL)
   integer(I4P)                    :: n_fac(NL)
   real(R8P)                       :: sag, mu, rxy, az, rad, xb(3), xw(3), xg(3), nw_ex(3)
   real(R8P)                       :: phi, gphi(3), nb_ex(3), gnorm, k1_ex, k2_ex, sc_ell, dk
   real(R8P)                       :: v_exact, a_exact, dx, v_solid
   integer(I4P)                    :: k, i, st, n_grid, u_csv

   print '(A)', '--- 1. 3-D Sphere & Posed Triaxial-Ellipsoid Geometry/Cut-Cell Code V&V ---'
   pose    = pose_from_axis_angle([1.0_R8P, -2.0_R8P, 1.5_R8P], 0.42_R8P, [0.09_R8P, -0.06_R8P, 0.04_R8P])
   v_exact = (4.0_R8P / 3.0_R8P) * AMOS_PI * ELL_A * ELL_B * ELL_C
   a_exact = exact_ellipsoid_area_gl4(ELL_A, ELL_B, ELL_C)

   do i = 1_I4P, NQ
      mu  = 1.0_R8P - (2.0_R8P * (real(i, R8P) - 0.5_R8P)) / real(NQ, R8P)
      rxy = sqrt(max(0.0_R8P, 1.0_R8P - mu * mu))
      az  = real(i - 1_I4P, R8P) * GOLDEN
      rad = merge(0.74_R8P, 1.26_R8P, mod(i, 3_I4P) == 0_I4P)
      pts_s(i) = vector_R8P(rad * R_SPH * rxy * cos(az), rad * R_SPH * rxy * sin(az), rad * R_SPH * mu)
      xb  = [rad * ELL_A * rxy * cos(az), rad * ELL_B * rxy * sin(az), rad * ELL_C * mu]
      xw  = to_world(pose, xb)
      pts_e(i) = vector_R8P(xw(1), xw(2), xw(3))
   enddo

   u_csv = -1_I4P
   if (do_csv) then
      open(newunit=u_csv, file=trim(rep_dir)//'/amos-geom-vv.csv', status='replace', action='write')
      write(u_csv, '(A)') 'family,quantity,norm,level,facets,h_eff,error,design_order'
   endif

   do k = 1_I4P, NL
      ! Sphere subdivision k (1..4 -> 80..5120 facets)
      call build_ellipsoid_icosphere(k, R_SPH, R_SPH, R_SPH, fc, h_sph(k), sag)
      n_fac(k) = size(fc, kind=I4P)
      call sph%adopt_facets(facets=fc)
      call sph%build_curvature(status=st)
      call check('geom sphere build_curvature STATUS_OK', st == STATUS_OK, ok_all)
      call sph%query_many(points=pts_s, distances=dist, closest_points=foot, normals=nrm, &
                          principal_curvatures=pk, principal_directions=pd, status=st)

      e_sd_s(k) = 0.0_R8P
      e_nr_s(k) = 0.0_R8P
      e_kv_s(k) = 0.0_R8P
      do i = 1_I4P, NQ
         xb  = [pts_s(i)%x, pts_s(i)%y, pts_s(i)%z]
         rad = vec_norm(xb)
         call amos_levelset_sphere(xb(1), xb(2), xb(3), 0.0_R8P, 0.0_R8P, 0.0_R8P, R_SPH, phi, gphi, nb_ex, gnorm)
         e_sd_s(k) = max(e_sd_s(k), abs(dist(i) - (rad - R_SPH)))
         e_nr_s(k) = max(e_nr_s(k), vec_norm(nrm(:, i) - nb_ex))
         dk        = max(abs(pk(1, i) * R_SPH - 1.0_R8P), abs(pk(2, i) * R_SPH - 1.0_R8P))
         e_kv_s(k) = e_kv_s(k) + dk * dk
      enddo
      e_kv_s(k) = sqrt(e_kv_s(k) / real(NQ, R8P))

      ! Posed triaxial ellipsoid subdivision k (1..4 -> 80..5120 facets)
      call build_ellipsoid_icosphere(k, ELL_A, ELL_B, ELL_C, fc, h_ell(k), sag)
      call ell%adopt_facets(facets=fc)
      call ell%build_curvature(status=st)
      call check('geom ellipsoid build_curvature STATUS_OK', st == STATUS_OK, ok_all)
      call ell%query_many(points=pts_e, distances=dist, closest_points=foot, normals=nrm, &
                          pose=pose, principal_curvatures=pk, principal_directions=pd, status=st)

      e_sd_e(k) = 0.0_R8P
      e_nr_e(k) = 0.0_R8P
      e_kv_e(k) = 0.0_R8P
      do i = 1_I4P, NQ
         xb = to_body(pose, foot(:, i))
         call amos_levelset_ellipsoid(xb(1), xb(2), xb(3), 0.0_R8P, 0.0_R8P, 0.0_R8P, &
                                      ELL_A, ELL_B, ELL_C, phi, gphi, nb_ex, gnorm)
         e_sd_e(k) = max(e_sd_e(k), abs(phi) / gnorm)
         sc_ell    = sqrt((xb(1) / ELL_A)**2 + (xb(2) / ELL_B)**2 + (xb(3) / ELL_C)**2)
         xg        = xb / sc_ell
         call amos_levelset_ellipsoid(xg(1), xg(2), xg(3), 0.0_R8P, 0.0_R8P, 0.0_R8P, &
                                      ELL_A, ELL_B, ELL_C, phi, gphi, nb_ex, gnorm)
         nw_ex     = rotate(pose, nb_ex)
         e_nr_e(k) = max(e_nr_e(k), vec_norm(nrm(:, i) - nw_ex))
         call ellipsoid_principal_curvatures(xg, ELL_A, ELL_B, ELL_C, k1_ex, k2_ex)
         dk        = max(abs(pk(1, i) - k1_ex), abs(pk(2, i) - k2_ex)) / k1_ex
         e_kv_e(k) = e_kv_e(k) + dk * dk
      enddo
      e_kv_e(k) = sqrt(e_kv_e(k) / real(NQ, R8P))

      ! 3-D cut-cell solid volume and wet surface area on coupled grid N = 8 * 2^(k-1)
      n_grid    = 8_I4P * (2_I4P**(k - 1_I4P))
      h_cut(k)  = 1.60_R8P / real(n_grid, R8P)
      dx        = h_cut(k)
      ell_cut   = ell
      call ell_cut%move(pose)
      x = uniform_line(-0.80_R8P, 0.80_R8P, n_grid)
      y = uniform_line(-0.80_R8P, 0.80_R8P, n_grid)
      z = uniform_line(-0.80_R8P, 0.80_R8P, n_grid)
      call cut_cells_3d(ell_cut, x, y, z, cut, status=st, walls=walls)
      call check('geom ellipsoid cut_cells_3d STATUS_OK', st == STATUS_OK, ok_all)
      v_solid   = (1.60_R8P**3) - sum(cut%alpha) * (dx**3)
      e_vol(k)  = abs(v_solid - v_exact) / v_exact
      e_area(k) = abs(sum(walls%wet_area(1:walls%n)) - a_exact) / a_exact
      call cut_walls_reset(walls)
   enddo

   if (u_csv /= -1_I4P) then
      do k = 1_I4P, NL
         call write_geom_row(u_csv, 'sphere_geom',    'sdf_sag',        'Linf',    k, n_fac(k), h_sph(k), e_sd_s(k), 2.0_R8P)
         call write_geom_row(u_csv, 'sphere_geom',    'normal_tilt',    'Linf',    k, n_fac(k), h_sph(k), e_nr_s(k), 1.0_R8P)
         call write_geom_row(u_csv, 'sphere_geom',    'principal_curv', 'L2',      k, n_fac(k), h_sph(k), e_kv_s(k), 2.0_R8P)
         call write_geom_row(u_csv, 'ellipsoid_geom', 'sdf_foot_sag',   'Linf',    k, n_fac(k), h_ell(k), e_sd_e(k), 2.0_R8P)
         call write_geom_row(u_csv, 'ellipsoid_geom', 'normal_tilt',    'Linf',    k, n_fac(k), h_ell(k), e_nr_e(k), 1.0_R8P)
         call write_geom_row(u_csv, 'ellipsoid_geom', 'principal_curv', 'L2',      k, n_fac(k), h_ell(k), e_kv_e(k), 2.0_R8P)
         call write_geom_row(u_csv, 'ellipsoid_cut',  'solid_volume',   'rel_err', k, n_fac(k), h_cut(k), e_vol(k),  2.0_R8P)
         call write_geom_row(u_csv, 'ellipsoid_cut',  'wetted_area',    'rel_err', k, n_fac(k), h_cut(k), e_area(k), 2.0_R8P)
      enddo
      close(u_csv)
   endif

   call check('sphere SDF sag order >= 1.85', obs_order(e_sd_s(NL - 1), e_sd_s(NL), h_sph(NL - 1), h_sph(NL)) >= 1.85_R8P, ok_all)
   call check('sphere normal tilt order >= 0.90', &
              obs_order(e_nr_s(NL - 1), e_nr_s(NL), h_sph(NL - 1), h_sph(NL)) >= 0.90_R8P, ok_all)
   call check('sphere principal curvature L2 order >= 1.75', &
              obs_order(e_kv_s(NL - 1), e_kv_s(NL), h_sph(NL - 1), h_sph(NL)) >= 1.75_R8P, ok_all)
   call check('posed ellipsoid foot sag order >= 1.85', &
              obs_order(e_sd_e(NL - 1), e_sd_e(NL), h_ell(NL - 1), h_ell(NL)) >= 1.85_R8P, ok_all)
   call check('posed ellipsoid principal curvature L2 order >= 1.70', &
              obs_order(e_kv_e(NL - 1), e_kv_e(NL), h_ell(NL - 1), h_ell(NL)) >= 1.70_R8P, ok_all)
   call check('posed ellipsoid cut-cell volume order >= 1.85', &
              obs_order(e_vol(NL - 1), e_vol(NL), h_cut(NL - 1), h_cut(NL)) >= 1.85_R8P, ok_all)
   call check('posed ellipsoid cut-cell wet area order >= 1.85', &
              obs_order(e_area(NL - 1), e_area(NL), h_cut(NL - 1), h_cut(NL)) >= 1.85_R8P, ok_all)
   endsubroutine run_geometry_code_vv

   ! -------------------------------------------------------------------------
   ! 2. Multi-grid 3-D Curved Navier-Stokes IB & Supersonic BL Ghost Closures
   ! -------------------------------------------------------------------------

   subroutine run_closure_code_vv(rep_dir, do_csv, ok_all)
   !< 4-level refinement (`r = 2`) of `fd_closure_3d` on `amos_mms_ns_ib` (exact vs faceted `h_s = c h`) and `amos_ode_bl`.
   character(len=*), intent(in)    :: rep_dir
   logical,          intent(in)    :: do_csv
   logical,          intent(inout) :: ok_all
   integer(I4P), parameter         :: NL = 4_I4P, NM = 3_I4P
   type(surface_stl_object)        :: sph, plate
   type(facet_object), allocatable :: fc(:)
   type(ib_closure_t)              :: cl, cl_bl
   type(amos_params_t)             :: p_iso, p_adi, p_bl
   real(R8P), allocatable          :: xs(:), ys(:), zs(:)
   real(R8P), allocatable          :: u_iso(:,:,:), t_iso(:,:,:), t_adi(:,:,:), us_bl(:,:,:), tm_bl(:,:,:)
   real(R8P)                       :: h_ns(NL), e_ex(NM, 3, NL), e_ch(3, NL), h_bl(NL), e_bl(NM, 2, NL)
   integer(I4P)                    :: n_gh_ns(NL), n_gh_bl(NL)
   real(R8P)                       :: h, b_box, h_s, sag, t_eval, rho, u, v, w, pr, temp, p_loc, tau_loc(3), dtn_loc
   real(R8P)                       :: p_pt(3), nrm_ex(3), foot_ex(3), eta_ex, prb_ex(3, NM), pw(3)
   real(R8P)                       :: tn(0:NM), fv(0:NM), ui4(NM), ui5(NM), ui(NM), q_val, l0
   real(R8P)                       :: e_s(3), e_n(3), e_b(3), y_wall, c_win(3), us_exact, tm_exact
   integer(I4P)                    :: cel_ex(3, NM), k, ng, i, j, kk, g, m, np_st, n_bad, st, u_csv
   logical                         :: bad

   print '(A)', '--- 2. 3-D Curved NS-IB & Supersonic Clenshaw BL Ghost-Closure Code V&V ---'
   t_eval         = 0.25_R8P
   p_iso          = amos_default_params()
   p_iso%cx       = 0.0_R8P
   p_iso%cy       = 0.0_R8P
   p_iso%cz       = 0.0_R8P
   p_iso%geom_a   = R_SPH
   p_iso%geom_b   = R_SPH
   p_iso%geom_c   = R_SPH
   p_iso%t_wall   = 1.25_R8P
   p_iso%visc_law = AMOS_VISC_SUTHERLAND
   p_iso%wall_bc  = AMOS_WALL_ISOTHERMAL
   p_adi          = p_iso
   p_adi%wall_bc  = AMOS_WALL_ADIABATIC

   e_ex  = 0.0_R8P
   e_ch  = 0.0_R8P
   e_bl  = 0.0_R8P
   n_bad = 0_I4P

   do k = 1_I4P, NL
      call build_ellipsoid_icosphere(1_I4P + k, R_SPH, R_SPH, R_SPH, fc, h_s, sag)
      call sph%adopt_facets(facets=fc)

      h       = R_SPH / (5.0_R8P * real(2_I4P**(k - 1_I4P), R8P))
      h_ns(k) = h
      b_box   = R_SPH + 0.03_R8P + 8.0_R8P * h
      ng      = ceiling(2.0_R8P * b_box / h) + 1_I4P
      xs      = [(-b_box + real(i - 1_I4P, R8P) * h + 0.0371_R8P * h, i = 1_I4P, ng)]
      ys      = [(-b_box + real(i - 1_I4P, R8P) * h + 0.0613_R8P * h, i = 1_I4P, ng)]
      zs      = [(-b_box + real(i - 1_I4P, R8P) * h + 0.0829_R8P * h, i = 1_I4P, ng)]

      call fd_closure_3d(sph, xs, ys, zs, [1_I4P, 1_I4P, 1_I4P], cl, status=st, &
                         lengths=h * [1.0_R8P, 2.0_R8P, 3.0_R8P])
      call check('closure sphere fd_closure_3d STATUS_OK', st == STATUS_OK .and. cl%n > 0_I4P, ok_all)
      n_gh_ns(k) = cl%n

      if (allocated(u_iso)) deallocate(u_iso, t_iso, t_adi)
      allocate(u_iso(ng, ng, ng), t_iso(ng, ng, ng), t_adi(ng, ng, ng))
      do kk = 1_I4P, ng
         do j = 1_I4P, ng
            do i = 1_I4P, ng
               call amos_mms_ns_ib_primitive(xs(i), ys(j), zs(kk), t_eval, p_iso, rho, u, v, w, pr, temp)
               u_iso(i, j, kk) = u
               t_iso(i, j, kk) = temp
               call amos_mms_ns_ib_primitive(xs(i), ys(j), zs(kk), t_eval, p_adi, rho, u, v, w, pr, temp)
               t_adi(i, j, kk) = temp
            enddo
         enddo
      enddo

      tn(0)    = 0.0_R8P
      tn(1:NM) = cl%lengths(1:NM)
      do g = 1_I4P, cl%n
         p_pt    = cl%points(:, g)
         nrm_ex  = p_pt / vec_norm(p_pt)
         foot_ex = R_SPH * nrm_ex
         eta_ex  = vec_norm(p_pt) - R_SPH
         do m = 1_I4P, NM
            prb_ex(:, m) = foot_ex + cl%lengths(m) * nrm_ex
            cel_ex(1, m) = locate_cell(xs, prb_ex(1, m))
            cel_ex(2, m) = locate_cell(ys, prb_ex(2, m))
            cel_ex(3, m) = locate_cell(zs, prb_ex(3, m))
         enddo

         ! Exact-geometry regime: orders m + 1 in {2, 3, 4}
         bad = .false.
         do m = 1_I4P, NM
            ui4(m) = interp_3d(xs, ys, zs, u_iso, prb_ex(:, m), cel_ex(:, m), 4_I4P, bad)
            ui5(m) = interp_3d(xs, ys, zs, u_iso, prb_ex(:, m), cel_ex(:, m), 5_I4P, bad)
         enddo
         if (bad) then
            n_bad = n_bad + 1_I4P
            cycle
         endif
         call amos_mms_ns_ib_primitive(p_pt(1), p_pt(2), p_pt(3), t_eval, p_iso, rho, u, v, w, pr, temp)
         do m = 1_I4P, NM
            ui = merge(ui5, ui4, m == 3_I4P)
            fv(0)    = 0.0_R8P
            fv(1:m)  = ui(1:m)
            call lagrange_eval(tn(0:m), fv(0:m), eta_ex, q_val, l0)
            e_ex(m, 1, k) = max(e_ex(m, 1, k), abs(q_val - u))
         enddo

         do m = 1_I4P, NM
            ui4(m) = interp_3d(xs, ys, zs, t_iso, prb_ex(:, m), cel_ex(:, m), 4_I4P, bad)
            ui5(m) = interp_3d(xs, ys, zs, t_iso, prb_ex(:, m), cel_ex(:, m), 5_I4P, bad)
         enddo
         do m = 1_I4P, NM
            ui = merge(ui5, ui4, m == 3_I4P)
            fv(0)    = p_iso%t_wall
            fv(1:m)  = ui(1:m)
            call lagrange_eval(tn(0:m), fv(0:m), eta_ex, q_val, l0)
            e_ex(m, 2, k) = max(e_ex(m, 2, k), abs(q_val - temp))
         enddo

         do m = 1_I4P, NM
            ui4(m) = interp_3d(xs, ys, zs, t_adi, prb_ex(:, m), cel_ex(:, m), 4_I4P, bad)
            ui5(m) = interp_3d(xs, ys, zs, t_adi, prb_ex(:, m), cel_ex(:, m), 5_I4P, bad)
         enddo
         call amos_mms_ns_ib_primitive(p_pt(1), p_pt(2), p_pt(3), t_eval, p_adi, rho, u, v, w, pr, temp)
         do m = 1_I4P, NM
            ui = merge(ui5, ui4, m == 3_I4P)
            q_val = neumann_eval(tn(1:m), ui(1:m), 0.0_R8P, eta_ex)
            e_ex(m, 3, k) = max(e_ex(m, 3, k), abs(q_val - temp))
         enddo

         ! Faceted h_s = c h regime (`m = 3`)
         bad = .false.
         pw  = R_SPH * cl%foot(:, g) / vec_norm(cl%foot(:, g))
         do m = 1_I4P, NM
            ui(m) = interp_3d(xs, ys, zs, u_iso, cl%probe(:, m, g), cl%probe_cell(:, m, g), 5_I4P, bad)
         enddo
         if (bad) then
            n_bad = n_bad + 1_I4P
            cycle
         endif
         call amos_mms_ns_ib_primitive(p_pt(1), p_pt(2), p_pt(3), t_eval, p_iso, rho, u, v, w, pr, temp)
         fv(0)    = 0.0_R8P
         fv(1:NM) = ui(1:NM)
         call lagrange_eval(tn, fv, cl%distance(g), q_val, l0)
         e_ch(1, k) = max(e_ch(1, k), abs(q_val - u))

         do m = 1_I4P, NM
            ui(m) = interp_3d(xs, ys, zs, t_iso, cl%probe(:, m, g), cl%probe_cell(:, m, g), 5_I4P, bad)
         enddo
         fv(0)    = p_iso%t_wall
         fv(1:NM) = ui(1:NM)
         call lagrange_eval(tn, fv, cl%distance(g), q_val, l0)
         e_ch(2, k) = max(e_ch(2, k), abs(q_val - temp))

         do m = 1_I4P, NM
            ui(m) = interp_3d(xs, ys, zs, t_adi, cl%probe(:, m, g), cl%probe_cell(:, m, g), 5_I4P, bad)
         enddo
         call amos_mms_ns_ib_surface_traction(pw(1), pw(2), pw(3), t_eval, p_adi, p_loc, tau_loc, dtn_loc)
         q_val = neumann_eval(tn(1:NM), ui(1:NM), dtn_loc, cl%distance(g))
         call amos_mms_ns_ib_primitive(p_pt(1), p_pt(2), p_pt(3), t_eval, p_adi, rho, u, v, w, pr, temp)
         e_ch(3, k) = max(e_ch(3, k), abs(q_val - temp))
      enddo
      call ib_closure_reset(cl)
   enddo

   ! 3-D-tilted M_inf = 2.0 Sutherland Clenshaw boundary layer on planar tilted wall inside smooth panel 2
   p_bl           = amos_default_params()
   p_bl%mode_id   = AMOS_BL_M2P0_SUTH_ISO
   p_bl%alpha_rot = 0.22_R8P
   p_bl%beta_rot  = -0.15_R8P
   p_bl%cx        = 0.0_R8P
   p_bl%cy        = 0.0_R8P
   p_bl%cz        = 0.0_R8P
   p_bl%lx        = 1.0_R8P
   p_bl%re_inf    = 50.0_R8P
   p_bl%t_ref     = 1.0_R8P
   p_bl%r_gas     = 1.0_R8P
   y_wall         = 0.130_R8P
   call amos_ode_bl_frame(alpha=p_bl%alpha_rot, beta=p_bl%beta_rot, e_s=e_s, e_n=e_n, e_b=e_b)
   call build_tilted_slab_offset(e_s, e_n, e_b, y_wall, plate)
   c_win = y_wall * e_n

   do k = 1_I4P, NL
      h       = 0.010_R8P / real(2_I4P**(k - 1_I4P), R8P)
      h_bl(k) = h
      b_box   = 7.5_R8P * h
      ng      = ceiling(2.0_R8P * b_box / h) + 1_I4P
      xs      = [(c_win(1) - b_box + real(i - 1_I4P, R8P) * h + 0.031_R8P * h, i = 1_I4P, ng)]
      ys      = [(c_win(2) - b_box + real(i - 1_I4P, R8P) * h + 0.053_R8P * h, i = 1_I4P, ng)]
      zs      = [(c_win(3) - b_box + real(i - 1_I4P, R8P) * h + 0.071_R8P * h, i = 1_I4P, ng)]

      call fd_closure_3d(plate, xs, ys, zs, [1_I4P, 1_I4P, 1_I4P], cl_bl, status=st, &
                         lengths=h * [1.0_R8P, 2.0_R8P, 3.0_R8P])
      call check('closure tilted BL fd_closure_3d STATUS_OK', st == STATUS_OK .and. cl_bl%n > 0_I4P, ok_all)
      n_gh_bl(k) = cl_bl%n

      if (allocated(us_bl)) deallocate(us_bl, tm_bl)
      allocate(us_bl(ng, ng, ng), tm_bl(ng, ng, ng))
      do kk = 1_I4P, ng
         do j = 1_I4P, ng
            do i = 1_I4P, ng
               call amos_ode_bl_primitive(xs(i), ys(j), zs(kk), p_bl, rho, u, v, w, pr, temp)
               us_bl(i, j, kk) = u * e_s(1) + v * e_s(2) + w * e_s(3)
               tm_bl(i, j, kk) = temp
            enddo
         enddo
      enddo

      tn(0)    = 0.0_R8P
      tn(1:NM) = cl_bl%lengths(1:NM)
      do g = 1_I4P, cl_bl%n
         if (dot_product(cl_bl%normal(:, g), e_n) < 0.99_R8P) cycle
         if (vec_norm(cl_bl%foot(:, g) - c_win) > 2.5_R8P * h) cycle
         bad = .false.
         do m = 1_I4P, NM
            np_st  = merge(5_I4P, 4_I4P, m == 3_I4P)
            ui4(m) = interp_3d(xs, ys, zs, us_bl, cl_bl%probe(:, m, g), cl_bl%probe_cell(:, m, g), 4_I4P, bad)
            ui5(m) = interp_3d(xs, ys, zs, us_bl, cl_bl%probe(:, m, g), cl_bl%probe_cell(:, m, g), 5_I4P, bad)
         enddo
         if (bad) then
            n_bad = n_bad + 1_I4P
            cycle
         endif
         call amos_ode_bl_primitive(cl_bl%foot(1, g), cl_bl%foot(2, g), cl_bl%foot(3, g), p_bl, rho, u, v, w, pr, temp)
         fv(0) = u * e_s(1) + v * e_s(2) + w * e_s(3)
         call amos_ode_bl_primitive(cl_bl%points(1, g), cl_bl%points(2, g), cl_bl%points(3, g), p_bl, rho, u, v, w, pr, temp)
         us_exact = u * e_s(1) + v * e_s(2) + w * e_s(3)
         tm_exact = temp
         do m = 1_I4P, NM
            ui      = merge(ui5, ui4, m == 3_I4P)
            fv(1:m) = ui(1:m)
            call lagrange_eval(tn(0:m), fv(0:m), cl_bl%distance(g), q_val, l0)
            e_bl(m, 1, k) = max(e_bl(m, 1, k), abs(q_val - us_exact))
         enddo

         do m = 1_I4P, NM
            ui4(m) = interp_3d(xs, ys, zs, tm_bl, cl_bl%probe(:, m, g), cl_bl%probe_cell(:, m, g), 4_I4P, bad)
            ui5(m) = interp_3d(xs, ys, zs, tm_bl, cl_bl%probe(:, m, g), cl_bl%probe_cell(:, m, g), 5_I4P, bad)
         enddo
         call amos_ode_bl_primitive(cl_bl%foot(1, g), cl_bl%foot(2, g), cl_bl%foot(3, g), p_bl, rho, u, v, w, pr, temp)
         fv(0) = temp
         do m = 1_I4P, NM
            ui      = merge(ui5, ui4, m == 3_I4P)
            fv(1:m) = ui(1:m)
            call lagrange_eval(tn(0:m), fv(0:m), cl_bl%distance(g), q_val, l0)
            e_bl(m, 2, k) = max(e_bl(m, 2, k), abs(q_val - tm_exact))
         enddo
      enddo
      call ib_closure_reset(cl_bl)
   enddo

   u_csv = -1_I4P
   if (do_csv) then
      open(newunit=u_csv, file=trim(rep_dir)//'/amos-closure-vv.csv', status='replace', action='write')
      write(u_csv, '(A)') 'regime,field_bc,probes_m,level,ghosts,h_eff,error,design_order'
      do k = 1_I4P, NL
         do m = 1_I4P, NM
            call write_closure_row(u_csv, 'exact_geom',   'ns_ib_u_dir',     m, k, n_gh_ns(k), h_ns(k), &
                                   e_ex(m, 1, k), real(m + 1_I4P, R8P))
            call write_closure_row(u_csv, 'exact_geom',   'ns_ib_T_iso_dir', m, k, n_gh_ns(k), h_ns(k), &
                                   e_ex(m, 2, k), real(m + 1_I4P, R8P))
            call write_closure_row(u_csv, 'exact_geom',   'ns_ib_T_adi_neu', m, k, n_gh_ns(k), h_ns(k), &
                                   e_ex(m, 3, k), real(m + 1_I4P, R8P))
            call write_closure_row(u_csv, 'planar_bl_m2', 'ode_bl_us_dir',   m, k, n_gh_bl(k), h_bl(k), &
                                   e_bl(m, 1, k), real(m + 1_I4P, R8P))
            call write_closure_row(u_csv, 'planar_bl_m2', 'ode_bl_T_dir',    m, k, n_gh_bl(k), h_bl(k), &
                                   e_bl(m, 2, k), real(m + 1_I4P, R8P))
         enddo
         call write_closure_row(u_csv, 'faceted_ch', 'ns_ib_u_dir',     3_I4P, k, n_gh_ns(k), h_ns(k), e_ch(1, k), 2.0_R8P)
         call write_closure_row(u_csv, 'faceted_ch', 'ns_ib_T_iso_dir', 3_I4P, k, n_gh_ns(k), h_ns(k), e_ch(2, k), 2.0_R8P)
         call write_closure_row(u_csv, 'faceted_ch', 'ns_ib_T_adi_neu', 3_I4P, k, n_gh_ns(k), h_ns(k), e_ch(3, k), 3.0_R8P)
      enddo
      close(u_csv)
   endif

   call check('closure all probe stencils inside block', n_bad == 0_I4P, ok_all)
   do m = 1_I4P, NM
      call check('exact_geom ns_ib_u_dir matches design order m + 1 within 0.35', &
                 abs(obs_order(e_ex(m, 1, NL - 1), e_ex(m, 1, NL), h_ns(NL - 1), h_ns(NL)) - real(m + 1_I4P, R8P)) <= 0.35_R8P, &
                 ok_all)
      call check('exact_geom ns_ib_T_iso_dir matches design order m + 1 within 0.35', &
                 abs(obs_order(e_ex(m, 2, NL - 1), e_ex(m, 2, NL), h_ns(NL - 1), h_ns(NL)) - real(m + 1_I4P, R8P)) <= 0.35_R8P, &
                 ok_all)
      call check('exact_geom ns_ib_T_adi_neu matches design order m + 1 within 0.35', &
                 abs(obs_order(e_ex(m, 3, NL - 1), e_ex(m, 3, NL), h_ns(NL - 1), h_ns(NL)) - real(m + 1_I4P, R8P)) <= 0.35_R8P, &
                 ok_all)
      call check('planar_bl_m2 ode_bl_us_dir matches design order m + 1 within 0.30', &
                 abs(obs_order(e_bl(m, 1, NL - 1), e_bl(m, 1, NL), h_bl(NL - 1), h_bl(NL)) - real(m + 1_I4P, R8P)) <= 0.30_R8P, &
                 ok_all)
   enddo
   call check('faceted_ch ns_ib_u_dir order >= 1.75', &
              obs_order(e_ch(1, NL - 1), e_ch(1, NL), h_ns(NL - 1), h_ns(NL)) >= 1.75_R8P, ok_all)
   call check('faceted_ch ns_ib_T_iso_dir order >= 1.75', &
              obs_order(e_ch(2, NL - 1), e_ch(2, NL), h_ns(NL - 1), h_ns(NL)) >= 1.75_R8P, ok_all)
   call check('faceted_ch ns_ib_T_adi_neu superconverges >= 2.75', &
              obs_order(e_ch(3, NL - 1), e_ch(3, NL), h_ns(NL - 1), h_ns(NL)) >= 2.75_R8P, ok_all)
   endsubroutine run_closure_code_vv

   ! -------------------------------------------------------------------------
   ! 3. Compressible Viscous & Heat-Transfer Surface Loads (Code VV & Sol VV)
   ! -------------------------------------------------------------------------

   subroutine run_loads_code_and_solution_vv(rep_dir, do_csv, ok_all)
   !< 4-level sphere Code-VV against `amos_mms_ns_ib_exact_sphere_loads` (FD q=1..3 & FV) and 4-grid Roache Solution-VV
   !< on both the sphere and a posed triaxial ellipsoid (`a /= b /= c`, no closed-form integral).
   character(len=*), intent(in)    :: rep_dir
   logical,          intent(in)    :: do_csv
   logical,          intent(inout) :: ok_all
   integer(I4P), parameter         :: NL = 4_I4P
   type(surface_stl_object)        :: sph, ell, ell_w
   type(facet_object), allocatable :: fc(:)
   type(rigid_pose_t)              :: pose
   type(load_samples_t)            :: ls
   type(cut_cells_3d_t)            :: cut
   type(cut_walls_3d_t)            :: walls
   type(amos_params_t)             :: p_sph, p_ell
   real(R8P), allocatable          :: p_arr(:), tau_arr(:,:), q_arr(:,:), x(:), y(:), z(:)
   real(R8P)                       :: h_s(NL), h_e(NL), c_fd(3, 3, NL), c_fv(3, NL), e_fd(3, NL), e_fv(3, NL)
   integer(I4P)                    :: nf_s(NL), nw_s(NL)
   real(R8P)                       :: sag, t_eval, c_ex(3), f_ref_s, q_ref_s, f_ref_e, q_ref_e
   real(R8P)                       :: fp(3), mp(3), fv(3), mv(3), fq(3), mq(3), xg(3), xb(3), sc_e
   real(R8P)                       :: p_loc, tau_loc(3), dtn_loc
   integer(I4P)                    :: k, q, i, n_grid, st, u_code, u_sol

   print '(A)', '--- 3. 3-D Compressible Viscous & Heat-Transfer Surface Loads (Code & Solution V&V) ---'
   t_eval          = 0.37_R8P
   p_sph           = amos_default_params()
   p_sph%cx        = 0.0_R8P
   p_sph%cy        = 0.0_R8P
   p_sph%cz        = 0.0_R8P
   p_sph%geom_a    = R_SPH
   p_sph%geom_b    = R_SPH
   p_sph%geom_c    = R_SPH
   p_sph%t_wall    = 1.25_R8P
   p_sph%zeta_bulk = 4.0e-3_R8P
   p_sph%visc_law  = AMOS_VISC_SUTHERLAND
   p_sph%wall_bc   = AMOS_WALL_ISOTHERMAL
   call amos_mms_ns_ib_exact_sphere_loads(t=t_eval, params=p_sph, c_dp=c_ex(1), c_dv=c_ex(2), nu_surf=c_ex(3))

   p_ell        = p_sph
   p_ell%geom_a = ELL_A
   p_ell%geom_b = ELL_B
   p_ell%geom_c = ELL_C
   pose         = pose_from_axis_angle([0.7_R8P, -1.1_R8P, 0.9_R8P], 0.38_R8P, [0.06_R8P, -0.05_R8P, 0.03_R8P])

   f_ref_s = 0.5_R8P * AMOS_PI * R_SPH * R_SPH
   q_ref_s = 2.0_R8P * AMOS_PI * R_SPH * p_sph%t_wall
   f_ref_e = 0.5_R8P * AMOS_PI * ELL_B * ELL_C
   q_ref_e = 2.0_R8P * AMOS_PI * ((ELL_A * ELL_B * ELL_C)**(1.0_R8P / 3.0_R8P)) * p_ell%t_wall

   do k = 1_I4P, NL
      ! Sphere subdivision 1+k (2..5 -> 320..20480 facets), grid N = 8 * 2^(k-1) (8^3..64^3)
      call build_ellipsoid_icosphere(1_I4P + k, R_SPH, R_SPH, R_SPH, fc, h_s(k), sag)
      nf_s(k) = size(fc, kind=I4P)
      call sph%adopt_facets(facets=fc)

      do q = 1_I4P, 3_I4P
         call load_samples_3d(sph, samples=ls, order=q, status=st)
         call check('loads sphere load_samples_3d STATUS_OK', st == STATUS_OK, ok_all)
         allocate(p_arr(ls%n), tau_arr(3, ls%n), q_arr(3, ls%n))
         q_arr = 0.0_R8P
         do i = 1_I4P, ls%n
            xg = R_SPH * ls%points(:, i) / vec_norm(ls%points(:, i))
            call amos_mms_ns_ib_surface_traction(xg(1), xg(2), xg(3), t_eval, p_sph, p_loc, tau_loc, dtn_loc)
            p_arr(i)      = p_loc
            tau_arr(:, i) = tau_loc
            q_arr(1, i)   = dtn_loc
         enddo
         call integrate_loads(ls, fp, mp, status=st, pressure=p_arr)
         call integrate_loads(ls, fv, mv, status=st, shear=tau_arr)
         call integrate_loads(ls, fq, mq, status=st, shear=q_arr)
         c_fd(1, q, k) = fp(1) / f_ref_s
         c_fd(2, q, k) = fv(1) / f_ref_s
         c_fd(3, q, k) = fq(1) / q_ref_s
         deallocate(p_arr, tau_arr, q_arr)
         call load_samples_reset(ls)
      enddo

      n_grid = 8_I4P * (2_I4P**(k - 1_I4P))
      x = uniform_line(-0.60_R8P, 0.60_R8P, n_grid)
      y = uniform_line(-0.60_R8P, 0.60_R8P, n_grid)
      z = uniform_line(-0.60_R8P, 0.60_R8P, n_grid)
      call cut_cells_3d(sph, x, y, z, cut, status=st, walls=walls)
      call check('loads sphere cut_cells_3d(walls=) STATUS_OK', st == STATUS_OK, ok_all)
      nw_s(k) = walls%n
      allocate(p_arr(walls%n), tau_arr(3, walls%n), q_arr(3, walls%n))
      q_arr = 0.0_R8P
      do i = 1_I4P, walls%n
         xg = R_SPH * walls%centroid(:, i) / vec_norm(walls%centroid(:, i))
         call amos_mms_ns_ib_surface_traction(xg(1), xg(2), xg(3), t_eval, p_sph, p_loc, tau_loc, dtn_loc)
         p_arr(i)      = p_loc
         tau_arr(:, i) = tau_loc
         q_arr(1, i)   = dtn_loc
      enddo
      call cut_loads_3d(walls, fp, mp, status=st, pressure=p_arr)
      call cut_loads_3d(walls, fv, mv, status=st, shear=tau_arr)
      call cut_loads_3d(walls, fq, mq, status=st, shear=q_arr)
      c_fv(1, k) = fp(1) / f_ref_s
      c_fv(2, k) = fv(1) / f_ref_s
      c_fv(3, k) = fq(1) / q_ref_s
      deallocate(p_arr, tau_arr, q_arr)
      call cut_walls_reset(walls)

      ! Posed triaxial ellipsoid Solution-Verification sequence (subdiv 1+k, grid N = 8 * 2^(k-1))
      call build_ellipsoid_icosphere(1_I4P + k, ELL_A, ELL_B, ELL_C, fc, h_e(k), sag)
      call ell%adopt_facets(facets=fc)
      call load_samples_3d(ell, samples=ls, order=3_I4P, pose=pose, status=st)
      call check('loads posed ellipsoid load_samples_3d STATUS_OK', st == STATUS_OK, ok_all)
      allocate(p_arr(ls%n), tau_arr(3, ls%n), q_arr(3, ls%n))
      q_arr = 0.0_R8P
      do i = 1_I4P, ls%n
         xb   = to_body(pose, ls%points(:, i))
         sc_e = sqrt((xb(1) / ELL_A)**2 + (xb(2) / ELL_B)**2 + (xb(3) / ELL_C)**2)
         xg   = xb / sc_e
         call amos_mms_ns_ib_surface_traction(xg(1), xg(2), xg(3), t_eval, p_ell, p_loc, tau_loc, dtn_loc)
         p_arr(i)      = p_loc
         tau_arr(:, i) = rotate(pose, tau_loc)
         q_arr(1, i)   = dtn_loc
      enddo
      call integrate_loads(ls, fp, mp, status=st, pressure=p_arr)
      call integrate_loads(ls, fv, mv, status=st, shear=tau_arr)
      call integrate_loads(ls, fq, mq, status=st, shear=q_arr)
      e_fd(1, k) = fp(1) / f_ref_e
      e_fd(2, k) = fv(1) / f_ref_e
      e_fd(3, k) = fq(1) / q_ref_e
      deallocate(p_arr, tau_arr, q_arr)
      call load_samples_reset(ls)

      ell_w = ell
      call ell_w%move(pose)
      x = uniform_line(-0.80_R8P, 0.80_R8P, n_grid)
      y = uniform_line(-0.80_R8P, 0.80_R8P, n_grid)
      z = uniform_line(-0.80_R8P, 0.80_R8P, n_grid)
      call cut_cells_3d(ell_w, x, y, z, cut, status=st, walls=walls)
      call check('loads posed ellipsoid cut_cells_3d STATUS_OK', st == STATUS_OK, ok_all)
      allocate(p_arr(walls%n), tau_arr(3, walls%n), q_arr(3, walls%n))
      q_arr = 0.0_R8P
      do i = 1_I4P, walls%n
         xb   = to_body(pose, walls%centroid(:, i))
         sc_e = sqrt((xb(1) / ELL_A)**2 + (xb(2) / ELL_B)**2 + (xb(3) / ELL_C)**2)
         xg   = xb / sc_e
         call amos_mms_ns_ib_surface_traction(xg(1), xg(2), xg(3), t_eval, p_ell, p_loc, tau_loc, dtn_loc)
         p_arr(i)      = p_loc
         tau_arr(:, i) = rotate(pose, tau_loc)
         q_arr(1, i)   = dtn_loc
      enddo
      call cut_loads_3d(walls, fp, mp, status=st, pressure=p_arr)
      call cut_loads_3d(walls, fv, mv, status=st, shear=tau_arr)
      call cut_loads_3d(walls, fq, mq, status=st, shear=q_arr)
      e_fv(1, k) = fp(1) / f_ref_e
      e_fv(2, k) = fv(1) / f_ref_e
      e_fv(3, k) = fq(1) / q_ref_e
      deallocate(p_arr, tau_arr, q_arr)
      call cut_walls_reset(walls)
   enddo

   u_code = -1_I4P
   u_sol  = -1_I4P
   if (do_csv) then
      open(newunit=u_code, file=trim(rep_dir)//'/amos-loads-codevv.csv', status='replace', action='write')
      write(u_code, '(A)') 'path,load_qty,level,elements,h_eff,numeric_val,exact_val,rel_error,design_order'
      do k = 1_I4P, NL
         call write_load_code_row(u_code, 'fd_dunavant_q1', 'C_dp',    k, nf_s(k), h_s(k), c_fd(1, 1, k), c_ex(1), 2.0_R8P)
         call write_load_code_row(u_code, 'fd_dunavant_q2', 'C_dp',    k, nf_s(k), h_s(k), c_fd(1, 2, k), c_ex(1), 2.0_R8P)
         call write_load_code_row(u_code, 'fd_dunavant_q3', 'C_dp',    k, nf_s(k), h_s(k), c_fd(1, 3, k), c_ex(1), 2.0_R8P)
         call write_load_code_row(u_code, 'fd_dunavant_q3', 'C_dv',    k, nf_s(k), h_s(k), c_fd(2, 3, k), c_ex(2), 2.0_R8P)
         call write_load_code_row(u_code, 'fd_dunavant_q3', 'Nu_surf', k, nf_s(k), h_s(k), c_fd(3, 3, k), c_ex(3), 2.0_R8P)
         call write_load_code_row(u_code, 'fv_cut_walls',   'C_dp',    k, nw_s(k), h_s(k), c_fv(1, k),    c_ex(1), 2.0_R8P)
         call write_load_code_row(u_code, 'fv_cut_walls',   'C_dv',    k, nw_s(k), h_s(k), c_fv(2, k),    c_ex(2), 2.0_R8P)
         call write_load_code_row(u_code, 'fv_cut_walls',   'Nu_surf', k, nw_s(k), h_s(k), c_fv(3, k),    c_ex(3), 2.0_R8P)
      enddo
      close(u_code)

      open(newunit=u_sol, file=trim(rep_dir)//'/amos-loads-solvv.csv', status='replace', action='write')
      write(u_sol, '(A)') 'body,path,quantity,level,h_eff,qoi_value,exact_ref'
      do k = 1_I4P, NL
         ! Exact geometric refinement ratio r = 2 nominal step h_nom = 1 / 2^(k-1) for Roache GCI
         call write_load_sol_row(u_sol, 'posed_ellipsoid', 'fd_dunavant_q3', 'C_dp',    k, 0.5_R8P**(k - 1), e_fd(1, k), &
                                 .false., 0.0_R8P)
         call write_load_sol_row(u_sol, 'posed_ellipsoid', 'fd_dunavant_q3', 'C_dv',    k, 0.5_R8P**(k - 1), e_fd(2, k), &
                                 .false., 0.0_R8P)
         call write_load_sol_row(u_sol, 'posed_ellipsoid', 'fd_dunavant_q3', 'Nu_surf', k, 0.5_R8P**(k - 1), e_fd(3, k), &
                                 .false., 0.0_R8P)
         call write_load_sol_row(u_sol, 'posed_ellipsoid', 'fv_cut_walls',   'C_dp',    k, 0.5_R8P**(k - 1), e_fv(1, k), &
                                 .false., 0.0_R8P)
         call write_load_sol_row(u_sol, 'posed_ellipsoid', 'fv_cut_walls',   'C_dv',    k, 0.5_R8P**(k - 1), e_fv(2, k), &
                                 .false., 0.0_R8P)
         call write_load_sol_row(u_sol, 'posed_ellipsoid', 'fv_cut_walls',   'Nu_surf', k, 0.5_R8P**(k - 1), e_fv(3, k), &
                                 .false., 0.0_R8P)
         call write_load_sol_row(u_sol, 'sphere_r0p45',    'fd_dunavant_q3', 'C_dp',    k, 0.5_R8P**(k - 1), c_fd(1, 3, k), &
                                 .true.,  c_ex(1))
         call write_load_sol_row(u_sol, 'sphere_r0p45',    'fd_dunavant_q3', 'C_dv',    k, 0.5_R8P**(k - 1), c_fd(2, 3, k), &
                                 .true.,  c_ex(2))
         call write_load_sol_row(u_sol, 'sphere_r0p45',    'fd_dunavant_q3', 'Nu_surf', k, 0.5_R8P**(k - 1), c_fd(3, 3, k), &
                                 .true.,  c_ex(3))
         call write_load_sol_row(u_sol, 'sphere_r0p45',    'fv_cut_walls',   'C_dp',    k, 0.5_R8P**(k - 1), c_fv(1, k), &
                                 .true.,  c_ex(1))
         call write_load_sol_row(u_sol, 'sphere_r0p45',    'fv_cut_walls',   'C_dv',    k, 0.5_R8P**(k - 1), c_fv(2, k), &
                                 .true.,  c_ex(2))
         call write_load_sol_row(u_sol, 'sphere_r0p45',    'fv_cut_walls',   'Nu_surf', k, 0.5_R8P**(k - 1), c_fv(3, k), &
                                 .true.,  c_ex(3))
      enddo
      close(u_sol)
   endif

   do i = 1_I4P, 3_I4P
      call check('sphere FD q=3 load converges at O(h_s^2)', &
                 obs_order(abs(c_fd(i, 3, NL - 1) - c_ex(i)), abs(c_fd(i, 3, NL) - c_ex(i)), h_s(NL - 1), h_s(NL)) >= 1.85_R8P, &
                 ok_all)
      call check('sphere FV cut_loads_3d converges at O(h_s^2)', &
                 obs_order(abs(c_fv(i, NL - 1) - c_ex(i)), abs(c_fv(i, NL) - c_ex(i)), h_s(NL - 1), h_s(NL)) >= 1.85_R8P, &
                 ok_all)
      call check('posed ellipsoid FD vs FV finest-grid agreement <= 5e-4', &
                 abs(e_fd(i, NL) - e_fv(i, NL)) / max(abs(e_fd(i, NL)), 1.0_R8P) <= 5.0e-4_R8P, ok_all)
   enddo
   endsubroutine run_loads_code_and_solution_vv

   ! -------------------------------------------------------------------------
   ! 4. Standalone FOSSIL Internal Multi-Grid & Machine-Precision Verification
   ! -------------------------------------------------------------------------

   subroutine run_internal_vv(rep_dir, do_csv, ok_all)
   !< Programmatic synthesis of FOSSIL's internal analytical testbeds: 2-D curve SDF/curvature, 2-D exact-geometry
   !< trigonometric `fd_closure_2d`, 3-D potential-flow sphere d'Alembert pressure drag, and hydrostatic gyration moments.
   character(len=*), intent(in)    :: rep_dir
   logical,          intent(in)    :: do_csv
   logical,          intent(inout) :: ok_all
   integer(I4P), parameter         :: NL = 4_I4P, NQ2 = 509_I4P
   type(curve_object)              :: cv
   type(surface_stl_object)        :: sph
   type(facet_object), allocatable :: fc(:)
   type(ib_closure_t)              :: cl2
   type(load_samples_t)            :: ls
   type(cut_cells_3d_t)            :: cut
   type(cut_walls_3d_t)            :: walls
   real(R8P), allocatable          :: u_c(:), v_c(:), xs(:), ys(:), zs(:), ug(:,:), p_arr(:), gy(:,:)
   real(R8P)                       :: pts2(2, NQ2), d2(NQ2), cp2(2, NQ2), n2(2, NQ2)
   real(R8P)                       :: h_cv(NL), e_cv_sdf(NL), e_cl2_m3(NL), h_cl2(NL), h_pf(NL), e_pf(NL), e_buoy(NL)
   real(R8P)                       :: th, rad, sag, h, b_box, tn(0:3), fv(0:3), ui5(3), q_val, l0, p_pt(2), nrm(2), foot(2)
   real(R8P)                       :: prb(2, 3), xg(3), u_tan2, f3(3), m3(3), v_m, x0(3), g_vec(3), c_pt(3), f_ex(3), m_ex(3)
   integer(I4P)                    :: cel(2, 3), k, nv, ng, i, j, g, m, st, u_csv
   logical                         :: bad

   print '(A)', '--- 4. Internal FOSSIL Analytical V&V Synthesis ---'
   g_vec = [0.3_R8P, -0.7_R8P, 1.1_R8P]
   c_pt  = [0.1_R8P, -0.2_R8P, 0.3_R8P]

   do i = 1_I4P, NQ2
      th  = 0.13_R8P + AMOS_TWO_PI * (real(i, R8P) - 0.5_R8P) / real(NQ2, R8P)
      rad = merge(0.34_R8P, 0.68_R8P, mod(i, 2_I4P) == 0_I4P)
      pts2(:, i) = [rad * cos(th), rad * sin(th)]
   enddo

   do k = 1_I4P, NL
      ! (a) 2-D circle polygon SDF sag O(h_s^2)
      nv       = 32_I4P * (2_I4P**(k - 1_I4P))
      h_cv(k)  = 2.0_R8P * 0.5_R8P * sin(AMOS_PI / real(nv, R8P))
      u_c      = [(0.5_R8P * cos(0.1_R8P + AMOS_TWO_PI * real(i, R8P) / real(nv, R8P)), i = 0_I4P, nv - 1_I4P)]
      v_c      = [(0.5_R8P * sin(0.1_R8P + AMOS_TWO_PI * real(i, R8P) / real(nv, R8P)), i = 0_I4P, nv - 1_I4P)]
      call cv%adopt_loops(u=u_c, v=v_c, loop_sizes=[nv], status=st)
      call cv%query_many(points=pts2, distances=d2, closest_points=cp2, normals=n2, status=st)
      e_cv_sdf(k) = 0.0_R8P
      do i = 1_I4P, NQ2
         rad         = sqrt(pts2(1, i)**2 + pts2(2, i)**2)
         e_cv_sdf(k) = max(e_cv_sdf(k), abs(d2(i) - (rad - 0.5_R8P)))
      enddo

      ! (b) 2-D exact-geometry trigonometric closure `fd_closure_2d` (m = 3 -> design order 4.0)
      h        = 0.5_R8P / (8.0_R8P * real(2_I4P**(k - 1_I4P), R8P))
      h_cl2(k) = h
      b_box    = 0.55_R8P + 9.0_R8P * h
      ng       = ceiling(2.0_R8P * b_box / h) + 1_I4P
      xs       = [(-b_box + real(i - 1_I4P, R8P) * h + 0.0371_R8P * h, i = 1_I4P, ng)]
      ys       = [(-b_box + real(i - 1_I4P, R8P) * h + 0.0613_R8P * h, i = 1_I4P, ng)]
      if (allocated(ug)) deallocate(ug)
      allocate(ug(ng, ng))
      do j = 1_I4P, ng
         do i = 1_I4P, ng
            ug(i, j) = trig_field_2d(xs(i), ys(j))
         enddo
      enddo
      call fd_closure_2d(cv, xs, ys, [2_I4P, 2_I4P], cl2, status=st, &
                         lengths=sqrt(2.0_R8P) * h * [1.0_R8P, 2.0_R8P, 3.0_R8P])
      e_cl2_m3(k) = 0.0_R8P
      tn(0)       = 0.0_R8P
      tn(1:3)     = cl2%lengths(1:3)
      do g = 1_I4P, cl2%n
         p_pt = cl2%points(:, g)
         nrm  = p_pt / sqrt(p_pt(1)**2 + p_pt(2)**2)
         foot = 0.5_R8P * nrm
         bad  = .false.
         do m = 1_I4P, 3_I4P
            prb(:, m) = foot + cl2%lengths(m) * nrm
            cel(1, m) = locate_cell(xs, prb(1, m))
            cel(2, m) = locate_cell(ys, prb(2, m))
            ui5(m)    = interp_2d(xs, ys, ug, prb(:, m), cel(:, m), 5_I4P, bad)
         enddo
         if (bad) cycle
         fv(0)   = trig_field_2d(foot(1), foot(2))
         fv(1:3) = ui5
         call lagrange_eval(tn, fv, sqrt(p_pt(1)**2 + p_pt(2)**2) - 0.5_R8P, q_val, l0)
         e_cl2_m3(k) = max(e_cl2_m3(k), abs(q_val - trig_field_2d(p_pt(1), p_pt(2))))
      enddo
      call ib_closure_reset(cl2)

      ! (c) 3-D stretched icosphere potential-flow d'Alembert pressure drag O(h_s^2) + hydrostatic gyration moment
      call build_stretched_sphere(k, 0.5_R8P, [0.11_R8P, -0.06_R8P, 0.08_R8P], fc, h_pf(k))
      call sph%adopt_facets(facets=fc)
      call load_samples_3d(sph, samples=ls, order=3_I4P, status=st)
      allocate(p_arr(ls%n))
      do i = 1_I4P, ls%n
         xg       = ls%points(:, i) / vec_norm(ls%points(:, i))
         u_tan2   = 2.25_R8P * max(0.0_R8P, 1.0_R8P - xg(1) * xg(1))
         p_arr(i) = 0.7_R8P + 0.5_R8P * (1.0_R8P - u_tan2)
      enddo
      call integrate_loads(ls, f3, m3, status=st, pressure=p_arr)
      e_pf(k) = vec_norm(f3) / (0.5_R8P * AMOS_PI * 0.25_R8P)
      deallocate(p_arr)
      call load_samples_reset(ls)

      call sph%mass_properties(volume=v_m, center=x0, status=st)
      f_ex = -g_vec * v_m
      m_ex = cross3(v_m * (x0 - c_pt), -g_vec)
      xs   = uniform_line(-0.62_R8P, 0.62_R8P, 16_I4P)
      ys   = uniform_line(-0.62_R8P, 0.62_R8P, 16_I4P)
      zs   = uniform_line(-0.62_R8P, 0.62_R8P, 16_I4P)
      call cut_cells_3d(sph, xs, ys, zs, cut, status=st, walls=walls)
      call cut_walls_gyration(walls, sph, xs, ys, zs, gy, status=st)
      allocate(p_arr(walls%n))
      do i = 1_I4P, walls%n
         p_arr(i) = 2.0_R8P + dot_product(g_vec, walls%centroid(:, i))
      enddo
      call cut_loads_3d(walls, f3, m3, status=st, pressure=p_arr, gradient=spread(g_vec, 2, walls%n), &
                        gyration=gy, about=c_pt)
      e_buoy(k) = max(vec_norm(f3 - f_ex) / vec_norm(f_ex), vec_norm(m3 - m_ex) / max(vec_norm(m_ex), 1.0e-12_R8P))
      deallocate(p_arr, gy)
      call cut_walls_reset(walls)
   enddo

   u_csv = -1_I4P
   if (do_csv) then
      open(newunit=u_csv, file=trim(rep_dir)//'/internal-vv.csv', status='replace', action='write')
      write(u_csv, '(A)') 'suite,quantity,kind,level,h_eff,error,design_order'
      do k = 1_I4P, NL
         write(u_csv, '(A,",",A,",",A,",",I0,",",ES23.15E3,",",ES23.15E3,",",F4.1)') &
            'curve_2d', 'circle_sdf_sag', 'convergence', k, h_cv(k), e_cv_sdf(k), 2.0_R8P
         write(u_csv, '(A,",",A,",",A,",",I0,",",ES23.15E3,",",ES23.15E3,",",F4.1)') &
            'fd_closure_2d', 'trig_dirichlet_m3', 'convergence', k, h_cl2(k), e_cl2_m3(k), 4.0_R8P
         write(u_csv, '(A,",",A,",",A,",",I0,",",ES23.15E3,",",ES23.15E3,",",F4.1)') &
            'surface_loads_3d', 'potential_dalembert_drag', 'convergence', k, h_pf(k), e_pf(k), 2.0_R8P
         write(u_csv, '(A,",",A,",",A,",",I0,",",ES23.15E3,",",ES23.15E3,",",F4.1)') &
            'cut_loads_gyration', 'hydrostatic_force_moment', 'invariant', k, h_pf(k), e_buoy(k), 0.0_R8P
      enddo
      close(u_csv)
   endif

   call check('internal 2-D curve SDF sag order >= 1.95', &
              obs_order(e_cv_sdf(NL - 1), e_cv_sdf(NL), h_cv(NL - 1), h_cv(NL)) >= 1.95_R8P, ok_all)
   call check('internal 2-D exact-geom fd_closure_2d m=3 order >= 3.80', &
              obs_order(e_cl2_m3(NL - 1), e_cl2_m3(NL), h_cl2(NL - 1), h_cl2(NL)) >= 3.80_R8P, ok_all)
   call check('internal 3-D potential-flow d''Alembert drag order >= 1.85', &
              obs_order(e_pf(NL - 1), e_pf(NL), h_pf(NL - 1), h_pf(NL)) >= 1.85_R8P, ok_all)
   call check('internal 3-D hydrostatic gyration force/moment <= 1e-13', maxval(e_buoy) <= 1.0e-13_R8P, ok_all)
   endsubroutine run_internal_vv

   ! -------------------------------------------------------------------------
   ! 5. Host-vs-Device Twin Bit-Exactness & Fused OpenACC AMOS Device Kernels
   ! -------------------------------------------------------------------------

   subroutine run_device_and_amos_gpu_parity(rep_dir, do_csv, ok_all)
   !< Verify 0-mismatch host-vs-device twin parity across FOSSIL's IB/cut-cell/load stages plus fused `!$acc parallel loop`
   !< evaluation of AMOS `!$acc routine seq` kernels (`amos_levelsets`, `amos_mms_ns_ib`, `amos_ode_bl`).
   character(len=*), intent(in)    :: rep_dir
   logical,          intent(in)    :: do_csv
   logical,          intent(inout) :: ok_all
   integer(I4P), parameter         :: NQ = 512_I4P
   real(R8P),    parameter         :: GOLDEN = 2.39996322972865332_R8P
   type(surface_stl_object)        :: ell, plate
   type(facet_object), allocatable :: fc(:)
   type(rigid_pose_t)              :: pose
   type(ib_closure_t)              :: cl_h, cl_d, cl_bl
   type(load_samples_t)            :: ls_h, ls_d
   type(cut_cells_3d_t)            :: cut_h, cut_d
   type(cut_walls_3d_t)            :: w_h, w_d
   type(amos_params_t)             :: p_ell, p_bl
   type(vector_R8P)                :: pts(NQ)
   real(R8P)                       :: d_h(NQ), d_d(NQ), cp_h(3, NQ), cp_d(3, NQ), n_h(3, NQ), n_d(3, NQ)
   real(R8P)                       :: pk_h(2, NQ), pk_d(2, NQ), pd_h(3, 2, NQ), pd_d(3, 2, NQ)
   real(R8P)                       :: feet_b(3, NQ), phi_cpu(NQ), phi_gpu(NQ), nrm_cpu(3, NQ), nrm_gpu(3, NQ)
   real(R8P), allocatable          :: x(:), y(:), z(:), smp_b(:,:), p_cpu(:), p_gpu(:), tau_cpu(:,:), tau_gpu(:,:)
   real(R8P), allocatable          :: dtn_cpu(:), dtn_gpu(:), prb_bl(:,:), bl_cpu(:,:), bl_gpu(:,:)
   real(R8P)                       :: h_s, sag, mu, rxy, az, rad, xb(3), xw(3), fh(3), mh(3), fd(3), md(3)
   real(R8P)                       :: max_diff_q, max_diff_cl, max_diff_w, max_diff_ls
   real(R8P)                       :: max_diff_lvl, max_diff_ns, max_diff_bl
   real(R8P)                       :: e_s(3), e_n(3), e_b(3)
   integer(I4P)                    :: nmis_q, nmis_cl, nmis_w, nmis_ls, nmis_lvl, nmis_ns, nmis_bl
   integer(int64)                  :: ulp_lvl, ulp_ns, ulp_bl
   integer(I4P)                    :: i, st, u_csv
   character(len=20)               :: backend_tag, csv_file

   print '(A)', '--- 5. FOSSIL Device Twins & Fused OpenACC AMOS Device Parity ---'
#ifdef _OPENACC
   backend_tag = 'openacc_cc89'
   csv_file    = '/amos-gpu-parity.csv'
#else
   backend_tag = 'cpu_host_twin'
   csv_file    = '/amos-cpu-parity.csv'
#endif

   pose = pose_from_axis_angle([1.0_R8P, -2.0_R8P, 1.5_R8P], 0.42_R8P, [0.07_R8P, -0.05_R8P, 0.03_R8P])
   call build_ellipsoid_icosphere(3_I4P, ELL_A, ELL_B, ELL_C, fc, h_s, sag)
   call ell%adopt_facets(facets=fc)
   call ell%build_curvature(status=st)
   call check('parity ellipsoid build_curvature STATUS_OK', st == STATUS_OK, ok_all)

   do i = 1_I4P, NQ
      mu  = 1.0_R8P - (2.0_R8P * (real(i, R8P) - 0.5_R8P)) / real(NQ, R8P)
      rxy = sqrt(max(0.0_R8P, 1.0_R8P - mu * mu))
      az  = real(i - 1_I4P, R8P) * GOLDEN
      rad = merge(0.75_R8P, 1.25_R8P, mod(i, 3_I4P) == 0_I4P)
      xb  = [rad * ELL_A * rxy * cos(az), rad * ELL_B * rxy * sin(az), rad * ELL_C * mu]
      xw  = to_world(pose, xb)
      pts(i) = vector_R8P(xw(1), xw(2), xw(3))
   enddo

   x = uniform_line(-0.85_R8P, 0.85_R8P, 20_I4P)
   y = uniform_line(-0.83_R8P, 0.87_R8P, 20_I4P)
   z = uniform_line(-0.86_R8P, 0.84_R8P, 20_I4P)

   call ell%query_many(points=pts, distances=d_h, closest_points=cp_h, normals=n_h, pose=pose, &
                       principal_curvatures=pk_h, principal_directions=pd_h, status=st)
   call fd_closure_3d(ell, x, y, z, [2_I4P, 2_I4P, 2_I4P], cl_h, status=st, &
                      lengths=[0.09_R8P, 0.18_R8P, 0.27_R8P], pose=pose, ilw=.true.)
   call load_samples_3d(ell, x, y, z, ls_h, status=st, order=3_I4P, lengths=[0.08_R8P], pose=pose)

   call ell%enter_device
   call ell%query_many_device(points=pts, distances=d_d, closest_points=cp_d, normals=n_d, pose=pose, &
                              principal_curvatures=pk_d, principal_directions=pd_d, status=st)
   call fd_closure_3d(ell, x, y, z, [2_I4P, 2_I4P, 2_I4P], cl_d, status=st, &
                      lengths=[0.09_R8P, 0.18_R8P, 0.27_R8P], pose=pose, ilw=.true., device=.true.)
   call load_samples_3d(ell, x, y, z, ls_d, status=st, order=3_I4P, lengths=[0.08_R8P], pose=pose, device=.true.)
   call ell%exit_device

   ! Move copy for cut_cells_3d vs cut_cells_3d_device
   call ell%move(pose)
   call cut_cells_3d(ell, x, y, z, cut_h, status=st, walls=w_h)
   call ell%enter_device
   call cut_cells_3d_device(ell, x, y, z, cut_d, status=st, walls=w_d)
   call ell%exit_device

   ! Fused OpenACC AMOS kernel 1: amos_levelset_ellipsoid at FOSSIL device-queried ellipsoid feet
   do i = 1_I4P, NQ
      feet_b(:, i) = to_body(pose, cp_d(:, i))
   enddo
   call eval_ellipsoid_feet_cpu(NQ, feet_b, ELL_A, ELL_B, ELL_C, phi_cpu, nrm_cpu)
   call eval_ellipsoid_feet_gpu(NQ, feet_b, ELL_A, ELL_B, ELL_C, phi_gpu, nrm_gpu)

   ! Fused OpenACC AMOS kernel 2: amos_mms_ns_ib_surface_traction at FOSSIL device-computed load samples
   p_ell           = amos_default_params()
   p_ell%geom_a    = ELL_A
   p_ell%geom_b    = ELL_B
   p_ell%geom_c    = ELL_C
   p_ell%t_wall    = 1.25_R8P
   p_ell%zeta_bulk = 4.0e-3_R8P
   p_ell%visc_law  = AMOS_VISC_SUTHERLAND
   p_ell%wall_bc   = AMOS_WALL_ISOTHERMAL
   allocate(smp_b(3, ls_d%n), p_cpu(ls_d%n), p_gpu(ls_d%n), tau_cpu(3, ls_d%n), tau_gpu(3, ls_d%n), &
            dtn_cpu(ls_d%n), dtn_gpu(ls_d%n))
   do i = 1_I4P, ls_d%n
      xb          = to_body(pose, ls_d%points(:, i))
      rad         = sqrt((xb(1) / ELL_A)**2 + (xb(2) / ELL_B)**2 + (xb(3) / ELL_C)**2)
      smp_b(:, i) = xb / rad
   enddo
   call eval_ns_ib_traction_cpu(ls_d%n, smp_b, 0.37_R8P, p_ell, p_cpu, tau_cpu, dtn_cpu)
   call eval_ns_ib_traction_gpu(ls_d%n, smp_b, 0.37_R8P, p_ell, p_gpu, tau_gpu, dtn_gpu)

   call integrate_loads(ls_h, fh, mh, status=st, pressure=p_cpu, shear=tau_cpu, device=.false.)
   call integrate_loads(ls_d, fd, md, status=st, pressure=p_cpu, shear=tau_cpu, device=.true.)

   ! Fused OpenACC AMOS kernel 3: amos_ode_bl_primitive (M = 2.0 Sutherland Clenshaw) at FOSSIL device closure probes
   p_bl           = amos_default_params()
   p_bl%mode_id   = AMOS_BL_M2P0_SUTH_ISO
   p_bl%alpha_rot = 0.22_R8P
   p_bl%beta_rot  = -0.15_R8P
   p_bl%lx        = 1.0_R8P
   p_bl%re_inf    = 1.0e4_R8P
   call amos_ode_bl_frame(alpha=p_bl%alpha_rot, beta=p_bl%beta_rot, e_s=e_s, e_n=e_n, e_b=e_b)
   call build_tilted_slab_offset(e_s, e_n, e_b, 0.0_R8P, plate)
   call plate%enter_device
   call fd_closure_3d(plate, x, y, z, [1_I4P, 1_I4P, 1_I4P], cl_bl, status=st, lengths=[0.04_R8P, 0.08_R8P], device=.true.)
   call plate%exit_device
   allocate(prb_bl(3, cl_bl%n), bl_cpu(6, cl_bl%n), bl_gpu(6, cl_bl%n))
   do i = 1_I4P, cl_bl%n
      prb_bl(:, i) = cl_bl%probe(:, 2, i)
   enddo
   call eval_ode_bl_probes_cpu(cl_bl%n, prb_bl, p_bl, bl_cpu)
   call eval_ode_bl_probes_gpu(cl_bl%n, prb_bl, p_bl, bl_gpu)

   nmis_q  = count_bits_diff_1d(d_h, d_d) + count_bits_diff_2d(cp_h, cp_d) + count_bits_diff_2d(n_h, n_d) + &
             count_bits_diff_2d(pk_h, pk_d)
   max_diff_q = max(maxval(abs(d_h - d_d)), maxval(abs(cp_h - cp_d)), maxval(abs(n_h - n_d)), maxval(abs(pk_h - pk_d)))

   nmis_cl     = ib_closure_mismatches(cl_h, cl_d)
   max_diff_cl = max(maxval(abs(cl_h%distance - cl_d%distance)), maxval(abs(cl_h%foot - cl_d%foot)), &
                     maxval(abs(cl_h%probe - cl_d%probe)))

   nmis_w     = abs(w_h%n - w_d%n)
   max_diff_w = 0.0_R8P
   if (w_h%n == w_d%n .and. w_h%n > 0_I4P) then
      nmis_w     = nmis_w + count_bits_diff_1d(w_h%wet_area, w_d%wet_area) + &
                   count_bits_diff_2d(w_h%area, w_d%area) + count_bits_diff_2d(w_h%centroid, w_d%centroid) + &
                   count_bits_diff_1d(reshape(cut_h%alpha, [size(cut_h%alpha)]), reshape(cut_d%alpha, [size(cut_d%alpha)]))
      max_diff_w = max(maxval(abs(w_h%wet_area - w_d%wet_area)), maxval(abs(cut_h%alpha - cut_d%alpha)))
   endif

   nmis_ls     = load_samples_mismatches(ls_h, ls_d) + count_bits_diff_1d(fh, fd) + count_bits_diff_1d(mh, md)
   max_diff_ls = max(maxval(abs(ls_h%points - ls_d%points)), maxval(abs(fh - fd)), maxval(abs(mh - md)))

   nmis_lvl     = count_bits_diff_1d(phi_cpu, phi_gpu) + count_bits_diff_2d(nrm_cpu, nrm_gpu)
   max_diff_lvl = max(maxval(abs(phi_cpu - phi_gpu)), maxval(abs(nrm_cpu - nrm_gpu)))
   ulp_lvl      = max(max_ulp_1d(phi_cpu, phi_gpu), max_ulp_2d(nrm_cpu, nrm_gpu))

   nmis_ns     = count_bits_diff_1d(p_cpu, p_gpu) + count_bits_diff_2d(tau_cpu, tau_gpu) + count_bits_diff_1d(dtn_cpu, dtn_gpu)
   max_diff_ns = max(maxval(abs(p_cpu - p_gpu)), maxval(abs(tau_cpu - tau_gpu)), maxval(abs(dtn_cpu - dtn_gpu)))
   ulp_ns      = max(max_ulp_1d(p_cpu, p_gpu), max_ulp_2d(tau_cpu, tau_gpu), max_ulp_1d(dtn_cpu, dtn_gpu))

   nmis_bl     = count_bits_diff_2d(bl_cpu, bl_gpu)
   max_diff_bl = maxval(abs(bl_cpu - bl_gpu))
   ulp_bl      = max_ulp_2d(bl_cpu, bl_gpu)

   u_csv = -1_I4P
   if (do_csv) then
      open(newunit=u_csv, file=trim(rep_dir)//trim(csv_file), status='replace', action='write')
      write(u_csv, '(A)') 'backend,kernel,items,bit_mismatches,max_abs_diff,max_ulp'
      call write_parity_row(u_csv, trim(backend_tag), 'query_many_device',               NQ,      nmis_q,   max_diff_q,   0_int64)
      call write_parity_row(u_csv, trim(backend_tag), 'fd_closure_3d_device',            cl_d%n,  nmis_cl,  max_diff_cl,  0_int64)
      call write_parity_row(u_csv, trim(backend_tag), 'cut_cells_3d_device_walls',       w_d%n,   nmis_w,   max_diff_w,   0_int64)
      call write_parity_row(u_csv, trim(backend_tag), 'load_samples_integrate_device',   ls_d%n,  nmis_ls,  max_diff_ls,  0_int64)
      call write_parity_row(u_csv, trim(backend_tag), 'fused_amos_levelset_ellipsoid',   NQ,      nmis_lvl, max_diff_lvl, ulp_lvl)
      call write_parity_row(u_csv, trim(backend_tag), 'fused_amos_mms_ns_ib_traction',   ls_d%n,  nmis_ns,  max_diff_ns,  ulp_ns)
      call write_parity_row(u_csv, trim(backend_tag), 'fused_amos_ode_bl_probes',        cl_bl%n, nmis_bl,  max_diff_bl,  ulp_bl)
      close(u_csv)
   endif

   call check('FOSSIL query_many_device bitwise parity == 0 mismatches', nmis_q == 0_I4P, ok_all)
   call check('FOSSIL fd_closure_3d_device bitwise parity == 0 mismatches', nmis_cl == 0_I4P, ok_all)
   call check('FOSSIL cut_cells_3d_device(walls) bitwise parity == 0 mismatches', nmis_w == 0_I4P, ok_all)
   call check('FOSSIL load_samples + integrate_loads device bitwise parity == 0', nmis_ls == 0_I4P, ok_all)
   call check('Fused OpenACC amos_levelset_ellipsoid max_diff <= 1e-14', max_diff_lvl <= 1.0e-14_R8P, ok_all)
   call check('Fused OpenACC amos_mms_ns_ib_surface_traction max_diff <= 1e-13', max_diff_ns <= 1.0e-13_R8P, ok_all)
   call check('Fused OpenACC amos_ode_bl_primitive max_diff <= 1e-13', max_diff_bl <= 1.0e-13_R8P, ok_all)

   call cut_h%exit_device
   call cut_d%exit_device
   call cut_walls_reset(w_h)
   call cut_walls_reset(w_d)
   call ib_closure_reset(cl_h)
   call ib_closure_reset(cl_d)
   call ib_closure_reset(cl_bl)
   call load_samples_reset(ls_h)
   call load_samples_reset(ls_d)
   endsubroutine run_device_and_amos_gpu_parity

   ! -------------------------------------------------------------------------
   ! CSV Writers & Mathematical Helpers
   ! -------------------------------------------------------------------------

   subroutine write_geom_row(u, fam, qty, nrm, lvl, nf, h, err, p_des)
   integer(I4P),     intent(in) :: u, lvl, nf
   character(len=*), intent(in) :: fam, qty, nrm
   real(R8P),        intent(in) :: h, err, p_des

   write(u, '(A,",",A,",",A,",",I0,",",I0,",",ES23.15E3,",",ES23.15E3,",",F4.1)') &
      fam, qty, nrm, lvl, nf, h, err, p_des
   endsubroutine write_geom_row

   subroutine write_closure_row(u, reg, fld, m, lvl, ngh, h, err, p_des)
   integer(I4P),     intent(in) :: u, m, lvl, ngh
   character(len=*), intent(in) :: reg, fld
   real(R8P),        intent(in) :: h, err, p_des

   write(u, '(A,",",A,",",I0,",",I0,",",I0,",",ES23.15E3,",",ES23.15E3,",",F4.1)') &
      reg, fld, m, lvl, ngh, h, err, p_des
   endsubroutine write_closure_row

   subroutine write_load_code_row(u, path, qty, lvl, nel, h, v_num, v_ex, p_des)
   integer(I4P),     intent(in) :: u, lvl, nel
   character(len=*), intent(in) :: path, qty
   real(R8P),        intent(in) :: h, v_num, v_ex, p_des

   write(u, '(A,",",A,",",I0,",",I0,",",ES23.15E3,",",ES23.15E3,",",ES23.15E3,",",ES23.15E3,",",F4.1)') &
      path, qty, lvl, nel, h, v_num, v_ex, abs(v_num - v_ex) / max(abs(v_ex), 1.0e-30_R8P), p_des
   endsubroutine write_load_code_row

   subroutine write_load_sol_row(u, body, path, qty, lvl, h, qoi, has_ref, ref_val)
   integer(I4P),     intent(in) :: u, lvl
   character(len=*), intent(in) :: body, path, qty
   real(R8P),        intent(in) :: h, qoi, ref_val
   logical,          intent(in) :: has_ref

   if (has_ref) then
      write(u, '(A,",",A,",",A,",",I0,",",ES23.15E3,",",ES23.15E3,",",ES23.15E3)') &
         body, path, qty, lvl, h, qoi, ref_val
   else
      write(u, '(A,",",A,",",A,",",I0,",",ES23.15E3,",",ES23.15E3,",")') &
         body, path, qty, lvl, h, qoi
   endif
   endsubroutine write_load_sol_row

   subroutine write_parity_row(u, bnd, krn, n_it, nmis, mdiff, mulp)
   integer(I4P),     intent(in) :: u, n_it, nmis
   character(len=*), intent(in) :: bnd, krn
   real(R8P),        intent(in) :: mdiff
   integer(int64),   intent(in) :: mulp

   write(u, '(A,",",A,",",I0,",",I0,",",ES23.15E3,",",I0)') bnd, krn, n_it, nmis, mdiff, mulp
   endsubroutine write_parity_row

   subroutine check(label, cond, ok_flag)
   character(*), intent(in)    :: label
   logical,      intent(in)    :: cond
   logical,      intent(inout) :: ok_flag

   if (cond) then
      print '(A)', 'ok: '//label
   else
      print '(A)', 'FAILED: '//label
      ok_flag = .false.
   endif
   endsubroutine check

   pure real(R8P) function obs_order(e_coarse, e_fine, h_coarse, h_fine) result(p)
   real(R8P), intent(in) :: e_coarse, e_fine, h_coarse, h_fine

   p = log(e_coarse / e_fine) / log(h_coarse / h_fine)
   endfunction obs_order

   pure real(R8P) function vec_norm(v) result(r)
   real(R8P), intent(in) :: v(:)

   r = sqrt(sum(v * v))
   endfunction vec_norm

   pure real(R8P) function trig_field_2d(x, y) result(val)
   real(R8P), intent(in) :: x, y

   val = cos(1.1_R8P * x - 0.7_R8P * y + 0.3_R8P) * exp(0.5_R8P * x) + sin(0.9_R8P * y)
   endfunction trig_field_2d

   pure function uniform_line(lo, hi, n_cells) result(line)
   real(R8P),    intent(in) :: lo, hi
   integer(I4P), intent(in) :: n_cells
   real(R8P), allocatable   :: line(:)
   integer(I4P)             :: i

   allocate(line(n_cells + 1_I4P))
   do i = 0_I4P, n_cells
      line(i + 1_I4P) = lo + (hi - lo) * real(i, R8P) / real(n_cells, R8P)
   enddo
   endfunction uniform_line

   pure integer(I4P) function locate_cell(line, q) result(idx)
   real(R8P), intent(in) :: line(:), q
   integer(I4P)          :: n_l

   idx = 0_I4P
   n_l = size(line, kind=I4P)
   if (.not. (q > line(1) .and. q <= line(n_l))) return
   idx = max(1_I4P, min(n_l - 1_I4P, int((q - line(1)) / (line(2) - line(1)), I4P) + 1_I4P))
   do while (idx > 1_I4P .and. q <= line(idx))
      idx = idx - 1_I4P
   enddo
   do while (idx < n_l - 1_I4P .and. q > line(idx + 1_I4P))
      idx = idx + 1_I4P
   enddo
   endfunction locate_cell

   pure subroutine ellipsoid_principal_curvatures(xg, a, b, c, k1, k2)
   real(R8P), intent(in)  :: xg(3), a, b, c
   real(R8P), intent(out) :: k1, k2
   real(R8P)              :: g(3), h_diag(3), gnorm, n(3), ref(3), t1(3), t2(3)
   real(R8P)              :: m11, m22, m12, tr_half, disc

   h_diag = [1.0_R8P / (a * a), 1.0_R8P / (b * b), 1.0_R8P / (c * c)]
   g      = [xg(1) * h_diag(1), xg(2) * h_diag(2), xg(3) * h_diag(3)]
   gnorm  = vec_norm(g)
   n      = g / gnorm
   if (abs(n(1)) < 0.8_R8P) then
      ref = [1.0_R8P, 0.0_R8P, 0.0_R8P]
   else
      ref = [0.0_R8P, 1.0_R8P, 0.0_R8P]
   endif
   t1  = cross3(n, ref)
   t1  = t1 / vec_norm(t1)
   t2  = cross3(n, t1)
   m11 = sum(t1 * h_diag * t1) / gnorm
   m22 = sum(t2 * h_diag * t2) / gnorm
   m12 = sum(t1 * h_diag * t2) / gnorm
   tr_half = 0.5_R8P * (m11 + m22)
   disc    = sqrt(max(0.0_R8P, (0.5_R8P * (m11 - m22))**2 + m12 * m12))
   k1      = tr_half + disc
   k2      = tr_half - disc
   endsubroutine ellipsoid_principal_curvatures

   pure function exact_ellipsoid_area_gl4(a, b, c) result(area)
   real(R8P), intent(in)   :: a, b, c
   real(R8P)               :: area
   integer(I4P), parameter :: NMU = 16_I4P, NPH = 32_I4P
   real(R8P)               :: dmu, dph, muc, phc, muq, phq, wmu, wph, om2, cp, sp, jac
   integer(I4P)            :: im, ip, qm, qp

   area = 0.0_R8P
   dmu  = 2.0_R8P / real(NMU, R8P)
   dph  = AMOS_TWO_PI / real(NPH, R8P)
   do im = 1_I4P, NMU
      muc = -1.0_R8P + (real(im, R8P) - 0.5_R8P) * dmu
      do qm = 1_I4P, 4_I4P
         muq = amos_gl4_point(xc=muc, dx=dmu, q=qm)
         wmu = amos_gl4_weight(q=qm) * dmu
         om2 = max(0.0_R8P, 1.0_R8P - muq * muq)
         do ip = 1_I4P, NPH
            phc = (real(ip, R8P) - 0.5_R8P) * dph
            do qp = 1_I4P, 4_I4P
               phq = amos_gl4_point(xc=phc, dx=dph, q=qp)
               wph = amos_gl4_weight(q=qp) * dph
               cp  = cos(phq)
               sp  = sin(phq)
               jac = sqrt((b * c)**2 * om2 * cp * cp + (a * c)**2 * om2 * sp * sp + (a * b)**2 * muq * muq)
               area = area + jac * wmu * wph
            enddo
         enddo
      enddo
   enddo
   endfunction exact_ellipsoid_area_gl4

   subroutine build_ellipsoid_icosphere(levels, a, b, c, fo, edge_max, sag_max)
   integer(I4P),                    intent(in)  :: levels
   real(R8P),                       intent(in)  :: a, b, c
   type(facet_object), allocatable, intent(out) :: fo(:)
   real(R8P),                       intent(out) :: edge_max, sag_max
   real(R8P), allocatable  :: tri(:,:,:), nxt(:,:,:)
   real(R8P)               :: vv(3, 12), gr, v3(3, 3), cen(3), cen_true(3), nn(3)
   integer(I4P), parameter :: IDX(3, 20) = reshape([1, 12, 6,  1, 6, 2,  1, 2, 8,  1, 8, 11,  1, 11, 12, &
                                                    2, 6, 10,  6, 12, 5,  12, 11, 3,  11, 8, 7,  8, 2, 9,  &
                                                    4, 10, 5,  4, 5, 3,  4, 3, 7,  4, 7, 9,  4, 9, 10, &
                                                    5, 10, 6,  3, 5, 12,  7, 3, 11,  9, 7, 8,  10, 9, 2], [3, 20])
   integer(I4P)            :: kk, l, m, j

   gr = 0.5_R8P * (1.0_R8P + sqrt(5.0_R8P))
   vv = reshape([-1.0_R8P, gr, 0.0_R8P,  1.0_R8P, gr, 0.0_R8P, -1.0_R8P, -gr, 0.0_R8P,  1.0_R8P, -gr, 0.0_R8P, &
                  0.0_R8P, -1.0_R8P, gr,  0.0_R8P, 1.0_R8P, gr,  0.0_R8P, -1.0_R8P, -gr, 0.0_R8P, 1.0_R8P, -gr, &
                  gr, 0.0_R8P, -1.0_R8P,  gr, 0.0_R8P, 1.0_R8P, -gr, 0.0_R8P, -1.0_R8P, -gr, 0.0_R8P, 1.0_R8P], [3, 12])
   do kk = 1_I4P, 12_I4P
      vv(:, kk) = vv(:, kk) / vec_norm(vv(:, kk))
   enddo
   allocate(tri(3, 3, 20))
   do kk = 1_I4P, 20_I4P
      tri(:, :, kk) = vv(:, IDX(:, kk))
   enddo
   do l = 1_I4P, levels
      m = size(tri, dim=3)
      allocate(nxt(3, 3, 4 * m))
      do kk = 1_I4P, m
         nxt(:, :, 4 * kk - 3) = reshape([tri(:, 1, kk), unit_mid(tri(:, 1, kk), tri(:, 2, kk)), &
                                          unit_mid(tri(:, 3, kk), tri(:, 1, kk))], [3, 3])
         nxt(:, :, 4 * kk - 2) = reshape([unit_mid(tri(:, 1, kk), tri(:, 2, kk)), tri(:, 2, kk), &
                                          unit_mid(tri(:, 2, kk), tri(:, 3, kk))], [3, 3])
         nxt(:, :, 4 * kk - 1) = reshape([unit_mid(tri(:, 3, kk), tri(:, 1, kk)), unit_mid(tri(:, 2, kk), tri(:, 3, kk)), &
                                          tri(:, 3, kk)], [3, 3])
         nxt(:, :, 4 * kk)     = reshape([unit_mid(tri(:, 1, kk), tri(:, 2, kk)), unit_mid(tri(:, 2, kk), tri(:, 3, kk)), &
                                          unit_mid(tri(:, 3, kk), tri(:, 1, kk))], [3, 3])
      enddo
      call move_alloc(from=nxt, to=tri)
   enddo
   m = size(tri, dim=3)
   allocate(fo(m))
   edge_max = 0.0_R8P
   sag_max  = 0.0_R8P
   do kk = 1_I4P, m
      do j = 1_I4P, 3_I4P
         v3(:, j)         = [a * tri(1, j, kk), b * tri(2, j, kk), c * tri(3, j, kk)]
         fo(kk)%vertex(j) = vector_R8P(v3(1, j), v3(2, j), v3(3, j))
      enddo
      do j = 1_I4P, 3_I4P
         edge_max = max(edge_max, vec_norm(v3(:, mod(j, 3_I4P) + 1_I4P) - v3(:, j)))
      enddo
      call fo(kk)%compute_metrix
      cen      = (v3(:, 1) + v3(:, 2) + v3(:, 3)) / 3.0_R8P
      cen_true = cen / sqrt((cen(1) / a)**2 + (cen(2) / b)**2 + (cen(3) / c)**2)
      nn       = cross3(v3(:, 2) - v3(:, 1), v3(:, 3) - v3(:, 1))
      nn       = nn / vec_norm(nn)
      sag_max  = max(sag_max, abs(dot_product(cen_true - v3(:, 1), nn)))
   enddo
   endsubroutine build_ellipsoid_icosphere

   subroutine build_stretched_sphere(levels, radius, shift_c, fo, edge_max)
   !< Symmetry-broken icosphere whose vertices are radially projected from `shift_c` onto `|x| = radius`.
   integer(I4P),                    intent(in)  :: levels
   real(R8P),                       intent(in)  :: radius, shift_c(3)
   type(facet_object), allocatable, intent(out) :: fo(:)
   real(R8P),                       intent(out) :: edge_max
   real(R8P)                                    :: sag_dummy, v3(3, 3), p_sh(3)
   integer(I4P)                                 :: kk, j

   call build_ellipsoid_icosphere(levels, radius, radius, radius, fo, edge_max, sag_dummy)
   edge_max = 0.0_R8P
   do kk = 1_I4P, size(fo, kind=I4P)
      do j = 1_I4P, 3_I4P
         p_sh     = [fo(kk)%vertex(j)%x, fo(kk)%vertex(j)%y, fo(kk)%vertex(j)%z] + shift_c
         v3(:, j) = radius * p_sh / vec_norm(p_sh)
         fo(kk)%vertex(j) = vector_R8P(v3(1, j), v3(2, j), v3(3, j))
      enddo
      do j = 1_I4P, 3_I4P
         edge_max = max(edge_max, vec_norm(v3(:, mod(j, 3_I4P) + 1_I4P) - v3(:, j)))
      enddo
      call fo(kk)%compute_metrix
   enddo
   endsubroutine build_stretched_sphere

   subroutine build_tilted_slab_offset(e_s, e_n, e_b, y_top, surf)
   !< Watertight 12-facet tilted rectangular slab with top wetted wall on `(x . e_n) = y_top` (outward `+e_n`).
   real(R8P),                intent(in)  :: e_s(3), e_n(3), e_b(3), y_top
   type(surface_stl_object), intent(out) :: surf
   type(facet_object), allocatable       :: fc(:)
   real(R8P)                             :: c(3, 8), y_bot
   integer(I4P), parameter               :: TRI(3, 12) = reshape([ &
      5, 8, 7,  5, 7, 6, &
      1, 2, 3,  1, 3, 4, &
      1, 5, 6,  1, 6, 2, &
      4, 3, 7,  4, 7, 8, &
      1, 4, 8,  1, 8, 5, &
      2, 6, 7,  2, 7, 3], [3, 12])
   integer(I4P)                          :: k, j

   y_bot   = y_top - 0.30_R8P
   c(:, 1) = -0.60_R8P * e_s + y_bot * e_n - 0.60_R8P * e_b
   c(:, 2) =  0.60_R8P * e_s + y_bot * e_n - 0.60_R8P * e_b
   c(:, 3) =  0.60_R8P * e_s + y_bot * e_n + 0.60_R8P * e_b
   c(:, 4) = -0.60_R8P * e_s + y_bot * e_n + 0.60_R8P * e_b
   c(:, 5) = -0.60_R8P * e_s + y_top * e_n - 0.60_R8P * e_b
   c(:, 6) =  0.60_R8P * e_s + y_top * e_n - 0.60_R8P * e_b
   c(:, 7) =  0.60_R8P * e_s + y_top * e_n + 0.60_R8P * e_b
   c(:, 8) = -0.60_R8P * e_s + y_top * e_n + 0.60_R8P * e_b

   allocate(fc(12))
   do k = 1_I4P, 12_I4P
      do j = 1_I4P, 3_I4P
         fc(k)%vertex(j) = vector_R8P(c(1, TRI(j, k)), c(2, TRI(j, k)), c(3, TRI(j, k)))
      enddo
      call fc(k)%compute_metrix
   enddo
   call surf%adopt_facets(facets=fc)
   endsubroutine build_tilted_slab_offset

   pure function unit_mid(p1, p2) result(pm)
   real(R8P), intent(in) :: p1(3), p2(3)
   real(R8P)             :: pm(3)

   pm = (p1 + p2) / vec_norm(p1 + p2)
   endfunction unit_mid

   pure function cross3(a, b) result(c)
   real(R8P), intent(in) :: a(3), b(3)
   real(R8P)             :: c(3)

   c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
   endfunction cross3

   pure subroutine lagrange_eval(tn, fv, s, q, l0)
   real(R8P), intent(in)  :: tn(0:), fv(0:), s
   real(R8P), intent(out) :: q, l0
   real(R8P)              :: w
   integer(I4P)           :: j, i

   q  = 0.0_R8P
   l0 = 0.0_R8P
   do j = 0_I4P, ubound(tn, 1)
      w = 1.0_R8P
      do i = 0_I4P, ubound(tn, 1)
         if (i /= j) w = w * (s - tn(i)) / (tn(j) - tn(i))
      enddo
      q = q + w * fv(j)
      if (j == 0_I4P) l0 = w
   enddo
   endsubroutine lagrange_eval

   pure function neumann_eval(tn, fv, gn, s) result(q)
   real(R8P), intent(in) :: tn(:), fv(:), gn, s
   real(R8P)             :: q
   real(R8P)             :: a(size(tn) + 1, size(tn) + 1), b(size(tn) + 1), c(size(tn) + 1), sc, piv
   integer(I4P)          :: m, i, j, p

   m  = size(tn, kind=I4P)
   sc = tn(1)
   a  = 0.0_R8P
   c  = 0.0_R8P
   a(1, 2) = 1.0_R8P / sc
   b(1)    = gn
   do i = 1_I4P, m
      do j = 0_I4P, m
         a(i + 1, j + 1) = (tn(i) / sc)**j
      enddo
      b(i + 1) = fv(i)
   enddo
   do i = 1_I4P, m + 1_I4P
      p = i - 1_I4P + maxloc(abs(a(i:, i)), dim=1)
      if (p /= i) then
         c       = a(i, :)
         a(i, :) = a(p, :)
         a(p, :) = c
         piv     = b(i)
         b(i)    = b(p)
         b(p)    = piv
      endif
      do j = i + 1_I4P, m + 1_I4P
         piv      = a(j, i) / a(i, i)
         a(j, i:) = a(j, i:) - piv * a(i, i:)
         b(j)     = b(j) - piv * b(i)
      enddo
   enddo
   c = 0.0_R8P
   do i = m + 1_I4P, 1_I4P, -1_I4P
      c(i) = (b(i) - dot_product(a(i, i + 1:), c(i + 1:))) / a(i, i)
   enddo
   q = 0.0_R8P
   do j = m, 0_I4P, -1_I4P
      q = q * (s / sc) + c(j + 1_I4P)
   enddo
   endfunction neumann_eval

   function interp_2d(xs, ys, ug, p, cel, np, bad) result(val)
   real(R8P),    intent(in)    :: xs(:), ys(:), ug(:,:), p(2)
   integer(I4P), intent(in)    :: cel(2), np
   logical,      intent(inout) :: bad
   real(R8P)                   :: val
   real(R8P)                   :: wx(np), wy(np)
   integer(I4P)                :: i0, j0, a, b

   val = 0.0_R8P
   if (any(cel < 1_I4P)) then
      bad = .true.
      return
   endif
   i0 = stencil_start(cel(1), size(xs, kind=I4P), np, xs, p(1), bad)
   j0 = stencil_start(cel(2), size(ys, kind=I4P), np, ys, p(2), bad)
   if (bad) return
   wx = lagrange_weights_1d(xs(i0:i0 + np - 1_I4P), p(1))
   wy = lagrange_weights_1d(ys(j0:j0 + np - 1_I4P), p(2))
   do b = 1_I4P, np
      do a = 1_I4P, np
         val = val + wx(a) * wy(b) * ug(i0 + a - 1_I4P, j0 + b - 1_I4P)
      enddo
   enddo
   endfunction interp_2d

   function interp_3d(xs, ys, zs, ug, p, cel, np, bad) result(val)
   real(R8P),    intent(in)    :: xs(:), ys(:), zs(:), ug(:,:,:), p(3)
   integer(I4P), intent(in)    :: cel(3), np
   logical,      intent(inout) :: bad
   real(R8P)                   :: val
   real(R8P)                   :: wx(np), wy(np), wz(np)
   integer(I4P)                :: i0, j0, k0, a, b, c

   val = 0.0_R8P
   if (any(cel < 1_I4P)) then
      bad = .true.
      return
   endif
   i0 = stencil_start(cel(1), size(xs, kind=I4P), np, xs, p(1), bad)
   j0 = stencil_start(cel(2), size(ys, kind=I4P), np, ys, p(2), bad)
   k0 = stencil_start(cel(3), size(zs, kind=I4P), np, zs, p(3), bad)
   if (bad) return
   wx = lagrange_weights_1d(xs(i0:i0 + np - 1_I4P), p(1))
   wy = lagrange_weights_1d(ys(j0:j0 + np - 1_I4P), p(2))
   wz = lagrange_weights_1d(zs(k0:k0 + np - 1_I4P), p(3))
   do c = 1_I4P, np
      do b = 1_I4P, np
         do a = 1_I4P, np
            val = val + wx(a) * wy(b) * wz(c) * ug(i0 + a - 1_I4P, j0 + b - 1_I4P, k0 + c - 1_I4P)
         enddo
      enddo
   enddo
   endfunction interp_3d

   integer(I4P) function stencil_start(ci, n_line, np, line, x_pt, bad) result(s0)
   integer(I4P), intent(in)    :: ci, n_line, np
   real(R8P),    intent(in)    :: line(:), x_pt
   logical,      intent(inout) :: bad

   if (mod(np, 2_I4P) == 0_I4P) then
      s0 = ci - (np / 2_I4P - 1_I4P)
   else
      s0 = ci - (np - 1_I4P) / 2_I4P
      if (x_pt - line(ci) > line(ci + 1_I4P) - x_pt) s0 = s0 + 1_I4P
   endif
   if (s0 < 1_I4P .or. s0 + np - 1_I4P > n_line) bad = .true.
   endfunction stencil_start

   pure function lagrange_weights_1d(xn, xp) result(w)
   real(R8P), intent(in) :: xn(:), xp
   real(R8P)             :: w(size(xn))
   integer(I4P)          :: i, j

   do j = 1_I4P, size(xn, kind=I4P)
      w(j) = 1.0_R8P
      do i = 1_I4P, size(xn, kind=I4P)
         if (i /= j) w(j) = w(j) * (xp - xn(i)) / (xn(j) - xn(i))
      enddo
   enddo
   endfunction lagrange_weights_1d

   pure integer(I4P) function count_bits_diff_1d(a, b) result(n_diff)
   real(R8P), intent(in) :: a(:), b(:)
   integer(I4P)          :: i

   n_diff = abs(size(a, kind=I4P) - size(b, kind=I4P))
   do i = 1_I4P, min(size(a, kind=I4P), size(b, kind=I4P))
      if (transfer(a(i), 0_int64) /= transfer(b(i), 0_int64)) n_diff = n_diff + 1_I4P
   enddo
   endfunction count_bits_diff_1d

   pure integer(I4P) function count_bits_diff_2d(a, b) result(n_diff)
   real(R8P), intent(in) :: a(:,:), b(:,:)
   integer(I4P)          :: i, j

   n_diff = abs(size(a, 1, kind=I4P) - size(b, 1, kind=I4P)) + abs(size(a, 2, kind=I4P) - size(b, 2, kind=I4P))
   do j = 1_I4P, min(size(a, 2, kind=I4P), size(b, 2, kind=I4P))
      do i = 1_I4P, min(size(a, 1, kind=I4P), size(b, 1, kind=I4P))
         if (transfer(a(i, j), 0_int64) /= transfer(b(i, j), 0_int64)) n_diff = n_diff + 1_I4P
      enddo
   enddo
   endfunction count_bits_diff_2d

   pure integer(int64) function ulp_distance_r8(x, y) result(d_ulp)
   real(R8P), intent(in) :: x, y
   integer(int64)        :: ix, iy, mx, my

   ix = transfer(x, 0_int64)
   iy = transfer(y, 0_int64)
   if ((ix < 0_int64) .eqv. (iy < 0_int64)) then
      mx    = ibclr(ix, 63)
      my    = ibclr(iy, 63)
      d_ulp = abs(mx - my)
   else
      d_ulp = ibclr(ix, 63) + ibclr(iy, 63)
   endif
   endfunction ulp_distance_r8

   pure integer(int64) function max_ulp_1d(a, b) result(m_ulp)
   real(R8P), intent(in) :: a(:), b(:)
   integer(I4P)          :: i

   m_ulp = 0_int64
   do i = 1_I4P, min(size(a, kind=I4P), size(b, kind=I4P))
      m_ulp = max(m_ulp, ulp_distance_r8(a(i), b(i)))
   enddo
   endfunction max_ulp_1d

   pure integer(int64) function max_ulp_2d(a, b) result(m_ulp)
   real(R8P), intent(in) :: a(:,:), b(:,:)
   integer(I4P)          :: i, j

   m_ulp = 0_int64
   do j = 1_I4P, min(size(a, 2, kind=I4P), size(b, 2, kind=I4P))
      do i = 1_I4P, min(size(a, 1, kind=I4P), size(b, 1, kind=I4P))
         m_ulp = max(m_ulp, ulp_distance_r8(a(i, j), b(i, j)))
      enddo
   enddo
   endfunction max_ulp_2d
endprogram fossil_val_amos
