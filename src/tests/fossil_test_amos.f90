!< FOSSIL regression test: fast Tier-1 verification against AMOS analytical and Clenshaw-embedded PDE/geometry oracles.
program fossil_test_amos
!< Verify FOSSIL's 3-D immersed-boundary geometry, shape-operator principal curvatures, cut-cell volumes/areas,
!< finite-difference ghost closures (`fd_closure_3d`), finite-difference/finite-volume compressible viscous and
!< heat-transfer surface loads (`integrate_loads`, `cut_loads_3d`), and host/device twin parity against AMOS
!< (`amos_levelsets`, `amos_mms_ns_ib`, `amos_ode_bl`), within the 2-second debug coverage budget.
use amos,              only : AMOS_PI, AMOS_TWO_PI, AMOS_VISC_SUTHERLAND, AMOS_WALL_ISOTHERMAL, AMOS_WALL_ADIABATIC, &
                              AMOS_BL_M2P0_SUTH_ISO, amos_params_t, amos_default_params, amos_gl4_point, amos_gl4_weight, &
                              amos_levelset_sphere, amos_levelset_ellipsoid, amos_mms_ns_ib_primitive, &
                              amos_mms_ns_ib_surface_traction, amos_mms_ns_ib_exact_sphere_loads, &
                              amos_ode_bl_frame, amos_ode_bl_wall_metadata, amos_ode_bl_primitive
use fossil,            only : surface_stl_object, facet_object, rigid_pose_t, pose_from_axis_angle, to_body, to_world, rotate, &
                              ib_closure_t, fd_closure_3d, ib_closure_mismatches, ib_closure_reset, &
                              load_samples_t, load_samples_3d, load_samples_mismatches, load_samples_reset, integrate_loads, &
                              cut_cells_3d_t, cut_cells_3d, cut_cells_3d_device, cut_walls_3d_t, cut_walls_reset, cut_loads_3d, &
                              STATUS_OK
use fossil_device_map, only : device_map_size
use iso_fortran_env,   only : int64
use penf,              only : I4P, R8P
use vecfor,            only : vector_R8P

implicit none

real(R8P), parameter :: R_SPH = 0.45_R8P
real(R8P), parameter :: ELL_A = 0.55_R8P, ELL_B = 0.42_R8P, ELL_C = 0.33_R8P
logical              :: ok

ok = .true.
call test_geometry_and_curvature(ok)
call test_cut_cell_ellipsoid_invariants(ok)
call test_ns_ib_and_bl_closures(ok)
call test_ns_ib_surface_loads(ok)
call test_device_twin_parity(ok)
call check('device_map_size() == 0 at exit', device_map_size() == 0_I4P, ok)

print '(A,L1)', 'Are all tests passed? ', ok
if (.not. ok) error stop 1

contains
   subroutine test_geometry_and_curvature(ok_all)
   !< Test 1: signed distance, foot, outward normal, and Weingarten principal curvatures against AMOS sphere/ellipsoid.
   logical, intent(inout)          :: ok_all
   integer(I4P), parameter         :: NQ = 96_I4P
   real(R8P),    parameter         :: GOLDEN = 2.39996322972865332_R8P
   type(surface_stl_object)        :: sph, ell
   type(facet_object), allocatable :: fc(:)
   type(rigid_pose_t)              :: pose
   type(vector_R8P)                :: pts(NQ), pts_w(NQ)
   real(R8P)                       :: dist(NQ), foot(3, NQ), nrm(3, NQ), pk(2, NQ), pd(3, 2, NQ)
   real(R8P)                       :: h_s, sag, mu, rxy, az, rad, udir(3), xb(3), xg(3), nw_ex(3)
   real(R8P)                       :: phi, gphi(3), nb_ex(3), gnorm, k1_ex, k2_ex, scale_ell
   real(R8P)                       :: err_d_sph, err_n_sph, err_k_sph, err_phi_ell, err_n_ell, err_k_ell, err_kg_ell
   integer(I4P)                    :: i, st

   call build_ellipsoid_icosphere(3_I4P, R_SPH, R_SPH, R_SPH, fc, h_s, sag)
   call sph%adopt_facets(facets=fc)
   call sph%build_curvature(status=st)
   call check('sphere build_curvature STATUS_OK', st == STATUS_OK, ok_all)

   do i = 1_I4P, NQ
      mu  = 1.0_R8P - (2.0_R8P * (real(i, R8P) - 0.5_R8P)) / real(NQ, R8P)
      rxy = sqrt(max(0.0_R8P, 1.0_R8P - mu * mu))
      az  = real(i - 1_I4P, R8P) * GOLDEN
      udir = [rxy * cos(az), rxy * sin(az), mu]
      if (mod(i, 3_I4P) == 0_I4P) then
         rad = 0.72_R8P * R_SPH
      else
         rad = 1.28_R8P * R_SPH
      endif
      pts(i) = vector_R8P(rad * udir(1), rad * udir(2), rad * udir(3))
   enddo

   call sph%query_many(points=pts, distances=dist, closest_points=foot, normals=nrm, &
                       principal_curvatures=pk, principal_directions=pd, status=st)
   call check('sphere query_many STATUS_OK', st == STATUS_OK, ok_all)

   err_d_sph = 0.0_R8P
   err_n_sph = 0.0_R8P
   err_k_sph = 0.0_R8P
   do i = 1_I4P, NQ
      xb  = [pts(i)%x, pts(i)%y, pts(i)%z]
      rad = norm2(xb)
      call amos_levelset_sphere(x=xb(1), y=xb(2), z=xb(3), cx=0.0_R8P, cy=0.0_R8P, cz=0.0_R8P, radius=R_SPH, &
                                phi=phi, grad_phi=gphi, normal=nb_ex, grad_norm=gnorm)
      err_d_sph = max(err_d_sph, abs(dist(i) - (rad - R_SPH)))
      err_n_sph = max(err_n_sph, norm2(nrm(:, i) - nb_ex))
      err_k_sph = max(err_k_sph, max(abs(pk(1, i) * R_SPH - 1.0_R8P), abs(pk(2, i) * R_SPH - 1.0_R8P)))
   enddo
   call check('sphere SDF within planar-facet sag bound', err_d_sph <= 1.05_R8P * sag, ok_all)
   call check('sphere normal within planar-facet tilt bound h_s / R', err_n_sph <= 1.05_R8P * (h_s / R_SPH), ok_all)
   call check('sphere principal curvatures vs 1/R < 3.5e-2', err_k_sph < 3.5e-2_R8P, ok_all)

   ! Posed triaxial ellipsoid
   pose = pose_from_axis_angle([1.0_R8P, -2.0_R8P, 1.5_R8P], 0.42_R8P, [0.11_R8P, -0.07_R8P, 0.05_R8P])
   call build_ellipsoid_icosphere(3_I4P, ELL_A, ELL_B, ELL_C, fc, h_s, sag)
   call ell%adopt_facets(facets=fc)
   call ell%build_curvature(status=st)
   call check('ellipsoid build_curvature STATUS_OK', st == STATUS_OK, ok_all)

   do i = 1_I4P, NQ
      mu  = 1.0_R8P - (2.0_R8P * (real(i, R8P) - 0.5_R8P)) / real(NQ, R8P)
      rxy = sqrt(max(0.0_R8P, 1.0_R8P - mu * mu))
      az  = real(i - 1_I4P, R8P) * GOLDEN
      if (mod(i, 4_I4P) == 0_I4P) then
         rad = 0.78_R8P
      else
         rad = 1.24_R8P
      endif
      xb = [rad * ELL_A * rxy * cos(az), rad * ELL_B * rxy * sin(az), rad * ELL_C * mu]
      nw_ex = to_world(pose, xb)
      pts_w(i) = vector_R8P(nw_ex(1), nw_ex(2), nw_ex(3))
   enddo

   call ell%query_many(points=pts_w, distances=dist, closest_points=foot, normals=nrm, &
                       pose=pose, principal_curvatures=pk, principal_directions=pd, status=st)
   call check('posed ellipsoid query_many STATUS_OK', st == STATUS_OK, ok_all)

   err_phi_ell = 0.0_R8P
   err_n_ell   = 0.0_R8P
   err_k_ell   = 0.0_R8P
   err_kg_ell  = 0.0_R8P
   do i = 1_I4P, NQ
      xb = to_body(pose, foot(:, i))
      scale_ell = sqrt((xb(1) / ELL_A)**2 + (xb(2) / ELL_B)**2 + (xb(3) / ELL_C)**2)
      xg = xb / scale_ell
      call amos_levelset_ellipsoid(x=xg(1), y=xg(2), z=xg(3), cx=0.0_R8P, cy=0.0_R8P, cz=0.0_R8P, &
                                   a=ELL_A, b=ELL_B, c=ELL_C, phi=phi, grad_phi=gphi, normal=nb_ex, grad_norm=gnorm)
      err_phi_ell = max(err_phi_ell, abs(phi))
      nw_ex = rotate(pose, nb_ex)
      err_n_ell = max(err_n_ell, norm2(nrm(:, i) - nw_ex))
      call ellipsoid_principal_curvatures(xg, ELL_A, ELL_B, ELL_C, k1_ex, k2_ex)
      err_kg_ell = max(err_kg_ell, abs(k1_ex * k2_ex - 16.0_R8P / ((ELL_A * ELL_B * ELL_C)**2 * gnorm**4)))
      err_k_ell  = max(err_k_ell, max(abs(pk(1, i) - k1_ex), abs(pk(2, i) - k2_ex)) / max(k1_ex, 1.0_R8P))
   enddo
   call check('amos_levelset_ellipsoid zero-locus <= 1e-14', err_phi_ell <= 1.0e-14_R8P, ok_all)
   call check('Weingarten Gaussian curvature identity <= 1e-13', err_kg_ell <= 1.0e-13_R8P, ok_all)
   call check('posed ellipsoid normal within planar-facet tilt bound', err_n_ell <= 1.15_R8P * (h_s / ELL_C), ok_all)
   call check('posed ellipsoid principal curvatures vs Weingarten < 4.5e-2', err_k_ell < 4.5e-2_R8P, ok_all)
   endsubroutine test_geometry_and_curvature

   subroutine test_cut_cell_ellipsoid_invariants(ok_all)
   !< Test 2: 3-D cut-cell solid volume and wetted wall area on posed triaxial ellipsoid vs exact invariants.
   logical, intent(inout)          :: ok_all
   type(surface_stl_object)        :: ell
   type(facet_object), allocatable :: fc(:)
   type(rigid_pose_t)              :: pose
   type(cut_cells_3d_t)            :: cut
   type(cut_walls_3d_t)            :: walls
   real(R8P), allocatable          :: x(:), y(:), z(:)
   real(R8P)                       :: h_s, sag, v_mesh, c_mesh(3), v_box, v_fluid, v_solid_cut, v_exact
   real(R8P)                       :: a_cut, a_exact, dx
   integer(I4P)                    :: st

   pose = pose_from_axis_angle([0.5_R8P, 1.0_R8P, -0.8_R8P], 0.35_R8P, [0.05_R8P, -0.04_R8P, 0.03_R8P])
   call build_ellipsoid_icosphere(3_I4P, ELL_A, ELL_B, ELL_C, fc, h_s, sag)
   call ell%adopt_facets(facets=fc)
   call ell%move(pose)
   call ell%mass_properties(volume=v_mesh, center=c_mesh, status=st)
   call check('posed ellipsoid mass_properties STATUS_OK', st == STATUS_OK, ok_all)

   x = uniform_line(-0.80_R8P, 0.80_R8P, 16_I4P)
   y = uniform_line(-0.80_R8P, 0.80_R8P, 16_I4P)
   z = uniform_line(-0.80_R8P, 0.80_R8P, 16_I4P)
   call cut_cells_3d(ell, x, y, z, cut, status=st, walls=walls)
   call check('posed ellipsoid cut_cells_3d STATUS_OK', st == STATUS_OK, ok_all)

   dx          = (0.80_R8P - (-0.80_R8P)) / 16.0_R8P
   v_box       = (1.60_R8P)**3
   v_fluid     = sum(cut%alpha) * (dx**3)
   v_solid_cut = v_box - v_fluid
   v_exact     = (4.0_R8P / 3.0_R8P) * AMOS_PI * ELL_A * ELL_B * ELL_C
   a_cut       = sum(walls%wet_area(1:walls%n))
   a_exact     = exact_ellipsoid_area_gl4(ELL_A, ELL_B, ELL_C)

   call check('cut-cell solid volume matches faceted mass_properties <= 1e-12', &
              abs(v_solid_cut - v_mesh) / v_exact <= 1.0e-12_R8P, ok_all)
   call check('cut-cell solid volume within 1.5% of 4/3 pi a b c', &
              abs(v_solid_cut - v_exact) / v_exact < 1.5e-2_R8P, ok_all)
   call check('cut-cell wet area within 1.0% of AMOS GL4 ellipsoid area', &
              abs(a_cut - a_exact) / a_exact < 1.0e-2_R8P, ok_all)
   call cut_walls_reset(walls)
   endsubroutine test_cut_cell_ellipsoid_invariants

   subroutine test_ns_ib_and_bl_closures(ok_all)
   !< Test 3: 2-level (`h = R/5 -> R/10`) `fd_closure_3d` ghost convergence on `amos_mms_ns_ib` and `amos_ode_bl`.
   logical, intent(inout)          :: ok_all
   integer(I4P), parameter         :: NM = 3_I4P
   type(surface_stl_object)        :: sph, plate
   type(facet_object), allocatable :: fc(:)
   type(ib_closure_t)              :: cl, cl_bl
   type(amos_params_t)             :: p_iso, p_adi, p_bl
   real(R8P), allocatable          :: xs(:), ys(:), zs(:)
   real(R8P), allocatable          :: u_iso(:,:,:), t_iso(:,:,:), t_adi(:,:,:)
   real(R8P)                       :: h, b_box, h_s, sag, t_eval, rho, u, v, w, pr, temp
   real(R8P)                       :: tn(0:NM), fv(0:NM), ui(NM), q_val, l0, pw(3), dtn_loc, p_loc, tau_loc(3)
   real(R8P)                       :: err_u_dir(2), err_t_dir(2), err_t_neu(2)
   real(R8P)                       :: e_s(3), e_n(3), e_b(3), mach_m, pr_m, fpp_w, g_w, gp_w
   real(R8P)                       :: err_bl_wall_u, err_bl_wall_t, max_bl_probe_u
   integer(I4P)                    :: lvl, ng, n_bad, n_top, i, j, k, g, m, st
   logical                         :: bad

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

   p_adi         = p_iso
   p_adi%wall_bc = AMOS_WALL_ADIABATIC

   err_u_dir = 0.0_R8P
   err_t_dir = 0.0_R8P
   err_t_neu = 0.0_R8P
   n_bad     = 0_I4P

   do lvl = 1_I4P, 2_I4P
      call build_ellipsoid_icosphere(2_I4P + lvl, R_SPH, R_SPH, R_SPH, fc, h_s, sag)
      call sph%adopt_facets(facets=fc)

      h     = R_SPH / (8.0_R8P * real(2_I4P**(lvl - 1_I4P), R8P))
      b_box = R_SPH + 0.03_R8P + 8.0_R8P * h
      ng    = ceiling(2.0_R8P * b_box / h) + 1_I4P
      xs    = [(-b_box + real(i - 1_I4P, R8P) * h + 0.0371_R8P * h, i = 1_I4P, ng)]
      ys    = [(-b_box + real(i - 1_I4P, R8P) * h + 0.0613_R8P * h, i = 1_I4P, ng)]
      zs    = [(-b_box + real(i - 1_I4P, R8P) * h + 0.0829_R8P * h, i = 1_I4P, ng)]

      call fd_closure_3d(sph, xs, ys, zs, [1_I4P, 1_I4P, 1_I4P], cl, status=st, &
                         lengths=h * [1.0_R8P, 2.0_R8P, 3.0_R8P])
      call check('sphere fd_closure_3d STATUS_OK and n > 0', st == STATUS_OK .and. cl%n > 0_I4P, ok_all)

      if (allocated(u_iso)) deallocate(u_iso, t_iso, t_adi)
      allocate(u_iso(ng, ng, ng), t_iso(ng, ng, ng), t_adi(ng, ng, ng))
      do k = 1_I4P, ng
         do j = 1_I4P, ng
            do i = 1_I4P, ng
               call amos_mms_ns_ib_primitive(xs(i), ys(j), zs(k), t_eval, p_iso, rho, u, v, w, pr, temp)
               u_iso(i, j, k) = u
               t_iso(i, j, k) = temp
               call amos_mms_ns_ib_primitive(xs(i), ys(j), zs(k), t_eval, p_adi, rho, u, v, w, pr, temp)
               t_adi(i, j, k) = temp
            enddo
         enddo
      enddo

      tn(0)    = 0.0_R8P
      tn(1:NM) = cl%lengths(1:NM)
      do g = 1_I4P, cl%n
         bad = .false.
         do m = 1_I4P, NM
            ui(m) = interp_3d(xs, ys, zs, u_iso, cl%probe(:, m, g), cl%probe_cell(:, m, g), 5_I4P, bad)
         enddo
         if (bad) then
            n_bad = n_bad + 1_I4P
            cycle
         endif
         pw = R_SPH * cl%foot(:, g) / norm2(cl%foot(:, g))
         call amos_mms_ns_ib_primitive(pw(1), pw(2), pw(3), t_eval, p_iso, rho, u, v, w, pr, temp)
         fv(0)    = u ! exact no-slip u|_Gamma = 0 verified via AMOS oracle
         fv(1:NM) = ui(1:NM)
         call lagrange_eval(tn, fv, cl%distance(g), q_val, l0)
         call amos_mms_ns_ib_primitive(cl%points(1, g), cl%points(2, g), cl%points(3, g), t_eval, p_iso, &
                                       rho, u, v, w, pr, temp)
         err_u_dir(lvl) = max(err_u_dir(lvl), abs(q_val - u))

         do m = 1_I4P, NM
            ui(m) = interp_3d(xs, ys, zs, t_iso, cl%probe(:, m, g), cl%probe_cell(:, m, g), 5_I4P, bad)
         enddo
         fv(0)    = p_iso%t_wall
         fv(1:NM) = ui(1:NM)
         call lagrange_eval(tn, fv, cl%distance(g), q_val, l0)
         err_t_dir(lvl) = max(err_t_dir(lvl), abs(q_val - temp))

         do m = 1_I4P, NM
            ui(m) = interp_3d(xs, ys, zs, t_adi, cl%probe(:, m, g), cl%probe_cell(:, m, g), 5_I4P, bad)
         enddo
         call amos_mms_ns_ib_surface_traction(pw(1), pw(2), pw(3), t_eval, p_adi, p_loc, tau_loc, dtn_loc)
         q_val = neumann_eval(tn(1:NM), ui(1:NM), dtn_loc, cl%distance(g))
         call amos_mms_ns_ib_primitive(cl%points(1, g), cl%points(2, g), cl%points(3, g), t_eval, p_adi, &
                                       rho, u, v, w, pr, temp)
         err_t_neu(lvl) = max(err_t_neu(lvl), abs(q_val - temp))
      enddo
      call ib_closure_reset(cl)
   enddo

   call check('fd_closure_3d all probe stencils inside block', n_bad == 0_I4P, ok_all)
   call check('amos_mms_ns_ib no-slip Dirichlet order >= 1.7 and < 4.5e-3', &
              log(err_u_dir(1) / err_u_dir(2)) / log(2.0_R8P) >= 1.70_R8P .and. err_u_dir(2) < 4.5e-3_R8P, ok_all)
   call check('amos_mms_ns_ib isothermal Dirichlet order >= 1.7 and < 1.0e-3', &
              log(err_t_dir(1) / err_t_dir(2)) / log(2.0_R8P) >= 1.70_R8P .and. err_t_dir(2) < 1.0e-3_R8P, ok_all)
   call check('amos_mms_ns_ib adiabatic Neumann order >= 2.7 and < 1.0e-4', &
              log(err_t_neu(1) / err_t_neu(2)) / log(2.0_R8P) >= 2.70_R8P .and. err_t_neu(2) < 1.0e-4_R8P, ok_all)

   ! Rotated M = 2.0 Sutherland Clenshaw boundary layer on a tilted planar slab (`amos_ode_bl_primitive`)
   p_bl           = amos_default_params()
   p_bl%mode_id   = AMOS_BL_M2P0_SUTH_ISO
   p_bl%alpha_rot = 0.22_R8P
   p_bl%beta_rot  = -0.15_R8P
   p_bl%cx        = 0.0_R8P
   p_bl%cy        = 0.0_R8P
   p_bl%cz        = 0.0_R8P
   p_bl%lx        = 1.0_R8P
   p_bl%re_inf    = 1.0e4_R8P
   p_bl%t_ref     = 1.0_R8P
   p_bl%r_gas     = 1.0_R8P
   call amos_ode_bl_frame(alpha=p_bl%alpha_rot, beta=p_bl%beta_rot, e_s=e_s, e_n=e_n, e_b=e_b)
   call amos_ode_bl_wall_metadata(mode_id=AMOS_BL_M2P0_SUTH_ISO, mach_inf=mach_m, prandtl=pr_m, &
                                  fpp_wall=fpp_w, g_wall=g_w, gp_wall=gp_w)
   call build_tilted_slab(e_s, e_n, e_b, plate)
   call check('tilted BL slab is watertight', plate%is_watertight(), ok_all)
   call fd_closure_3d(plate, xs, ys, zs, [1_I4P, 1_I4P, 1_I4P], cl_bl, status=st, &
                      lengths=[0.04_R8P, 0.08_R8P])
   call check('tilted BL slab fd_closure_3d STATUS_OK and n > 0', st == STATUS_OK .and. cl_bl%n > 0_I4P, ok_all)

   err_bl_wall_u  = 0.0_R8P
   err_bl_wall_t  = 0.0_R8P
   max_bl_probe_u = 0.0_R8P
   n_top          = 0_I4P
   do g = 1_I4P, cl_bl%n
      ! Check ghosts projecting onto the top wetted wall (normal aligned with +e_n)
      if (dot_product(cl_bl%normal(:, g), e_n) > 0.99_R8P .and. &
          abs(dot_product(cl_bl%foot(:, g), e_s)) < 0.45_R8P .and. &
          abs(dot_product(cl_bl%foot(:, g), e_b)) < 0.45_R8P) then
         n_top = n_top + 1_I4P
         call amos_ode_bl_primitive(cl_bl%foot(1, g), cl_bl%foot(2, g), cl_bl%foot(3, g), p_bl, &
                                    rho, u, v, w, pr, temp)
         err_bl_wall_u = max(err_bl_wall_u, abs(u * e_s(1) + v * e_s(2) + w * e_s(3)))
         err_bl_wall_t = max(err_bl_wall_t, abs(temp - p_bl%t_ref * g_w))
         call amos_ode_bl_primitive(cl_bl%probe(1, 2, g), cl_bl%probe(2, 2, g), cl_bl%probe(3, 2, g), p_bl, &
                                    rho, u, v, w, pr, temp)
         max_bl_probe_u = max(max_bl_probe_u, u * e_s(1) + v * e_s(2) + w * e_s(3))
      endif
   enddo
   call check('amos_ode_bl M=2 top-wall ghost sample non-empty', n_top > 0_I4P, ok_all)
   call check('amos_ode_bl M=2 wall foot streamwise no-slip <= 1e-13', err_bl_wall_u <= 1.0e-13_R8P, ok_all)
   call check('amos_ode_bl M=2 wall foot isothermal T == g(0) T_ref <= 1e-13', err_bl_wall_t <= 1.0e-13_R8P, ok_all)
   call check('amos_ode_bl M=2 fluid probe samples supersonic shear layer', max_bl_probe_u > 1.0_R8P, ok_all)
   call ib_closure_reset(cl_bl)
   endsubroutine test_ns_ib_and_bl_closures

   subroutine test_ns_ib_surface_loads(ok_all)
   !< Test 4: compressible viscous + heat-flux sphere loads via FD `integrate_loads` and FV `cut_loads_3d` vs AMOS exact.
   logical, intent(inout)          :: ok_all
   type(surface_stl_object)        :: sph
   type(facet_object), allocatable :: fc(:)
   type(load_samples_t)            :: ls
   type(cut_cells_3d_t)            :: cut
   type(cut_walls_3d_t)            :: walls
   type(amos_params_t)             :: params
   real(R8P), allocatable          :: p_s(:), tau_s(:,:), q_s(:,:), x(:), y(:), z(:)
   real(R8P), allocatable          :: p_w(:), tau_w(:,:), q_w(:,:)
   real(R8P)                       :: h_s, sag, t_eval, xg(3), p_loc, tau_loc(3), dtn_loc
   real(R8P)                       :: fp(3), mp(3), fv(3), mv(3), fq(3), mq(3)
   real(R8P)                       :: c_dp_fd, c_dv_fd, nu_fd, c_dp_fv, c_dv_fv, nu_fv
   real(R8P)                       :: c_dp_ex, c_dv_ex, nu_ex, f_ref, q_ref
   integer(I4P)                    :: i, st

   call build_ellipsoid_icosphere(3_I4P, R_SPH, R_SPH, R_SPH, fc, h_s, sag)
   call sph%adopt_facets(facets=fc)

   t_eval           = 0.37_R8P
   params           = amos_default_params()
   params%cx        = 0.0_R8P
   params%cy        = 0.0_R8P
   params%cz        = 0.0_R8P
   params%geom_a    = R_SPH
   params%geom_b    = R_SPH
   params%geom_c    = R_SPH
   params%t_wall    = 1.25_R8P
   params%zeta_bulk = 4.0e-3_R8P
   params%visc_law  = AMOS_VISC_SUTHERLAND
   params%wall_bc   = AMOS_WALL_ISOTHERMAL

   call amos_mms_ns_ib_exact_sphere_loads(t=t_eval, params=params, c_dp=c_dp_ex, c_dv=c_dv_ex, nu_surf=nu_ex)
   f_ref = 0.5_R8P * AMOS_PI * R_SPH * R_SPH
   q_ref = 2.0_R8P * AMOS_PI * R_SPH * params%t_wall

   ! FD path (`load_samples_3d` Dunavant order 3 + `integrate_loads`)
   call load_samples_3d(sph, samples=ls, order=3_I4P, status=st)
   call check('load_samples_3d order=3 STATUS_OK', st == STATUS_OK .and. ls%n > 0_I4P, ok_all)
   allocate(p_s(ls%n), tau_s(3, ls%n), q_s(3, ls%n))
   q_s = 0.0_R8P
   do i = 1_I4P, ls%n
      xg = R_SPH * ls%points(:, i) / norm2(ls%points(:, i))
      call amos_mms_ns_ib_surface_traction(xg(1), xg(2), xg(3), t_eval, params, p_loc, tau_loc, dtn_loc)
      p_s(i)      = p_loc
      tau_s(:, i) = tau_loc
      q_s(1, i)   = dtn_loc
   enddo
   call integrate_loads(ls, fp, mp, status=st, pressure=p_s)
   call check('integrate_loads pressure STATUS_OK', st == STATUS_OK, ok_all)
   call integrate_loads(ls, fv, mv, status=st, shear=tau_s)
   call check('integrate_loads shear STATUS_OK', st == STATUS_OK, ok_all)
   call integrate_loads(ls, fq, mq, status=st, shear=q_s)
   call check('integrate_loads heat flux STATUS_OK', st == STATUS_OK, ok_all)
   c_dp_fd = fp(1) / f_ref
   c_dv_fd = fv(1) / f_ref
   nu_fd   = fq(1) / q_ref

   ! FV path (`cut_cells_3d(walls=)` + `cut_loads_3d`)
   x = uniform_line(-0.60_R8P, 0.60_R8P, 16_I4P)
   y = uniform_line(-0.60_R8P, 0.60_R8P, 16_I4P)
   z = uniform_line(-0.60_R8P, 0.60_R8P, 16_I4P)
   call cut_cells_3d(sph, x, y, z, cut, status=st, walls=walls)
   call check('sphere cut_cells_3d(walls=) STATUS_OK', st == STATUS_OK .and. walls%n > 0_I4P, ok_all)
   allocate(p_w(walls%n), tau_w(3, walls%n), q_w(3, walls%n))
   q_w = 0.0_R8P
   do i = 1_I4P, walls%n
      xg = R_SPH * walls%centroid(:, i) / norm2(walls%centroid(:, i))
      call amos_mms_ns_ib_surface_traction(xg(1), xg(2), xg(3), t_eval, params, p_loc, tau_loc, dtn_loc)
      p_w(i)      = p_loc
      tau_w(:, i) = tau_loc
      q_w(1, i)   = dtn_loc
   enddo
   call cut_loads_3d(walls, fp, mp, status=st, pressure=p_w)
   call check('cut_loads_3d pressure STATUS_OK', st == STATUS_OK, ok_all)
   call cut_loads_3d(walls, fv, mv, status=st, shear=tau_w)
   call check('cut_loads_3d shear STATUS_OK', st == STATUS_OK, ok_all)
   call cut_loads_3d(walls, fq, mq, status=st, shear=q_w)
   call check('cut_loads_3d heat flux STATUS_OK', st == STATUS_OK, ok_all)
   c_dp_fv = fp(1) / f_ref
   c_dv_fv = fv(1) / f_ref
   nu_fv   = fq(1) / q_ref

   call check('FD C_dp vs AMOS exact < 1.0e-2', abs(c_dp_fd - c_dp_ex) / abs(c_dp_ex) < 1.0e-2_R8P, ok_all)
   call check('FD C_dv vs AMOS exact < 1.0e-2', abs(c_dv_fd - c_dv_ex) / abs(c_dv_ex) < 1.0e-2_R8P, ok_all)
   call check('FD Nu vs AMOS exact < 1.0e-2', abs(nu_fd - nu_ex) / abs(nu_ex) < 1.0e-2_R8P, ok_all)
   call check('FV C_dp vs AMOS exact < 1.0e-2', abs(c_dp_fv - c_dp_ex) / abs(c_dp_ex) < 1.0e-2_R8P, ok_all)
   call check('FV C_dv vs AMOS exact < 1.0e-2', abs(c_dv_fv - c_dv_ex) / abs(c_dv_ex) < 1.0e-2_R8P, ok_all)
   call check('FV Nu vs AMOS exact < 1.0e-2', abs(nu_fv - nu_ex) / abs(nu_ex) < 1.0e-2_R8P, ok_all)
   call check('FD vs FV load agreement < 2.0e-3', &
              max(abs(c_dp_fd - c_dp_fv) / abs(c_dp_ex), abs(c_dv_fd - c_dv_fv) / abs(c_dv_ex)) < 2.0e-3_R8P, ok_all)

   call load_samples_reset(ls)
   call cut_walls_reset(walls)
   endsubroutine test_ns_ib_surface_loads

   subroutine test_device_twin_parity(ok_all)
   !< Test 5: bitwise host-vs-device twin parity across `query_many_device`, `fd_closure_3d`, `cut_cells_3d_device`,
   !< `load_samples_3d`, and `integrate_loads`, plus complete `exit_device` cleanup.
   logical, intent(inout)          :: ok_all
   integer(I4P), parameter         :: NQ = 32_I4P
   type(surface_stl_object)        :: sph
   type(facet_object), allocatable :: fc(:)
   type(ib_closure_t)              :: cl_h, cl_d
   type(load_samples_t)            :: ls_h, ls_d
   type(cut_cells_3d_t)            :: cut_h, cut_d
   type(cut_walls_3d_t)            :: w_h, w_d
   type(amos_params_t)             :: params
   type(vector_R8P)                :: pts(NQ)
   real(R8P)                       :: d_h(NQ), d_d(NQ), cp_h(3, NQ), cp_d(3, NQ), n_h(3, NQ), n_d(3, NQ)
   real(R8P)                       :: pk_h(2, NQ), pk_d(2, NQ), pd_h(3, 2, NQ), pd_d(3, 2, NQ)
   real(R8P), allocatable          :: x(:), y(:), z(:), p_s(:), tau_s(:,:)
   real(R8P)                       :: h_s, sag, fh(3), mh(3), fd(3), md(3), xg(3), p_loc, tau_loc(3), dtn_loc
   integer(I4P)                    :: i, st, nmis_q, nmis_w

   call build_ellipsoid_icosphere(2_I4P, R_SPH, R_SPH, R_SPH, fc, h_s, sag)
   call sph%adopt_facets(facets=fc)
   call sph%build_curvature(status=st)
   call check('device twin build_curvature STATUS_OK', st == STATUS_OK, ok_all)

   do i = 1_I4P, NQ
      pts(i) = vector_R8P(-0.6_R8P + 0.037_R8P * real(i, R8P), &
                          0.55_R8P - 0.031_R8P * real(i, R8P), &
                          -0.35_R8P + 0.023_R8P * real(i, R8P))
   enddo

   x = uniform_line(-0.65_R8P, 0.65_R8P, 12_I4P)
   y = uniform_line(-0.63_R8P, 0.67_R8P, 12_I4P)
   z = uniform_line(-0.66_R8P, 0.64_R8P, 12_I4P)

   call sph%query_many(points=pts, distances=d_h, closest_points=cp_h, normals=n_h, &
                       principal_curvatures=pk_h, principal_directions=pd_h, status=st)
   call fd_closure_3d(sph, x, y, z, [2_I4P, 2_I4P, 2_I4P], cl_h, status=st, lengths=[0.12_R8P, 0.24_R8P], ilw=.true.)
   call cut_cells_3d(sph, x, y, z, cut_h, status=st, walls=w_h)
   call load_samples_3d(sph, x, y, z, ls_h, status=st, order=3_I4P, lengths=[0.10_R8P])

   call sph%enter_device
   call check('sph%get_is_on_device() .and. is_curvature_on_device()', &
              sph%get_is_on_device() .and. sph%is_curvature_on_device(), ok_all)

   call sph%query_many_device(points=pts, distances=d_d, closest_points=cp_d, normals=n_d, &
                              principal_curvatures=pk_d, principal_directions=pd_d, status=st)
   call check('query_many_device STATUS_OK', st == STATUS_OK, ok_all)
   call fd_closure_3d(sph, x, y, z, [2_I4P, 2_I4P, 2_I4P], cl_d, status=st, lengths=[0.12_R8P, 0.24_R8P], &
                      ilw=.true., device=.true.)
   call check('fd_closure_3d(device=.true.) STATUS_OK', st == STATUS_OK, ok_all)
   call cut_cells_3d_device(sph, x, y, z, cut_d, status=st, walls=w_d)
   call check('cut_cells_3d_device(walls=) STATUS_OK', st == STATUS_OK, ok_all)
   call load_samples_3d(sph, x, y, z, ls_d, status=st, order=3_I4P, lengths=[0.10_R8P], device=.true.)
   call check('load_samples_3d(device=.true.) STATUS_OK', st == STATUS_OK, ok_all)

   params        = amos_default_params()
   params%geom_a = R_SPH
   params%geom_b = R_SPH
   params%geom_c = R_SPH
   allocate(p_s(ls_h%n), tau_s(3, ls_h%n))
   do i = 1_I4P, ls_h%n
      xg = R_SPH * ls_h%points(:, i) / norm2(ls_h%points(:, i))
      call amos_mms_ns_ib_surface_traction(xg(1), xg(2), xg(3), 0.20_R8P, params, p_loc, tau_loc, dtn_loc)
      p_s(i)      = p_loc
      tau_s(:, i) = tau_loc
   enddo
   call integrate_loads(ls_h, fh, mh, status=st, pressure=p_s, shear=tau_s, device=.false.)
   call integrate_loads(ls_d, fd, md, status=st, pressure=p_s, shear=tau_s, device=.true.)

   nmis_q = count_bits_diff_1d(d_h, d_d) + count_bits_diff_2d(cp_h, cp_d) + count_bits_diff_2d(n_h, n_d) + &
            count_bits_diff_2d(pk_h, pk_d)
   nmis_w = abs(w_h%n - w_d%n)
   if (w_h%n == w_d%n .and. w_h%n > 0_I4P) then
      nmis_w = nmis_w + count_bits_diff_1d(w_h%wet_area, w_d%wet_area) + &
               count_bits_diff_2d(w_h%area, w_d%area) + count_bits_diff_2d(w_h%centroid, w_d%centroid) + &
               count_bits_diff_1d(reshape(cut_h%alpha, [size(cut_h%alpha)]), reshape(cut_d%alpha, [size(cut_d%alpha)]))
   endif

   call check('query_many_device bitwise equal to query_many', nmis_q == 0_I4P, ok_all)
   call check('fd_closure_3d(device) bitwise equal to host', ib_closure_mismatches(cl_h, cl_d) == 0_I4P, ok_all)
   call check('cut_cells_3d_device(walls) bitwise equal to host', nmis_w == 0_I4P, ok_all)
   call check('load_samples_3d(device) bitwise equal to host', load_samples_mismatches(ls_h, ls_d) == 0_I4P, ok_all)
   call check('integrate_loads(device) bitwise equal to host', &
              count_bits_diff_1d(fh, fd) + count_bits_diff_1d(mh, md) == 0_I4P, ok_all)

   call sph%exit_device
   call cut_h%exit_device
   call cut_d%exit_device
   call cut_walls_reset(w_h)
   call cut_walls_reset(w_d)
   call ib_closure_reset(cl_h)
   call ib_closure_reset(cl_d)
   call load_samples_reset(ls_h)
   call load_samples_reset(ls_d)
   endsubroutine test_device_twin_parity

   ! -------------------------------------------------------------------------
   ! Helpers
   ! -------------------------------------------------------------------------

   subroutine check(label, cond, ok_flag)
   !< Record a single test assertion.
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

   pure function uniform_line(lo, hi, n_cells) result(line)
   !< Strictly increasing uniform grid line with `n_cells + 1` nodes over `[lo, hi]`.
   real(R8P),    intent(in) :: lo, hi
   integer(I4P), intent(in) :: n_cells
   real(R8P), allocatable   :: line(:)
   integer(I4P)             :: i

   allocate(line(n_cells + 1_I4P))
   do i = 0_I4P, n_cells
      line(i + 1_I4P) = lo + (hi - lo) * real(i, R8P) / real(n_cells, R8P)
   enddo
   endfunction uniform_line

   pure subroutine ellipsoid_principal_curvatures(xg, a, b, c, k1, k2)
   !< Exact Weingarten principal curvatures `k1 >= k2 > 0` at a point `xg` on `x^2/a^2 + y^2/b^2 + z^2/c^2 = 1`.
   real(R8P), intent(in)  :: xg(3), a, b, c
   real(R8P), intent(out) :: k1, k2
   real(R8P)              :: g(3), h_diag(3), gnorm, n(3), ref(3), t1(3), t2(3)
   real(R8P)              :: m11, m22, m12, tr_half, disc

   h_diag = [1.0_R8P / (a * a), 1.0_R8P / (b * b), 1.0_R8P / (c * c)]
   g      = [xg(1) * h_diag(1), xg(2) * h_diag(2), xg(3) * h_diag(3)]
   gnorm  = norm2(g)
   n      = g / gnorm
   if (abs(n(1)) < 0.8_R8P) then
      ref = [1.0_R8P, 0.0_R8P, 0.0_R8P]
   else
      ref = [0.0_R8P, 1.0_R8P, 0.0_R8P]
   endif
   t1 = cross3(n, ref)
   t1 = t1 / norm2(t1)
   t2 = cross3(n, t1)
   m11 = sum(t1 * h_diag * t1) / gnorm
   m22 = sum(t2 * h_diag * t2) / gnorm
   m12 = sum(t1 * h_diag * t2) / gnorm
   tr_half = 0.5_R8P * (m11 + m22)
   disc    = sqrt(max(0.0_R8P, (0.5_R8P * (m11 - m22))**2 + m12 * m12))
   k1      = tr_half + disc
   k2      = tr_half - disc
   endsubroutine ellipsoid_principal_curvatures

   pure function exact_ellipsoid_area_gl4(a, b, c) result(area)
   !< 15-digit exact surface area of triaxial ellipsoid `(a, b, c)` via composite `12 x 24` 4-pt AMOS Gauss-Legendre panels.
   real(R8P), intent(in)   :: a, b, c
   real(R8P)               :: area
   integer(I4P), parameter :: NMU = 12_I4P, NPH = 24_I4P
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
   !< Subdivided icosahedron projected onto the unit sphere and mapped onto `(a x, b y, c z)` with outward normals.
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
      vv(:, kk) = vv(:, kk) / norm2(vv(:, kk))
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
         edge_max = max(edge_max, norm2(v3(:, mod(j, 3_I4P) + 1_I4P) - v3(:, j)))
      enddo
      call fo(kk)%compute_metrix
      cen      = (v3(:, 1) + v3(:, 2) + v3(:, 3)) / 3.0_R8P
      cen_true = cen / sqrt((cen(1) / a)**2 + (cen(2) / b)**2 + (cen(3) / c)**2)
      nn       = cross3(v3(:, 2) - v3(:, 1), v3(:, 3) - v3(:, 1))
      nn       = nn / norm2(nn)
      sag_max  = max(sag_max, abs(dot_product(cen_true - v3(:, 1), nn)))
   enddo
   endsubroutine build_ellipsoid_icosphere

   subroutine build_tilted_slab(e_s, e_n, e_b, surf)
   !< Watertight 12-facet tilted rectangular slab whose top face lies on `(x . e_n) = 0` with outward normal `+e_n`.
   real(R8P),                intent(in)  :: e_s(3), e_n(3), e_b(3)
   type(surface_stl_object), intent(out) :: surf
   type(facet_object), allocatable       :: fc(:)
   real(R8P)                             :: c(3, 8)
   integer(I4P), parameter               :: TRI(3, 12) = reshape([ &
      5, 8, 7,  5, 7, 6, & ! top face y_n = 0, outward +e_n
      1, 2, 3,  1, 3, 4, & ! bottom face y_n = -0.30, outward -e_n
      1, 5, 6,  1, 6, 2, & ! -e_b side, outward -e_b
      4, 3, 7,  4, 7, 8, & ! +e_b side, outward +e_b
      1, 4, 8,  1, 8, 5, & ! -e_s side, outward -e_s
      2, 6, 7,  2, 7, 3], [3, 12]) ! +e_s side, outward +e_s
   integer(I4P)                          :: k, j

   c(:, 1) = -0.60_R8P * e_s - 0.30_R8P * e_n - 0.60_R8P * e_b
   c(:, 2) =  0.60_R8P * e_s - 0.30_R8P * e_n - 0.60_R8P * e_b
   c(:, 3) =  0.60_R8P * e_s - 0.30_R8P * e_n + 0.60_R8P * e_b
   c(:, 4) = -0.60_R8P * e_s - 0.30_R8P * e_n + 0.60_R8P * e_b
   c(:, 5) = -0.60_R8P * e_s                  - 0.60_R8P * e_b
   c(:, 6) =  0.60_R8P * e_s                  - 0.60_R8P * e_b
   c(:, 7) =  0.60_R8P * e_s                  + 0.60_R8P * e_b
   c(:, 8) = -0.60_R8P * e_s                  + 0.60_R8P * e_b

   allocate(fc(12))
   do k = 1_I4P, 12_I4P
      do j = 1_I4P, 3_I4P
         fc(k)%vertex(j) = vector_R8P(c(1, TRI(j, k)), c(2, TRI(j, k)), c(3, TRI(j, k)))
      enddo
      call fc(k)%compute_metrix
   enddo
   call surf%adopt_facets(facets=fc)
   endsubroutine build_tilted_slab

   pure function unit_mid(p1, p2) result(pm)
   !< Midpoint projected onto the unit sphere.
   real(R8P), intent(in) :: p1(3), p2(3)
   real(R8P)             :: pm(3)

   pm = (p1 + p2) / norm2(p1 + p2)
   endfunction unit_mid

   pure function cross3(a, b) result(c)
   !< 3-D cross product.
   real(R8P), intent(in) :: a(3), b(3)
   real(R8P)             :: c(3)

   c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
   endfunction cross3

   pure subroutine lagrange_eval(tn, fv, s, q, l0)
   !< Interpolating polynomial through `(tn(0:m), fv(0:m))` evaluated at `s`.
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
   !< Degree-`m` polynomial `q` with `q'(0) = gn` and `q(tn(1:m)) = fv(1:m)` evaluated at `s`.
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
         piv     = a(j, i) / a(i, i)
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

   function interp_3d(xs, ys, zs, ug, p, cel, np, bad) result(val)
   !< Tensor-product Lagrange interpolation on `np` points per axis centered on `cel(1:3)`.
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
   !< First node index of an `np`-point interpolation stencil around cell `ci`.
   integer(I4P), intent(in)    :: ci, n_line, np
   real(R8P),    intent(in)    :: line(:), x_pt
   logical,      intent(inout) :: bad

   if (np == 4_I4P) then
      s0 = ci - 1_I4P
   else
      if (x_pt - line(ci) <= line(ci + 1_I4P) - x_pt) then
         s0 = ci - 2_I4P
      else
         s0 = ci - 1_I4P
      endif
   endif
   if (s0 < 1_I4P .or. s0 + np - 1_I4P > n_line) bad = .true.
   endfunction stencil_start

   pure function lagrange_weights_1d(xn, xp) result(w)
   !< 1-D Lagrange basis weights at `xp`.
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
   !< Count elementwise IEEE-754 bit mismatches between two 1-D `R8P` arrays.
   real(R8P), intent(in) :: a(:), b(:)
   integer(I4P)          :: i

   n_diff = abs(size(a, kind=I4P) - size(b, kind=I4P))
   do i = 1_I4P, min(size(a, kind=I4P), size(b, kind=I4P))
      if (transfer(a(i), 0_int64) /= transfer(b(i), 0_int64)) n_diff = n_diff + 1_I4P
   enddo
   endfunction count_bits_diff_1d

   pure integer(I4P) function count_bits_diff_2d(a, b) result(n_diff)
   !< Count elementwise IEEE-754 bit mismatches between two 2-D `R8P` arrays.
   real(R8P), intent(in) :: a(:,:), b(:,:)
   integer(I4P)          :: i, j

   n_diff = abs(size(a, 1, kind=I4P) - size(b, 1, kind=I4P)) + abs(size(a, 2, kind=I4P) - size(b, 2, kind=I4P))
   do j = 1_I4P, min(size(a, 2, kind=I4P), size(b, 2, kind=I4P))
      do i = 1_I4P, min(size(a, 1, kind=I4P), size(b, 1, kind=I4P))
         if (transfer(a(i, j), 0_int64) /= transfer(b(i, j), 0_int64)) n_diff = n_diff + 1_I4P
      enddo
   enddo
   endfunction count_bits_diff_2d
endprogram fossil_test_amos
