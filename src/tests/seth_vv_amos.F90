!< SETH verification (H4): 3-D curved sharp-IB TENO-5 probes, 3-D Ducros rotational invariance & selectivity, and 3-D KEEP-PE/hybrid verification with AMOS.
module seth_vv_amos_mod
!< Support routines for `seth_vv_amos` (issue #14, step 1.2, case H4).
use amos, only : amos_params_t, amos_default_params, amos_gl4_point, amos_gl4_reduce_1d, &
                 amos_levelset_sphere, amos_levelset_ellipsoid, &
                 amos_mms_ns_ib_primitive, amos_mms_ns_ib_primitive_grads, &
                 amos_mms_ns_periodic_primitive, amos_mms_ns_periodic_state, amos_mms_ns_periodic_source, &
                 amos_ode_bl_frame, amos_ode_bl_primitive, &
                 amos_ode_mhd_frame, amos_ode_mhd_primitive, amos_ode_mhd_state, &
                 AMOS_PI, AMOS_NV_NS, AMOS_NV_MHD_GLM, AMOS_IQ_BY, AMOS_WALL_ISOTHERMAL, AMOS_WALL_ADIABATIC, &
                 AMOS_BL_M0P5_SUTH_ADI, AMOS_BL_M2P0_SUTH_ADI, AMOS_BL_M4P0_POW_ISO, &
                 AMOS_MHD_BECKER_MF2P0_CONST, AMOS_MHD_BECKER_MF2P2_SUTH, AMOS_MHD_BECKER_MF2P5_POW, &
                 AMOS_MHD_TEARING_S100_GUIDE
use ruth, only : ruth_euler_conservative_to_auxiliary, ruth_euler_roe_average, ruth_euler_eigenvectors, &
                 ruth_euler_hllc, ruth_euler_llf
use selah, only : stepper, box, box_interior, SCHEME_SSP_33, FORM_SHU_OSHER_2R
use seth
use seth_test_parameters, only : CENTRAL_FLOOR_N, CONV_ORDER_LOSS, EPS_FIELD_SENSOR, EPS_ZT, ORDER_FLOOR, &
                                 ORDER_FLOOR_EULER, ORDERS_AT_FLOOR_OK, POSITIVITY_FLOOR, TOL_CONSERVATION, &
                                 TOL_DUCROS_SQRT, TOL_KE_PEP, T_SLACK
use seth_vv_report, only : vv_open, vv_report
implicit none
private
public :: check_ib_teno5_probes, check_ducros_3d, check_keep3d_and_hybrids

integer(I4P), parameter :: NG3 = 4_I4P !< Ghost width for 8-point KEEP-PE8 and 6-point WENO/TENO.
real(R_P),    parameter :: EPS = epsilon(1.0_R_P)

contains
   pure recursive function pairwise_sum(a) result(s)
   !< Recursive pairwise sum (`O(log N * eps)` diagnostic floor per `CLAUDE-gpu.md`).
   real(R_P), intent(in) :: a(:)
   real(R_P)             :: s
   integer               :: m
   if (size(a) <= 8) then
      s = sum(a)
   else
      m = size(a) / 2
      s = pairwise_sum(a(1:m)) + pairwise_sum(a(m + 1:))
   endif
   endfunction pairwise_sum

   pure subroutine rotation_matrix_3d(alpha, beta, rot)
   !< Right-handed 3-D rotation matrix `R = R_y(-beta) R_z(alpha)` (`det R = +1`, `R^T R = I`).
   real(R_P), intent(in)  :: alpha, beta
   real(R_P), intent(out) :: rot(3, 3)
   real(R_P)              :: ca, sa, cb, sb
   ca = cos(alpha) ; sa = sin(alpha)
   cb = cos(beta)  ; sb = sin(beta)
   rot(1, 1) =  ca * cb ; rot(1, 2) = -sa ; rot(1, 3) = -ca * sb
   rot(2, 1) =  sa * cb ; rot(2, 2) =  ca ; rot(2, 3) = -sa * sb
   rot(3, 1) =  sb      ; rot(3, 2) = 0.0_R_P ; rot(3, 3) = cb
   endsubroutine rotation_matrix_3d

   pure subroutine exact_euler_div_3d(x, y, z, params, div_f)
   !< Exact analytical 3-D inviscid Euler spatial flux divergence `div(F_Euler)(x, y, z, t=0)`.
   !<
   !< `amos_mms_ns_periodic_source` with `mu0_visc = zeta_bulk = 0` equals `dQ/dt + div(F_Euler)`. Since every
   !< component of `Q(x, y, z, t)` is a trigonometric polynomial in `t` of period `1` and max harmonic `M = 3`,
   !< the 6-point O(1)-spacing (`t = +-1/8, +-1/4, +-3/8`) Fourier differentiation rule evaluates `dQ/dt(t=0)`
   !< analytically with zero truncation error and zero small-step cancellation in both `R4P` and `R8P`.
   real(R_P),           intent(in)  :: x, y, z
   type(amos_params_t), intent(in)  :: params
   real(R_P),           intent(out) :: div_f(AMOS_NV_NS)
   real(R_P)                        :: s_tot(AMOS_NV_NS), qp(AMOS_NV_NS), qm(AMOS_NV_NS)
   real(R_P)                        :: d1(AMOS_NV_NS), d2(AMOS_NV_NS), d3(AMOS_NV_NS), dq_dt(AMOS_NV_NS), inv_s2

   call amos_mms_ns_periodic_source(x=x, y=y, z=z, t=0.0_R_P, params=params, s=s_tot)
   call amos_mms_ns_periodic_state(x=x, y=y, z=z, t= 0.125_R_P, params=params, q=qp)
   call amos_mms_ns_periodic_state(x=x, y=y, z=z, t=-0.125_R_P, params=params, q=qm)
   d1 = qp - qm
   call amos_mms_ns_periodic_state(x=x, y=y, z=z, t= 0.250_R_P, params=params, q=qp)
   call amos_mms_ns_periodic_state(x=x, y=y, z=z, t=-0.250_R_P, params=params, q=qm)
   d2 = qp - qm
   call amos_mms_ns_periodic_state(x=x, y=y, z=z, t= 0.375_R_P, params=params, q=qp)
   call amos_mms_ns_periodic_state(x=x, y=y, z=z, t=-0.375_R_P, params=params, q=qm)
   d3 = qp - qm

   inv_s2 = 1.0_R_P / sqrt(2.0_R_P)
   dq_dt  = 2.0_R_P * AMOS_PI * ((inv_s2 + 0.5_R_P) * d1 - 0.5_R_P * d2 + (inv_s2 - 0.5_R_P) * d3)
   div_f  = s_tot - dq_dt
   endsubroutine exact_euler_div_3d

   subroutine check_ib_teno5_probes(rep, good)
   !< Block 1: 3-D curved sharp-IB 5-point wall-normal probes (`seth_sensor_teno_5`) across spheres, triaxial
   !< ellipsoids, rotated 3-D compressible boundary layers, and rotated 3-D Becker MHD shocks.
   logical, intent(in)  :: rep
   logical, intent(out) :: good
   integer(I4P), parameter :: N_RAYS = 64_I4P
   integer(I4P), parameter :: BL_MODES(3) = [AMOS_BL_M0P5_SUTH_ADI, AMOS_BL_M2P0_SUTH_ADI, AMOS_BL_M4P0_POW_ISO]
   type(amos_params_t)     :: p_sph, p_ell, p_bl, p_bk
   real(R_P)               :: golden, z_fib, r_fib, phi_fib, ux, uy, uz
   real(R_P)               :: xw, yw, zw, phi_ls, gphi(3), nrm(3), gn, dn, xk, yk, zk
   real(R_P)               :: rho, u, v, w, pr, temp, bx, by, bz, v5(0:4), rmu, s_val
   real(R_P)               :: e_s(3), e_n(3), e_b(3), e_t(3)
   real(R_P)               :: s_min_ell, s_min_bl, s_min_bk_dns, s_max_jump, s_max_bk_coarse
   integer(I4P)            :: ir, k, bc_idx, m_idx, isweep, n_flag_smooth, n_flag_jump, n_flag_bl
   integer(I4P)            :: n_flag_bk_coarse, n_flag_bk_dns
   integer                 :: uf

   good   = .true.
   golden = 0.5_R_P * (1.0_R_P + sqrt(5.0_R_P))

   p_sph         = amos_default_params()
   p_sph%amp     = 0.20_R_P
   p_sph%geom_a  = 0.35_R_P
   p_sph%geom_b  = 0.35_R_P
   p_sph%geom_c  = 0.35_R_P

   p_ell         = amos_default_params()
   p_ell%amp     = 0.20_R_P
   p_ell%geom_a  = 0.42_R_P
   p_ell%geom_b  = 0.33_R_P
   p_ell%geom_c  = 0.26_R_P

   dn            = 0.025_R_P
   n_flag_smooth = 0_I4P
   n_flag_jump   = 0_I4P
   s_min_ell     = 1.0_R_P
   s_max_jump    = 0.0_R_P

   do bc_idx = 1_I4P, 2_I4P
      p_sph%wall_bc = merge(AMOS_WALL_ISOTHERMAL, AMOS_WALL_ADIABATIC, bc_idx == 1_I4P)
      p_ell%wall_bc = p_sph%wall_bc
      do ir = 1_I4P, N_RAYS
         z_fib   = 1.0_R_P - (2.0_R_P * real(ir, R_P) - 1.0_R_P) / real(N_RAYS, R_P)
         r_fib   = sqrt(max(0.0_R_P, 1.0_R_P - z_fib * z_fib))
         phi_fib = 2.0_R_P * AMOS_PI * real(ir - 1_I4P, R_P) / golden
         ux      = r_fib * cos(phi_fib)
         uy      = r_fib * sin(phi_fib)
         uz      = z_fib

         ! 1a. Sphere smooth fluid wall-normal probe vs solid/fluid jump across phi = 0
         xw = p_sph%geom_a * ux ; yw = p_sph%geom_a * uy ; zw = p_sph%geom_a * uz
         call amos_levelset_sphere(xw, yw, zw, 0.0_R_P, 0.0_R_P, 0.0_R_P, p_sph%geom_a, phi_ls, gphi, nrm, gn)
         if (abs(phi_ls) > 32.0_R_P * EPS .or. abs( norm2(nrm) - 1.0_R_P ) > 32.0_R_P * EPS) good = .false.
         do k = 0_I4P, 4_I4P
            xk = xw + real(k + 1_I4P, R_P) * dn * nrm(1)
            yk = yw + real(k + 1_I4P, R_P) * dn * nrm(2)
            zk = zw + real(k + 1_I4P, R_P) * dn * nrm(3)
            call amos_mms_ns_ib_primitive(xk, yk, zk, 0.1_R_P, p_sph, rho, u, v, w, pr, temp)
            v5(k) = rho + 0.3_R_P * u
         enddo
         rmu = 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P)
         call seth_sensor_teno_5(v5, rmu, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_val)
         if (s_val < 1.0_R_P) n_flag_smooth = n_flag_smooth + 1_I4P

         ! Straddling ray across Gamma (k = 0, 1 inside solid mask state; k = 2, 3, 4 in exterior fluid)
         do k = 0_I4P, 4_I4P
            xk = xw + (real(k, R_P) - 1.5_R_P) * dn * nrm(1)
            yk = yw + (real(k, R_P) - 1.5_R_P) * dn * nrm(2)
            zk = zw + (real(k, R_P) - 1.5_R_P) * dn * nrm(3)
            call amos_levelset_sphere(xk, yk, zk, 0.0_R_P, 0.0_R_P, 0.0_R_P, p_sph%geom_a, phi_ls, gphi, gphi, gn)
            if (phi_ls < 0.0_R_P) then
               v5(k) = 0.15_R_P
            else
               call amos_mms_ns_ib_primitive(xk, yk, zk, 0.1_R_P, p_sph, rho, u, v, w, pr, temp)
               v5(k) = rho
            endif
         enddo
         rmu = 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P)
         call seth_sensor_teno_5(v5, rmu, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_val)
         if (s_val < 1.0_R_P) n_flag_jump = n_flag_jump + 1_I4P
         s_max_jump = max(s_max_jump, s_val)

         ! 1b. Triaxial ellipsoid smooth fluid wall-normal probe
         xw = p_ell%geom_a * ux ; yw = p_ell%geom_b * uy ; zw = p_ell%geom_c * uz
         call amos_levelset_ellipsoid(xw, yw, zw, 0.0_R_P, 0.0_R_P, 0.0_R_P, &
                                      p_ell%geom_a, p_ell%geom_b, p_ell%geom_c, phi_ls, gphi, nrm, gn)
         if (abs(phi_ls) > 32.0_R_P * EPS .or. abs( norm2(nrm) - 1.0_R_P ) > 32.0_R_P * EPS) good = .false.
         do k = 0_I4P, 4_I4P
            xk = xw + real(k + 1_I4P, R_P) * dn * nrm(1)
            yk = yw + real(k + 1_I4P, R_P) * dn * nrm(2)
            zk = zw + real(k + 1_I4P, R_P) * dn * nrm(3)
            call amos_mms_ns_ib_primitive(xk, yk, zk, 0.1_R_P, p_ell, rho, u, v, w, pr, temp)
            v5(k) = temp + 0.25_R_P * pr
         enddo
         rmu = 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P)
         call seth_sensor_teno_5(v5, rmu, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_val)
         s_min_ell = min(s_min_ell, s_val)
         if (s_val < 1.0_R_P) n_flag_smooth = n_flag_smooth + 1_I4P
      enddo
   enddo

   ! 1c. Rotated 3-D compressible boundary-layer wall-normal rays (Mach 0.5, 2.0, 4.0)
   p_bl           = amos_default_params()
   p_bl%re_inf    = 100.0_R_P
   p_bl%alpha_rot = 0.42_R_P
   p_bl%beta_rot  = -0.31_R_P
   call amos_ode_bl_frame(p_bl%alpha_rot, p_bl%beta_rot, e_s, e_n, e_b)
   n_flag_bl = 0_I4P
   s_min_bl  = 1.0_R_P
   do m_idx = 1_I4P, 3_I4P
      p_bl%mode_id = BL_MODES(m_idx)
      do ir = 1_I4P, 20_I4P
         xw = (0.15_R_P * real(ir - 10_I4P, R_P)) * e_s(1) + (0.05_R_P * real(ir, R_P)) * e_b(1)
         yw = (0.15_R_P * real(ir - 10_I4P, R_P)) * e_s(2) + (0.05_R_P * real(ir, R_P)) * e_b(2)
         zw = (0.15_R_P * real(ir - 10_I4P, R_P)) * e_s(3) + (0.05_R_P * real(ir, R_P)) * e_b(3)
         do k = 0_I4P, 4_I4P
            xk = xw + (0.05_R_P + real(k, R_P) * 0.02_R_P) * e_n(1)
            yk = yw + (0.05_R_P + real(k, R_P) * 0.02_R_P) * e_n(2)
            zk = zw + (0.05_R_P + real(k, R_P) * 0.02_R_P) * e_n(3)
            call amos_ode_bl_primitive(xk, yk, zk, p_bl, rho, u, v, w, pr, temp)
            v5(k) = rho * (u * e_s(1) + v * e_s(2) + w * e_s(3))
         enddo
         rmu = 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P)
         call seth_sensor_teno_5(v5, rmu, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_val)
         s_min_bl = min(s_min_bl, s_val)
         if (s_val < 1.0_R_P) n_flag_bl = n_flag_bl + 1_I4P
      enddo
   enddo

   ! 1d. Rotated 3-D Becker MHD shock rays: coarse shock-capturing dn = 1.2 vs DNS-resolved dn = 0.015
   p_bk           = amos_default_params()
   p_bk%mode_id   = AMOS_MHD_BECKER_MF2P5_POW
   p_bk%alpha_rot = 0.55_R_P
   p_bk%beta_rot  = 0.37_R_P
   call amos_ode_mhd_frame(p_bk%alpha_rot, p_bk%beta_rot, e_n, e_t, e_b)
   n_flag_bk_coarse = 0_I4P
   n_flag_bk_dns    = 0_I4P
   s_max_bk_coarse  = 0.0_R_P
   s_min_bk_dns     = 1.0_R_P
   do ir = 1_I4P, 16_I4P
      xw = 0.03_R_P * real(ir - 8_I4P, R_P) * e_t(1)
      yw = 0.03_R_P * real(ir - 8_I4P, R_P) * e_t(2)
      zw = 0.03_R_P * real(ir - 8_I4P, R_P) * e_t(3)

      ! Coarse ray straddling xi = 0 with off-centre shift
      do k = 0_I4P, 4_I4P
         xk = xw + ((real(k, R_P) - 1.65_R_P) * 1.2_R_P) * e_n(1)
         yk = yw + ((real(k, R_P) - 1.65_R_P) * 1.2_R_P) * e_n(2)
         zk = zw + ((real(k, R_P) - 1.65_R_P) * 1.2_R_P) * e_n(3)
         call amos_ode_mhd_primitive(xk, yk, zk, 0.0_R_P, p_bk, rho, u, v, w, pr, temp, bx, by, bz)
         v5(k) = rho
      enddo
      rmu = 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P)
      call seth_sensor_teno_5(v5, rmu, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_val)
      if (s_val < 1.0_R_P) n_flag_bk_coarse = n_flag_bk_coarse + 1_I4P
      s_max_bk_coarse = max(s_max_bk_coarse, s_val)

      ! DNS-resolved ray inside the viscous shock core (dn = 0.015)
      do k = 0_I4P, 4_I4P
         xk = xw + ((real(k, R_P) - 2.0_R_P) * 0.015_R_P) * e_n(1)
         yk = yw + ((real(k, R_P) - 2.0_R_P) * 0.015_R_P) * e_n(2)
         zk = zw + ((real(k, R_P) - 2.0_R_P) * 0.015_R_P) * e_n(3)
         call amos_ode_mhd_primitive(xk, yk, zk, 0.0_R_P, p_bk, rho, u, v, w, pr, temp, bx, by, bz)
         v5(k) = rho
      enddo
      rmu = 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P)
      call seth_sensor_teno_5(v5, rmu, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_val)
      if (s_val < 1.0_R_P) n_flag_bk_dns = n_flag_bk_dns + 1_I4P
      s_min_bk_dns = min(s_min_bk_dns, s_val)
   enddo

   print '(A,I0,A,I0,A,I0,A,I0,A,I0)', '   teno_5 probes: smooth_ib_flagged=', n_flag_smooth, &
         ' ib_jump_flagged=', n_flag_jump, '/128 bl_flagged=', n_flag_bl, &
         ' becker_coarse=', n_flag_bk_coarse, '/16 becker_dns=', n_flag_bk_dns
   if (n_flag_smooth /= 0_I4P .or. n_flag_jump /= 2_I4P * N_RAYS .or. n_flag_bl /= 0_I4P .or. &
       n_flag_bk_coarse /= 16_I4P .or. n_flag_bk_dns /= 0_I4P) good = .false.

   if (rep) then
      call vv_open('amos-ib-sensors.dat', uf, 'dn s_ellipsoid_ib s_mach4_bl s_becker_shock s_ib_solid_jump')
      p_bl%mode_id = AMOS_BL_M4P0_POW_ISO
      call amos_ode_bl_frame(p_bl%alpha_rot, p_bl%beta_rot, e_s, e_n, e_b)
      xw = p_ell%geom_a * (1.0_R_P / sqrt(3.0_R_P))
      yw = p_ell%geom_b * (1.0_R_P / sqrt(3.0_R_P))
      zw = p_ell%geom_c * (1.0_R_P / sqrt(3.0_R_P))
      call amos_levelset_ellipsoid(xw, yw, zw, 0.0_R_P, 0.0_R_P, 0.0_R_P, &
                                   p_ell%geom_a, p_ell%geom_b, p_ell%geom_c, phi_ls, gphi, nrm, gn)
      do isweep = 1_I4P, 28_I4P
         dn = 0.008_R_P * (2.2_R_P / 0.008_R_P)**(real(isweep - 1_I4P, R_P) / 27.0_R_P)

         ! Ellipsoid smooth fluid probe (scaled dn <= 0.12 so points remain well behaved)
         do k = 0_I4P, 4_I4P
            xk = xw + real(k + 1_I4P, R_P) * min(dn, 0.15_R_P) * nrm(1)
            yk = yw + real(k + 1_I4P, R_P) * min(dn, 0.15_R_P) * nrm(2)
            zk = zw + real(k + 1_I4P, R_P) * min(dn, 0.15_R_P) * nrm(3)
            call amos_mms_ns_ib_primitive(xk, yk, zk, 0.1_R_P, p_ell, rho, u, v, w, pr, temp)
            v5(k) = rho
         enddo
         call seth_sensor_teno_5(v5, 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P), &
                                 SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_min_ell)

         ! Mach-4 BL wall-normal probe
         do k = 0_I4P, 4_I4P
            xk = (0.04_R_P + real(k, R_P) * min(dn, 0.12_R_P)) * e_n(1)
            yk = (0.04_R_P + real(k, R_P) * min(dn, 0.12_R_P)) * e_n(2)
            zk = (0.04_R_P + real(k, R_P) * min(dn, 0.12_R_P)) * e_n(3)
            call amos_ode_bl_primitive(xk, yk, zk, p_bl, rho, u, v, w, pr, temp)
            v5(k) = rho * (u * e_s(1) + v * e_s(2) + w * e_s(3))
         enddo
         call seth_sensor_teno_5(v5, 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P), &
                                 SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_min_bl)

         ! Becker MHD shock probe across resolution scale dn (DNS -> under-resolved)
         call amos_ode_mhd_frame(p_bk%alpha_rot, p_bk%beta_rot, e_n, e_t, e_b)
         do k = 0_I4P, 4_I4P
            xk = ((real(k, R_P) - 1.65_R_P) * dn) * e_n(1)
            yk = ((real(k, R_P) - 1.65_R_P) * dn) * e_n(2)
            zk = ((real(k, R_P) - 1.65_R_P) * dn) * e_n(3)
            call amos_ode_mhd_primitive(xk, yk, zk, 0.0_R_P, p_bk, rho, u, v, w, pr, temp, bx, by, bz)
            v5(k) = rho
         enddo
         call seth_sensor_teno_5(v5, 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P), &
                                 SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_val)

         ! Solid-fluid jump probe across phi = 0
         do k = 0_I4P, 4_I4P
            xk = xw + (real(k, R_P) - 1.5_R_P) * min(dn, 0.15_R_P) * nrm(1)
            yk = yw + (real(k, R_P) - 1.5_R_P) * min(dn, 0.15_R_P) * nrm(2)
            zk = zw + (real(k, R_P) - 1.5_R_P) * min(dn, 0.15_R_P) * nrm(3)
            call amos_levelset_ellipsoid(xk, yk, zk, 0.0_R_P, 0.0_R_P, 0.0_R_P, &
                                         p_ell%geom_a, p_ell%geom_b, p_ell%geom_c, phi_ls, gphi, gphi, gn)
            if (phi_ls < 0.0_R_P) then
               v5(k) = 0.15_R_P
            else
               call amos_mms_ns_ib_primitive(xk, yk, zk, 0.1_R_P, p_ell, rho, u, v, w, pr, temp)
               v5(k) = rho
            endif
         enddo
         call seth_sensor_teno_5(v5, 1.0_R_P / max(maxval(abs(v5)), 1.0_R_P), &
                                 SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_max_jump)

         write(uf, '(5(ES14.6,1X))') dn, s_min_ell, s_min_bl, s_val, s_max_jump
      enddo
      close(uf)
   endif
   endsubroutine check_ib_teno5_probes

   pure subroutine fd_vel_grad_mhd(x, y, z, h, params, g)
   !< Second-order central 3-D velocity gradient `g(a, b) = du_a / dx_b` of an `amos_ode_mhd` field.
   real(R_P),           intent(in)  :: x, y, z, h
   type(amos_params_t), intent(in)  :: params
   real(R_P),           intent(out) :: g(3, 3)
   real(R_P)                        :: rho, up, vp, wp, um, vm, wm, pr, temp, bx, by, bz, inv2h

   inv2h = 0.5_R_P / h
   call amos_ode_mhd_primitive(x + h, y, z, 0.0_R_P, params, rho, up, vp, wp, pr, temp, bx, by, bz)
   call amos_ode_mhd_primitive(x - h, y, z, 0.0_R_P, params, rho, um, vm, wm, pr, temp, bx, by, bz)
   g(1, 1) = (up - um) * inv2h ; g(2, 1) = (vp - vm) * inv2h ; g(3, 1) = (wp - wm) * inv2h

   call amos_ode_mhd_primitive(x, y + h, z, 0.0_R_P, params, rho, up, vp, wp, pr, temp, bx, by, bz)
   call amos_ode_mhd_primitive(x, y - h, z, 0.0_R_P, params, rho, um, vm, wm, pr, temp, bx, by, bz)
   g(1, 2) = (up - um) * inv2h ; g(2, 2) = (vp - vm) * inv2h ; g(3, 2) = (wp - wm) * inv2h

   call amos_ode_mhd_primitive(x, y, z + h, 0.0_R_P, params, rho, up, vp, wp, pr, temp, bx, by, bz)
   call amos_ode_mhd_primitive(x, y, z - h, 0.0_R_P, params, rho, um, vm, wm, pr, temp, bx, by, bz)
   g(1, 3) = (up - um) * inv2h ; g(2, 3) = (vp - vm) * inv2h ; g(3, 3) = (wp - wm) * inv2h
   endsubroutine fd_vel_grad_mhd

   pure subroutine fd_vel_grad_bl(x, y, z, h, params, g)
   !< Second-order central 3-D velocity gradient `g(a, b) = du_a / dx_b` of an `amos_ode_bl` field.
   real(R_P),           intent(in)  :: x, y, z, h
   type(amos_params_t), intent(in)  :: params
   real(R_P),           intent(out) :: g(3, 3)
   real(R_P)                        :: rho, up, vp, wp, um, vm, wm, pr, temp, inv2h

   inv2h = 0.5_R_P / h
   call amos_ode_bl_primitive(x + h, y, z, params, rho, up, vp, wp, pr, temp)
   call amos_ode_bl_primitive(x - h, y, z, params, rho, um, vm, wm, pr, temp)
   g(1, 1) = (up - um) * inv2h ; g(2, 1) = (vp - vm) * inv2h ; g(3, 1) = (wp - wm) * inv2h

   call amos_ode_bl_primitive(x, y + h, z, params, rho, up, vp, wp, pr, temp)
   call amos_ode_bl_primitive(x, y - h, z, params, rho, um, vm, wm, pr, temp)
   g(1, 2) = (up - um) * inv2h ; g(2, 2) = (vp - vm) * inv2h ; g(3, 2) = (wp - wm) * inv2h

   call amos_ode_bl_primitive(x, y, z + h, params, rho, up, vp, wp, pr, temp)
   call amos_ode_bl_primitive(x, y, z - h, params, rho, um, vm, wm, pr, temp)
   g(1, 3) = (up - um) * inv2h ; g(2, 3) = (vp - vm) * inv2h ; g(3, 3) = (wp - wm) * inv2h
   endsubroutine fd_vel_grad_bl

   subroutine check_ducros_3d(rep, good)
   !< Block 2: 3-D Ducros rotational invariance, shear-vs-shock selectivity, and De Vanna compression identity.
   logical, intent(in)  :: rep
   logical, intent(out) :: good
   integer(I4P), parameter :: BK_MODES(3) = [AMOS_MHD_BECKER_MF2P0_CONST, AMOS_MHD_BECKER_MF2P2_SUTH, &
                                             AMOS_MHD_BECKER_MF2P5_POW]
   type(amos_params_t)     :: p_ib, p_bl, p_tear, p_bk
   real(R_P)               :: g0(3,3), gr(3,3), rot(3,3), gt(3), e_s(3), e_n(3), e_b(3), e_t(3)
   real(R_P)               :: rho, u, v, w, pr, temp, phi0, psi0, phir, psir, worst_rot, worst_sqrt
   real(R_P)               :: xi, x, y, z, h_fd, max_psi_bl, max_psi_tear, min_psi_shock
   real(R_P)               :: psi_bl_p, psi_tr_p, phi_bk_p, psi_bk_p
   integer(I4P)            :: ip, ir, m_idx, n_bl_flag, n_tear_flag, n_shock_core, n_shock_flag
   real(R_P), parameter    :: EPS_PHYS_DUCROS = 1.0e-2_R_P !< De Vanna (u_ref/L_ref)^2 gradient-squared regulariser.

   integer                 :: uf

   good       = .true.
   h_fd       = 2.0e-3_R_P
   worst_rot  = 0.0_R_P
   worst_sqrt = 0.0_R_P

   ! 2a. Exact 3-D SO(3) rotational invariance on exact 3-D curved-IB velocity Jacobians
   p_ib          = amos_default_params()
   p_ib%amp      = 0.25_R_P
   p_ib%wall_bc  = AMOS_WALL_ADIABATIC
   p_ib%geom_a   = 0.40_R_P
   p_ib%geom_b   = 0.32_R_P
   p_ib%geom_c   = 0.25_R_P
   do ip = 1_I4P, 24_I4P
      x = 0.45_R_P + 0.02_R_P * real(ip, R_P)
      y = 0.35_R_P - 0.015_R_P * real(mod(ip * 3_I4P, 11_I4P), R_P)
      z = 0.30_R_P + 0.018_R_P * real(mod(ip * 5_I4P, 9_I4P), R_P)
      call amos_mms_ns_ib_primitive_grads(x, y, z, 0.2_R_P, p_ib, rho, u, v, w, pr, temp, g0, gt)
      ! Shift trace on alternating points so both compressive (theta < 0) and expansive (theta > 0) states are rotated
      if (mod(ip, 2_I4P) == 0_I4P) then
         g0(1,1) = g0(1,1) - 1.5_R_P
      else
         g0(1,1) = g0(1,1) + 1.5_R_P
      endif
      call seth_ducros(EPS_FIELD_SENSOR, g0, phi0)
      call seth_ducros_compression(EPS_FIELD_SENSOR, g0, psi0)
      if (g0(1,1) + g0(2,2) + g0(3,3) > 0.0_R_P) then
         if (psi0 /= 0.0_R_P) good = .false. ! Expansion: compression sensor strictly zero
      else
         worst_sqrt = max(worst_sqrt, abs(psi0 - sqrt(phi0)))
      endif
      do ir = 1_I4P, 12_I4P
         call rotation_matrix_3d(0.51_R_P * real(ir, R_P), -0.37_R_P * real(ir, R_P), rot)
         gr = matmul(rot, matmul(g0, transpose(rot)))
         call seth_ducros(EPS_FIELD_SENSOR, gr, phir)
         call seth_ducros_compression(EPS_FIELD_SENSOR, gr, psir)
         worst_rot = max(worst_rot, abs(phir - phi0), abs(psir - psi0))
      enddo
   enddo

   ! 2b. Supersonic 3-D boundary layers (M = 2.0, 4.0, Re = 1e4): strong vorticity shear, 0 shock flags
   p_bl           = amos_default_params()
   p_bl%re_inf    = 1.0e4_R_P
   p_bl%alpha_rot = 0.38_R_P
   p_bl%beta_rot  = -0.27_R_P
   call amos_ode_bl_frame(p_bl%alpha_rot, p_bl%beta_rot, e_s, e_n, e_b)
   n_bl_flag  = 0_I4P
   max_psi_bl = 0.0_R_P
   do m_idx = 1_I4P, 2_I4P
      p_bl%mode_id = merge(AMOS_BL_M2P0_SUTH_ADI, AMOS_BL_M4P0_POW_ISO, m_idx == 1_I4P)
      do ip = 1_I4P, 25_I4P
         xi = 0.004_R_P + 0.003_R_P * real(ip, R_P)
         x  = xi * e_n(1) ; y = xi * e_n(2) ; z = xi * e_n(3)
         call fd_vel_grad_bl(x, y, z, 5.0e-4_R_P, p_bl, g0)
         call seth_ducros_compression(EPS_PHYS_DUCROS, g0, psi0)
         max_psi_bl = max(max_psi_bl, psi0)
         if (psi0 > 0.2_R_P) n_bl_flag = n_bl_flag + 1_I4P
      enddo
   enddo

   ! 2c. 3-D rotated tearing current sheet (vorticity sheet): 0 shock flags
   p_tear           = amos_default_params()
   p_tear%mode_id   = AMOS_MHD_TEARING_S100_GUIDE
   p_tear%amp       = 0.05_R_P
   p_tear%alpha_rot = -0.44_R_P
   p_tear%beta_rot  = 0.29_R_P
   call amos_ode_mhd_frame(p_tear%alpha_rot, p_tear%beta_rot, e_n, e_t, e_b)
   n_tear_flag  = 0_I4P
   max_psi_tear = 0.0_R_P
   do ip = -20_I4P, 20_I4P
      xi = 0.12_R_P * real(ip, R_P)
      x  = xi * e_n(1) + 0.4_R_P * e_t(1)
      y  = xi * e_n(2) + 0.4_R_P * e_t(2)
      z  = xi * e_n(3) + 0.4_R_P * e_t(3)
      call fd_vel_grad_mhd(x, y, z, h_fd, p_tear, g0)
      call seth_ducros_compression(EPS_PHYS_DUCROS, g0, psi0)
      max_psi_tear = max(max_psi_tear, psi0)
      if (psi0 > 0.2_R_P) n_tear_flag = n_tear_flag + 1_I4P
   enddo

   ! 2d. 3-D rotated visco-resistive Becker MHD shocks (M_f = 2.0, 2.2, 2.5): 100% shock-core cells flagged
   p_bk           = amos_default_params()
   p_bk%alpha_rot = 0.48_R_P
   p_bk%beta_rot  = -0.33_R_P
   call amos_ode_mhd_frame(p_bk%alpha_rot, p_bk%beta_rot, e_n, e_t, e_b)
   n_shock_core  = 0_I4P
   n_shock_flag  = 0_I4P
   min_psi_shock = 1.0_R_P
   do m_idx = 1_I4P, 3_I4P
      p_bk%mode_id = BK_MODES(m_idx)
      do ip = -4_I4P, 4_I4P
         xi = 0.015_R_P * real(ip, R_P)
         x  = xi * e_n(1) ; y = xi * e_n(2) ; z = xi * e_n(3)
         call fd_vel_grad_mhd(x, y, z, h_fd, p_bk, g0)
         call seth_ducros(EPS_PHYS_DUCROS, g0, phi0)
         call seth_ducros_compression(EPS_PHYS_DUCROS, g0, psi0)
         n_shock_core  = n_shock_core + 1_I4P
         min_psi_shock = min(min_psi_shock, psi0)
         if (psi0 > 0.90_R_P .and. phi0 > 0.81_R_P) n_shock_flag = n_shock_flag + 1_I4P
         worst_sqrt = max(worst_sqrt, abs(psi0 - sqrt(phi0)))
      enddo
   enddo

   print '(A,ES9.2,A,ES9.2,A,I0,A,I0,A,I0,A,I0)', '   ducros 3-D: rot_err=', worst_rot, ' sqrt_err=', worst_sqrt, &
         ' bl_flag=', n_bl_flag, ' tear_flag=', n_tear_flag, ' shock_core=', n_shock_flag, '/', n_shock_core
   if (worst_rot > 64.0_R_P * EPS .or. worst_sqrt > TOL_DUCROS_SQRT .or. &
       n_bl_flag /= 0_I4P .or. n_tear_flag /= 0_I4P .or. n_shock_flag /= n_shock_core) good = .false.

   if (rep) then
      call vv_open('amos-ducros3d.dat', uf, 's_norm psi_mach4_bl psi_tearing_sheet phi_becker_shock psi_becker_shock')
      p_bl%mode_id = AMOS_BL_M4P0_POW_ISO
      p_bk%mode_id = AMOS_MHD_BECKER_MF2P5_POW
      call amos_ode_bl_frame(p_bl%alpha_rot, p_bl%beta_rot, e_s, e_n, e_b)
      do ip = -40_I4P, 40_I4P
         ! Normalised coordinate s_norm in [-1, 1] mapping each 3-D layer across its active core
         xi = real(ip, R_P) / 40.0_R_P

         ! Mach-4 BL (wall-normal distance in [0.004, 0.084])
         call amos_ode_bl_frame(p_bl%alpha_rot, p_bl%beta_rot, e_s, e_n, e_b)
         x = (0.044_R_P + 0.040_R_P * xi) * e_n(1)
         y = (0.044_R_P + 0.040_R_P * xi) * e_n(2)
         z = (0.044_R_P + 0.040_R_P * xi) * e_n(3)
         call fd_vel_grad_bl(x, y, z, 5.0e-4_R_P, p_bl, g0)
         call seth_ducros_compression(EPS_PHYS_DUCROS, g0, psi_bl_p)

         ! Tearing sheet (xi_sheet in [-2.0, 2.0])
         call amos_ode_mhd_frame(p_tear%alpha_rot, p_tear%beta_rot, e_n, e_t, e_b)
         x = (2.0_R_P * xi) * e_n(1) + 0.4_R_P * e_t(1)
         y = (2.0_R_P * xi) * e_n(2) + 0.4_R_P * e_t(2)
         z = (2.0_R_P * xi) * e_n(3) + 0.4_R_P * e_t(3)
         call fd_vel_grad_mhd(x, y, z, h_fd, p_tear, g0)
         call seth_ducros_compression(EPS_PHYS_DUCROS, g0, psi_tr_p)

         ! Becker shock (xi_shock in [-0.8, 0.8])
         call amos_ode_mhd_frame(p_bk%alpha_rot, p_bk%beta_rot, e_n, e_t, e_b)
         x = (0.8_R_P * xi) * e_n(1)
         y = (0.8_R_P * xi) * e_n(2)
         z = (0.8_R_P * xi) * e_n(3)
         call fd_vel_grad_mhd(x, y, z, h_fd, p_bk, g0)
         call seth_ducros(EPS_PHYS_DUCROS, g0, phi_bk_p)
         call seth_ducros_compression(EPS_PHYS_DUCROS, g0, psi_bk_p)

         write(uf, '(5(ES14.6,1X))') xi, psi_bl_p, psi_tr_p, phi_bk_p, psi_bk_p
      enddo
      close(uf)
   endif
   endsubroutine check_ducros_3d

   pure subroutine fill_ghosts_3d_vec(n, a)
   !< Periodic 3-D ghost fill for a 5-component rank-4 array `a(5, 1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3)`.
   integer(I4P), intent(in)    :: n
   real(R_P),    intent(inout) :: a(5, 1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3)
   integer(I4P)                :: g

   do g = 1_I4P, NG3
      a(:, 1 - g, 1:n, 1:n) = a(:, n + 1 - g, 1:n, 1:n)
      a(:, n + g, 1:n, 1:n) = a(:, g,         1:n, 1:n)
   enddo
   do g = 1_I4P, NG3
      a(:, :, 1 - g, 1:n) = a(:, :, n + 1 - g, 1:n)
      a(:, :, n + g, 1:n) = a(:, :, g,         1:n)
   enddo
   do g = 1_I4P, NG3
      a(:, :, :, 1 - g) = a(:, :, :, n + 1 - g)
      a(:, :, :, n + g) = a(:, :, :, g)
   enddo
   endsubroutine fill_ghosts_3d_vec

   pure subroutine fill_ghosts_3d_sca(n, a)
   !< Periodic 3-D ghost fill for a scalar rank-3 array `a(1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3)`.
   integer(I4P), intent(in)    :: n
   real(R_P),    intent(inout) :: a(1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3)
   integer(I4P)                :: g

   do g = 1_I4P, NG3
      a(1 - g, 1:n, 1:n) = a(n + 1 - g, 1:n, 1:n)
      a(n + g, 1:n, 1:n) = a(g,         1:n, 1:n)
   enddo
   do g = 1_I4P, NG3
      a(:, 1 - g, 1:n) = a(:, n + 1 - g, 1:n)
      a(:, n + g, 1:n) = a(:, g,         1:n)
   enddo
   do g = 1_I4P, NG3
      a(:, :, 1 - g) = a(:, :, n + 1 - g)
      a(:, :, n + g) = a(:, :, g)
   enddo
   endsubroutine fill_ghosts_3d_sca

   pure subroutine keep_face_flux(kid, dir, gamma, w_sten, f)
   !< Dispatch one of the five `seth_keep_pe*` kernels on `w_sten(5, -3:4)`.
   integer(I4P), intent(in)  :: kid, dir
   real(R_P),    intent(in)  :: gamma, w_sten(5, -3:4)
   real(R_P),    intent(out) :: f(5)
   select case (kid)
   case (1_I4P) ; call seth_keep_pe2(dir, gamma, w_sten(:,  0:1), f)
   case (2_I4P) ; call seth_keep_pe4(dir, gamma, w_sten(:, -1:2), f)
   case (3_I4P) ; call seth_keep_pe6(dir, gamma, w_sten(:, -2:3), f)
   case (4_I4P) ; call seth_keep_pe8(dir, gamma, w_sten(:, -3:4), f)
   case default ; call seth_keep_pe8_opt(dir, gamma, w_sten(:, -3:4), f)
   endselect
   endsubroutine keep_face_flux

   pure subroutine keep_div_3d(kid, n, h, gamma, w, div_h)
   !< Compute the 3-D conservative central flux divergence `div_h(5, n, n, n)` of `w` with periodic ghosts filled.
   integer(I4P), intent(in)  :: kid, n
   real(R_P),    intent(in)  :: h, gamma
   real(R_P),    intent(in)  :: w(5, 1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3)
   real(R_P),    intent(out) :: div_h(5, n, n, n)
   real(R_P)                 :: fx(5, 0:n), fy(5, 0:n), fz(5, 0:n), ws(5, -3:4), inv_h
   integer(I4P)              :: i, j, k, m

   inv_h = 1.0_R_P / h
   div_h = 0.0_R_P

   ! x-faces
   do k = 1_I4P, n
      do j = 1_I4P, n
         do i = 0_I4P, n
            do m = -3_I4P, 4_I4P
               ws(:, m) = w(:, i + m, j, k)
            enddo
            call keep_face_flux(kid, 1_I4P, gamma, ws, fx(:, i))
         enddo
         do i = 1_I4P, n
            div_h(:, i, j, k) = div_h(:, i, j, k) + (fx(:, i) - fx(:, i - 1_I4P)) * inv_h
         enddo
      enddo
   enddo

   ! y-faces
   do k = 1_I4P, n
      do i = 1_I4P, n
         do j = 0_I4P, n
            do m = -3_I4P, 4_I4P
               ws(:, m) = w(:, i, j + m, k)
            enddo
            call keep_face_flux(kid, 2_I4P, gamma, ws, fy(:, j))
         enddo
         do j = 1_I4P, n
            div_h(:, i, j, k) = div_h(:, i, j, k) + (fy(:, j) - fy(:, j - 1_I4P)) * inv_h
         enddo
      enddo
   enddo

   ! z-faces
   do j = 1_I4P, n
      do i = 1_I4P, n
         do k = 0_I4P, n
            do m = -3_I4P, 4_I4P
               ws(:, m) = w(:, i, j, k + m)
            enddo
            call keep_face_flux(kid, 3_I4P, gamma, ws, fz(:, k))
         enddo
         do k = 1_I4P, n
            div_h(:, i, j, k) = div_h(:, i, j, k) + (fz(:, k) - fz(:, k - 1_I4P)) * inv_h
         enddo
      enddo
   enddo
   endsubroutine keep_div_3d

   pure subroutine cons_to_prim_5(gamma, q, w)
   real(R_P), intent(in)  :: gamma, q(5)
   real(R_P), intent(out) :: w(5)
   real(R_P)              :: inv_r
   inv_r = 1.0_R_P / q(1)
   w(1)  = q(1)
   w(2)  = q(2) * inv_r
   w(3)  = q(3) * inv_r
   w(4)  = q(4) * inv_r
   w(5)  = (gamma - 1.0_R_P) * (q(5) - 0.5_R_P * q(1) * (w(2)*w(2) + w(3)*w(3) + w(4)*w(4)))
   endsubroutine cons_to_prim_5

   pure subroutine hybrid_face_flux_3d(hyb_mode, dir, gamma, dt_h, q_sten, w_sten, f_face, flagged)
   !< 3-D face flux for pure `KEEP-PE6` (`hyb_mode = 0`), `KEEP-PE6 + TENO5 (LCR)` (`1`), or
   !< `KEEP-PE6 + TENO5 (Fu MD)` (`2`), with `RUTH` characteristic projection + `ruth_euler_hllc` +
   !< `seth_positivity_euler` on flagged faces.
   integer(I4P), intent(in)  :: hyb_mode, dir
   real(R_P),    intent(in)  :: gamma, dt_h
   real(R_P),    intent(in)  :: q_sten(5, -2:3), w_sten(5, -2:3)
   real(R_P),    intent(out) :: f_face(5)
   logical,      intent(out) :: flagged
   real(R_P)                 :: rho_s(-2:3), rmu, s_val
   real(R_P)                 :: qal(8), qar(8), roe(8), el(5,5), er(5,5), wc(-2:3), wp(5), wm(5)
   real(R_P)                 :: ql_rec(5), qr_rec(5), f_high(5), f_low(5), theta
   integer(I4P)              :: m, v

   flagged = .false.
   if (hyb_mode > 0_I4P) then
      rho_s = w_sten(1, -2:3)
      rmu   = 1.0_R_P / max(maxval(abs(rho_s)), 1.0_R_P)
      if (hyb_mode == 1_I4P) then
         call seth_sensor_lcr(rho_s, rmu, SETH_SENSOR_LCR_PSIC, s_val)
      else
         call seth_sensor_teno_eps(rho_s, rmu, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s_val)
      endif
      flagged = (s_val < 1.0_R_P)
   endif

   if (.not. flagged) then
      call seth_keep_pe6(dir, gamma, w_sten, f_face)
   else
      call ruth_euler_conservative_to_auxiliary(5_I4P, gamma, 1.0_R_P, q_sten(:, 0), qal)
      call ruth_euler_conservative_to_auxiliary(5_I4P, gamma, 1.0_R_P, q_sten(:, 1), qar)
      call ruth_euler_roe_average(5_I4P, gamma, qal, qar, roe)
      call ruth_euler_eigenvectors(5_I4P, gamma, dir, roe, el, er)
      do v = 1_I4P, 5_I4P
         do m = -2_I4P, 3_I4P
            wc(m) = dot_product(el(v, 1:5), q_sten(1:5, m))
         enddo
         call seth_teno5_interp(wc, wc, EPS_ZT, SETH_TENO5_CT, wp(v), wm(v))
      enddo
      ql_rec = matmul(er, wp)
      qr_rec = matmul(er, wm)
      if (.not. seth_euler_admissible(5_I4P, gamma, ql_rec, POSITIVITY_FLOOR, POSITIVITY_FLOOR)) ql_rec = q_sten(:, 0)
      if (.not. seth_euler_admissible(5_I4P, gamma, qr_rec, POSITIVITY_FLOOR, POSITIVITY_FLOOR)) qr_rec = q_sten(:, 1)
      call ruth_euler_hllc(5_I4P, gamma, dir, ql_rec, qr_rec, f_high)
      call ruth_euler_llf(5_I4P, gamma, dir, q_sten(:, 0), q_sten(:, 1), f_low)
      call seth_positivity_euler(5_I4P, gamma, 6.0_R_P * dt_h, POSITIVITY_FLOOR, POSITIVITY_FLOOR, &
                                 q_sten(:, 0), q_sten(:, 1), f_high, f_low, f_face, theta)
   endif
   endsubroutine hybrid_face_flux_3d

   subroutine euler3d_residual(hyb_mode, use_mms_src, n, h, dt, t_stage, params, q, rhs, n_flagged, n_faces)
   !< Assemble 3-D Euler residual `-div_h(F) [+ s_MMS]` for SELAH stage at time `t_stage`.
   integer(I4P),        intent(in)    :: hyb_mode, n
   logical,             intent(in)    :: use_mms_src
   real(R_P),           intent(in)    :: h, dt, t_stage
   type(amos_params_t), intent(in)    :: params
   real(R_P),           intent(inout) :: q(5, 1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3)
   real(R_P),           intent(out)   :: rhs(5, n, n, n)
   integer(I8P),        intent(inout) :: n_flagged, n_faces
   real(R_P), allocatable             :: w(:, :, :, :)
   real(R_P)                          :: fline(5, 0:n), qs(5, -2:3), ws(5, -2:3), src(5), inv_h, dt_h, x, y, z
   integer(I4P)                       :: i, j, k, m
   logical                            :: flg

   call fill_ghosts_3d_vec(n, q)
   allocate(w(5, 1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3))
   do k = 1_I4P - NG3, n + NG3
      do j = 1_I4P - NG3, n + NG3
         do i = 1_I4P - NG3, n + NG3
            call cons_to_prim_5(params%gamma, q(:, i, j, k), w(:, i, j, k))
         enddo
      enddo
   enddo

   inv_h = 1.0_R_P / h
   dt_h  = dt * inv_h
   rhs   = 0.0_R_P

   ! x-faces
   do k = 1_I4P, n
      do j = 1_I4P, n
         do i = 0_I4P, n
            do m = -2_I4P, 3_I4P
               qs(:, m) = q(:, i + m, j, k)
               ws(:, m) = w(:, i + m, j, k)
            enddo
            call hybrid_face_flux_3d(hyb_mode, 1_I4P, params%gamma, dt_h, qs, ws, fline(:, i), flg)
            n_faces = n_faces + 1_I8P
            if (flg) n_flagged = n_flagged + 1_I8P
         enddo
         do i = 1_I4P, n
            rhs(:, i, j, k) = rhs(:, i, j, k) - (fline(:, i) - fline(:, i - 1_I4P)) * inv_h
         enddo
      enddo
   enddo

   ! y-faces
   do k = 1_I4P, n
      do i = 1_I4P, n
         do j = 0_I4P, n
            do m = -2_I4P, 3_I4P
               qs(:, m) = q(:, i, j + m, k)
               ws(:, m) = w(:, i, j + m, k)
            enddo
            call hybrid_face_flux_3d(hyb_mode, 2_I4P, params%gamma, dt_h, qs, ws, fline(:, j), flg)
            n_faces = n_faces + 1_I8P
            if (flg) n_flagged = n_flagged + 1_I8P
         enddo
         do j = 1_I4P, n
            rhs(:, i, j, k) = rhs(:, i, j, k) - (fline(:, j) - fline(:, j - 1_I4P)) * inv_h
         enddo
      enddo
   enddo

   ! z-faces + optional exact MMS source
   do j = 1_I4P, n
      do i = 1_I4P, n
         do k = 0_I4P, n
            do m = -2_I4P, 3_I4P
               qs(:, m) = q(:, i, j, k + m)
               ws(:, m) = w(:, i, j, k + m)
            enddo
            call hybrid_face_flux_3d(hyb_mode, 3_I4P, params%gamma, dt_h, qs, ws, fline(:, k), flg)
            n_faces = n_faces + 1_I8P
            if (flg) n_flagged = n_flagged + 1_I8P
         enddo
         do k = 1_I4P, n
            rhs(:, i, j, k) = rhs(:, i, j, k) - (fline(:, k) - fline(:, k - 1_I4P)) * inv_h
         enddo
      enddo
   enddo

   if (use_mms_src) then
      do k = 1_I4P, n
         z = (real(k, R_P) - 0.5_R_P) * h
         do j = 1_I4P, n
            y = (real(j, R_P) - 0.5_R_P) * h
            do i = 1_I4P, n
               x = (real(i, R_P) - 0.5_R_P) * h
               call amos_mms_ns_periodic_source(x=x, y=y, z=z, t=t_stage, params=params, s=src)
               rhs(:, i, j, k) = rhs(:, i, j, k) + src
            enddo
         enddo
      enddo
   endif
   deallocate(w)
   endsubroutine euler3d_residual

   subroutine run_euler3d_mms(hyb_mode, n, tend, params, q_end, err_inf, cons_err, n_flagged, n_faces, pos_ok)
   !< Evolve 3-D periodic inviscid `amos_mms_ns_periodic` with `SELAH` `SCHEME_SSP_33` to `tend`.
   integer(I4P),        intent(in)  :: hyb_mode, n
   real(R_P),           intent(in)  :: tend
   type(amos_params_t), intent(in)  :: params
   real(R_P),           intent(out) :: q_end(5, n, n, n)
   real(R_P),           intent(out) :: err_inf, cons_err
   integer(I8P),        intent(out) :: n_flagged, n_faces
   logical,             intent(out) :: pos_ok
   type(stepper)                    :: st
   type(box)                        :: bx
   real(R_P), allocatable           :: q(:, :, :, :)
   real(R_P), pointer               :: r_ptr(:, :, :, :)
   real(R_P)                        :: h, dt, t, t_stage, q_ex(5), tot0(5), tot1(5), x, y, z
   integer(I4P)                     :: i, j, k, ks, nsteps, step

   allocate(q(5, 1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3))
   q  = 0.0_R_P
   h  = 1.0_R_P / real(n, R_P)
   do k = 1_I4P, n
      z = (real(k, R_P) - 0.5_R_P) * h
      do j = 1_I4P, n
         y = (real(j, R_P) - 0.5_R_P) * h
         do i = 1_I4P, n
            x = (real(i, R_P) - 0.5_R_P) * h
            call amos_mms_ns_periodic_state(x=x, y=y, z=z, t=0.0_R_P, params=params, q=q(:, i, j, k))
         enddo
      enddo
   enddo

   do i = 1_I4P, 5_I4P
      tot0(i) = pairwise_sum(reshape(q(i, 1:n, 1:n, 1:n), [n * n * n]))
   enddo

   ! Choose dt ~ h^2 so 3rd-order SSP-RK3 temporal error O(dt^3) = O(h^6) matches 6th-order KEEP-PE6
   nsteps = max(4_I4P, 4_I4P * (n / 12_I4P) * (n / 12_I4P))
   dt     = tend / real(nsteps, R_P)

   bx = box_interior(lb=[1_I4P, 1_I4P - NG3, 1_I4P - NG3, 1_I4P - NG3], &
                     ub=[5_I4P, n + NG3,     n + NG3,     n + NG3], ngc=NG3, components=.true.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, &
                      lb=[1_I4P, 1_I4P - NG3, 1_I4P - NG3, 1_I4P - NG3], &
                      ub=[5_I4P, n + NG3,     n + NG3,     n + NG3], components=.true.)

   n_flagged = 0_I8P
   n_faces   = 0_I8P
   pos_ok    = .true.
   t         = 0.0_R_P

   do step = 1_I4P, nsteps
      call st%begin_step(bx, q)
      do ks = 1_I4P, st%stages()
         call st%begin_stage(ks, bx, dt, q)
         call st%rhs_register_view(r_ptr)
         t_stage = t + st%stage_time(ks) * dt
         call euler3d_residual(hyb_mode, .true., n, h, dt, t_stage, params, q, r_ptr(:, 1:n, 1:n, 1:n), &
                               n_flagged, n_faces)
         call st%end_stage(ks, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
      t = real(step, R_P) * dt
   enddo
   call st%destroy

   q_end   = q(:, 1:n, 1:n, 1:n)
   err_inf = 0.0_R_P
   do k = 1_I4P, n
      z = (real(k, R_P) - 0.5_R_P) * h
      do j = 1_I4P, n
         y = (real(j, R_P) - 0.5_R_P) * h
         do i = 1_I4P, n
            x = (real(i, R_P) - 0.5_R_P) * h
            if (.not. seth_euler_admissible(5_I4P, params%gamma, q_end(:, i, j, k), &
                                            POSITIVITY_FLOOR, POSITIVITY_FLOOR)) pos_ok = .false.
            call amos_mms_ns_periodic_state(x=x, y=y, z=z, t=tend, params=params, q=q_ex)
            err_inf = max(err_inf, abs(q_end(1, i, j, k) - q_ex(1)))
         enddo
      enddo
   enddo

   ! Nonlinear products in Q_exact (p = rho R T, rho |u|^2) carry a non-zero spatial mean whose time derivative matches
   ! integral(s_MMS), so compare the discrete total of q_end against the exact total at t = tend (homogeneous 3-D
   ! conservation to round-off is asserted separately in run_euler3d_shock_hybrid).
   tot0 = 0.0_R_P
   do k = 1_I4P, n
      z = (real(k, R_P) - 0.5_R_P) * h
      do j = 1_I4P, n
         y = (real(j, R_P) - 0.5_R_P) * h
         do i = 1_I4P, n
            x = (real(i, R_P) - 0.5_R_P) * h
            call amos_mms_ns_periodic_state(x=x, y=y, z=z, t=tend, params=params, q=q_ex)
            tot0 = tot0 + q_ex
         enddo
      enddo
   enddo
   do i = 1_I4P, 5_I4P
      tot1(i) = pairwise_sum(reshape(q_end(i, 1:n, 1:n, 1:n), [n * n * n]))
   enddo
   cons_err = maxval(abs(tot1 - tot0) / max(abs(tot0), real(n * n * n, R_P)))
   deallocate(q)
   endsubroutine run_euler3d_mms

   subroutine run_euler3d_shock_hybrid(good)
   !< Active 3-D shock-capturing junction check: spherical high-pressure blast inside a periodic 12^3 box evolved
   !< with the 3-D `KEEP-PE6 + TENO5` hybrid (`SELAH` `SCHEME_SSP_33` + `RUTH` `ruth_euler_hllc`), asserting active
   !< sensor flagging (`n_flagged > 0`), strict positivity, and 3-D conservation.
   logical, intent(out)   :: good
   integer(I4P), parameter :: N = 12_I4P
   type(amos_params_t)    :: p
   type(stepper)          :: st
   type(box)              :: bx
   real(R_P), allocatable :: q(:, :, :, :)
   real(R_P), pointer     :: r_ptr(:, :, :, :)
   real(R_P)              :: h, dt, x, y, z, r2, pr, tot0(5), tot1(5), cons_err
   integer(I8P)           :: n_flagged, n_faces
   integer(I4P)           :: i, j, k, ks, step

   good = .true.
   p    = amos_default_params()
   h    = 1.0_R_P / real(N, R_P)
   dt   = 2.0e-3_R_P
   allocate(q(5, 1-NG3:N+NG3, 1-NG3:N+NG3, 1-NG3:N+NG3))
   q = 0.0_R_P
   do k = 1_I4P, N
      z = (real(k, R_P) - 0.5_R_P) * h - 0.5_R_P
      do j = 1_I4P, N
         y = (real(j, R_P) - 0.5_R_P) * h - 0.5_R_P
         do i = 1_I4P, N
            x  = (real(i, R_P) - 0.5_R_P) * h - 0.5_R_P
            r2 = x*x + y*y + z*z
            if (r2 < 0.06_R_P) then
               q(1, i, j, k) = 2.0_R_P ; pr = 5.0_R_P
            else
               q(1, i, j, k) = 0.2_R_P ; pr = 0.2_R_P
            endif
            q(2:4, i, j, k) = 0.0_R_P
            q(5,   i, j, k) = pr / (p%gamma - 1.0_R_P)
         enddo
      enddo
   enddo
   do i = 1_I4P, 5_I4P
      tot0(i) = pairwise_sum(reshape(q(i, 1:N, 1:N, 1:N), [N * N * N]))
   enddo

   bx = box_interior(lb=[1_I4P, 1_I4P - NG3, 1_I4P - NG3, 1_I4P - NG3], &
                     ub=[5_I4P, N + NG3,     N + NG3,     N + NG3], ngc=NG3, components=.true.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, &
                      lb=[1_I4P, 1_I4P - NG3, 1_I4P - NG3, 1_I4P - NG3], &
                      ub=[5_I4P, N + NG3,     N + NG3,     N + NG3], components=.true.)
   n_flagged = 0_I8P ; n_faces = 0_I8P
   do step = 1_I4P, 5_I4P
      call st%begin_step(bx, q)
      do ks = 1_I4P, st%stages()
         call st%begin_stage(ks, bx, dt, q)
         call st%rhs_register_view(r_ptr)
         call euler3d_residual(2_I4P, .false., N, h, dt, 0.0_R_P, p, q, r_ptr(:, 1:N, 1:N, 1:N), n_flagged, n_faces)
         call st%end_stage(ks, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
   enddo
   call st%destroy

   do k = 1_I4P, N
      do j = 1_I4P, N
         do i = 1_I4P, N
            if (.not. seth_euler_admissible(5_I4P, p%gamma, q(:, i, j, k), POSITIVITY_FLOOR, POSITIVITY_FLOOR)) &
               good = .false.
         enddo
      enddo
   enddo
   do i = 1_I4P, 5_I4P
      tot1(i) = pairwise_sum(reshape(q(i, 1:N, 1:N, 1:N), [N * N * N]))
   enddo
   cons_err = maxval(abs(tot1 - tot0) / max(abs(tot0), real(N * N * N, R_P)))
   print '(A,I0,A,I0,A,ES9.2)', '   3-D blast hybrid: flagged=', n_flagged, '/', n_faces, ' cons_err=', cons_err
   if (n_flagged <= 0_I8P .or. cons_err > 10.0_R_P * TOL_CONSERVATION) good = .false.
   deallocate(q)
   endsubroutine run_euler3d_shock_hybrid

   pure subroutine upwind_face_1d(sid, vel, u_sten, flux)
   !< Scalar upwind flux `vel * u_{i+1/2}` for `weno5_js` (`1`), `wenoz5` (`2`), `teno5` (`3`), `teno6` (`4`).
   integer(I4P), intent(in)  :: sid
   real(R_P),    intent(in)  :: vel, u_sten(-2:3)
   real(R_P),    intent(out) :: flux
   real(R_P)                 :: rp, rm
   select case (sid)
   case (1_I4P) ; call seth_weno5_js(u_sten, u_sten, SETH_WENO_JS_EPS, 1.0_R_P, rp, rm)
   case (2_I4P) ; call seth_wenoz5(u_sten, u_sten, EPS_ZT, 1_I4P, rp, rm)
   case (3_I4P) ; call seth_teno5(u_sten, u_sten, EPS_ZT, SETH_TENO5_CT, rp, rm)
   case default ; call seth_teno6(u_sten, u_sten, EPS_ZT, SETH_TENO6_CT, rp, rm)
   endselect
   flux = merge(vel * rp, vel * rm, vel >= 0.0_R_P)
   endsubroutine upwind_face_1d

   subroutine advect3d_residual(sid, n, h, ax, ay, az, u, rhs)
   integer(I4P), intent(in)    :: sid, n
   real(R_P),    intent(in)    :: h, ax, ay, az
   real(R_P),    intent(inout) :: u(1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3)
   real(R_P),    intent(out)   :: rhs(n, n, n)
   real(R_P)                   :: fl(0:n), us(-2:3), inv_h
   integer(I4P)                :: i, j, k, m

   call fill_ghosts_3d_sca(n, u)
   inv_h = 1.0_R_P / h
   rhs   = 0.0_R_P

   do k = 1_I4P, n
      do j = 1_I4P, n
         do i = 0_I4P, n
            do m = -2_I4P, 3_I4P
               us(m) = u(i + m, j, k)
            enddo
            call upwind_face_1d(sid, ax, us, fl(i))
         enddo
         do i = 1_I4P, n
            rhs(i, j, k) = rhs(i, j, k) - (fl(i) - fl(i - 1_I4P)) * inv_h
         enddo
      enddo
   enddo

   do k = 1_I4P, n
      do i = 1_I4P, n
         do j = 0_I4P, n
            do m = -2_I4P, 3_I4P
               us(m) = u(i, j + m, k)
            enddo
            call upwind_face_1d(sid, ay, us, fl(j))
         enddo
         do j = 1_I4P, n
            rhs(i, j, k) = rhs(i, j, k) - (fl(j) - fl(j - 1_I4P)) * inv_h
         enddo
      enddo
   enddo

   do j = 1_I4P, n
      do i = 1_I4P, n
         do k = 0_I4P, n
            do m = -2_I4P, 3_I4P
               us(m) = u(i, j, k + m)
            enddo
            call upwind_face_1d(sid, az, us, fl(k))
         enddo
         do k = 1_I4P, n
            rhs(i, j, k) = rhs(i, j, k) - (fl(k) - fl(k - 1_I4P)) * inv_h
         enddo
      enddo
   enddo
   endsubroutine advect3d_residual

   subroutine run_advect3d(sid, n, tend, params, err_inf)
   !< Evolve 3-D constant-velocity `(1.0, 0.5, -0.5)` periodic advection of `amos_mms_ns_periodic` density.
   integer(I4P),        intent(in)  :: sid, n
   real(R_P),           intent(in)  :: tend
   type(amos_params_t), intent(in)  :: params
   real(R_P),           intent(out) :: err_inf
   real(R_P), parameter             :: AX = 1.0_R_P, AY = 0.5_R_P, AZ = -0.5_R_P
   type(stepper)                    :: st
   type(box)                        :: bx
   real(R_P), allocatable           :: u(:, :, :)
   real(R_P), pointer               :: r_ptr(:, :, :)
   real(R_P)                        :: h, dt, x, y, z, q_pt(5)
   integer(I4P)                     :: i, j, k, ks, nsteps, step

   allocate(u(1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3))
   u = 0.0_R_P
   h = 1.0_R_P / real(n, R_P)
   do k = 1_I4P, n
      z = (real(k, R_P) - 0.5_R_P) * h
      do j = 1_I4P, n
         y = (real(j, R_P) - 0.5_R_P) * h
         do i = 1_I4P, n
            x = (real(i, R_P) - 0.5_R_P) * h
            call amos_mms_ns_periodic_state(x=x, y=y, z=z, t=0.0_R_P, params=params, q=q_pt)
            u(i, j, k) = q_pt(1)
         enddo
      enddo
   enddo

   nsteps = max(4_I4P, 4_I4P * (n / 12_I4P) * (n / 12_I4P))
   dt     = tend / real(nsteps, R_P)

   bx = box_interior(lb=[1_I4P - NG3, 1_I4P - NG3, 1_I4P - NG3], &
                     ub=[n + NG3,     n + NG3,     n + NG3], ngc=NG3, components=.false.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, &
                      lb=[1_I4P - NG3, 1_I4P - NG3, 1_I4P - NG3], &
                      ub=[n + NG3,     n + NG3,     n + NG3], components=.false.)
   do step = 1_I4P, nsteps
      call st%begin_step(bx, u)
      do ks = 1_I4P, st%stages()
         call st%begin_stage(ks, bx, dt, u)
         call st%rhs_register_view(r_ptr)
         call advect3d_residual(sid, n, h, AX, AY, AZ, u, r_ptr(1:n, 1:n, 1:n))
         call st%end_stage(ks, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
   enddo
   call st%destroy

   err_inf = 0.0_R_P
   do k = 1_I4P, n
      z = modulo((real(k, R_P) - 0.5_R_P) * h - AZ * tend, 1.0_R_P)
      do j = 1_I4P, n
         y = modulo((real(j, R_P) - 0.5_R_P) * h - AY * tend, 1.0_R_P)
         do i = 1_I4P, n
            x = modulo((real(i, R_P) - 0.5_R_P) * h - AX * tend, 1.0_R_P)
            call amos_mms_ns_periodic_state(x=x, y=y, z=z, t=0.0_R_P, params=params, q=q_pt)
            err_inf = max(err_inf, abs(u(i, j, k) - q_pt(1)))
         enddo
      enddo
   enddo
   deallocate(u)
   endsubroutine run_advect3d

   subroutine check_keep3d_and_hybrids(rep, good)
   !< Block 3: 3-D KEEP-PE (`2, 4, 6, 8, 8_opt`) flux-divergence orders & KE/PE identities, 3-D `KEEP-PE6 + TENO5`
   !< Euler MMS evolution (`SELAH` + `RUTH`), and 3-D upwind `weno5_js`/`wenoz5`/`teno5`/`teno6` advection.
   logical, intent(in)  :: rep
   logical, intent(out) :: good
   character(14), parameter :: KNAME(5) = [character(14) :: 'keep_pe2      ', 'keep_pe4      ', 'keep_pe6      ', &
                                                            'keep_pe8      ', 'keep_pe8_opt  ']
   real(R_P),     parameter :: KMIN(5)  = [1.85_R_P, 3.85_R_P, 5.75_R_P, 7.65_R_P, 5.50_R_P]
   character(12), parameter :: UNAME(4) = [character(12) :: 'weno5_js    ', 'wenoz5      ', 'teno5       ', &
                                                            'teno6       ']
   real(R_P),     parameter :: UMIN(4)  = [4.65_R_P, 4.70_R_P, 4.70_R_P, 5.65_R_P]
   integer(I4P),  parameter :: N_DIV(4) = [8_I4P, 16_I4P, 32_I4P, 64_I4P]
   integer(I4P),  parameter :: N_EVO(3) = [12_I4P, 24_I4P, 48_I4P]
   type(amos_params_t)      :: p_inv
   real(R_P), allocatable   :: w(:, :, :, :), div_ex(:, :, :, :), div_h(:, :, :, :)
   real(R_P), allocatable   :: q_pure(:, :, :, :), q_lcr(:, :, :, :), q_teno(:, :, :, :), ke_terms(:)
   real(R_P)                :: err_div(5, 4), ord_div(5), ke_err(5), pe_err(5)
   real(R_P)                :: err_hyb(0:2, 3), cons_hyb(0:2, 3), err_upw(4, 3), ord_upw(4), ord_hyb(0:2)
   real(R_P)                :: h, x, y, z, rho, ux, uy, uz, pr, temp, floor_, ke_scale, u2_half
   integer(I8P)             :: lcg, nfl(0:2, 3), nfc(0:2, 3)
   integer(I4P)             :: ng_div, ng_evo, ig, n, i, j, k, kid, sid, hm, diff_lcr, diff_teno
   integer                  :: uf, ut
   logical                  :: pos_ok, blast_ok
#ifdef _R_P_IS_R4P
   integer(I4P)             :: b1, b2
#else
   integer(I8P)             :: b1, b2
#endif

   good           = .true.
   p_inv          = amos_default_params()
   p_inv%amp      = 0.12_R_P
   p_inv%mu0_visc = 0.0_R_P
   p_inv%zeta_bulk = 0.0_R_P

   ! 3a. 3-D KEEP-PE (2, 4, 6, 8, 8_opt) spatial flux-divergence orders against exact AMOS Euler divergence
   ng_div  = merge(4_I4P, 3_I4P, rep)
   err_div = 0.0_R_P
   do ig = 1_I4P, ng_div
      n = N_DIV(ig)
      h = 1.0_R_P / real(n, R_P)
      allocate(w(5, 1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3), div_ex(5, n, n, n), div_h(5, n, n, n))
      w = 0.0_R_P
      do k = 1_I4P, n
         z = (real(k, R_P) - 0.5_R_P) * h
         do j = 1_I4P, n
            y = (real(j, R_P) - 0.5_R_P) * h
            do i = 1_I4P, n
               x = (real(i, R_P) - 0.5_R_P) * h
               call amos_mms_ns_periodic_primitive(x, y, z, 0.0_R_P, p_inv, rho, ux, uy, uz, pr, temp)
               w(:, i, j, k) = [rho, ux, uy, uz, pr]
               call exact_euler_div_3d(x, y, z, p_inv, div_ex(:, i, j, k))
            enddo
         enddo
      enddo
      call fill_ghosts_3d_vec(n, w)
      do kid = 1_I4P, 5_I4P
         call keep_div_3d(kid, n, h, p_inv%gamma, w, div_h)
         err_div(kid, ig) = maxval(abs(div_h - div_ex))
      enddo
      deallocate(w, div_ex, div_h)
   enddo

   do kid = 1_I4P, 5_I4P
      ord_div(kid) = -1.0_R_P
      do ig = ng_div - 1_I4P, 1_I4P, -1_I4P
         ! 3-D divergence sums 3 coordinate derivatives + exact 6-pt Fourier dQ/dt (~6x 1-D CENTRAL_FLOOR_N in R4P;
         ! CENTRAL_FLOOR_N == 0 in R8P so R8P uses ORDER_FLOOR unchanged).
         floor_ = max(ORDER_FLOOR, 6.0_R_P * CENTRAL_FLOOR_N * real(N_DIV(ig + 1_I4P), R_P))
         if (err_div(kid, ig + 1_I4P) > floor_) then
            ord_div(kid) = log(err_div(kid, ig) / err_div(kid, ig + 1_I4P)) / log(2.0_R_P)
            exit
         endif
      enddo
      print '(A,A14,A,F6.2,A,ES9.2)', '   3-D div ', KNAME(kid), ': order=', ord_div(kid), &
            ' finest_err=', err_div(kid, ng_div)
      if (ord_div(kid) < KMIN(kid) - CONV_ORDER_LOSS .and. .not. (ORDERS_AT_FLOOR_OK .and. ord_div(kid) < 0.0_R_P .and. &
          err_div(kid, ng_div) < 12.0_R_P * CENTRAL_FLOOR_N * real(N_DIV(ng_div), R_P))) good = .false.
      if (rep .and. kid == 5_I4P .and. ord_div(kid) < 5.85_R_P .and. .not. ORDERS_AT_FLOOR_OK) good = .false.
   enddo

   ! 3b. 3-D discrete kinetic-energy conservation & 3-D pressure equilibrium (100:1 density contrast) on 12^3 box
   n = 12_I4P
   h = 1.0_R_P / real(n, R_P)
   allocate(w(5, 1-NG3:n+NG3, 1-NG3:n+NG3, 1-NG3:n+NG3), div_h(5, n, n, n), ke_terms(n * n * n))
   w   = 0.0_R_P
   lcg = 20261219_I8P
   do k = 1_I4P, n
      do j = 1_I4P, n
         do i = 1_I4P, n
            lcg = mod(16807_I8P * lcg, 2147483647_I8P) ; rho = 0.2_R_P + 1.8_R_P * real(lcg, R_P) / 2147483647.0_R_P
            lcg = mod(16807_I8P * lcg, 2147483647_I8P) ; ux  = 2.0_R_P * real(lcg, R_P) / 2147483647.0_R_P - 1.0_R_P
            lcg = mod(16807_I8P * lcg, 2147483647_I8P) ; uy  = 2.0_R_P * real(lcg, R_P) / 2147483647.0_R_P - 1.0_R_P
            lcg = mod(16807_I8P * lcg, 2147483647_I8P) ; uz  = 2.0_R_P * real(lcg, R_P) / 2147483647.0_R_P - 1.0_R_P
            w(:, i, j, k) = [rho, ux, uy, uz, 1.3_R_P]
         enddo
      enddo
   enddo
   call fill_ghosts_3d_vec(n, w)
   do kid = 1_I4P, 5_I4P
      call keep_div_3d(kid, n, h, p_inv%gamma, w, div_h)
      ke_scale = 0.0_R_P
      ig       = 0_I4P
      do k = 1_I4P, n
         do j = 1_I4P, n
            do i = 1_I4P, n
               ig = ig + 1_I4P
               ux = w(2, i, j, k) ; uy = w(3, i, j, k) ; uz = w(4, i, j, k)
               u2_half = 0.5_R_P * (ux*ux + uy*uy + uz*uz)
               ! R = -div_h: u . R(rho u) - (|u|^2 / 2) R(rho)
               ke_terms(ig) = -(ux * div_h(2, i, j, k) + uy * div_h(3, i, j, k) + uz * div_h(4, i, j, k)) + &
                              u2_half * div_h(1, i, j, k)
               ke_scale = ke_scale + abs(ux * div_h(2, i, j, k)) + abs(uy * div_h(3, i, j, k)) + &
                          abs(uz * div_h(4, i, j, k)) + u2_half * abs(div_h(1, i, j, k))
            enddo
         enddo
      enddo
      ke_err(kid) = abs(pairwise_sum(ke_terms)) / max(ke_scale, 1.0_R_P)
      if (ke_err(kid) > TOL_KE_PEP) good = .false.
   enddo

   ! Pressure equilibrium: 100:1 density variation [0.02, 2.0], uniform velocity (0.7, -0.4, 0.3) and p = 1.1
   lcg = 9876543_I8P
   do k = 1_I4P, n
      do j = 1_I4P, n
         do i = 1_I4P, n
            lcg = mod(16807_I8P * lcg, 2147483647_I8P)
            rho = 0.02_R_P + 1.98_R_P * real(lcg, R_P) / 2147483647.0_R_P
            w(:, i, j, k) = [rho, 0.7_R_P, -0.4_R_P, 0.3_R_P, 1.1_R_P]
         enddo
      enddo
   enddo
   call fill_ghosts_3d_vec(n, w)
   u2_half = 0.5_R_P * (0.7_R_P**2 + (-0.4_R_P)**2 + 0.3_R_P**2)
   do kid = 1_I4P, 5_I4P
      call keep_div_3d(kid, n, h, p_inv%gamma, w, div_h)
      pe_err(kid) = max(maxval(abs(div_h(2, :, :, :) - 0.7_R_P * div_h(1, :, :, :))), &
                        maxval(abs(div_h(3, :, :, :) - (-0.4_R_P) * div_h(1, :, :, :))), &
                        maxval(abs(div_h(4, :, :, :) - 0.3_R_P * div_h(1, :, :, :))), &
                        maxval(abs(div_h(5, :, :, :) - u2_half * div_h(1, :, :, :)))) / &
                    max(maxval(abs(div_h(1, :, :, :))), 1.0_R_P)
      if (pe_err(kid) > TOL_KE_PEP) good = .false.
   enddo
   deallocate(w, div_h, ke_terms)

   ! 3c. 3-D Euler MMS time evolution (SELAH SSP-RK3 + RUTH HLLC): pure KEEP-PE6 vs LCR & Fu-MD hybrids
   ng_evo   = merge(3_I4P, 2_I4P, rep)
   err_hyb  = 0.0_R_P
   cons_hyb = 0.0_R_P
   nfl      = 0_I8P
   nfc      = 0_I8P
   diff_lcr  = 0_I4P
   diff_teno = 0_I4P

   do ig = 1_I4P, ng_evo
      n = N_EVO(ig)
      allocate(q_pure(5, n, n, n), q_lcr(5, n, n, n), q_teno(5, n, n, n))
      call run_euler3d_mms(0_I4P, n, 0.02_R_P, p_inv, q_pure, err_hyb(0, ig), cons_hyb(0, ig), &
                           nfl(0, ig), nfc(0, ig), pos_ok)
      if (.not. pos_ok) good = .false.
      call run_euler3d_mms(1_I4P, n, 0.02_R_P, p_inv, q_lcr,  err_hyb(1, ig), cons_hyb(1, ig), &
                           nfl(1, ig), nfc(1, ig), pos_ok)
      if (.not. pos_ok) good = .false.
      call run_euler3d_mms(2_I4P, n, 0.02_R_P, p_inv, q_teno, err_hyb(2, ig), cons_hyb(2, ig), &
                           nfl(2, ig), nfc(2, ig), pos_ok)
      if (.not. pos_ok) good = .false.

      if (nfl(1, ig) /= 0_I8P .or. nfl(2, ig) /= 0_I8P) good = .false.
      do k = 1_I4P, n
         do j = 1_I4P, n
            do i = 1_I4P, n
               do hm = 1_I4P, 5_I4P
                  b1 = transfer(q_pure(hm, i, j, k), b1)
                  b2 = transfer(q_lcr(hm,  i, j, k), b2)
                  if (b1 /= b2) diff_lcr = diff_lcr + 1_I4P
                  b2 = transfer(q_teno(hm, i, j, k), b2)
                  if (b1 /= b2) diff_teno = diff_teno + 1_I4P
               enddo
            enddo
         enddo
      enddo
      ! Volume-averaged total error tracks O(h^6) MMS accuracy (and vanishes to round-off in homogeneous blast test)
      if (cons_hyb(0, ig) > err_hyb(0, ig) + 10.0_R_P * TOL_CONSERVATION) good = .false.
      deallocate(q_pure, q_lcr, q_teno)
   enddo

   do hm = 0_I4P, 2_I4P
      ord_hyb(hm) = -1.0_R_P
      do ig = ng_evo - 1_I4P, 1_I4P, -1_I4P
         floor_ = max(ORDER_FLOOR_EULER, CENTRAL_FLOOR_N * real(N_EVO(ig + 1_I4P), R_P))
         if (err_hyb(hm, ig + 1_I4P) > floor_) then
            ord_hyb(hm) = log(err_hyb(hm, ig) / err_hyb(hm, ig + 1_I4P)) / log(2.0_R_P)
            exit
         endif
      enddo
   enddo
   print '(A,F6.2,A,I0,A,I0,A,ES9.2)', '   3-D Euler MMS KEEP-PE6+TENO5: order=', ord_hyb(0), &
         ' diff_bits(LCR,FuMD)=', diff_lcr, ',', diff_teno, ' cons_err=', cons_hyb(0, ng_evo)
   if (diff_lcr /= 0_I4P .or. diff_teno /= 0_I4P) good = .false.
   if (ord_hyb(0) < 5.70_R_P - CONV_ORDER_LOSS .and. .not. (ORDERS_AT_FLOOR_OK .and. ord_hyb(0) < 0.0_R_P)) &
      good = .false.

   call run_euler3d_shock_hybrid(blast_ok)
   if (.not. blast_ok) good = .false.

   ! 3d. 3-D constant-velocity periodic scalar advection (`weno5_js`, `wenoz5`, `teno5`, `teno6`)
   err_upw = 0.0_R_P
   do sid = 1_I4P, 4_I4P
      do ig = 1_I4P, ng_evo
         call run_advect3d(sid, N_EVO(ig), 0.02_R_P, p_inv, err_upw(sid, ig))
      enddo
      ord_upw(sid) = -1.0_R_P
      do ig = ng_evo - 1_I4P, 1_I4P, -1_I4P
         floor_ = max(ORDER_FLOOR, CENTRAL_FLOOR_N * real(N_EVO(ig + 1_I4P), R_P))
         if (err_upw(sid, ig + 1_I4P) > floor_) then
            ord_upw(sid) = log(err_upw(sid, ig) / err_upw(sid, ig + 1_I4P)) / log(2.0_R_P)
            exit
         endif
      enddo
      print '(A,A12,A,F6.2,A,ES9.2)', '   3-D advect ', UNAME(sid), ': order=', ord_upw(sid), &
            ' finest_err=', err_upw(sid, ng_evo)
      if (ord_upw(sid) < UMIN(sid) - CONV_ORDER_LOSS .and. .not. (ORDERS_AT_FLOOR_OK .and. ord_upw(sid) < 0.0_R_P)) &
         good = .false.
   enddo

   if (rep) then
      call vv_open('amos-keep3d.dat', uf, 'kind scheme N err_inf')
      do kid = 1_I4P, 5_I4P
         do ig = 1_I4P, ng_div
            write(uf, '(A,1X,A,1X,I0,1X,ES14.6)') 'div', trim(KNAME(kid)), N_DIV(ig), err_div(kid, ig)
         enddo
      enddo
      do ig = 1_I4P, ng_evo
         write(uf, '(A,1X,A,1X,I0,1X,ES14.6)') 'mms', 'keep_pe6', N_EVO(ig), err_hyb(0, ig)
      enddo
      do ig = 1_I4P, ng_evo
         write(uf, '(A,1X,A,1X,I0,1X,ES14.6)') 'mms', 'hyb_lcr',  N_EVO(ig), err_hyb(1, ig)
      enddo
      do ig = 1_I4P, ng_evo
         write(uf, '(A,1X,A,1X,I0,1X,ES14.6)') 'mms', 'hyb_teno', N_EVO(ig), err_hyb(2, ig)
      enddo
      do sid = 1_I4P, 4_I4P
         do ig = 1_I4P, ng_evo
            write(uf, '(A,1X,A,1X,I0,1X,ES14.6)') 'adv', trim(UNAME(sid)), N_EVO(ig), err_upw(sid, ig)
         enddo
      enddo
      close(uf)

      call vv_open('amos-hybrid3d-table.dat', ut, 'group name order err_finest aux1 aux2')
      do kid = 1_I4P, 5_I4P
         write(ut, '(A,1X,A,1X,F6.2,3(1X,ES12.4))') 'keep_div', trim(KNAME(kid)), ord_div(kid), &
               err_div(kid, ng_div), ke_err(kid), pe_err(kid)
      enddo
      write(ut, '(A,1X,A,1X,F6.2,1X,ES12.4,1X,I0,1X,I0)') 'euler_mms', 'keep_pe6', ord_hyb(0), &
            err_hyb(0, ng_evo), 0_I4P, 0_I4P
      write(ut, '(A,1X,A,1X,F6.2,1X,ES12.4,1X,I0,1X,I0)') 'euler_mms', 'keep_pe6+teno5_lcr', ord_hyb(1), &
            err_hyb(1, ng_evo), int(nfl(1, ng_evo), I4P), diff_lcr
      write(ut, '(A,1X,A,1X,F6.2,1X,ES12.4,1X,I0,1X,I0)') 'euler_mms', 'keep_pe6+teno5_fumd', ord_hyb(2), &
            err_hyb(2, ng_evo), int(nfl(2, ng_evo), I4P), diff_teno
      do sid = 1_I4P, 4_I4P
         write(ut, '(A,1X,A,1X,F6.2,3(1X,ES12.4))') 'advect3d', trim(UNAME(sid)), ord_upw(sid), &
               err_upw(sid, ng_evo), 0.0_R_P, 0.0_R_P
      enddo
      close(ut)

      call vv_open('amos-keep3d-vv.dat', ut, 'group scheme design N h err_inf floor aux1 aux2')
      do kid = 1_I4P, 5_I4P
         do ig = 1_I4P, ng_div
            h = 1.0_R_P / real(N_DIV(ig), R_P)
            floor_ = 32.0_R_P * EPS / h
            write(ut, '(A,1X,A,1X,I0,1X,I0,5(1X,ES16.8E3))') 'keep_div', trim(KNAME(kid)), &
                  merge(2_I4P * kid, 6_I4P, kid <= 4_I4P), N_DIV(ig), h, err_div(kid, ig), floor_, &
                  ke_err(kid), pe_err(kid)
         enddo
      enddo
      do ig = 1_I4P, ng_evo
         h = 1.0_R_P / real(N_EVO(ig), R_P)
         floor_ = 64.0_R_P * EPS / h
         write(ut, '(A,1X,A,1X,I0,1X,I0,3(1X,ES16.8E3),1X,I0,1X,I0)') 'euler_mms', 'keep_pe6', 6_I4P, &
               N_EVO(ig), h, err_hyb(0, ig), floor_, 0_I4P, 0_I4P
         write(ut, '(A,1X,A,1X,I0,1X,I0,3(1X,ES16.8E3),1X,I0,1X,I0)') 'euler_mms', 'keep_pe6+teno5_lcr', 6_I4P, &
               N_EVO(ig), h, err_hyb(1, ig), floor_, int(nfl(1, ng_evo), I4P), diff_lcr
         write(ut, '(A,1X,A,1X,I0,1X,I0,3(1X,ES16.8E3),1X,I0,1X,I0)') 'euler_mms', 'keep_pe6+teno5_fumd', 6_I4P, &
               N_EVO(ig), h, err_hyb(2, ig), floor_, int(nfl(2, ng_evo), I4P), diff_teno
      enddo
      do sid = 1_I4P, 4_I4P
         do ig = 1_I4P, ng_evo
            h = 1.0_R_P / real(N_EVO(ig), R_P)
            floor_ = 64.0_R_P * EPS / h
            write(ut, '(A,1X,A,1X,I0,1X,I0,5(1X,ES16.8E3))') 'advect3d', trim(UNAME(sid)), &
                  merge(6_I4P, 5_I4P, sid == 4_I4P), N_EVO(ig), h, err_upw(sid, ig), floor_, 0.0_R_P, 0.0_R_P
         enddo
      enddo
      close(ut)

      call write_becker_solvv_1d()
   endif
   endsubroutine check_keep3d_and_hybrids

   pure function becker_pair_by(xi, p_bk, by_inf) result(val)
   !< Periodic Mach-2.5 Becker tangential-B_y shock pair on [-8, 8) (shocks at xi = -4 and xi = +4).
   real(R_P),           intent(in) :: xi, by_inf
   type(amos_params_t), intent(in) :: p_bk
   real(R_P)                       :: val
   real(R_P)                       :: xp, q1(AMOS_NV_MHD_GLM), q2(AMOS_NV_MHD_GLM)
   xp = modulo(xi + 8.0_R_P, 16.0_R_P) - 8.0_R_P
   call amos_ode_mhd_state(x=xp + 4.0_R_P, y=0.0_R_P, z=0.0_R_P, t=0.0_R_P, params=p_bk, q=q1)
   call amos_ode_mhd_state(x=4.0_R_P - xp, y=0.0_R_P, z=0.0_R_P, t=0.0_R_P, params=p_bk, q=q2)
   val = q1(AMOS_IQ_BY) + q2(AMOS_IQ_BY) - by_inf
   endfunction becker_pair_by

   subroutine write_becker_solvv_1d()
   !< 4-grid (N = 40, 80, 160, 320, r = 2) Solution-Verification (Roache GCI) sweep on Mach-2.5 Becker shock-pair advection.
   integer(I4P),  parameter :: N_BK(4) = [40_I4P, 80_I4P, 160_I4P, 320_I4P]
   character(12), parameter :: UNAME(4) = [character(12) :: 'weno5_js    ', 'wenoz5      ', 'teno5       ', 'teno6       ']
   real(R_P),     parameter :: LDOM = 16.0_R_P, TEND = 0.8_R_P, CFL_BK = 0.35_R_P
   type(amos_params_t)      :: p_bk
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), allocatable   :: u(:), u_ex(:), u_prev(:), fl(:), diff(:)
   real(R_P), pointer       :: r_ptr(:)
   real(R_P)                :: q_inf(AMOS_NV_MHD_GLM), fv4(4), us(-2:3), by_inf, h, dt, xc, xq, err_l1, delta_l1
   integer(I4P)             :: sid, ig, n, n_prev, nsteps, step, ks, i, m, q
   integer                  :: ubk

   p_bk         = amos_default_params()
   p_bk%mode_id = AMOS_MHD_BECKER_MF2P5_POW
   call amos_ode_mhd_state(x=12.0_R_P, y=0.0_R_P, z=0.0_R_P, t=0.0_R_P, params=p_bk, q=q_inf)
   by_inf = q_inf(AMOS_IQ_BY)

   call vv_open('amos-becker-solvv.dat', ubk, 'scheme N h err_l1 delta_sol_l1 floor')
   do sid = 1_I4P, 4_I4P
      do ig = 1_I4P, 4_I4P
         n      = N_BK(ig)
         h      = LDOM / real(n, R_P)
         nsteps = max(4_I4P, ceiling(TEND / (CFL_BK * h)))
         dt     = TEND / real(nsteps, R_P)
         allocate(u(1-NG3:n+NG3), u_ex(n), fl(0:n), diff(n))
         u = 0.0_R_P
         do i = 1_I4P, n
            xc = -8.0_R_P + (real(i, R_P) - 0.5_R_P) * h
            do q = 1_I4P, 4_I4P
               xq     = amos_gl4_point(xc=xc, dx=h, q=q)
               fv4(q) = becker_pair_by(xq, p_bk, by_inf)
            enddo
            u(i) = amos_gl4_reduce_1d(fval=fv4)
            do q = 1_I4P, 4_I4P
               xq     = amos_gl4_point(xc=xc - TEND, dx=h, q=q)
               fv4(q) = becker_pair_by(xq, p_bk, by_inf)
            enddo
            u_ex(i) = amos_gl4_reduce_1d(fval=fv4)
         enddo

         bx = box_interior(lb=[1_I4P - NG3], ub=[n + NG3], ngc=NG3, components=.false.)
         call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[1_I4P - NG3], ub=[n + NG3], components=.false.)
         do step = 1_I4P, nsteps
            call st%begin_step(bx, u)
            do ks = 1_I4P, st%stages()
               call st%begin_stage(ks, bx, dt, u)
               call st%rhs_register_view(r_ptr)
               u(1-NG3:0)   = u(n-NG3+1:n)
               u(n+1:n+NG3) = u(1:NG3)
               do i = 0_I4P, n
                  do m = -2_I4P, 3_I4P
                     us(m) = u(i + m)
                  enddo
                  call upwind_face_1d(sid, 1.0_R_P, us, fl(i))
               enddo
               do i = 1_I4P, n
                  r_ptr(i) = -(fl(i) - fl(i - 1_I4P)) / h
               enddo
               call st%end_stage(ks, bx, dt, u)
            enddo
            call st%finish_step(bx, dt, u)
         enddo
         call st%destroy

         diff     = abs(u(1:n) - u_ex(1:n))
         err_l1   = pairwise_sum(diff) / real(n, R_P)
         delta_l1 = 0.0_R_P
         if (ig > 1_I4P) then
            n_prev = n / 2_I4P
            deallocate(diff)
            allocate(diff(n_prev))
            do i = 1_I4P, n_prev
               diff(i) = abs(0.5_R_P * (u(2_I4P * i - 1_I4P) + u(2_I4P * i)) - u_prev(i))
            enddo
            delta_l1 = pairwise_sum(diff) / real(n_prev, R_P)
            deallocate(u_prev)
         endif
         allocate(u_prev(n))
         u_prev = u(1:n)
         write(ubk, '(A,1X,I0,4(1X,ES16.8E3))') trim(UNAME(sid)), n, h, err_l1, delta_l1, &
               90.0_R_P * EPS + 32.0_R_P * EPS / h
         deallocate(u, u_ex, fl, diff)
      enddo
      if (allocated(u_prev)) deallocate(u_prev)
   enddo
   close(ubk)
   endsubroutine write_becker_solvv_1d
endmodule seth_vv_amos_mod

program seth_vv_amos
!< SETH verification (H4): 3-D curved sharp-IB TENO-5 probes, 3-D Ducros rotational invariance & selectivity, and 3-D KEEP-PE/hybrid verification with AMOS.
use seth_vv_amos_mod, only : check_ducros_3d, check_ib_teno5_probes, check_keep3d_and_hybrids
use seth_vv_report, only : vv_report
implicit none
logical :: passed, ok, rep

passed = .true.
rep    = vv_report()

call check_ib_teno5_probes(rep, ok)
call verdict(ok, '3-D curved sharp-IB wall-normal seth_sensor_teno_5 probes across sphere, ellipsoid, BL, and Becker shock')

call check_ducros_3d(rep, ok)
call verdict(ok, '3-D Ducros rotational invariance, shear-vs-shock selectivity, and De Vanna compression identity')

call check_keep3d_and_hybrids(rep, ok)
call verdict(ok, '3-D KEEP-PE(2..8) divergence & identities, 3-D KEEP-PE6+TENO5 Euler MMS hybrid, and 3-D upwind advection')

if (.not. passed) error stop 'seth_vv_amos: verification failed'
print '(A)', 'seth_vv_amos: ok'

contains
   subroutine verdict(good, msg)
   logical,      intent(in) :: good
   character(*), intent(in) :: msg
   print '(A,A)', merge('PASS: ', 'FAIL: ', good), msg
   if (.not. good) passed = .false.
   endsubroutine verdict
endprogram seth_vv_amos
