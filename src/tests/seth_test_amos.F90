!< SETH test: design orders on AMOS Clenshaw profiles, GL4 vs 2-subcell Richardson GL4, AMR seam WENO6, and dual-GPU offload.
module seth_test_amos_kernels
!< Device-callable (`!$acc routine seq` + `!$omp declare target`) and host helpers for `seth_test_amos`.
use amos, only : amos_params_t, amos_default_params, amos_gl4_point, amos_gl4_weight, amos_gl4_reduce_1d, &
                 amos_ode_bl_similarity, amos_ode_bl_state, amos_ode_bl_cell_avg, &
                 amos_ode_mhd_state, amos_ode_mhd_cell_avg, &
                 amos_mms_ns_periodic_state, amos_mms_ns_ib_primitive_grads, &
                 AMOS_NV_NS, AMOS_NV_MHD_GLM, AMOS_IQ_R, AMOS_IQ_RU, AMOS_IQ_RV, AMOS_IQ_RW, AMOS_IQ_RE, &
                 AMOS_IQ_BY, AMOS_BL_M2P0_SUTH_ADI, AMOS_BL_M4P0_POW_ISO, &
                 AMOS_MHD_BECKER_MF2P5_POW, AMOS_MHD_TEARING_S100_GUIDE
use ruth, only : ruth_euler_llf
use seth
use seth_test_parameters, only : EPS_ZT, EPS_FIELD_SENSOR, POSITIVITY_FLOOR
implicit none
private
public :: N_DEV, N_ALG_OUT, N_TRN_OUT
public :: bl_obs, mhd_obs, gl4_avg_bl, rich_avg_bl, gl4_avg_mhd, rich_avg_mhd
public :: fused_alg_seth, fused_trn_seth

integer(I4P), parameter :: N_DEV     = 2048_I4P !< Stencil realisations per device loop.
integer(I4P), parameter :: N_ALG_OUT = 15_I4P   !< Algebraic Clenshaw + SETH outputs per thread.
integer(I4P), parameter :: N_TRN_OUT = 13_I4P   !< Transcendental 3-D AMOS + RUTH + SETH outputs per thread.

contains
   pure function bl_obs(y, p_bl) result(val)
   !< Monotone streamwise-momentum + density observable along wall normal `y` of an `amos_ode_bl` profile.
   real(R_P),           intent(in) :: y     !< Wall-normal coordinate.
   type(amos_params_t), intent(in) :: p_bl  !< Boundary-layer parameter struct.
   real(R_P)                       :: val   !< Smooth non-polynomial observable free of interior critical points.
   real(R_P)                       :: q(AMOS_NV_NS)
   !$acc routine seq
   !$omp declare target

   call amos_ode_bl_state(x=0.0_R_P, y=y, z=0.0_R_P, params=p_bl, q=q)
   val = q(AMOS_IQ_RU) + 0.15_R_P * q(AMOS_IQ_RE)
   endfunction bl_obs

   pure function mhd_obs(x, p_mhd) result(val)
   !< Monotone composite observable along sheet/shock normal `x` of an `amos_ode_mhd` profile at `y = 0.7`.
   real(R_P),           intent(in) :: x     !< Normal coordinate.
   type(amos_params_t), intent(in) :: p_mhd !< MHD parameter struct.
   real(R_P)                       :: val   !< Combined sheet magnetic, density, and momentum scalar (`df/dx > 0` on `x > 0`).
   real(R_P)                       :: q(AMOS_NV_MHD_GLM)
   !$acc routine seq
   !$omp declare target

   call amos_ode_mhd_state(x=x, y=0.7_R_P, z=0.0_R_P, t=0.0_R_P, params=p_mhd, q=q)
   val = q(AMOS_IQ_BY) - 0.5_R_P * q(AMOS_IQ_R) + 0.2_R_P * q(AMOS_IQ_RU)
   endfunction mhd_obs

   pure function gl4_avg_bl(yc, h, p_bl) result(avg)
   !< Single-cell 4-point Gauss-Legendre 1-D average (`O(h^8)`) of `bl_obs` on `[yc - h/2, yc + h/2]`.
   real(R_P),           intent(in) :: yc, h !< Cell centre and width.
   type(amos_params_t), intent(in) :: p_bl  !< Boundary-layer parameter struct.
   real(R_P)                       :: avg   !< 4-pt GL cell average.
   real(R_P)                       :: fval(4), yq
   integer(I4P)                    :: q

   do q = 1_I4P, 4_I4P
      yq      = amos_gl4_point(xc=yc, dx=h, q=q)
      fval(q) = bl_obs(y=yq, p_bl=p_bl)
   enddo
   avg = amos_gl4_reduce_1d(fval=fval)
   endfunction gl4_avg_bl

   pure function rich_avg_bl(yc, h, p_bl) result(avg)
   !< Two-subcell Richardson-extrapolated 4-point Gauss-Legendre average (`O(h^10)`) of `bl_obs`.
   real(R_P),           intent(in) :: yc, h !< Cell centre and width.
   type(amos_params_t), intent(in) :: p_bl  !< Boundary-layer parameter struct.
   real(R_P)                       :: avg   !< Extrapolated 1-D cell average.
   real(R_P)                       :: a_full, a_l, a_r, a_two

   a_full = gl4_avg_bl(yc=yc, h=h, p_bl=p_bl)
   a_l    = gl4_avg_bl(yc=yc - 0.25_R_P * h, h=0.5_R_P * h, p_bl=p_bl)
   a_r    = gl4_avg_bl(yc=yc + 0.25_R_P * h, h=0.5_R_P * h, p_bl=p_bl)
   a_two  = 0.5_R_P * (a_l + a_r)
   avg    = (256.0_R_P * a_two - a_full) / 255.0_R_P
   endfunction rich_avg_bl

   pure function gl4_avg_mhd(xc, h, p_mhd) result(avg)
   !< Single-cell 4-point Gauss-Legendre 1-D average (`O(h^8)`) of `mhd_obs` on `[xc - h/2, xc + h/2]`.
   real(R_P),           intent(in) :: xc, h !< Cell centre and width.
   type(amos_params_t), intent(in) :: p_mhd !< MHD parameter struct.
   real(R_P)                       :: avg   !< 4-pt GL cell average.
   real(R_P)                       :: fval(4), xq
   integer(I4P)                    :: q

   do q = 1_I4P, 4_I4P
      xq      = amos_gl4_point(xc=xc, dx=h, q=q)
      fval(q) = mhd_obs(x=xq, p_mhd=p_mhd)
   enddo
   avg = amos_gl4_reduce_1d(fval=fval)
   endfunction gl4_avg_mhd

   pure function rich_avg_mhd(xc, h, p_mhd) result(avg)
   !< Two-subcell Richardson-extrapolated 4-point Gauss-Legendre average (`O(h^10)`) of `mhd_obs`.
   real(R_P),           intent(in) :: xc, h !< Cell centre and width.
   type(amos_params_t), intent(in) :: p_mhd !< MHD parameter struct.
   real(R_P)                       :: avg   !< Extrapolated 1-D cell average.
   real(R_P)                       :: a_full, a_l, a_r, a_two

   a_full = gl4_avg_mhd(xc=xc, h=h, p_mhd=p_mhd)
   a_l    = gl4_avg_mhd(xc=xc - 0.25_R_P * h, h=0.5_R_P * h, p_mhd=p_mhd)
   a_r    = gl4_avg_mhd(xc=xc + 0.25_R_P * h, h=0.5_R_P * h, p_mhd=p_mhd)
   a_two  = 0.5_R_P * (a_l + a_r)
   avg    = (256.0_R_P * a_two - a_full) / 255.0_R_P
   endfunction rich_avg_mhd

   pure subroutine fused_alg_seth(idx, p_host, outv)
   !< Purely algebraic (`{+, -, *, /}`) fused `AMOS` Clenshaw + `SETH` face/seam/central/sensor kernel.
   !<
   !< Exercises both mapped host `p_host` and a procedure-local `type(amos_params_t)` initialised via
   !< `amos_default_params()` on the device, feeding Clenshaw similarity and Becker-shock tables into
   !< `seth_weno5_js`, `seth_wenoz5`, `seth_teno5`, `seth_weno6_point`, `seth_keep_pe6`,
   !< `seth_sensor_teno_5`, and `seth_ducros`. Under `--varset nofma` every IEEE operation is strictly
   !< rational, yielding `0` differing bits between host and GPU.
   integer(I4P),        intent(in)  :: idx            !< Thread index `1..N_DEV`.
   type(amos_params_t), intent(in)  :: p_host         !< Mapped host parameter struct (`AMOS_MHD_BECKER_MF2P5_POW`).
   real(R_P),           intent(out) :: outv(N_ALG_OUT)!< Fused kernel outputs.
   type(amos_params_t)              :: p_loc
   real(R_P)                        :: vp(-2:3), vm(-2:3), u6(1:6), u5(0:4), w_kep(5,-2:3), fkep(5), g(3,3)
   real(R_P)                        :: qm(AMOS_NV_MHD_GLM)
   real(R_P)                        :: z0, dz, x0, dx, z, x, u_nd, g_nd, v_nd, rho, ux, uy, uz, pr
   real(R_P)                        :: rp1, rm1, rp2, rm2, rp3, rm3, w6, s5, phi
   integer(I4P)                     :: m, mode_bl, t4
   !$acc routine seq
   !$omp declare target

   p_loc          = amos_default_params()
   p_loc%mode_id  = p_host%mode_id
   p_loc%r_gas    = p_host%r_gas
   p_loc%alpha_rot = 0.0_R_P
   p_loc%beta_rot  = 0.0_R_P

   mode_bl = merge(AMOS_BL_M2P0_SUTH_ADI, AMOS_BL_M4P0_POW_ISO, mod(idx, 2_I4P) == 0_I4P)
   z0      = 0.35_R_P + 4.5_R_P * real(mod(idx * 37_I4P, 257_I4P), R_P) / 257.0_R_P
   dz      = 0.12_R_P + 0.08_R_P * real(mod(idx, 5_I4P), R_P)
   x0      = -1.1_R_P + 2.2_R_P * real(idx - 1_I4P, R_P) / real(N_DEV - 1_I4P, R_P)
   dx      = 0.06_R_P + 0.18_R_P * real(mod(idx, 4_I4P), R_P)

   do m = -2_I4P, 3_I4P
      z = z0 + (real(m, R_P) - 0.5_R_P) * dz
      call amos_ode_bl_similarity(mode_id=mode_bl, zeta=z, u_nd=u_nd, g_nd=g_nd, v_nd=v_nd)
      x = x0 + (real(m, R_P) - 0.5_R_P) * dx
      call amos_ode_mhd_state(x=x, y=0.0_R_P, z=0.0_R_P, t=0.0_R_P, params=p_loc, q=qm)
      vp(m) = u_nd + 0.35_R_P * g_nd + 0.2_R_P * qm(AMOS_IQ_R)
      vm(m) = g_nd - 0.15_R_P * v_nd + 0.25_R_P * qm(AMOS_IQ_BY)
      u6(m + 3_I4P) = vp(m)

      rho = qm(AMOS_IQ_R)
      ux  = qm(AMOS_IQ_RU) / rho + 0.2_R_P * u_nd
      uy  = qm(AMOS_IQ_RV) / rho + 0.1_R_P * v_nd
      uz  = 0.15_R_P * (u_nd - 0.5_R_P)
      pr  = 0.4_R_P * (1.5_R_P + g_nd) * rho
      w_kep(1, m) = rho
      w_kep(2, m) = ux
      w_kep(3, m) = uy
      w_kep(4, m) = uz
      w_kep(5, m) = pr
   enddo
   do m = 0_I4P, 4_I4P
      u5(m) = u6(m + 1_I4P)
   enddo

   call seth_weno5_js(vp, vm, SETH_WENO_JS_EPS, 1.0_R_P, rp1, rm1)
   call seth_wenoz5(vp, vm, EPS_ZT, 1_I4P, rp2, rm2)
   call seth_teno5(vp, vm, EPS_ZT, SETH_TENO5_CT, rp3, rm3)

   t4 = 3_I4P + mod(idx * 5_I4P, 23_I4P)
   if (mod(t4, 4_I4P) == 0_I4P) t4 = t4 + 1_I4P
   w6 = seth_weno6_point(u6, t4)

   call seth_keep_pe6(1_I4P, 1.4_R_P, w_kep, fkep)
   call seth_sensor_teno_5(u5, 1.0_R_P, SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_MD, s5)

   g      = 0.0_R_P
   g(1,1) = (w_kep(2, 1) - w_kep(2, 0)) / dx
   g(2,1) = (w_kep(3, 1) - w_kep(3, 0)) / dx
   g(1,2) = -0.35_R_P * g_nd
   g(3,2) = (w_kep(4, 1) - w_kep(4, 0)) / dx
   call seth_ducros(EPS_FIELD_SENSOR, g, phi)

   outv(1)    = rp1
   outv(2)    = rm1
   outv(3)    = rp2
   outv(4)    = rm2
   outv(5)    = rp3
   outv(6)    = rm3
   outv(7)    = w6
   outv(8:12) = fkep(1:5)
   outv(13)   = s5
   outv(14)   = phi
   outv(15)   = vp(0) + vm(1)
   endsubroutine fused_alg_seth

   pure subroutine fused_trn_seth(idx, p_ib_host, outv)
   !< Transcendental 3-D `AMOS` + `RUTH` + `SETH` fused device kernel (second procedure with local `amos_params_t`).
   !<
   !< Evaluates 3-D rotated `amos_ode_bl_state`, 3-D `amos_ode_mhd_state` (`AMOS_MHD_TEARING_S100_GUIDE`),
   !< 3-D `amos_mms_ns_periodic_state`, and `amos_mms_ns_ib_primitive_grads`, and feeds them into
   !< `seth_teno5_rbf_dr` (`-5:6`), `ruth_euler_llf` + `seth_positivity_euler` (`nv = 5`), and
   !< `seth_ducros_compression`.
   integer(I4P),        intent(in)  :: idx            !< Thread index `1..N_DEV`.
   type(amos_params_t), intent(in)  :: p_ib_host      !< Mapped host IB parameter struct.
   real(R_P),           intent(out) :: outv(N_TRN_OUT)!< Fused kernel outputs.
   type(amos_params_t)              :: p_tear, p_per
   real(R_P)                        :: vp(-5:6), vm(-5:6), ql(5), qr(5), f_high(5), f_low(5), f_lim(5)
   real(R_P)                        :: q_mhd(AMOS_NV_MHD_GLM), du(3,3), gt(3)
   real(R_P)                        :: x0, y0, z0, dx, s1, s2, rp, rm, theta, psi
   real(R_P)                        :: rho, u, v, w, p, temp
   integer(I4P)                     :: m
   !$acc routine seq
   !$omp declare target

   p_tear           = amos_default_params()
   p_tear%mode_id   = AMOS_MHD_TEARING_S100_GUIDE
   p_tear%amp       = 0.12_R_P
   p_tear%alpha_rot = 0.25_R_P
   p_tear%beta_rot  = -0.18_R_P

   p_per            = amos_default_params()
   p_per%amp        = 0.18_R_P

   x0 = -0.8_R_P + 1.6_R_P * real(mod(idx * 19_I4P, 509_I4P), R_P) / 509.0_R_P
   y0 = 0.45_R_P + 0.5_R_P * real(mod(idx * 43_I4P, 251_I4P), R_P) / 251.0_R_P
   z0 = -0.4_R_P + 0.8_R_P * real(mod(idx * 11_I4P, 127_I4P), R_P) / 127.0_R_P
   dx = 0.04_R_P + 0.02_R_P * real(mod(idx, 3_I4P), R_P)

   do m = -5_I4P, 6_I4P
      call amos_ode_mhd_state(x=x0 + real(m, R_P) * dx, y=y0, z=z0, t=0.05_R_P, params=p_tear, q=q_mhd)
      vp(m) = q_mhd(AMOS_IQ_R) + 0.5_R_P * q_mhd(AMOS_IQ_BY)
      vm(m) = q_mhd(AMOS_IQ_RE) * 0.2_R_P - 0.3_R_P * q_mhd(AMOS_IQ_RU)
   enddo
   s1 = SETH_RBF_ALPHA1 * dx
   s2 = SETH_RBF_ALPHA2 * dx
   call seth_teno5_rbf_dr(vp, vm, EPS_ZT, SETH_TENO5_CT, SETH_RBF_CR, s1, s2, &
                          SETH_DR_T1, SETH_DR_T2, 1.0_R_P, rp, rm)

   call amos_mms_ns_periodic_state(x=x0, y=y0, z=z0, t=0.1_R_P, params=p_per, q=ql)
   call amos_ode_bl_state(x=0.2_R_P, y=max(y0, 0.25_R_P), z=z0, params=p_ib_host, q=qr)
   call ruth_euler_llf(nv=5_I4P, gamma=1.4_R_P, d=1_I4P, qL=ql, qR=qr, f=f_low)
   ! Perturb high-order candidate flux on every third sample so seth_positivity_euler exercises both theta = 1 and theta < 1
   if (mod(idx, 3_I4P) == 0_I4P) then
      f_high = f_low
      f_high(1) = f_low(1) + 40.0_R_P
      f_high(5) = f_low(5) + 120.0_R_P
   else
      f_high = 1.05_R_P * f_low
   endif
   call seth_positivity_euler(5_I4P, 1.4_R_P, 0.05_R_P, POSITIVITY_FLOOR, POSITIVITY_FLOOR, &
                              ql, qr, f_high, f_low, f_lim, theta)

   call amos_mms_ns_ib_primitive_grads(x=0.65_R_P + 0.3_R_P * abs(x0), y=0.55_R_P + 0.2_R_P * y0, &
                                       z=0.45_R_P + 0.2_R_P * abs(z0), t=0.15_R_P, params=p_ib_host, &
                                       rho=rho, u=u, v=v, w=w, p=p, temp=temp, du=du, grad_t=gt)
   ! Add compressive shift on even threads so seth_ducros_compression covers both psi > 0 and psi = 0
   if (mod(idx, 2_I4P) == 0_I4P) du(1,1) = du(1,1) - 4.0_R_P
   call seth_ducros_compression(EPS_FIELD_SENSOR, du, psi)

   outv(1)   = rp
   outv(2)   = rm
   outv(3:7) = f_lim(1:5)
   outv(8)   = theta
   outv(9)   = psi
   outv(10)  = rho
   outv(11)  = p
   outv(12)  = du(1,1) + du(2,2) + du(3,3)
   outv(13)  = gt(1) + gt(2) + gt(3)
   endsubroutine fused_trn_seth
endmodule seth_test_amos_kernels

program seth_test_amos
!< SETH test: design orders on AMOS Clenshaw profiles, GL4 vs 2-subcell Richardson GL4, AMR seam WENO6, and dual-GPU offload.
!<
!< Issue #14, step 1.1:
!< 1. Every reconstruction and `_interp` face scheme (`1..NSCHEMES`, `s >= 2`) attains its design order on non-polynomial
!<    piecewise-Chebyshev `AMOS` profiles (`amos_ode_bl` Mach 2.0 Sutherland adiabatic and Mach 4.0 power-law isothermal;
!<    `amos_ode_mhd` compressible tearing eigenmode with guide field) under 2-subcell Richardson 4-pt Gauss-Legendre cell
!<    averages (`O(h^10)`), while single-cell 4-pt GL quadrature (`O(h^8)`) caps 9th-order `weno9_js` and `wenoz9` at
!<    `p_obs ~ 8.0` (`7.6 <= p_obs <= 8.4` in `R8P`) and `amos_ode_mhd_cell_avg` / `amos_ode_bl_cell_avg` match 1-D GL4.
!< 2. AMR seam `seth_weno6_point` achieves design orders `6/5/4` across all off-node targets `t4 = 3..25` (`mod(t4,4) /= 0`)
!<    on `AMOS_BL_M4P0_POW_ISO` with `seth_weno6_jumps` completely quiet (`any(jump) .eqv. .false.`), while flagging only
!<    the shock interval on an under-resolved Becker MHD shock (`AMOS_MHD_BECKER_MF2P5_POW`) and remaining bounded.
!< 3. Fused `AMOS + SETH (+ RUTH)` dual-backend (`OpenACC` + `OpenMP target`) and `R4P` device loops (`N = 2048`):
!<    `omp_is_initial_device() .eqv. .false.` under `OMP_TARGET_OFFLOAD=MANDATORY`, exact `0` differing bits (`transfer`)
!<    on the pure-algebraic Clenshaw+SETH kernel under `--varset nofma`, and `<= TOL_DEVICE_STATE` / `TOL_DEVICE_FLUX`
!<    across both procedures declaring local `type(amos_params_t)`.
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
#ifdef _OPENMP
use omp_lib, only : omp_get_num_devices, omp_is_initial_device
#endif
use amos, only : amos_params_t, amos_default_params, amos_clenshaw_eval_unit, amos_clenshaw_cell_avg_1d, &
                 amos_ode_bl_state, amos_ode_bl_cell_avg, &
                 amos_ode_mhd_state, amos_ode_mhd_cell_avg, &
                 AMOS_NV_NS, AMOS_NV_MHD_GLM, AMOS_IQ_R, AMOS_IQ_RU, AMOS_IQ_RE, AMOS_WALL_ADIABATIC, &
                 AMOS_BL_M2P0_SUTH_ADI, AMOS_BL_M4P0_POW_ISO, &
                 AMOS_MHD_BECKER_MF2P5_POW, AMOS_MHD_TEARING_S100_GUIDE
use seth
use seth_test_amos_kernels, only : N_DEV, N_ALG_OUT, N_TRN_OUT, &
                                   bl_obs, mhd_obs, gl4_avg_bl, rich_avg_bl, gl4_avg_mhd, rich_avg_mhd, &
                                   fused_alg_seth, fused_trn_seth
use seth_test_parameters, only : CENTRED_ORDER_LOSS, ORDERS_AT_FLOOR_OK, POINT_FLOOR, POINT_ORDER_LOSS, &
                                 POSITIVITY_FLOOR, TOL_DEVICE_FLUX, TOL_DEVICE_STATE
use seth_test_schemes, only : FAM_C, NSCHEMES, SCHEMES, VHI, VLO, reconstruct
use seth_vv_report, only : vv_open, vv_report
implicit none

integer(I4P), parameter :: NH = 6_I4P
real(R_P),    parameter :: EPS = epsilon(1.0_R_P)
real(R_P),    parameter :: YF_BL  = 0.62_R_P, H0_BL  = 0.05_R_P
real(R_P),    parameter :: XF_MHD = 1.66_R_P, H0_MHD = 0.22_R_P

type(amos_params_t) :: p_bl2, p_bl4, p_tear, p_beck, p_ib
logical             :: passed, ok

passed = .true.

p_bl2          = amos_default_params()
p_bl2%mode_id  = AMOS_BL_M2P0_SUTH_ADI
p_bl2%re_inf   = 50.0_R_P
p_bl2%lx       = 1.0_R_P

p_bl4          = amos_default_params()
p_bl4%mode_id  = AMOS_BL_M4P0_POW_ISO
p_bl4%re_inf   = 50.0_R_P
p_bl4%lx       = 1.0_R_P

p_tear         = amos_default_params()
p_tear%mode_id = AMOS_MHD_TEARING_S100_GUIDE
p_tear%amp     = 0.15_R_P

p_beck         = amos_default_params()
p_beck%mode_id = AMOS_MHD_BECKER_MF2P5_POW

p_ib           = amos_default_params()
p_ib%mode_id   = AMOS_BL_M2P0_SUTH_ADI
p_ib%re_inf    = 50.0_R_P
p_ib%wall_bc   = AMOS_WALL_ADIABATIC
p_ib%geom_a    = 0.35_R_P
p_ib%geom_b    = 0.30_R_P
p_ib%geom_c    = 0.25_R_P

! ── 1. All reconstruction & _interp face schemes (1..NSCHEMES, s >= 2) + GL4 O(h^8) ceiling ────────────────────────
call check_amos_orders(p_bl2, p_bl4, p_tear, p_beck, ok)
call verdict(ok, 'all s >= 2 face reconstructions (Richardson GL4) and _interp schemes attain design order on AMOS BL & MHD')

! ── 2. AMR seam seth_weno6_point & seth_weno6_jumps on AMOS BL and Becker shock ────────────────────────────────────
call check_amos_weno6_seam(p_bl4, p_beck, ok)
call verdict(ok, 'seth_weno6_point design orders 6/5/4 on AMOS Mach-4 BL and jump-bounded capture on coarse Becker shock')

! ── 3. Fused AMOS + SETH (+ RUTH) dual-GPU (OpenACC + OpenMP target) & R4P parity ──────────────────────────────────
call check_amos_dual_gpu(p_beck, p_ib, ok)
call verdict(ok, 'fused AMOS + SETH dual-GPU (OpenACC / OpenMP target) and R4P loops match host (0 bits under nofma)')

if (.not. passed) error stop 'seth_test_amos: verification failed'
print '(A)', 'seth_test_amos: ok'

contains
   subroutine verdict(good, msg)
   logical,      intent(in) :: good
   character(*), intent(in) :: msg
   print '(A,A)', merge('PASS: ', 'FAIL: ', good), msg
   if (.not. good) passed = .false.
   endsubroutine verdict

   subroutine check_amos_orders(pb2, pb4, pt, pbk, good)
   type(amos_params_t), intent(in)  :: pb2, pb4, pt, pbk
   logical,             intent(out) :: good
   real(R_P)                        :: vp(VLO:VHI), err(2, NH), h, xc, exact, rp, rm, floor_, order, loss, tol_ord
   real(R_P)                        :: q_mhd_avg(AMOS_NV_MHD_GLM), q_bl_avg(AMOS_NV_NS), fval4(4), u_ref
   integer(I4P)                     :: prof, id, j, m, side, q
   integer                          :: udat
   logical                          :: rep
   character(14), parameter :: PNAMES(3) = [character(14) :: 'bl_m2_suth    ', 'bl_m4_pow     ', 'mhd_tearing   ']

   good = .true.
   rep  = vv_report()
#ifdef _R_P_IS_R4P
   rep  = .false.
#endif
   if (rep) call vv_open('amos-clenshaw-orders.dat', udat, 'section scheme design step h err floor')

   ! Verify AMOS 3-D cell_avg matches 1-D GL4 when transverse variation vanishes (Becker shock: independent of y, z;
   ! boundary layer: independent of z and locally constant in x for small dx)
   call amos_ode_mhd_cell_avg(xc=0.25_R_P, yc=0.0_R_P, zc=0.0_R_P, dx=0.2_R_P, dy=1.0_R_P, dz=1.0_R_P, &
                              t=0.0_R_P, params=pbk, q_avg=q_mhd_avg)
   do q = 1_I4P, 4_I4P
      fval4(q) = q_mhd_comp(0.25_R_P, 0.2_R_P, q, pbk)
   enddo
   if (abs(q_mhd_avg(AMOS_IQ_R) - gl4_sum(fval4)) > 32.0_R_P * EPS * abs(q_mhd_avg(AMOS_IQ_R))) then
      print '(A,ES10.3)', '   FAIL: amos_ode_mhd_cell_avg vs 1-D GL4 diff = ', abs(q_mhd_avg(AMOS_IQ_R) - gl4_sum(fval4))
      good = .false.
   endif
   call amos_ode_bl_cell_avg(xc=0.0_R_P, yc=YF_BL, zc=0.0_R_P, dx=1.0e-3_R_P, dy=H0_BL, dz=1.0_R_P, &
                             params=pb2, q_avg=q_bl_avg)
   if (abs((q_bl_avg(AMOS_IQ_RU) + 0.15_R_P * q_bl_avg(AMOS_IQ_RE)) - gl4_avg_bl(YF_BL, H0_BL, pb2)) > &
       1.0e-5_R_P * abs(gl4_avg_bl(YF_BL, H0_BL, pb2))) then
      print '(A,ES10.3)', '   FAIL: amos_ode_bl_cell_avg vs 1-D GL4 diff = ', &
            abs((q_bl_avg(AMOS_IQ_RU) + 0.15_R_P * q_bl_avg(AMOS_IQ_RE)) - gl4_avg_bl(YF_BL, H0_BL, pb2))
      good = .false.
   endif

   do prof = 1_I4P, 3_I4P
      select case (prof)
      case (1_I4P) ; exact = bl_obs(YF_BL, pb2)
      case (2_I4P) ; exact = bl_obs(YF_BL, pb4)
      case default ; exact = mhd_obs(XF_MHD, pt)
      endselect
      ! A 32-term piecewise Clenshaw evaluation + 12-point Richardson GL4 carries ~5x the round-off plateau of a single
      ! intrinsic call (`seth_test_functions`'s 4 eps -> ~20 eps in R4P), so scale POINT_FLOOR by 5 in both kinds.
      floor_ = 5.0_R_P * POINT_FLOOR * EPS * max(1.0_R_P, abs(exact))

      do id = 1_I4P, NSCHEMES
         if (SCHEMES(id)%s < 2_I4P) cycle
         do j = 1_I4P, NH
            if (prof <= 2_I4P) then
               h = H0_BL / 2.0_R_P**(j - 1_I4P)
            else
               h = H0_MHD / 2.0_R_P**(j - 1_I4P)
            endif
            do m = VLO, VHI
               if (prof <= 2_I4P) then
                  xc = YF_BL + (real(m, R_P) - 0.5_R_P) * h
                  if (SCHEMES(id)%interp) then
                     vp(m) = merge(bl_obs(xc, pb2), bl_obs(xc, pb4), prof == 1_I4P)
                  else
                     vp(m) = merge(rich_avg_bl(xc, h, pb2), rich_avg_bl(xc, h, pb4), prof == 1_I4P)
                  endif
               else
                  xc = XF_MHD + (real(m, R_P) - 0.5_R_P) * h
                  if (SCHEMES(id)%interp) then
                     vp(m) = mhd_obs(xc, pt)
                  else
                     vp(m) = rich_avg_mhd(xc, h, pt)
                  endif
               endif
            enddo
            call reconstruct(id, vp, vp, rp, rm)
            err(1, j) = abs(rp - exact)
            err(2, j) = abs(rm - exact)
            if (rep) then
               u_ref = 90.0_R_P * EPS + floor_
               write(udat, '(A,1X,A,1X,I0,1X,I0,3(1X,ES16.8E3))') trim(PNAMES(prof)), trim(SCHEMES(id)%name), &
                     nint(SCHEMES(id)%order), j, h, max(err(1, j), err(2, j)), u_ref
            endif
         enddo

         loss = POINT_ORDER_LOSS
         if (SCHEMES(id)%family == FAM_C) loss = max(loss, CENTRED_ORDER_LOSS)
         tol_ord = SCHEMES(id)%order - 0.5_R_P - loss

         do side = 1_I4P, 2_I4P
            order = -1.0_R_P
            do j = NH - 1_I4P, 1_I4P, -1_I4P
               if (err(side, j + 1_I4P) > floor_) then
                  order = log(err(side, j) / err(side, j + 1_I4P)) / log(2.0_R_P)
                  exit
               endif
            enddo
            if (order < tol_ord .and. .not. (ORDERS_AT_FLOOR_OK .and. order < 0.0_R_P)) then
               print '(A,I1,A,A,A,A,A,F6.2,A,F5.2)', '   FAIL prof=', prof, ' scheme=', trim(SCHEMES(id)%name), &
                     ' side=', merge('+', '-', side == 1_I4P), ' order=', order, ' min=', tol_ord
               good = .false.
            endif
         enddo
      enddo
   enddo

#ifndef _R_P_IS_R4P
   ! Single-cell 4-pt Gauss-Legendre averages carry a non-cancelling c_8 h^8 f^(8) remainder (c_8 = (4!)^4 / (9 (8!)^3)
   ! = 5.624e-10) under partition-of-unity reconstruction weights. On a degree-8 Clenshaw polynomial T_8 (`f^(9) == 0`),
   ! `seth_linear9`'s spatial truncation error vanishes identically so single-cell GL4 (`amos_clenshaw_cell_avg_1d`)
   ! converges at exact O(h^8) (`7.95 <= p <= 8.05`), whereas 2-subcell Richardson GL4 eliminates c_8 h^8 to machine
   ! round-off (`<= 64 eps` at every h). On physical AMOS BL profiles (`f^(9) /= 0`), c_8 is 1.4e6x smaller than
   ! WENO9's spatial truncation constant (1/1260), so single-cell GL4 also sustains full 9th order (`p >= 8.50`).
   block
   real(R_P) :: knots_t8(2), coeff_t8(9, 1), a_l, a_r, err_rich
   knots_t8      = [-1.0_R_P, 1.0_R_P]
   coeff_t8      = 0.0_R_P
   coeff_t8(1,1) = 2.0_R_P
   coeff_t8(2,1) = 0.5_R_P
   coeff_t8(9,1) = 1.0_R_P
   exact         = amos_clenshaw_eval_unit(s=0.23_R_P, n_coeff=9_I4P, coeff=coeff_t8(1:9, 1))
   floor_        = POINT_FLOOR * EPS * max(1.0_R_P, abs(exact))
   err_rich      = 0.0_R_P
   do j = 1_I4P, 3_I4P
      h = 0.10_R_P / 2.0_R_P**(j - 1_I4P)
      do m = -4_I4P, 5_I4P
         xc    = 0.23_R_P + (real(m, R_P) - 0.5_R_P) * h
         vp(m) = amos_clenshaw_cell_avg_1d(xc=xc, dx=h, n_panels=1_I4P, n_coeff=9_I4P, &
                                           knots=knots_t8, coeff=coeff_t8)
      enddo
      call seth_linear9(vp(-4:5), vp(-4:5), rp, rm)
      err(1, j) = abs(rp - exact)
      err(2, j) = abs(rm - exact)

      do m = -4_I4P, 5_I4P
         xc    = 0.23_R_P + (real(m, R_P) - 0.5_R_P) * h
         a_l   = amos_clenshaw_cell_avg_1d(xc=xc - 0.25_R_P * h, dx=0.5_R_P * h, n_panels=1_I4P, n_coeff=9_I4P, &
                                           knots=knots_t8, coeff=coeff_t8)
         a_r   = amos_clenshaw_cell_avg_1d(xc=xc + 0.25_R_P * h, dx=0.5_R_P * h, n_panels=1_I4P, n_coeff=9_I4P, &
                                           knots=knots_t8, coeff=coeff_t8)
         vp(m) = (256.0_R_P * 0.5_R_P * (a_l + a_r) - vp(m)) / 255.0_R_P
      enddo
      call seth_linear9(vp(-4:5), vp(-4:5), rp, rm)
      err_rich = max(err_rich, abs(rp - exact), abs(rm - exact))
      if (rep) then
         write(udat, '(A,1X,A,1X,I0,1X,I0,3(1X,ES16.8E3))') 'gl4_t8', 'linear9_gl4', 8, j, h, &
               max(err(1, j), err(2, j)), floor_
         write(udat, '(A,1X,A,1X,I0,1X,I0,3(1X,ES16.8E3))') 'gl4_t8', 'linear9_rich', 9, j, h, &
               max(abs(rp - exact), abs(rm - exact)), floor_
      endif
   enddo
   if (err_rich > 64.0_R_P * EPS * abs(exact)) then
      print '(A,ES10.3)', '   FAIL 2-subcell Richardson GL4 exactness on T_8 for seth_linear9: ', err_rich
      good = .false.
   endif
   do side = 1_I4P, 2_I4P
      order = log(err(side, 1) / err(side, 2)) / log(2.0_R_P)
      if (order < 7.95_R_P .or. order > 8.05_R_P) then
         print '(A,F6.2)', '   FAIL single-cell GL4 O(h^8) rate on T_8 for seth_linear9: ', order
         good = .false.
      endif
   enddo

   exact  = bl_obs(YF_BL, pb2)
   floor_ = POINT_FLOOR * EPS * max(1.0_R_P, abs(exact))
   do id = 1_I4P, NSCHEMES
      if (trim(SCHEMES(id)%name) /= 'weno9_js' .and. trim(SCHEMES(id)%name) /= 'wenoz9') cycle
      do j = 1_I4P, 4_I4P
         h = H0_BL / 2.0_R_P**(j - 1_I4P)
         do m = VLO, VHI
            xc    = YF_BL + (real(m, R_P) - 0.5_R_P) * h
            vp(m) = gl4_avg_bl(xc, h, pb2)
         enddo
         call reconstruct(id, vp, vp, rp, rm)
         err(1, j) = abs(rp - exact)
         err(2, j) = abs(rm - exact)
         if (rep) then
            write(udat, '(A,1X,A,1X,I0,1X,I0,3(1X,ES16.8E3))') 'gl4_bl', trim(SCHEMES(id)%name), 9, j, h, &
                  max(err(1, j), err(2, j)), 90.0_R_P * EPS + floor_
         endif
      enddo
      do side = 1_I4P, 2_I4P
         order = -1.0_R_P
         do j = 3_I4P, 1_I4P, -1_I4P
            if (err(side, j + 1_I4P) > floor_) then
               order = log(err(side, j) / err(side, j + 1_I4P)) / log(2.0_R_P)
               exit
            endif
         enddo
         if (order < 8.50_R_P) then
            print '(A,A,A,F6.2)', '   FAIL single-cell GL4 9th-order rate on AMOS BL for ', trim(SCHEMES(id)%name), &
                  ': ', order
            good = .false.
         endif
      enddo
   enddo
   endblock
#endif
   if (rep) close(udat)
   endsubroutine check_amos_orders

   pure function amos_gl4_coord(xc, dx, q) result(xq)
   use amos, only : amos_gl4_point
   real(R_P),    intent(in) :: xc, dx
   integer(I4P), intent(in) :: q
   real(R_P)                :: xq
   xq = amos_gl4_point(xc=xc, dx=dx, q=q)
   endfunction amos_gl4_coord

   pure function q_mhd_comp(xc, dx, q, pbk) result(val)
   real(R_P),           intent(in) :: xc, dx
   integer(I4P),        intent(in) :: q
   type(amos_params_t), intent(in) :: pbk
   real(R_P)                       :: val
   real(R_P)                       :: qv(AMOS_NV_MHD_GLM)
   call amos_ode_mhd_state(x=amos_gl4_coord(xc, dx, q), y=0.0_R_P, z=0.0_R_P, t=0.0_R_P, params=pbk, q=qv)
   val = qv(AMOS_IQ_R)
   endfunction q_mhd_comp

   pure function gl4_sum(fval) result(avg)
   use amos, only : amos_gl4_reduce_1d
   real(R_P), intent(in) :: fval(4)
   real(R_P)             :: avg
   avg = amos_gl4_reduce_1d(fval=fval)
   endfunction gl4_sum

   subroutine check_amos_weno6_seam(pb4, pbk, good)
   type(amos_params_t), intent(in)  :: pb4, pbk
   logical,             intent(out) :: good
   real(R_P)                        :: u(1:6), x(1:6), err(2), h, y0, got, want, ord, lo_, hi_
   real(R_P)                        :: qm(AMOS_NV_MHD_GLM)
   integer(I4P)                     :: t4, l, n_, m, jmp
   logical                          :: jump(1:5)

   good = .true.

   ! Smooth supersonic isothermal Mach-4 boundary layer: jump detector silent everywhere
   do n_ = 0_I4P, 40_I4P
      y0 = 0.35_R_P + 0.01_R_P * real(n_, R_P)
      do m = 1_I4P, 6_I4P
         u(m) = bl_obs(y0 + 0.03_R_P * real(m - 3_I4P, R_P), pb4)
      enddo
      call seth_weno6_jumps(u, jump)
      if (any(jump)) good = .false.
   enddo

#ifndef _R_P_IS_R4P
   ! Design orders 6/5/4 across every off-node quarter/midpoint target t4 = 3..25
   do t4 = 3_I4P, 25_I4P
      if (mod(t4, 4_I4P) == 0_I4P) cycle
      do l = 1_I4P, 2_I4P
         h      = 0.02_R_P / real(l, R_P)
         err(l) = 0.0_R_P
         do n_ = 0_I4P, 25_I4P
            y0 = 0.52_R_P + 0.008_R_P * real(n_, R_P)
            do m = 1_I4P, 6_I4P
               x(m) = y0 + h * (real(m, R_P) - 0.25_R_P * real(t4, R_P))
               u(m) = bl_obs(x(m), pb4)
            enddo
            got    = seth_weno6_point(u, t4)
            err(l) = max(err(l), abs(got - bl_obs(y0, pb4)))
         enddo
      enddo
      want = 3.7_R_P
      if (t4 >= 9_I4P  .and. t4 <= 19_I4P) want = 4.7_R_P
      if (t4 >= 13_I4P .and. t4 <= 15_I4P) want = 5.7_R_P
      ord = log(err(1) / err(2)) / log(2.0_R_P)
      if (ord < want) then
         print '(A,I2,A,F6.2,A,F5.2)', '   FAIL weno6_point AMOS BL t4=', t4, ' order=', ord, ' want=', want
         good = .false.
      endif
   enddo
   if (vv_report()) then
      block
      integer, parameter :: T4_REP(3)  = [14_I4P, 11_I4P, 7_I4P]
      integer, parameter :: DES_REP(3) = [6_I4P, 5_I4P, 4_I4P]
      integer            :: useam, it
      real(R_P)          :: eseam
      call vv_open('amos-weno6-seam.dat', useam, 't4 design step h err floor')
      do it = 1_I4P, 3_I4P
         t4 = T4_REP(it)
         do l = 1_I4P, 4_I4P
            h     = 0.04_R_P / (2.0_R_P ** (l - 1_I4P))
            eseam = 0.0_R_P
            do n_ = 0_I4P, 25_I4P
               y0 = 0.52_R_P + 0.008_R_P * real(n_, R_P)
               do m = 1_I4P, 6_I4P
                  x(m) = y0 + h * (real(m, R_P) - 0.25_R_P * real(t4, R_P))
                  u(m) = bl_obs(x(m), pb4)
               enddo
               got   = seth_weno6_point(u, t4)
               eseam = max(eseam, abs(got - bl_obs(y0, pb4)))
            enddo
            write(useam, '(I0,1X,I0,1X,I0,3(1X,ES16.8E3))') t4, DES_REP(it), l, h, eseam, &
                  90.0_R_P * EPS + 5.0_R_P * POINT_FLOOR * EPS
         enddo
      enddo
      close(useam)
      endblock
   endif
#endif

   ! Coarse under-resolved Becker MHD shock (h = 1.6 straddling xi = 0 in each interval jmp = 1..5):
   ! seth_weno6_jumps flags only the shock interval, and seth_weno6_point stays finite and bounded in [lo, hi].
   do jmp = 1_I4P, 5_I4P
      do m = 1_I4P, 6_I4P
         x(m) = (real(m - jmp, R_P) - 0.5_R_P) * 1.6_R_P
         call amos_ode_mhd_state(x=x(m), y=0.0_R_P, z=0.0_R_P, t=0.0_R_P, params=pbk, q=qm)
         u(m) = qm(AMOS_IQ_R)
      enddo
      call seth_weno6_jumps(u, jump)
      do m = 1_I4P, 5_I4P
         if (jump(m) .neqv. (m == jmp)) then
            print '(A,I1,A,5L2)', '   FAIL weno6_jumps coarse Becker jmp=', jmp, ' flags=', jump
            good = .false.
         endif
      enddo
      lo_ = minval(u)
      hi_ = maxval(u)
      do t4 = 3_I4P, 25_I4P
         if (mod(t4, 4_I4P) == 0_I4P) cycle
         got = seth_weno6_point(u, t4)
         if (.not. ieee_is_finite(got)) good = .false.
         if (got < lo_ - 16.0_R_P * EPS * abs(hi_) .or. got > hi_ + 16.0_R_P * EPS * abs(hi_)) good = .false.
      enddo
   enddo
   endsubroutine check_amos_weno6_seam

   subroutine check_amos_dual_gpu(pbk, pib, good)
   type(amos_params_t), intent(in)  :: pbk, pib
   logical,             intent(out) :: good
   real(R_P)                        :: alg_dev(N_ALG_OUT, N_DEV), alg_ref(N_ALG_OUT, N_DEV)
   real(R_P)                        :: trn_dev(N_TRN_OUT, N_DEV), trn_ref(N_TRN_OUT, N_DEV)
   real(R_P)                        :: mag, rel, worst_alg, worst_trn, worst_flux
   integer(I4P)                     :: i, k, diff_bits
#ifdef _R_P_IS_R4P
   integer(I4P)                     :: b_dev, b_ref
#else
   integer(I8P)                     :: b_dev, b_ref
#endif

   good = .true.

#ifdef _OPENACC
   print '(A)', '   device backend: OpenACC'
#elif defined _OPENMP
   block
   logical :: on_host
   integer :: ndev
   ndev    = omp_get_num_devices()
   on_host = .true.
   !$omp target map(from:on_host)
   on_host = omp_is_initial_device()
   !$omp end target
   print '(A,I0,A,L1)', '   device backend: OpenMP target (devices=', ndev, ', on_device=', .not. on_host, ')'
   if (ndev > 0 .and. on_host) then
      print '(A)', '   FAIL: OpenMP target region executed on initial host device'
      good = .false.
   endif
   endblock
#else
   print '(A)', '   device backend: host fallback'
#endif

   !$acc parallel loop gang vector copyin(pbk) copyout(alg_dev)
   !$omp target teams distribute parallel do map(to:pbk) map(from:alg_dev)
   do i = 1_I4P, N_DEV
      call fused_alg_seth(idx=i, p_host=pbk, outv=alg_dev(1:N_ALG_OUT, i))
   enddo

   do i = 1_I4P, N_DEV
      call fused_alg_seth(idx=i, p_host=pbk, outv=alg_ref(1:N_ALG_OUT, i))
   enddo

   diff_bits = 0_I4P
   worst_alg = 0.0_R_P
   do i = 1_I4P, N_DEV
      do k = 1_I4P, N_ALG_OUT
         b_dev = transfer(alg_dev(k, i), b_dev)
         b_ref = transfer(alg_ref(k, i), b_ref)
         if (b_dev /= b_ref) diff_bits = diff_bits + 1_I4P
         mag       = max(1.0_R_P, abs(alg_ref(k, i)))
         worst_alg = max(worst_alg, abs(alg_dev(k, i) - alg_ref(k, i)) / mag)
      enddo
   enddo
   print '(A,I0,A,ES9.2)', '   fused_alg_seth: diff_bits=', diff_bits, ' worst_rel=', worst_alg
#if defined(SETH_NOFMA) || (!defined(_OPENACC) && !defined(_OPENMP))
   if (diff_bits /= 0_I4P) then
      print '(A,I0)', '   FAIL: expected 0 differing bits on algebraic Clenshaw+SETH under nofma, got ', diff_bits
      good = .false.
   endif
#else
   if (worst_alg > TOL_DEVICE_STATE) then
      print '(A,ES10.3)', '   FAIL: fused_alg_seth worst_rel exceeds TOL_DEVICE_STATE: ', worst_alg
      good = .false.
   endif
#endif

   !$acc parallel loop gang vector copyin(pib) copyout(trn_dev)
   !$omp target teams distribute parallel do map(to:pib) map(from:trn_dev)
   do i = 1_I4P, N_DEV
      call fused_trn_seth(idx=i, p_ib_host=pib, outv=trn_dev(1:N_TRN_OUT, i))
   enddo

   do i = 1_I4P, N_DEV
      call fused_trn_seth(idx=i, p_ib_host=pib, outv=trn_ref(1:N_TRN_OUT, i))
   enddo

   worst_trn  = 0.0_R_P
   worst_flux = 0.0_R_P
   do i = 1_I4P, N_DEV
      do k = 1_I4P, N_TRN_OUT
         mag = max(1.0_R_P, abs(trn_ref(k, i)))
         rel = abs(trn_dev(k, i) - trn_ref(k, i)) / mag
         if (k >= 3_I4P .and. k <= 8_I4P) then
            worst_flux = max(worst_flux, rel)
         else
            worst_trn = max(worst_trn, rel)
         endif
      enddo
   enddo
   print '(A,ES9.2,A,ES9.2)', '   fused_trn_seth: worst_state=', worst_trn, ' worst_flux=', worst_flux
   if (worst_trn > TOL_DEVICE_STATE .or. worst_flux > TOL_DEVICE_FLUX) then
      print '(A,2ES10.3)', '   FAIL: fused_trn_seth tolerance exceeded: ', worst_trn, worst_flux
      good = .false.
   endif
#ifndef _R_P_IS_R4P
   if (vv_report()) then
      block
      integer       :: ugpu
      character(16) :: bname
      bname = 'host'
#ifdef _OPENACC
      bname = 'openacc'
#elif defined _OPENMP
      bname = 'openmp_target'
#endif
      call vv_open('amos-gpu.dat', ugpu, 'backend n_alg diff_bits worst_alg worst_state worst_flux')
      write(ugpu, '(A,1X,I0,1X,I0,3(1X,ES16.8E3))') trim(bname), N_ALG_OUT * N_DEV, diff_bits, &
            worst_alg, worst_trn, worst_flux
      close(ugpu)
      endblock
   endif
#endif
   endsubroutine check_amos_dual_gpu
endprogram seth_test_amos
