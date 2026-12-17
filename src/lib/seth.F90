!< SETH, Smoothness-weighted ENO, TENO and Hybrids: the library's entry point.
module seth
!< SETH, Smoothness-weighted ENO, TENO and Hybrids: the library's entry point.
!<
!< `use seth` gives the working kinds (R_P, the kernels' kind, chosen at build time: seth_kind_parameters) and every
!< scheme family. Each kernel reconstructs (or interpolates) the two states at one face from two stencils, its
!< coefficients compile-time constants; see seth_weno_js. One kernel interpolates instead a line of six point values
!< at an off-node point: seth_weno6_point (seth_point_weno6).
use penf, only : I4P, I8P, R4P, R8P, R_P
use seth_kind_parameters
use seth_descaling
use seth_weno_js
use seth_weno_js_tables
! Deprecated aliases, kept for one release (issue #8 2.4, D1 = B): the `_sym` names (the mirror-symmetric twins until
! 2.4) name the plain procedures, whose order is now the mirror one; ADAM's `[weno] mirror` calls them.
! No wrappers: an alias is the procedure itself, `acc routine seq` and `omp declare target` included. The plain
! names are listed too, since a name renamed in any USE of a module is otherwise not accessible by its own name.
use seth_descaling, only : seth_weno_descaling, seth_weno_descaling_ai, &
                           seth_weno_descaling_sym => seth_weno_descaling, &
                           seth_weno_descaling_ai_sym => seth_weno_descaling_ai
use seth_weno_js, only : seth_weno1_js, seth_weno1_js_wr, seth_weno1_js_interp, seth_weno1_js_interp_wr, &
                         seth_weno3_js, seth_weno3_js_wr, seth_weno3_js_interp, seth_weno3_js_interp_wr, &
                         seth_weno5_js, seth_weno5_js_wr, seth_weno5_js_interp, seth_weno5_js_interp_wr, &
                         seth_weno7_js, seth_weno7_js_wr, seth_weno7_js_interp, seth_weno7_js_interp_wr, &
                         seth_weno9_js, seth_weno9_js_wr, seth_weno9_js_interp, seth_weno9_js_interp_wr, &
                         seth_weno1_js_sym => seth_weno1_js, seth_weno1_js_wr_sym => seth_weno1_js_wr, &
                         seth_weno1_js_interp_sym => seth_weno1_js_interp, &
                         seth_weno1_js_interp_wr_sym => seth_weno1_js_interp_wr, &
                         seth_weno3_js_sym => seth_weno3_js, seth_weno3_js_wr_sym => seth_weno3_js_wr, &
                         seth_weno3_js_interp_sym => seth_weno3_js_interp, &
                         seth_weno3_js_interp_wr_sym => seth_weno3_js_interp_wr, &
                         seth_weno5_js_sym => seth_weno5_js, seth_weno5_js_wr_sym => seth_weno5_js_wr, &
                         seth_weno5_js_interp_sym => seth_weno5_js_interp, &
                         seth_weno5_js_interp_wr_sym => seth_weno5_js_interp_wr, &
                         seth_weno7_js_sym => seth_weno7_js, seth_weno7_js_wr_sym => seth_weno7_js_wr, &
                         seth_weno7_js_interp_sym => seth_weno7_js_interp, &
                         seth_weno7_js_interp_wr_sym => seth_weno7_js_interp_wr, &
                         seth_weno9_js_sym => seth_weno9_js, seth_weno9_js_wr_sym => seth_weno9_js_wr, &
                         seth_weno9_js_interp_sym => seth_weno9_js_interp, &
                         seth_weno9_js_interp_wr_sym => seth_weno9_js_interp_wr
use seth_wenoz
use seth_weno_c
use seth_teno
use seth_nonpoly
use seth_positivity
use seth_mp
use seth_linear
use seth_sensors
use seth_kep
use seth_shock_sensors
use seth_point_weno6
implicit none
private
public :: I4P, I8P, R4P, R8P, R_P
public :: seth_weno_descaling, seth_weno_descaling_ai
public :: seth_weno_descaling_sym, seth_weno_descaling_ai_sym ! deprecated aliases (issue #8)
public :: SETH_WENO_JS_EPS
public :: seth_weno1_js, seth_weno1_js_wr, seth_weno1_js_interp, seth_weno1_js_interp_wr
public :: seth_weno3_js, seth_weno3_js_wr, seth_weno3_js_interp, seth_weno3_js_interp_wr
public :: seth_weno5_js, seth_weno5_js_wr, seth_weno5_js_interp, seth_weno5_js_interp_wr
public :: seth_weno7_js, seth_weno7_js_wr, seth_weno7_js_interp, seth_weno7_js_interp_wr
public :: seth_weno9_js, seth_weno9_js_wr, seth_weno9_js_interp, seth_weno9_js_interp_wr
! deprecated aliases of the plain kernels, kept for one release (issue #8 2.4)
public :: seth_weno1_js_sym, seth_weno1_js_wr_sym, seth_weno1_js_interp_sym, seth_weno1_js_interp_wr_sym
public :: seth_weno3_js_sym, seth_weno3_js_wr_sym, seth_weno3_js_interp_sym, seth_weno3_js_interp_wr_sym
public :: seth_weno5_js_sym, seth_weno5_js_wr_sym, seth_weno5_js_interp_sym, seth_weno5_js_interp_wr_sym
public :: seth_weno7_js_sym, seth_weno7_js_wr_sym, seth_weno7_js_interp_sym, seth_weno7_js_interp_wr_sym
public :: seth_weno9_js_sym, seth_weno9_js_wr_sym, seth_weno9_js_interp_sym, seth_weno9_js_interp_wr_sym
public :: seth_wenoz3, seth_wenoz5, seth_wenoz7, seth_wenoz9
public :: seth_wenoz3_interp, seth_wenoz5_interp, seth_wenoz7_interp, seth_wenoz9_interp
public :: seth_weno4_c, seth_weno6_c, seth_weno8_c
public :: seth_teno5, seth_teno5_opt, seth_teno5_az, seth_teno6, seth_teno6_opt, seth_teno6_neno6, seth_teno8
public :: seth_teno5_a, seth_teno8_a
public :: seth_teno5_interp, seth_teno6_interp
public :: seth_teno5_mask, seth_teno5_zeta, seth_dr_detect, seth_thinc_detect
public :: seth_thinc_override, seth_dr_override, seth_teno5_dr, seth_teno5_thinc
public :: seth_teno5_st, seth_teno5_rbf, seth_teno5_rbf_dr, SETH_RBF_CR, SETH_RBF_ALPHA1, SETH_RBF_ALPHA2
public :: seth_teno5_face_masks, seth_teno5_dr_stored, seth_teno5_thinc_stored, seth_teno5_rbf_dr_stored
public :: SETH_DR_T1, SETH_DR_T2, SETH_THINC_BETA, SETH_NONPOLY_GUARD
public :: SETH_TENO_EPS, SETH_TENO5_CT, SETH_TENO5_OPT_CT, SETH_TENO5_AZ_CT, SETH_TENO6_CT, SETH_TENO6_OPT_CT
public :: SETH_TENO6_NENO6_CT, SETH_TENO8_CT
public :: SETH_TENO5_A_CR, SETH_TENO5_A_XI, SETH_TENO5_A_A1, SETH_TENO5_A_A2
public :: SETH_TENO8_A_CR, SETH_TENO8_A_XI, SETH_TENO8_A_A1, SETH_TENO8_A_A2
public :: SETH_MP_ALPHA, seth_mp_bound
public :: SETH_SENSOR_TENO_CT, SETH_SENSOR_TENO_EPS_1D, SETH_SENSOR_TENO_EPS_MD
public :: SETH_SENSOR_REN_PSIC, SETH_SENSOR_LCR_PSIC, SETH_SENSOR_TAU_ETA
public :: seth_sensor_teno, seth_sensor_teno_eps, seth_sensor_teno_5, seth_sensor_ren, seth_sensor_lcr, seth_sensor_tau
public :: seth_keep_pe2, seth_keep_pe4, seth_keep_pe6, seth_keep_pe8, seth_keep_pe8_opt
public :: seth_ducros, seth_ducros_compression
public :: seth_linear3, seth_linear5, seth_linear7, seth_linear9, seth_linear6, seth_linear8
public :: seth_linear3_interp, seth_linear5_interp, seth_linear7_interp, seth_linear9_interp, seth_linear6_interp
public :: SETH_POSITIVITY_EPS, SETH_POSITIVITY_NV_MAX, seth_positivity_euler, seth_euler_admissible
public :: SETH_WENO6_EPS, SETH_WENO6_JUMP_RATIO, seth_weno6_point, seth_weno6_jumps
public :: WENO1_JS_D_SCALE, WENO3_JS_D_SCALE, WENO5_JS_D_SCALE, WENO7_JS_D_SCALE, WENO9_JS_D_SCALE
endmodule seth
