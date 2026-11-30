!< SETH tests: twins of seth_weno<N>_js that also return the smoothness indicators of their two states (issue #11).
module seth_test_js_is
!< SETH tests: twins of seth_weno<N>_js that also return the smoothness indicators of their two states (issue #11).
!<
!< The library's body (seth_weno_js_body.INC) compiled with SETH_IS: the kernel's code, plus the outputs isp(k), ism(k).
!< seth_test_cancellation checks that their states are the library kernels' bitwise (so they are the kernels) and
!< measures the indicators of v and v + C.
use penf, only : I4P, R_P
use seth_weno_js_tables
use seth_weno_js_ldl_tables
implicit none
private
public :: weno1_js_is, weno3_js_is, weno5_js_is, weno7_js_is, weno9_js_is

contains
   pure subroutine weno1_js_is(vp, vm, eps, rmu, rp, rm, isp, ism)
   !< seth_weno1_js with the smoothness indicators of its two states.
   integer(I4P), parameter :: S = 1_I4P
   integer(I4P), parameter :: WEXP = 1_I4P
   real(R_P),    parameter :: WA(1:2,0:S-1) = WENO1_JS_A
   real(R_P),    parameter :: WP(1:2,0:S-1,0:S-1) = WENO1_JS_P
   real(R_P),    parameter :: WL(0:S-1,0:S-1,0:S-1) = WENO1_JS_L
   real(R_P),    parameter :: WDQ(0:S-1,0:S-1) = WENO1_JS_DQ
#define SETH_JS_ROWS_EQUAL
#define SETH_IS
#include "../lib/seth_weno_js_body.INC"
#undef SETH_IS
#undef SETH_JS_ROWS_EQUAL
   endsubroutine weno1_js_is

   pure subroutine weno3_js_is(vp, vm, eps, rmu, rp, rm, isp, ism)
   !< seth_weno3_js with the smoothness indicators of its two states.
   integer(I4P), parameter :: S = 2_I4P
   integer(I4P), parameter :: WEXP = 2_I4P
   real(R_P),    parameter :: WA(1:2,0:S-1) = WENO3_JS_A
   real(R_P),    parameter :: WP(1:2,0:S-1,0:S-1) = WENO3_JS_P
   real(R_P),    parameter :: WL(0:S-1,0:S-1,0:S-1) = WENO3_JS_L
   real(R_P),    parameter :: WDQ(0:S-1,0:S-1) = WENO3_JS_DQ
#define SETH_IS
#include "../lib/seth_weno_js_body.INC"
#undef SETH_IS
   endsubroutine weno3_js_is

   pure subroutine weno5_js_is(vp, vm, eps, rmu, rp, rm, isp, ism)
   !< seth_weno5_js with the smoothness indicators of its two states.
   integer(I4P), parameter :: S = 3_I4P
   integer(I4P), parameter :: WEXP = 3_I4P
   real(R_P),    parameter :: WA(1:2,0:S-1) = WENO5_JS_A
   real(R_P),    parameter :: WP(1:2,0:S-1,0:S-1) = WENO5_JS_P
   real(R_P),    parameter :: WL(0:S-1,0:S-1,0:S-1) = WENO5_JS_L
   real(R_P),    parameter :: WDQ(0:S-1,0:S-1) = WENO5_JS_DQ
#define SETH_IS
#include "../lib/seth_weno_js_body.INC"
#undef SETH_IS
   endsubroutine weno5_js_is

   pure subroutine weno7_js_is(vp, vm, eps, rmu, rp, rm, isp, ism)
   !< seth_weno7_js with the smoothness indicators of its two states.
   integer(I4P), parameter :: S = 4_I4P
   integer(I4P), parameter :: WEXP = 4_I4P
   real(R_P),    parameter :: WA(1:2,0:S-1) = WENO7_JS_A
   real(R_P),    parameter :: WP(1:2,0:S-1,0:S-1) = WENO7_JS_P
   real(R_P),    parameter :: WL(0:S-1,0:S-1,0:S-1) = WENO7_JS_L
   real(R_P),    parameter :: WDQ(0:S-1,0:S-1) = WENO7_JS_DQ
#define SETH_IS
#include "../lib/seth_weno_js_body.INC"
#undef SETH_IS
   endsubroutine weno7_js_is

   pure subroutine weno9_js_is(vp, vm, eps, rmu, rp, rm, isp, ism)
   !< seth_weno9_js with the smoothness indicators of its two states.
   integer(I4P), parameter :: S = 5_I4P
   integer(I4P), parameter :: WEXP = 4_I4P
   real(R_P),    parameter :: WA(1:2,0:S-1) = WENO9_JS_A
   real(R_P),    parameter :: WP(1:2,0:S-1,0:S-1) = WENO9_JS_P
   real(R_P),    parameter :: WL(0:S-1,0:S-1,0:S-1) = WENO9_JS_L
   real(R_P),    parameter :: WDQ(0:S-1,0:S-1) = WENO9_JS_DQ
#define SETH_IS
#include "../lib/seth_weno_js_body.INC"
#undef SETH_IS
   endsubroutine weno9_js_is
endmodule seth_test_js_is
