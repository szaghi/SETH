!< SETH verification: the exact solution of the Riemann problem of the 1-D Euler equations (ideal gas), from RUTH.
module seth_vv_riemann
!< SETH verification: the exact solution of the Riemann problem of the 1-D Euler equations (ideal gas), from RUTH.
!<
!< RUTH's exact solver (issue #12, step 1.3): Toro, Riemann Solvers and Numerical Methods for Fluid Dynamics, 3rd ed.
!< (2009), chapter 4: the star pressure from the pressure functions by Newton's method (ruth_euler_exact_star, to
!< RUTH_EXACT_TOLERANCE, 1e-12 relative in double precision: Newton converges quadratically, so the last iterate is at
!< round-off), the star velocity, and the sampling of the self-similar solution at xi = (x - x0)/t
!< (ruth_euler_exact_sample, vacuum included).
use penf, only : I4P, R_P
use ruth, only : ruth_euler_exact_sample, ruth_euler_exact_star
implicit none
private
public :: exact_state

contains
   pure function exact_state(wl, wr, g, xi) result(w)
   !< The primitive state (rho, u, p) at xi = (x - x0)/t of the Riemann problem of the primitive states wl, wr.
   real(R_P), intent(in) :: wl(3), wr(3), g, xi
   real(R_P)             :: w(3), ps, us
   integer(I4P)          :: iterations, side
   call ruth_euler_exact_star(g, wl(1), wl(2), wl(3), wr(1), wr(2), wr(3), ps, us, iterations)
   call ruth_euler_exact_sample(g, wl(1), wl(2), wl(3), wr(1), wr(2), wr(3), ps, us, xi, w(1), w(2), w(3), side)
   endfunction exact_state
endmodule seth_vv_riemann
