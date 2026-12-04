!< SETH verification: the tests' bridge to RUTH, the family's Riemann solvers and Euler system layer (issue #12).
module seth_vv_ruth
!< SETH verification: the tests' bridge to RUTH, the family's Riemann solvers and Euler system layer (issue #12).
!<
!< SETH's tests hold an Euler state as nv = 3, 4 or 5 components: the density, nv - 2 momenta and the total energy last
!< (the layout of seth_positivity_euler, of the 1-D harness, nv = 3, and of the 2-D one, nv = 4). RUTH's kernels take
!< (rho, rho u, rho v, rho w, E). Each routine here copies the states into RUTH's five slots (component v < nv to slot
!< v, the energy to slot 5, the missing momenta zero), calls RUTH with nv = 5 in direction d = 1, and copies back the
!< components of the result (decision D1 A of issue #12). With the missing velocities exactly zero, the entries RUTH
!< computes for them never reach the copied components: the restricted eigenvector matrices are RUTH's 1-D and 2-D
!< eigensystems, exact inverses of each other as the full ones are.
!<
!< Always RUTH's run-time routines with nv = 5, never its `_nv5` instances: the two are bitwise the same, and the
!< Davis-speed HLLC core the harness uses exists in `ruth` only in run-time form (issue #12, D1 and D2).
use penf, only : I4P, R_P
use ruth, only : ruth_euler_conservative_to_auxiliary, ruth_euler_eigenvalues, ruth_euler_eigenvectors, &
                 ruth_euler_hllc_speeds, ruth_euler_llf_speeds, ruth_euler_roe_average, ruth_euler_speeds_davis, &
                 RUTH_IA_A, RUTH_IA_U
implicit none
private
public :: ruth_hllc_davis, ruth_llf, ruth_roe_eigen

integer(I4P), parameter :: NV5 = 5_I4P   !< RUTH's Euler width.
integer(I4P), parameter :: NA5 = 8_I4P   !< Its auxiliary width.
real(R_P),    parameter :: R_GAS = 1._R_P !< RUTH's gas constant: it sets the temperature only, which no caller reads.

contains
   pure function slot(nv, v) result(s)
   !< RUTH's slot of component v of an nv-component state (the energy last).
   integer(I4P), intent(in) :: nv, v
   integer(I4P)             :: s
   s = v
   if (v == nv) s = NV5
   endfunction slot

   pure subroutine widen(nv, gamma, q, q5, qa)
   !< The 5-slot state of q and its auxiliary variables.
   integer(I4P), intent(in)  :: nv
   real(R_P),    intent(in)  :: gamma, q(nv)
   real(R_P),    intent(out) :: q5(NV5), qa(NA5)
   integer(I4P)              :: v
   q5 = 0._R_P
   do v=1, nv
      q5(slot(nv, v)) = q(v)
   enddo
   call ruth_euler_conservative_to_auxiliary(NV5, gamma, R_GAS, q5, qa)
   endsubroutine widen

   pure subroutine ruth_hllc_davis(nv, gamma, ql, qr, f)
   !< HLLC (Toro, Spruce & Speares 1994; Batten's contact speed) with Davis's outer speeds, min(u_L - c_L, u_R - c_R)
   !< and max(u_L + c_L, u_R + c_R): RUTH's core ruth_euler_hllc_speeds with ruth_euler_speeds_davis (issue #12, D2 A).
   integer(I4P), intent(in)  :: nv
   real(R_P),    intent(in)  :: gamma, ql(nv), qr(nv)
   real(R_P),    intent(out) :: f(nv)
   real(R_P)                 :: q5l(NV5), q5r(NV5), qal(NA5), qar(NA5), f5(NV5), sl, sr, sm
   integer(I4P)              :: v
   call widen(nv, gamma, ql, q5l, qal) ; call widen(nv, gamma, qr, q5r, qar)
   call ruth_euler_speeds_davis(qal(RUTH_IA_U), qal(RUTH_IA_A), qar(RUTH_IA_U), qar(RUTH_IA_A), sl, sr)
   call ruth_euler_hllc_speeds(NV5, 1_I4P, q5l, qal, q5r, qar, sl, sr, f5, sm)
   do v=1, nv
      f(v) = f5(slot(nv, v))
   enddo
   endsubroutine ruth_hllc_davis

   pure subroutine ruth_llf(nv, gamma, ql, qr, s, f)
   !< The (local) Lax-Friedrichs flux with the caller's speed s, (f_L + f_R)/2 - s (q_R - q_L)/2: RUTH's core
   !< ruth_euler_llf_speeds.
   integer(I4P), intent(in)  :: nv
   real(R_P),    intent(in)  :: gamma, ql(nv), qr(nv), s
   real(R_P),    intent(out) :: f(nv)
   real(R_P)                 :: q5l(NV5), q5r(NV5), qal(NA5), qar(NA5), f5(NV5)
   integer(I4P)              :: v
   call widen(nv, gamma, ql, q5l, qal) ; call widen(nv, gamma, qr, q5r, qar)
   call ruth_euler_llf_speeds(NV5, 1_I4P, q5l, qal, q5r, qar, s, f5)
   do v=1, nv
      f(v) = f5(slot(nv, v))
   enddo
   endsubroutine ruth_llf

   pure subroutine ruth_roe_eigen(nv, gamma, ql, qr, l, r, lam)
   !< The left (rows of l) and right (columns of r) eigenvectors of the x flux Jacobian at the Roe average of ql and qr,
   !< and its eigenvalues: RUTH's ruth_euler_roe_average, ruth_euler_eigenvectors and ruth_euler_eigenvalues (D3 A).
   !< The waves kept are those of the kept components: u - c, u, [the shear wave of v,] u + c.
   integer(I4P), intent(in)  :: nv
   real(R_P),    intent(in)  :: gamma, ql(nv), qr(nv)
   real(R_P),    intent(out) :: l(nv,nv), r(nv,nv), lam(nv)
   real(R_P)                 :: q5l(NV5), q5r(NV5), qal(NA5), qar(NA5), roe(NA5), el(NV5,NV5), er(NV5,NV5), lam5(NV5)
   integer(I4P)              :: j, k
   call widen(nv, gamma, ql, q5l, qal) ; call widen(nv, gamma, qr, q5r, qar)
   call ruth_euler_roe_average(NV5, gamma, qal, qar, roe)
   call ruth_euler_eigenvalues(NV5, 1_I4P, roe, lam5)
   call ruth_euler_eigenvectors(NV5, gamma, 1_I4P, roe, el, er)
   do k=1, nv
      do j=1, nv
         l(j,k) = el(slot(nv, j), slot(nv, k))
         r(j,k) = er(slot(nv, j), slot(nv, k))
      enddo
      lam(k) = lam5(slot(nv, k))
   enddo
   endsubroutine ruth_roe_eigen
endmodule seth_vv_ruth
