!< Tutorial 1: one face by hand. The two states of WENO5-JS at one face, on smooth data and across a jump.
program t01_face
!run t01_face t01_face
!data stencil.txt
!data states.txt
use seth
implicit none
real(R_P), parameter :: PI = acos(-1._R_P)
real(R_P), parameter :: H = 0.02_R_P            ! cell width
real(R_P), parameter :: XF = 0.1_R_P            ! the face
real(R_P)            :: u(-2:3), s(-2:3), rp, rm, lp, lm, wrp, wrm
integer              :: m, fu

!region smooth
! cell averages of sin(2 pi x) on the six cells around the face: cell m is [XF + (m-1) H, XF + m H]
do m=-2, 3
   u(m) = (cos(2*PI*(XF + (m - 1)*H)) - cos(2*PI*(XF + m*H)))/(2*PI*H)
enddo
s = u                                           ! kept for the mirror, below
call seth_weno5_js_wr(u, u, SETH_WENO_JS_EPS, 1._R_P, rp, rm, wrp, wrm)
call seth_linear5(u, u, lp, lm)
!endregion smooth
print '(A)', 'smooth data, sin(2 pi x)'
print '(A,F10.6)', '  exact value at the face  ', sin(2*PI*XF)
print '(A,2F10.6)', '  WENO5-JS   rp, rm        ', rp, rm
print '(A,2F10.6)', '  linear5    rp, rm        ', lp, lm
print '(A,2F10.6)', '  weights ratios wrp, wrm  ', wrp, wrm

!region jump
! a step between cells 1 and 2: the left state's stencil (cells -2..2) crosses it, the right state's (-1..3) too
u(-2:1) = 1._R_P
u(2:3)  = 0._R_P
call seth_weno5_js_wr(u, u, SETH_WENO_JS_EPS, 1._R_P, rp, rm, wrp, wrm)
call seth_linear5(u, u, lp, lm)
!endregion jump
print '(A)', 'a step between cells 1 and 2'
print '(A,2F10.6)', '  WENO5-JS   rp, rm        ', rp, rm
print '(A,2F10.6)', '  linear5    rp, rm        ', lp, lm
print '(A,2F10.6)', '  weights ratios wrp, wrm  ', wrp, wrm

!region mirror
! vm(m) = vp(1-m): the right state from the mirrored data is the left state from the data
call seth_weno5_js(s, s(3:-2:-1), SETH_WENO_JS_EPS, 1._R_P, rp, rm)
!endregion mirror
print '(A)', 'the smooth data and its mirror'
print '(A,2F10.6)', '  rp, rm                   ', rp, rm
print '(A,L2)', '  equal to round-off       ', abs(rp - rm) <= 4*epsilon(1._R_P)

! the data of the chapter's figure: the six cells around the face (s the smooth data, u the step) and their states
open(newunit=fu, file='stencil.txt', action='write', status='replace')
write(fu, '(A,F7.4,A,F7.4)') '# the face at x =', XF, ', cell width', H
write(fu, '(A)') '#   m  x_centre    smooth      step'
do m=-2, 3
   write(fu, '(I5,3F10.5)') m, XF + (m - 0.5_R_P)*H, rounded([s(m), u(m)])
enddo
close(fu)
open(newunit=fu, file='states.txt', action='write', status='replace')
write(fu, '(A,F8.5)') '# the exact value at the face of sin(2 pi x):', sin(2*PI*XF)
write(fu, '(A)') '#   data  weno5_rp  weno5_rm linear_rp linear_rm       wrp       wrm'
call seth_weno5_js_wr(s, s, SETH_WENO_JS_EPS, 1._R_P, rp, rm, wrp, wrm)
call seth_linear5(s, s, lp, lm)
write(fu, '(A8,6F10.5)') 'smooth', rounded([rp, rm, lp, lm, wrp, wrm])
call seth_weno5_js_wr(u, u, SETH_WENO_JS_EPS, 1._R_P, rp, rm, wrp, wrm)
call seth_linear5(u, u, lp, lm)
write(fu, '(A8,6F10.5)') 'step', rounded([rp, rm, lp, lm, wrp, wrm])
close(fu)

contains
   elemental real(R_P) function rounded(v)
   !< v to 5 decimals for the data files, a negative zero written as 0 (the digits must not depend on the machine).
   real(R_P), intent(in) :: v
   rounded = anint(v*1e5_R_P)/1e5_R_P + 0._R_P
   endfunction rounded
endprogram t01_face
