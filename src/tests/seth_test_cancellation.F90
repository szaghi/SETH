!< SETH test: the WENO-JS smoothness indicators of v and of v + C, a cancellation test (issue #11).
program seth_test_cancellation
!< SETH test: the WENO-JS smoothness indicators of v and of v + C, a cancellation test (issue #11).
!<
!< A smoothness indicator does not see constants: IS(v + C) = IS(v) in exact arithmetic, and the states move by C. In
!< floating point the raw quadratic form sum_{a,b} WD(a,b) u_a u_b adds terms of size |C|^2 whose difference is the
!< result, so its round-off grows as |C|^2 eps sum|WD|; written as a sum of squares of combinations that annihilate
!< constants (the exact LDL^T of seth_weno_js_ldl_tables) the round-off grows as |C| |dv| eps, and every indicator is
!< >= 0 by construction.
!<
!< Data: NSTEN smooth stencils (sin(0.3 m + phase), unit variation) and NSTEN rough ones (uniform in [-1, 1) per cell),
!< each with the offsets of seth_test_parameters' CANCEL_OFFSETS. The offset is applied exactly: v' = (v + C) - C is
!< the reference stencil and w = v' + C is exact, so a difference between the two is the kernel's own round-off.
!< Measured, per width S = 2..5 and offset: the indicators' error max_k |IS_k(w) - IS_k(v')| / sum_k IS_k(v') (both
!< states), the negative indicators, and the states' error |(r(w) - C) - r(v')| in units of eps (1 + |C|).
!<
!< The indicators come from seth_test_js_is, the library's body compiled with SETH_IS: its states are checked bitwise
!< against the library kernels', so they are the kernels.
!<
!< LDL_FORM selects what is asserted: .false. (the raw form, before #11 1.3) asserts the control, that the test sees the
!< defect (an indicator error above CANCEL_CTL_MIN at the offset CANCEL_OFFSETS(CANCEL_CTL)); .true. (the kernels since
!< #11 1.3) asserts the sums of squares' bounds: the indicator error at most CANCEL_TOL_IS eps (1 + |C|) (linear in C,
!< where the raw form's grew as C^2), the states' at most CANCEL_TOL_STATE, and no negative indicator.
use penf, only : I4P, R_P
use seth
use seth_test_js_is,      only : weno1_js_is, weno3_js_is, weno5_js_is, weno7_js_is, weno9_js_is
use seth_test_parameters, only : CANCEL_OFFSETS, CANCEL_CTL, CANCEL_CTL_MIN, CANCEL_TOL_IS, CANCEL_TOL_STATE
use seth_test_rng,        only : seed_rng
implicit none
logical,      parameter :: LDL_FORM = .true.  !< The indicators' form whose bounds are asserted (see above).
integer(I4P), parameter :: NSTEN = 2000_I4P   !< Stencils per kind (smooth, rough).
integer(I4P), parameter :: NOFF = size(CANCEL_OFFSETS, kind=I4P)
real(R_P)               :: err_is(2:5,NOFF), err_st(1:5,NOFF), ctl
integer(I4P)            :: nneg(2:5,NOFF), s, j
logical                 :: passed

call seed_rng(20261130_I4P)
passed = .true.
err_is = 0._R_P ; err_st = 0._R_P ; nneg = 0
do s=1, 5
   call width(s)
enddo
print '(A)', 'seth_test_cancellation: max_k |IS_k(v+C) - IS_k(v)| / sum_k IS_k(v), negative indicators, '// &
             'state error / eps(1+C)'
do j=1, NOFF
   print '(A,ES9.1)', '  C = ', CANCEL_OFFSETS(j)
   do s=2, 5
      print '(A,I1,A,ES10.2,A,I6,A,ES10.2)', '    WENO-', 2*s-1, '  IS error', err_is(s,j), '  negative', nneg(s,j), &
            '  state error', err_st(s,j)
   enddo
   print '(A,ES10.2)', '    WENO-1  state error', err_st(1,j)
enddo
ctl = maxval(err_is(:,CANCEL_CTL))
if (LDL_FORM) then
   do j=1, NOFF
      if (.not.(maxval(err_is(:,j)) <= CANCEL_TOL_IS*epsilon(1._R_P)*(1._R_P + abs(CANCEL_OFFSETS(j))))) &
         call fail('an indicator moved by more than CANCEL_TOL_IS eps (1 + |C|) of the indicators')
      if (.not.(maxval(err_st(:,j)) <= CANCEL_TOL_STATE)) call fail('a state moved by more than CANCEL_TOL_STATE eps (1 + |C|)')
   enddo
   if (sum(nneg) > 0) call fail('a negative indicator')
   print '(A,ES10.2,A,F6.1,A,F6.1)', 'sums of squares: IS error / (eps (1 + |C|)) at most ', &
         maxval([(maxval(err_is(:,j))/(epsilon(1._R_P)*(1._R_P + abs(CANCEL_OFFSETS(j)))), j=1, NOFF)]), &
         ', bound ', CANCEL_TOL_IS, '; state error at most', maxval(err_st)
else
   print '(A,ES10.2,A,ES9.1,A,ES9.1)', 'control (raw form): IS error', ctl, ' at C = ', CANCEL_OFFSETS(CANCEL_CTL), &
         ', must exceed ', CANCEL_CTL_MIN
   if (.not.(ctl > CANCEL_CTL_MIN)) call fail('the control does not see the raw form''s cancellation')
endif
if (.not.passed) error stop 'seth_test_cancellation: failed'
print '(A)', 'seth_test_cancellation: ok'

contains
   subroutine width(s)
   !< Every stencil and offset of the width s: the errors into err_is, err_st, nneg.
   integer(I4P), intent(in) :: s
   real(R_P)                :: v(1-s:s), vr(1-s:s), w(1-s:s), x(1-s:s), ph
   real(R_P)                :: is0p(0:s-1), is0m(0:s-1), iswp(0:s-1), iswm(0:s-1)
   real(R_P)                :: r0p, r0m, rwp, rwm, lp, lm
   integer(I4P)             :: n, kind_, m, jj
   do kind_=1, 2
      do n=1, NSTEN
         if (kind_ == 1) then
            call random_number(ph)
            do m=1-s, s ; v(m) = sin(0.3_R_P*m + 6.283_R_P*ph) ; enddo
         else
            call random_number(x)
            v = 2._R_P*x - 1._R_P
         endif
         do jj=1, NOFF
            vr = (v + CANCEL_OFFSETS(jj)) - CANCEL_OFFSETS(jj) ! exact offset: w - C = vr, w = vr + C
            w = vr + CANCEL_OFFSETS(jj)
            call kernel(s, vr, r0p, r0m, is0p, is0m, lp, lm)
            call kernel(s, w, rwp, rwm, iswp, iswm, lp, lm)
            err_st(s,jj) = max(err_st(s,jj), abs((rwp - CANCEL_OFFSETS(jj)) - r0p)/scale_st(jj), &
                               abs((rwm - CANCEL_OFFSETS(jj)) - r0m)/scale_st(jj))
            if (s >= 2) then
               err_is(s,jj) = max(err_is(s,jj), maxval(abs(iswp - is0p))/max(sum(is0p), tiny(1._R_P)), &
                                  maxval(abs(iswm - is0m))/max(sum(is0m), tiny(1._R_P)))
               nneg(s,jj) = nneg(s,jj) + count(iswp < 0._R_P) + count(iswm < 0._R_P) + count(is0p < 0._R_P) + &
                            count(is0m < 0._R_P)
            endif
         enddo
      enddo
   enddo
   endsubroutine width

   pure function scale_st(jj) result(sc)
   !< eps (1 + |C|): the unit of the states' error.
   integer(I4P), intent(in) :: jj
   real(R_P)                :: sc
   sc = epsilon(1._R_P)*(1._R_P + abs(CANCEL_OFFSETS(jj)))
   endfunction scale_st

   subroutine kernel(s, v, rp, rm, isp, ism, lp, lm)
   !< The twin of width s on v (vp = vm = v), checked bitwise against the library kernel (lp, lm its states).
   integer(I4P), intent(in)  :: s
   real(R_P),    intent(in)  :: v(1-s:s)
   real(R_P),    intent(out) :: rp, rm, isp(0:s-1), ism(0:s-1), lp, lm
   select case(s)
   case(1)
      call weno1_js_is(v, v, SETH_WENO_JS_EPS, 1._R_P, rp, rm, isp, ism)
      call seth_weno1_js(v, v, SETH_WENO_JS_EPS, 1._R_P, lp, lm)
   case(2)
      call weno3_js_is(v, v, SETH_WENO_JS_EPS, 1._R_P, rp, rm, isp, ism)
      call seth_weno3_js(v, v, SETH_WENO_JS_EPS, 1._R_P, lp, lm)
   case(3)
      call weno5_js_is(v, v, SETH_WENO_JS_EPS, 1._R_P, rp, rm, isp, ism)
      call seth_weno5_js(v, v, SETH_WENO_JS_EPS, 1._R_P, lp, lm)
   case(4)
      call weno7_js_is(v, v, SETH_WENO_JS_EPS, 1._R_P, rp, rm, isp, ism)
      call seth_weno7_js(v, v, SETH_WENO_JS_EPS, 1._R_P, lp, lm)
   case(5)
      call weno9_js_is(v, v, SETH_WENO_JS_EPS, 1._R_P, rp, rm, isp, ism)
      call seth_weno9_js(v, v, SETH_WENO_JS_EPS, 1._R_P, lp, lm)
   endselect
   if (.not.(rp == lp .and. rm == lm)) call fail('the twin''s states are not the library kernel''s')
   endsubroutine kernel

   subroutine fail(msg)
   !< Record a failure.
   character(*), intent(in) :: msg
   if (passed) print '(A)', 'FAIL: '//msg
   passed = .false.
   endsubroutine fail
endprogram seth_test_cancellation
