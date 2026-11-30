!< Tutorial 6: a nonlinear flux. Burgers' equation, a sine steepening into a shock.
program t06_burgers
!run t06_burgers t06_burgers
!data solution.txt
!data frames.txt
use seth
use selah, only : stepper, box, box_interior, SCHEME_SSP_33, FORM_SHU_OSHER_2R   ! the time integrator: SELAH's
implicit none
real(R_P), parameter :: PI = acos(-1._R_P)
integer,   parameter :: N = 100, NG = 4          ! WENO-Z7 reads cells -3..4: four ghost cells
integer,   parameter :: WENO5 = 1, WENOZ7 = 2, TENO5 = 3, LINEAR5 = 4
character(8)         :: label(4) = [character(8) :: 'WENO5-JS', 'WENO-Z7', 'TENO5', 'linear5']
real(R_P)            :: u(N), h, tv0, uend(N,4)
integer              :: s, i, fu

h = 1._R_P/N
print '(A)', 'u_t + (u^2/2)_x = 0, u0 = 0.5 + sin(2 pi x), 100 cells, t = 0.5 (shock from t = 1/(2 pi))'
print '(A)', 'scheme     extrema  total variation  mass conserved'
do s=1, 4
   do i=1, N                                    ! the cell averages of 0.5 + sin(2 pi x)
      u(i) = 0.5_R_P + (cos(2*PI*(i - 1)*h) - cos(2*PI*i*h))/(2*PI*h)
   enddo
   tv0 = sum(abs(u - cshift(u, 1)))
   call evolve(s, u, 0.5_R_P)
   print '(A8,I10,F17.4,L16)', label(s), extrema(u), sum(abs(u - cshift(u, 1))), abs(sum(u)*h - 0.5_R_P) < 1.e-13_R_P
   uend(:,s) = u
enddo
print '(A8,I10,F17.4)', 'initial', 2, tv0

! the data of the chapter's figure and animation: the solutions at t = 0.5, and the frames of the run
open(newunit=fu, file='solution.txt', action='write', status='replace')
write(fu, '(A)') '#        x  weno5_js   wenoz7     teno5   linear5'
write(fu, '(5F10.5)') ((i - 0.5_R_P)*h, rounded(uend(i,:)), i=1, N)
close(fu)
call write_frames

contains
   !region residual
   subroutine residual(s, u, res)
   !< res = -(F_{i+1/2} - F_{i-1/2})/h for f(u) = u^2/2, Lax-Friedrichs splitting with alpha = 1.1 max|u|.
   integer,   intent(in)  :: s
   real(R_P), intent(in)  :: u(N)
   real(R_P), intent(out) :: res(N)
   real(R_P)              :: ug(1-NG:N+NG), fp(1-NG:N+NG), fm(1-NG:N+NG), f(0:N), alpha, rp, rm
   integer                :: i
   ug(1:N) = u ; ug(1-NG:0) = u(N+1-NG:N) ; ug(N+1:N+NG) = u(1:NG)
   alpha = 1.1_R_P*maxval(abs(u))               ! f'(u) = u; a margin above max|f'| (see the text)
   fp = 0.5_R_P*(0.5_R_P*ug**2 + alpha*ug)
   fm = 0.5_R_P*(0.5_R_P*ug**2 - alpha*ug)
   do i=0, N
      select case(s)
      case(WENO5)
         call seth_weno5_js(fp(i-2:i+3), fm(i-2:i+3), SETH_WENO_JS_EPS, 1._R_P, rp, rm)
      case(WENOZ7)
         call seth_wenoz7(fp(i-3:i+4), fm(i-3:i+4), SETH_TENO_EPS, 1, rp, rm)
      case(TENO5)
         call seth_teno5(fp(i-2:i+3), fm(i-2:i+3), SETH_TENO_EPS, SETH_TENO5_CT, rp, rm)
      case default
         call seth_linear5(fp(i-2:i+3), fm(i-2:i+3), rp, rm)
      endselect
      f(i) = rp + rm
   enddo
   res = -(f(1:N) - f(0:N-1))/h
   endsubroutine residual
   !endregion residual

   pure integer function extrema(u)
   !< The local extrema of the periodic field u: the exact solution has one maximum and one minimum.
   real(R_P), intent(in) :: u(N)
   real(R_P)             :: d(N)
   d = cshift(u, 1) - u                         ! d(i) = u(i+1) - u(i)
   extrema = count(d*cshift(d, -1) < 0)
   endfunction extrema

   subroutine evolve(s, u, tend)
   !< SSP-RK3 to tend, CFL 0.4 on max|u|.
   integer,   intent(in)    :: s
   real(R_P), intent(inout) :: u(N)
   real(R_P), intent(in)    :: tend
   real(R_P)                :: t, dt
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), pointer       :: r(:)
   integer                  :: k
   bx = box_interior(lb=[1], ub=[N], ngc=0, components=.false.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[1], ub=[N], components=.false.)
   t = 0
   do while (t < tend)
      dt = min(0.4_R_P*h/maxval(abs(u)), tend - t)
      call st%begin_step(bx, u)
      do k=1, st%stages()                          ! SELAH's SSP(3,3): the stage state is u itself
         call st%begin_stage(k, bx, dt, u)
         call st%rhs_register_view(r)
         call residual(s, u, r)
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
      t = t + dt
   enddo
   call st%destroy
   endsubroutine evolve

   subroutine write_frames
   !< frames.txt: each scheme from t = 0 to 0.5 by 20 calls of evolve, 0.025 each (the last step of each call shortened
   !< to the frame's time). One row per cell: x, then the 21 frames of WENO5-JS, of WENO-Z7, of TENO5 and of linear5.
   integer, parameter :: NF = 20
   real(R_P)          :: uf(N,0:NF,4), u(N)
   integer            :: s, i, k, fu
   do s=1, 4
      do i=1, N
         u(i) = 0.5_R_P + (cos(2*PI*(i - 1)*h) - cos(2*PI*i*h))/(2*PI*h)
      enddo
      uf(:,0,s) = u
      do k=1, NF
         call evolve(s, u, 0.5_R_P/NF) ; uf(:,k,s) = u
      enddo
   enddo
   open(newunit=fu, file='frames.txt', action='write', status='replace')
   write(fu, '(A,*(F6.3))') '# frame times:', [(0.5_R_P*k/NF, k=0, NF)]
   write(fu, '(A,I0,A)') '# x, then the ', NF + 1, ' frames of weno5_js, of wenoz7, of teno5 and of linear5'
   do i=1, N
      write(fu, '(F8.5,*(1X,F8.5))') (i - 0.5_R_P)*h, rounded(uf(i,:,:))
   enddo
   close(fu)
   endsubroutine write_frames

   elemental real(R_P) function rounded(v)
   !< v to 5 decimals for the data files, a negative zero written as 0 (the digits must not depend on the machine).
   real(R_P), intent(in) :: v
   rounded = anint(v*1e5_R_P)/1e5_R_P + 0._R_P
   endfunction rounded
endprogram t06_burgers
