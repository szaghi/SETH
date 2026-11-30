!< Tutorial 3: a conservation law. Linear advection by finite volumes: flux splitting, face fluxes, SSP-RK3.
program t03_advection
!run t03_advection t03_advection
!data period.txt
!data frames.txt
use seth
implicit none
integer,   parameter :: N = 200, NG = 3         ! cells, ghost cells
real(R_P), parameter :: A = 1._R_P              ! advection speed: u_t + (A u)_x = 0
real(R_P), parameter :: CFL = 0.4_R_P
integer,   parameter :: WENO5 = 1, TENO5 = 2, LINEAR5 = 3
integer,   parameter :: NF = 20, STEPS = 25      ! the animation's frames: one every 25 steps of 0.002, 1/20 period
character(8)         :: label(3) = [character(8) :: 'WENO5-JS', 'TENO5', 'linear5']
real(R_P)            :: u0(N), u(N), h, uend(N,3)
integer              :: s, i, fu

h = 1._R_P/N
do i=1, N                                       ! a square wave and a smooth bump, sampled at the cell centres
   u0(i) = profile((i - 0.5_R_P)*h)
enddo
print '(A)', 'one period of linear advection, 200 cells, CFL 0.4'
print '(A)', 'scheme      L1 error  undershoot  overshoot'
do s=1, 3
   u = u0
   call advect(s, u)
   print '(A8,3ES11.2)', label(s), sum(abs(u - u0))*h, max(-minval(u), 0._R_P), max(maxval(u) - 1, 0._R_P)
   uend(:,s) = u
enddo

! the data of the chapter's figure and animation: the profiles after one period, and the frames of the period
open(newunit=fu, file='period.txt', action='write', status='replace')
write(fu, '(A)') '#        x     exact  weno5_js     teno5   linear5'
write(fu, '(F10.5,4F10.5)') ((i - 0.5_R_P)*h, rounded([u0(i), uend(i,:)]), i=1, N)
close(fu)
call write_frames

contains
   pure function profile(x) result(v)
   real(R_P), intent(in) :: x
   real(R_P)             :: v
   v = merge(1._R_P, 0._R_P, x > 0.2_R_P .and. x < 0.4_R_P) + exp(-300*(x - 0.7_R_P)**2)
   endfunction profile

   !region residual
   subroutine residual(s, u, res)
   !< res = -(F_{i+1/2} - F_{i-1/2})/h, the face fluxes from the scheme s.
   integer,   intent(in)  :: s
   real(R_P), intent(in)  :: u(N)
   real(R_P), intent(out) :: res(N)
   real(R_P)              :: ug(1-NG:N+NG), fp(1-NG:N+NG), fm(1-NG:N+NG), f(0:N), rp, rm
   integer                :: i
   ug(1:N) = u ; ug(1-NG:0) = u(N+1-NG:N) ; ug(N+1:N+NG) = u(1:NG)   ! periodic ghost cells
   fp = 0.5_R_P*(A*ug + abs(A)*ug)              ! Lax-Friedrichs splitting, f = f+ + f-
   fm = 0.5_R_P*(A*ug - abs(A)*ug)
   do i=0, N                                    ! the face i+1/2: f+ reconstructed from the left, f- from the right
      select case(s)
      case(WENO5)
         call seth_weno5_js(fp(i-2:i+3), fm(i-2:i+3), SETH_WENO_JS_EPS, 1._R_P, rp, rm)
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

   !region rk3
   subroutine advect(s, u)
   !< One period, by the three-stage SSP Runge-Kutta scheme of Shu and Osher.
   integer,   intent(in)    :: s
   real(R_P), intent(inout) :: u(N)
   real(R_P)                :: u1(N), u2(N), res(N), t, dt
   t = 0
   do while (t < 1._R_P)
      dt = min(CFL*h/abs(A), 1._R_P - t)
      call residual(s, u, res)  ; u1 = u + dt*res
      call residual(s, u1, res) ; u2 = 0.75_R_P*u + 0.25_R_P*(u1 + dt*res)
      call residual(s, u2, res) ; u  = u/3 + 2._R_P/3*(u2 + dt*res)
      t = t + dt
   enddo
   endsubroutine advect
   !endregion rk3

   subroutine write_frames
   !< frames.txt: advect's steps for each scheme, the state every STEPS steps. One row per cell: x, then the NF + 1
   !< frames of WENO5-JS, of TENO5 and of linear5.
   real(R_P) :: uf(N,0:NF,3), tf(0:NF), u(N), u1(N), u2(N), res(N), t, dt
   integer   :: s, k, i, fu
   do s=1, 3
      u = u0 ; uf(:,0,s) = u0 ; tf(0) = 0
      t = 0 ; k = 0
      do while (t < 1._R_P)                      ! advect's loop, its last step frame NF
         dt = min(CFL*h/abs(A), 1._R_P - t)
         call residual(s, u, res)  ; u1 = u + dt*res
         call residual(s, u1, res) ; u2 = 0.75_R_P*u + 0.25_R_P*(u1 + dt*res)
         call residual(s, u2, res) ; u  = u/3 + 2._R_P/3*(u2 + dt*res)
         t = t + dt ; k = k + 1
         if (mod(k, STEPS) == 0) then
            uf(:,k/STEPS,s) = u ; tf(k/STEPS) = t
         endif
      enddo
   enddo
   open(newunit=fu, file='frames.txt', action='write', status='replace')
   write(fu, '(A,*(F6.3))') '# frame times:', tf
   write(fu, '(A,I0,A)') '# x, then the ', NF + 1, ' frames of weno5_js, of teno5 and of linear5'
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
endprogram t03_advection
