!< SETH test: a stencil and its mirror image give the same states and weights ratios, bit for bit (issue #8).
program seth_test_mirror
!< SETH test: a stencil and its mirror image give the same states and weights ratios, bit for bit (issue #8).
!<
!< The image of a face with the left- and right-biased values vp, vm is the face with vp' = mirror(vm) and
!< vm' = mirror(vp), mirror(v)(m) = v(1-m): what a mirror-symmetric problem holds at the image of a face. Its left state
!< must be the right state of the original, and its right state the original's left one; the same for the weights
!< ratios. A client that switches on the ratio (ADAM's flux-correction sensor, min_k w_k/d_k >= tau) then decides
!< alike at a face and at its image. Smooth data on a ramp, 1 + 0.01 m + amp (x - 0.5) with x uniform in [0, 1), at four
!< amplitudes (seth_test_parameters' MIRROR_AMPS: 1, 1e-3, 1e-6, 1e-9 in R8P; 1, 1e-2, 1e-4, 1e-6 in R4P), NPER stencils
!< each: 10^6 stencils per kernel.
!<
!< Kernels: `checked` must give no mismatch (the `_sym` WENO-JS kernels of issue #8, and the WENO-Z and TENO controls,
!< whose body packs the right state mirrored since they were written); `reported` print their counts and do not fail
!< (the default WENO-JS kernels, which keep ADAM's evaluation order, D1 = A of issue #8: measured up to 75 % of the
!< ratios differing at WENO-3, about 100 % at WENO-5/7/9).
use seth
use seth_test_parameters, only : MIRROR_AMPS
use seth_test_rng,     only : seed_rng
use seth_test_schemes, only : SCHEMES, NALL, VLO, VHI, reconstruct
implicit none
integer(I4P), parameter :: NPER = 250000_I4P !< Stencils per amplitude.
integer(I4P), parameter :: NAMP = 4_I4P      !< Amplitudes.
real(R_P),    parameter :: AMPS(NAMP) = MIRROR_AMPS
integer(I4P), parameter :: NREP = 10_I4P     !< Reported kernels.
integer(I4P), parameter :: NCHK = 14_I4P     !< Checked kernels.
character(16), parameter :: REPORTED(NREP) = [character(16) :: &
   'weno1_js', 'weno3_js', 'weno5_js', 'weno7_js', 'weno9_js', &
   'weno1_js_interp', 'weno3_js_interp', 'weno5_js_interp', 'weno7_js_interp', 'weno9_js_interp']
character(20), parameter :: CHECKED(NCHK) = [character(20) :: 'wenoz5', 'wenoz5_interp', 'teno5', 'teno5_interp', &
   'weno1_js_sym', 'weno3_js_sym', 'weno5_js_sym', 'weno7_js_sym', 'weno9_js_sym', &
   'weno1_js_int_sym', 'weno3_js_int_sym', 'weno5_js_int_sym', 'weno7_js_int_sym', 'weno9_js_int_sym']
real(R_P), allocatable  :: vp(:,:), vm(:,:)
integer(I4P)            :: k, nfail

call seed_rng(20261129_I4P)
allocate(vp(VLO:VHI,NPER*NAMP), vm(VLO:VHI,NPER*NAMP))
call stencils(vp, vm)
print '(A)', 'kernel                amplitude  ratio differs  max rel. (ratio)  state differs  max rel. (state)'
nfail = 0
do k=1, NREP
   call mirror_check(REPORTED(k), .false.)
enddo
do k=1, NCHK
   call mirror_check(CHECKED(k), .true.)
enddo
if (nfail > 0) error stop 'seth_test_mirror: a checked kernel is not mirror-symmetric'
print '(A)', 'seth_test_mirror: ok'

contains
   subroutine mirror_check(name, checked)
   !< Count the stencils whose image gives different states or ratios, per amplitude; fail a checked kernel on any.
   character(*), intent(in) :: name    !< Scheme name in the registry.
   logical,      intent(in) :: checked !< Fail on a mismatch.
   real(R_P)                :: ip(VLO:VHI), im(VLO:VHI), rp, rm, wrp, wrm, rpi, rmi, wrpi, wrmi, dr, ds
   integer(I4P)             :: id, a, n, i, m, nr, ns

   id = scheme_id(name)
   do a=1, NAMP
      nr = 0 ; ns = 0 ; dr = 0._R_P ; ds = 0._R_P
      do n=1, NPER
         i = (a - 1)*NPER + n
         do m=VLO, VHI
            ip(m) = vm(1-m,i)
            im(m) = vp(1-m,i)
         enddo
         call reconstruct(id, vp(:,i), vm(:,i), rp, rm, wrp, wrm)
         call reconstruct(id, ip, im, rpi, rmi, wrpi, wrmi)
         if (wrp /= wrmi .or. wrm /= wrpi) nr = nr + 1
         if (rp /= rmi .or. rm /= rpi) ns = ns + 1
         dr = max(dr, reldiff(wrp, wrmi), reldiff(wrm, wrpi))
         ds = max(ds, reldiff(rp, rmi), reldiff(rm, rpi))
      enddo
      print '(A20,A,ES9.1,F13.4,A,ES16.2,F13.4,A,ES16.2,A)', name, '  ', AMPS(a), 100._R_P*nr/NPER, ' %', dr, &
            100._R_P*ns/NPER, ' %', ds, merge(' (checked) ', ' (reported)', checked)
      if (checked .and. (nr > 0 .or. ns > 0)) nfail = nfail + 1
   enddo
   endsubroutine mirror_check

   pure function reldiff(x, y) result(d)
   !< |x - y| relative to the larger magnitude (0 when both are 0).
   real(R_P), intent(in) :: x, y
   real(R_P)             :: d
   d = abs(x - y)/max(abs(x), abs(y), tiny(1._R_P))
   endfunction reldiff

   function scheme_id(name) result(id)
   !< Index of a scheme in the registry; stops if absent.
   character(*), intent(in) :: name
   integer(I4P)             :: id
   do id=1, NALL
      if (trim(SCHEMES(id)%name) == trim(name)) return
   enddo
   error stop 'seth_test_mirror: scheme not in the registry'
   endfunction scheme_id

   subroutine stencils(vp, vm)
   !< Ramps with uniform noise, vp and vm drawn independently, NPER per amplitude.
   real(R_P), intent(out) :: vp(VLO:,:), vm(VLO:,:)
   real(R_P)              :: x(VLO:VHI), y(VLO:VHI)
   integer(I4P)           :: a, n, i, m
   do a=1, NAMP
      do n=1, NPER
         i = (a - 1)*NPER + n
         call random_number(x) ; call random_number(y)
         do m=VLO, VHI
            vp(m,i) = 1._R_P + 0.01_R_P*m + AMPS(a)*(x(m) - 0.5_R_P)
            vm(m,i) = 1._R_P + 0.01_R_P*m + AMPS(a)*(y(m) - 0.5_R_P)
         enddo
      enddo
   enddo
   endsubroutine stencils
endprogram seth_test_mirror
