!< SETH test: regression against stored golden values of every kernel on deterministic stencils.
program seth_test_golden
!< SETH test: regression against stored golden values of every kernel on deterministic stencils.
!<
!< The verification tests assert orders, properties and bounds: a change of a few ulp, or a 30% change of an error
!< that stays inside a bound, passes them. This test pins the values themselves. Every scheme of the registry (WENO-Z
!< also with p = 2) is evaluated on NST deterministic stencils (smooth polynomials, jumps at every cell boundary,
!< data scaled by powers of 2, rough data from an integer LCG): exact arithmetic only (no libm, no random-number
!< generator), so the inputs are bit-identical on every compiler and any difference is the kernels'. The two states
!< (and the weights ratios of WENO-JS) are compared with the golden file:
!<
!<   seth_test_golden                    compare with the golden file of the build's kind, GOLDEN_FILE of
!<                                       seth_test_parameters (run from the repository root)
!<   seth_test_golden write <file>       write a new golden file (refuses to overwrite an existing one)
!<
!< A state passes when it differs from the golden one by at most 1e-13 of the stencil's magnitude: other compilers
!< and flags contract multiply-adds differently from the build that wrote the file (its compiler and options are in
!< the file's header). A weights ratio passes within TOL_GOLDEN_WR (2.4e-9 in R8P): it reads the weights themselves, which move by about
!< wexp dIS/(eps + IS) when the indicators round differently (dIS: the round-off of IS, large against a small IS with
!< the Balsara-Shu coefficients of WENO-7/9), while the states, a combination of nearly equal candidates on smooth
!< data, barely move (measured: gfortran -O3 2.6e-13, nvfortran -fast 3.5e-10). The numbers of bitwise-equal values
!< and the worst differences are printed. A golden file is never edited: a deliberate change of results gets a new
!< file and this test's default path. v2 (2026-11-15) adds the WENO-Z and TENO interpolations; its lines for the schemes
!< of v1 are identical to v1's, character for character (checked when v2 was written, same build), and v1 is kept.
!< v3 (2026-11-15) adds TENO5-opt, v4 TENO5-AZ, v5 TENO8, v6 TENO5-A and TENO8-A; each keeps the lines of the previous
!< file identical (same build), and the previous files are kept. v7 (2026-11-16) adds the centred WENO (WENO4/6/8-C),
!< written by the optimised gfortran build: v6's 2368 lines are its first lines, character for character.
!< R4P: seth_golden_r4_v2 adds them the same way (r4_v1's 2368 lines its first lines, the build of r4_v1's options).
!< v8 (2026-11-17) adds the composite non-polynomial kernels TENO5-DR and TENO5-THINC (issue #6), written by the
!< optimised gfortran build: v7's 2563 lines are its first lines, character for character; seth_golden_r4_v3 the same
!< way after r4_v2's 2563 lines (gfortran -O3, R4P).
!< v9 (2026-11-17) adds the schemes the sweeps leave out, NSCHEMES+1..NALL of the registry (TENO5-ST, the
!< Gaussian-RBF TENO5, TENO5-ST-DR and the RBF+DR scheme of Liang & Fu 2024), evaluated with rbf_dx = GOLDEN_DX below
!< (the RBF kernels' s depends on the grid's dx; their results are not scale invariant, so the scaled stencils pin
!< them too): v8's 2691 lines are its first lines, character for character; seth_golden_r4_v4 the same way after
!< r4_v3's lines (same builds as v8 and r4_v3).
!< v10 (2026-11-29) adds the mirror-symmetric `_sym` WENO-JS kernels of issue #8 (registry names weno<w>_js_sym and
!< weno<w>_js_int_sym), written by the optimised gfortran build: v9's 2944 lines are its first lines, character for
!< character; seth_golden_r4_v5 the same way after r4_v4's 2944 lines (gfortran -O3, R4P).
!< v12 (2026-11-30) is the fold of issue #8 2.4: the mirror order is the default of every WENO-JS kernel, so the
!< `_sym` lines go (the names are aliases of the plain kernels) and the WENO-JS lines, and the centred WENO's whose
!< upwind part is WENO-JS, move by round-off against v11; every other line is v11's, character for character.
!< seth_golden_r4_v7 the same way against r4_v6 (gfortran -O3, R4P).
use, intrinsic :: iso_fortran_env, only : compiler_version, compiler_options
use seth
use seth_test_parameters, only : GOLDEN_FILE, GOLDEN_SCALE_EXP0, GOLDEN_SCALE_DEXP, TOL_GOLDEN, TOL_GOLDEN_WR
use seth_test_schemes
implicit none
character(*), parameter :: GOLDEN = GOLDEN_FILE
integer(I4P), parameter :: NST = 64_I4P
real(R_P),    parameter :: GOLDEN_DX = 0.01_R_P !< The dx of the RBF kernels in the golden files from v9 (r4_v4) on.
real(R_P),    parameter :: TOL = TOL_GOLDEN, TOL_WR = TOL_GOLDEN_WR
real(R_P)               :: vp(VLO:VHI,NST), vm(VLO:VHI,NST), r(4), g(4), mag, d, worst, worst_wr
integer(I4P)            :: id, p, k, u, n_values, n_bitwise, n_fail, ios, kk
character(16)           :: name, gname
character(256)          :: arg, path, line
logical                 :: write_mode, exists

call stencils(vp, vm)
rbf_dx = GOLDEN_DX
write_mode = .false.
if (command_argument_count() >= 1) then
   call get_command_argument(1, arg)
   write_mode = trim(arg) == 'write'
endif
if (write_mode) then
   call get_command_argument(2, path)
   inquire(file=trim(path), exist=exists)
   if (exists) error stop 'seth_test_golden: refusing to overwrite an existing golden file'
   open(newunit=u, file=trim(path), status='new', action='write')
   write(u, '(A)') '# SETH golden values: scheme p stencil rp rm wrp wrm (wr = -1: no weights ratio)'
   write(u, '(A)') '# compiler: '//compiler_version()
   write(u, '(A)') '# options: '//compiler_options()
   do id=1, NALL
      do p=1, merge(2, 1, SCHEMES(id)%family == FAM_Z)
         do k=1, NST
            call evaluate(id, p, k, r)
            write(u, '(A16,1X,I1,1X,I3,4(1X,ES25.17E3))') SCHEMES(id)%name, p, k, r
         enddo
      enddo
   enddo
   close(u)
   print '(A)', 'golden values written to '//trim(path)
   stop
endif
open(newunit=u, file=GOLDEN, status='old', action='read', iostat=ios)
if (ios /= 0) error stop 'seth_test_golden: cannot open '//GOLDEN//' (run from the repository root)'
n_values = 0 ; n_bitwise = 0 ; n_fail = 0 ; worst = 0._R_P ; worst_wr = 0._R_P
do
   read(u, '(A)', iostat=ios) line
   if (ios /= 0) exit
   if (line(1:1) == '#') cycle
   read(line, *) gname, p, k, g
   id = scheme_index(gname)
   if (id < 1) then ; print '(A)', 'unknown scheme in the golden file: '//trim(gname) ; n_fail = n_fail + 1 ; cycle ; endif
   call evaluate(id, p, k, r)
   mag = max(maxval(abs(vp(:,k))), maxval(abs(vm(:,k))), tiny(1._R_P))
   do kk=1, 4
      n_values = n_values + 1
      if (r(kk) == g(kk)) then
         n_bitwise = n_bitwise + 1
      else
         if (kk <= 2) then
            d = abs(r(kk) - g(kk))/mag ; worst = max(worst, d)
         else
            d = abs(r(kk) - g(kk)) ; worst_wr = max(worst_wr, d)
         endif
         if (.not.(d <= merge(TOL, TOL_WR, kk <= 2))) then
            n_fail = n_fail + 1
            if (n_fail <= 10) print '(A16,I2,I4,I2,2ES25.16)', gname, p, k, kk, r(kk), g(kk)
         endif
      endif
   enddo
enddo
close(u)
print '(A,I0,A,I0,A,ES9.2,A,ES9.2)', 'values: ', n_values, ', bitwise equal: ', n_bitwise, &
      ', worst state difference (scaled): ', worst, ', worst weights-ratio difference: ', worst_wr
if (n_values /= expected_values()) then
   print '(A,I0)', 'the golden file does not cover every scheme and stencil; expected values: ', expected_values()
   n_fail = n_fail + 1
endif
if (n_fail > 0) error stop 'golden regression failed'
print '(A)', 'seth_test_golden: ok'

contains
   subroutine evaluate(id, p, k, r)
   !< rp, rm, wrp, wrm of scheme id (WENO-Z: exponent p) on stencil k.
   integer(I4P), intent(in)  :: id, p, k
   real(R_P),    intent(out) :: r(4)
   if (SCHEMES(id)%family == FAM_Z) then
      call reconstruct(id, vp(:,k), vm(:,k), r(1), r(2), r(3), r(4), par=real(p, R_P))
   else
      call reconstruct(id, vp(:,k), vm(:,k), r(1), r(2), r(3), r(4))
   endif
   endsubroutine evaluate

   pure function scheme_index(n) result(id)
   character(*), intent(in) :: n
   integer(I4P)             :: id
   do id=1, NALL
      if (trim(SCHEMES(id)%name) == trim(n)) return
   enddo
   id = -1
   endfunction scheme_index

   pure function expected_values() result(n)
   integer(I4P) :: n, id
   n = 0
   do id=1, NALL
      n = n + 4*NST*merge(2, 1, SCHEMES(id)%family == FAM_Z)
   enddo
   endfunction expected_values

   subroutine stencils(vp, vm)
   !< NST deterministic stencil pairs, exact in binary: 16 smooth cubics with dyadic coefficients, 20 jumps (each cell
   !< boundary of WLO:WHI, two shapes; WLO: constants), 12 scaled (a cubic with a jump times powers of 2 spanning the kind's range:
   !< 2^-498 .. 2^96, about 1e-150 .. 1e29, in R8P; seth_test_parameters' GOLDEN_SCALE_*),
   !< 16 rough (an integer LCG).
   real(R_P), intent(out) :: vp(VLO:VHI,NST), vm(VLO:VHI,NST)
   integer(I4P)           :: k, m, j
   integer(I8P)           :: state
   real(R_P)              :: sc
   k = 0
   do j=1, 16 ! smooth: cubics with dyadic coefficients (exact)
      k = k + 1
      do m=VLO, VHI
         vp(m,k) = 1._R_P + (j/8._R_P)*m - (j/64._R_P)*m*m + (1._R_P/512._R_P)*m**3
         vm(m,k) = -0.5_R_P + (j/16._R_P)*m + (j/128._R_P)*m*m - (j/1024._R_P)*m**3
      enddo
   enddo
   do j=WLO, WHI ! jumps between cells j-1 and j, both orientations (j = WLO: the constant stencils)
      k = k + 1
      do m=VLO, VHI
         vp(m,k) = merge(1._R_P, 0._R_P, m >= j)
         vm(m,k) = merge(0._R_P, 2._R_P, m >= j)
      enddo
      k = k + 1
      do m=VLO, VHI
         vp(m,k) = merge(-3._R_P, 0.5_R_P, m >= j)
         vm(m,k) = merge(1._R_P, 1.25_R_P, m >= j)
      enddo
   enddo
   do j=1, 12 ! scaled: a cubic with a jump, times 2^(GOLDEN_SCALE_EXP0 + (j-1) GOLDEN_SCALE_DEXP) (exact)
      k = k + 1
      sc = 2._R_P**(GOLDEN_SCALE_EXP0 + (j-1)*GOLDEN_SCALE_DEXP)
      do m=VLO, VHI
         vp(m,k) = sc*(0.25_R_P*m - 0.03125_R_P*m*m + merge(1._R_P, 0._R_P, m >= 1))
         vm(m,k) = sc*(1._R_P - 0.125_R_P*m + 0.0078125_R_P*m**3 - merge(0.5_R_P, 0._R_P, m >= 0))
      enddo
   enddo
   state = 20261115_I8P
   do j=1, 16 ! rough: a 31-bit LCG (Park-Miller), the same numbers on every compiler
      k = k + 1
      do m=WLO, WHI
         state = mod(16807_I8P*state, 2147483647_I8P) ; vp(m,k) = real(state, R_P)/2147483647._R_P - 0.5_R_P
         state = mod(16807_I8P*state, 2147483647_I8P) ; vm(m,k) = real(state, R_P)/2147483647._R_P - 0.3_R_P
      enddo
      call extend(vp(:,k)) ; call extend(vm(:,k))
   enddo
   if (k /= NST) error stop 'stencils: count mismatch'
   endsubroutine stencils
endprogram seth_test_golden
