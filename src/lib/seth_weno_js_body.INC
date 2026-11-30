   ! Body of a WENO-JS kernel of SETH, included by every routine of seth_weno_js after it declares the named constants
   ! of its scheme: S (candidates, of width S), WA(1:2,0:S-1), WP(1:2,0:S-1,0:S-1), WL(0:S-1,0:S-1,0:S-1),
   ! WDQ(0:S-1,0:S-1) (the smoothness indicators as sums of squares, seth_weno_js_ldl_tables), WEXP.
   ! With SETH_WR defined, the routine also returns the weights ratio of each state.
   !
   ! Stencil convention: cells by their offset from the face i+1/2 (cell 0 left of it, cell 1 right of it); vp holds
   ! the values reconstructed with a left bias, vm those reconstructed with a right bias, both unshifted. Internally the
   ! two are packed as two rows: row 2 = vp, row 1 = vm mirrored about the face, v(1,m) = vm(1-m), and both rows read
   ! row 2 of the tables (issue #8, D1 = B). The right state is the left state's arithmetic on the mirrored values, so a
   ! stencil and its mirror image give the swapped states and weights ratios bit for bit (seth_test_mirror). Before the
   ! fold of #8 2.4 the default kernels used ADAM's order (row 1 = vm shifted one cell, row 1 of the tables), which sums
   ! the image's candidates in the reverse order: their ratios differed from the image's by up to 1e-8 relative.
   ! With SETH_IS defined (test code: seth_test_js_is), the routine also returns the smoothness indicators of each state
   ! times rmu^2, isp(k) and ism(k); no library kernel defines it.
   real(R_P), intent(in)  :: vp(1-S:S) !< Values reconstructed with a left bias (cells 1-S..S-1 used).
   real(R_P), intent(in)  :: vm(1-S:S) !< Values reconstructed with a right bias (cells 2-S..S used).
   real(R_P), intent(in)  :: eps       !< Regulariser of the smoothness indicators.
   real(R_P), intent(in)  :: rmu       !< Inverse descaler of the smoothness indicators (1: Jiang-Shu weights).
   real(R_P), intent(out) :: rp        !< Left state at the face, from vp.
   real(R_P), intent(out) :: rm        !< Right state at the face, from vm.
#ifdef SETH_IS
   real(R_P), intent(out) :: isp(0:S-1) !< Smoothness indicators of the left state (test code).
   real(R_P), intent(out) :: ism(0:S-1) !< Smoothness indicators of the right state, row 1 (test code).
#endif
#ifdef SETH_WR
   real(R_P), intent(out) :: wrp       !< Weights ratio of the left state, min_k w_k/d_k: 1 smooth, toward 0 rough.
   real(R_P), intent(out) :: wrm       !< Weights ratio of the right state.
   real(R_P)              :: wr(1:2)   !< Weights ratios, rows 1 (right) and 2 (left).
#endif
   real(R_P)              :: v(1:2,1-S:S-1) !< Stencils: row 1 vm mirrored, row 2 vp.
   real(R_P)              :: q(1:2,0:S-1)   !< Candidate reconstructions.
   real(R_P)              :: is(1:2,0:S-1)  !< Smoothness indicators times rmu^2.
   real(R_P)              :: al(1:2,0:S-1)  !< Non-normalised weights.
   real(R_P)              :: al_tot(1:2)    !< Sum of the non-normalised weights.
   real(R_P)              :: w(1:2,0:S-1)   !< Weights.
   real(R_P)              :: r(1:2)         !< Reconstructed states, rows 1 (right) and 2 (left).
   real(R_P)              :: b, bp          !< Denominator base and its power.
   real(R_P)              :: t(1:2)         !< A factor of an indicator, both rows.
#ifdef _R_P_IS_R4P
   real(R_P)              :: bb(1:2,0:S-1)  !< |eps + IS rmu^2| (R4P weights; is holds IS rmu^2).
   real(R_P)              :: bmin(1:2)      !< Its smallest value per state.
#endif
   integer(I4P)           :: m, s1, s2, s3, f
   ! both rows read row 2 of the tables, held as two equal rows so that the code has a two-row shape: a compiler pairs
   ! the two rows (packed SSE2 on x86-64), which one shared scalar per entry defeated (+6..20 % on a CPU core); the
   ! same constants, the same operations (an implied do: nvfortran 26.9 has no spread in an initialisation)
#ifdef SETH_JS_ROWS_EQUAL
   ! the scheme's two table rows are equal already (WENO-1): the tables themselves, the same values; the two-row copies
   ! below doubled WENO-1's cost on the GPU (nvfortran 26.9 loads them, a load the other widths hide)
#define SETH_WA WA
#define SETH_WP WP
#else
   real(R_P), parameter   :: WAS(1:2,0:S-1) = reshape([((WA(2,s1), f=1,2), s1=0,S-1)], [2,S]) !< Optimal weights,
                                                                                         !< row 2 twice.
   real(R_P), parameter   :: WPS(1:2,0:S-1,0:S-1) = &                !< Candidate coefficients, row 2 twice.
                             reshape([(((WP(2,s2,s1), f=1,2), s2=0,S-1), s1=0,S-1)], [2,S,S])
#define SETH_WA WAS
#define SETH_WP WPS
#endif
   !$acc routine seq
   !$omp declare target

   do m=1-S, S-1
      v(1,m) = vm(1-m)
      v(2,m) = vp(m)
   enddo
   ! candidate polynomials
   q = 0._R_P
   do s1=0, S-1
      do s2=0, S-1
         do f=1, 2
            q(f,s1) = q(f,s1) + SETH_WP(f,s2,s1)*v(f,-s2+s1)
         enddo
      enddo
   enddo
   ! smoothness indicators as sums of squares (issue #11): IS_k = sum_{i<S-1} WDQ(i,k) (sum_{a>=i} WL(a,i,k) v(k-a))^2,
   ! the exact LDL^T of the quadratic form (seth_weno_js_ldl_tables). Every term is >= 0 and every factor annihilates
   ! constants, so the round-off is linear in |v|: the raw form sum WD v v added terms of size |v|^2 and its round-off
   ! reached the weights on data large compared with its variation (a 1e6 amplification in ADAM's MV-15 blast). The
   ! inverse descaler multiplies each factor before it is squared, is = IS rmu^2: the squares are those of the descaled
   ! data, so data far from 1 (1e-25 in R4P) neither underflows nor overflows them when rmu is its inverse magnitude;
   ! with rmu = 1 the multiplication is exact. Both rows run the same operations in the same order (the mirror
   ! symmetry, issue #8).
   do s1=0, S-1
      do f=1, 2
         is(f,s1) = 0._R_P
      enddo
      do s2=0, S-2
         do f=1, 2
            t(f) = 0._R_P
         enddo
         do s3=s2, S-1
            do f=1, 2
               t(f) = t(f) + WL(s3,s2,s1)*v(f,s1-s3)
            enddo
         enddo
         do f=1, 2
            t(f) = t(f)*rmu
            is(f,s1) = is(f,s1) + WDQ(s2,s1)*(t(f)*t(f))
         enddo
      enddo
   enddo
   ! weights: the power written out as ADAM's host does (WEXP is a constant: the branch folds)
   al_tot = 0._R_P
#ifdef _R_P_IS_R4P
   ! R4P: al_k = WA_k (bmin/b_k)**WEXP, the R8P weights times the common bmin**WEXP: every factor in [0, 1], where
   ! 1/b**WEXP overflows R4P (3.4e38) once IS rmu^2 passes about 1e19 (data of about 1e9 without a descaler); |b|, as the
   ! even power of the R8P branch has it, floored at tiny so that a b rounded to 0 does not divide by 0
   do f=1, 2
      bmin(f) = huge(1._R_P)
      do s1=0, S-1
         bb(f,s1) = max(abs(eps + is(f,s1)), tiny(1._R_P))
         bmin(f) = min(bmin(f), bb(f,s1))
      enddo
   enddo
   do s1=0, S-1
      do f=1, 2
         b = bmin(f)/bb(f,s1)
#else
   do s1=0, S-1
      do f=1, 2
         b = eps + is(f,s1)
#endif
         select case(WEXP)
         case(1)
            bp = b
         case(2)
            bp = b*b
         case(3)
            bp = b*(b*b)
         case(4)
            bp = (b*b)*(b*b)
         case default
            bp = b**WEXP
         endselect
#ifdef _R_P_IS_R4P
         al(f,s1) = SETH_WA(f,s1)*bp ; al_tot(f) = al_tot(f) + al(f,s1)
#else
         al(f,s1) = SETH_WA(f,s1)*(1._R_P/bp) ; al_tot(f) = al_tot(f) + al(f,s1)
#endif
      enddo
   enddo
   do s1=0, S-1
      do f=1, 2
         w(f,s1) = al(f,s1)/al_tot(f)
      enddo
   enddo
   ! convolution
   r = 0._R_P
   do s1=0, S-1
      do f=1, 2
         r(f) = r(f) + w(f,s1)*q(f,s1)
      enddo
   enddo
   rm = r(1)
   rp = r(2)
#ifdef SETH_IS
   ism = is(1,:)
   isp = is(2,:)
#endif
#ifdef SETH_WR
   do f=1, 2
      wr(f) = w(f,0) / SETH_WA(f,0)
      do s1=1, S-1
         wr(f) = min(wr(f), w(f,s1) / SETH_WA(f,s1))
      enddo
   enddo
   wrm = wr(1)
   wrp = wr(2)
#endif
#undef SETH_WA
#undef SETH_WP
