   ! Body of a WENO-JS kernel of SETH, included by every routine of seth_weno_js after it declares the named constants
   ! of its scheme: S (candidates, of width S), WA(1:2,0:S-1), WP(1:2,0:S-1,0:S-1), WD(0:S-1,0:S-1,0:S-1), WEXP.
   ! With SETH_WR defined, the routine also returns the weights ratio of each state.
   !
   ! Stencil convention: cells by their offset from the face i+1/2 (cell 0 left of it, cell 1 right of it); vp holds
   ! the values reconstructed with a left bias, vm those reconstructed with a right bias, both unshifted. Internally the
   ! two are packed as ADAM's rows (row 2 = vp, row 1 = vm shifted one cell) and every operation follows ADAM's host
   ! routines in the same order, so the result is ADAM's.
   !
   ! With SETH_MIRROR defined (the _sym kernels, issue #8), row 1 holds vm mirrored, v(1,m) = vm(1-m), and both rows
   ! read row 2 of the tables: the right state is the left state's arithmetic on the mirrored values, so a stencil and
   ! its mirror image give the swapped states and weights ratios bit for bit. ADAM's order (the default) sums the
   ! image's candidates in the reverse order: its ratios differ from the image's by up to 1e-8 relative.
   real(R_P), intent(in)  :: vp(1-S:S) !< Values reconstructed with a left bias (cells 1-S..S-1 used).
   real(R_P), intent(in)  :: vm(1-S:S) !< Values reconstructed with a right bias (cells 2-S..S used).
   real(R_P), intent(in)  :: eps       !< Regulariser of the smoothness indicators.
   real(R_P), intent(in)  :: rmu       !< Inverse descaler of the smoothness indicators (1: Jiang-Shu weights).
   real(R_P), intent(out) :: rp        !< Left state at the face, from vp.
   real(R_P), intent(out) :: rm        !< Right state at the face, from vm.
#ifdef SETH_WR
   real(R_P), intent(out) :: wrp       !< Weights ratio of the left state, min_k w_k/d_k: 1 smooth, toward 0 rough.
   real(R_P), intent(out) :: wrm       !< Weights ratio of the right state.
   real(R_P)              :: wr(1:2)   !< Weights ratios, ADAM's rows.
#endif
   real(R_P)              :: v(1:2,1-S:S-1) !< Stencils, ADAM's rows.
   real(R_P)              :: q(1:2,0:S-1)   !< Candidate reconstructions.
   real(R_P)              :: is(1:2,0:S-1)  !< Smoothness indicators.
   real(R_P)              :: al(1:2,0:S-1)  !< Non-normalised weights.
   real(R_P)              :: al_tot(1:2)    !< Sum of the non-normalised weights.
   real(R_P)              :: w(1:2,0:S-1)   !< Weights.
   real(R_P)              :: r(1:2)         !< Reconstructed states, ADAM's rows.
   real(R_P)              :: b, bp          !< Denominator base and its power.
#ifdef _R_P_IS_R4P
   real(R_P)              :: bb(1:2,0:S-1)  !< |eps + IS rmu^2| (R4P weights).
   real(R_P)              :: bmin(1:2)      !< Its smallest value per state.
#endif
   integer(I4P)           :: m, s1, s2, s3, f
   !$acc routine seq
   !$omp declare target

#ifdef SETH_MIRROR
#define SETH_ROW 2
   do m=1-S, S-1
      v(1,m) = vm(1-m)
      v(2,m) = vp(m)
   enddo
#else
#define SETH_ROW f
   do m=1-S, S-1
      v(1,m) = vm(m+1)
      v(2,m) = vp(m)
   enddo
#endif
   ! candidate polynomials
   q = 0._R_P
   do s1=0, S-1
      do s2=0, S-1
         do f=1, 2
            q(f,s1) = q(f,s1) + WP(SETH_ROW,s2,s1)*v(f,-s2+s1)
         enddo
      enddo
   enddo
   ! smoothness indicators
   do s1=0, S-1
      do f=1, 2
         is(f,s1) = 0._R_P
         do s2=0, S-1
            do s3=0, S-1
               is(f,s1) = is(f,s1) + WD(s3,s2,s1)*v(f,s1-s3)*v(f,s1-s2)
            enddo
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
         bb(f,s1) = max(abs(eps + is(f,s1)*rmu*rmu), tiny(1._R_P))
         bmin(f) = min(bmin(f), bb(f,s1))
      enddo
   enddo
   do s1=0, S-1
      do f=1, 2
         b = bmin(f)/bb(f,s1)
#else
   do s1=0, S-1
      do f=1, 2
         b = eps + is(f,s1)*rmu*rmu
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
         al(f,s1) = WA(SETH_ROW,s1)*bp ; al_tot(f) = al_tot(f) + al(f,s1)
#else
         al(f,s1) = WA(SETH_ROW,s1)*(1._R_P/bp) ; al_tot(f) = al_tot(f) + al(f,s1)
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
#ifdef SETH_WR
   do f=1, 2
      wr(f) = w(f,0) / WA(SETH_ROW,0)
      do s1=1, S-1
         wr(f) = min(wr(f), w(f,s1) / WA(SETH_ROW,s1))
      enddo
   enddo
   wrm = wr(1)
   wrp = wr(2)
#endif
#undef SETH_ROW
