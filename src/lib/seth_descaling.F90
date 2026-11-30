!< SETH, the generic descaler of the smoothness indicators (scale-invariant WENO weights).
module seth_descaling
!< SETH, the generic descaler of the smoothness indicators (scale-invariant WENO weights).
!<
!< Scale-invariant weights (Don, Li, Wang & Wang 2022, JCP 448, 110724) read `(IS rmu) rmu` in place of `IS`, so that
!< the regulariser acts relative to the magnitude of the data. `seth_weno_descaling` returns `rmu = 1/mu`, `mu` the
!< mean |value| over both stencils of a face (floored at `tiny`): the generic magnitude, for callers without a better
!< one (a field near zero by construction should pass a magnitude of its own). `sigma = 0` gives `rmu = 1` exactly,
!< the Jiang-Shu weights; `sigma = 1` the scale-invariant ones. ADAM's weno_descaling, in SETH's stencil convention,
!< summed in a mirror-invariant order.
!<
!< `seth_weno_descaling_ai` is the affine-invariant descaler of Wang & Don (2022, Appl. Numer. Math. 181:630, Eq. (13)):
!< the mean deviation from the stencil's mean, mu = mean |v_j - mean v|, instead of the mean |v_j|. The indicators are
!< blind to a constant, so with this mu the weights are blind to it too: small fluctuations riding on a large offset
!< (pressure, density, temperature) keep the ENO property, which the mean |v| loses (it is then the offset, and eps
!< swamps the indicators). Each bias over its own stencil (left: vp(1-S:S-1), right: vm(2-S:S)), the two averaged; mu
!< floored at 64 eps mean|v| and tiny, so that exactly constant data (where the weights do not matter) cannot send the
!< indicators' round-off times rmu^2 to overflow. Scaling by 2^k is exact, so the result stays bitwise scale invariant.
!<
!< Both descalers are mirror invariant (issue #8): a face and its mirror image (vp' = mirror(vm), vm' = mirror(vp)) give
!< the same rmu bit for bit, as the mirror-symmetric WENO-JS kernels need. Until #8 2.4 these were the `_sym` twins and
!< the plain descalers summed in ADAM's order; the `_sym` names remain as deprecated aliases in module seth.
use penf, only : I4P, R_P
implicit none
private
public :: seth_weno_descaling
public :: seth_weno_descaling_ai

contains
   pure function seth_weno_descaling(S, sigma, vp, vm) result(rmu)
   !< Inverse descaler `1/mu` of the smoothness indicators of one face, from its own stencils.
   !< Mirror invariant (issue #8): a face and its mirror image (vp' = mirror(vm), vm' = mirror(vp), mirror(v)(m) =
   !< v(1-m)) give the same rmu bit for bit. Each term pairs |vp(m)| with |vm(1-m)|, a pair the mirror swaps, and IEEE
   !< addition is commutative.
   integer(I4P), intent(in) :: S         !< Candidates of the scheme (WENO-(2S-1)).
   real(R_P),    intent(in) :: sigma     !< Descaler switch: 0 Jiang-Shu, 1 scale-invariant.
   real(R_P),    intent(in) :: vp(1-S:S) !< Values reconstructed with a left bias.
   real(R_P),    intent(in) :: vm(1-S:S) !< Values reconstructed with a right bias.
   real(R_P)                :: rmu       !< Inverse of the descaler.
   real(R_P)                :: mu        !< Descaler.
   integer(I4P)             :: m         !< Counter.
   !$acc routine seq
   !$omp declare target

   mu = 0._R_P
   do m=1-S, S-1
      mu = mu + (abs(vp(m)) + abs(vm(1-m)))
   enddo
   mu = max(mu/real(2*(2*S-1), R_P), tiny(1._R_P))
   rmu = sigma*(1._R_P/mu) + (1._R_P - sigma)
   endfunction seth_weno_descaling

   pure function seth_weno_descaling_ai(S, vp, vm) result(rmu)
   !< Inverse affine-invariant descaler `1/mu`, mu = the mean deviation from the mean of each bias's stencil (Wang & Don).
   !< Mirror invariant (issue #8): the mean of vm summed from cell S down to 2-S, the mirror of vp's order, and every
   !< other sum over pairs (vp(m), vm(1-m)) that the mirror swaps: a face and its mirror image give the same rmu bit for
   !< bit.
   integer(I4P), intent(in) :: S         !< Candidates of the scheme (WENO-(2S-1)).
   real(R_P),    intent(in) :: vp(1-S:S) !< Values reconstructed with a left bias.
   real(R_P),    intent(in) :: vm(1-S:S) !< Values reconstructed with a right bias.
   real(R_P)                :: rmu       !< Inverse of the descaler.
   real(R_P)                :: avp, avm  !< Means of the two stencils.
   real(R_P)                :: mu, mabs  !< Descaler; mean |v|, for the floor.
   integer(I4P)             :: m         !< Counter.
   !$acc routine seq
   !$omp declare target

   avp = 0._R_P ; avm = 0._R_P ; mabs = 0._R_P
   do m=1-S, S-1
      avp = avp + vp(m)
      avm = avm + vm(1-m)
      mabs = mabs + (abs(vp(m)) + abs(vm(1-m)))
   enddo
   avp = avp/real(2*S-1, R_P) ; avm = avm/real(2*S-1, R_P)
   mu = 0._R_P
   do m=1-S, S-1
      mu = mu + (abs(vp(m) - avp) + abs(vm(1-m) - avm))
   enddo
   mu = mu/real(2*(2*S-1), R_P)
   mabs = mabs/real(2*(2*S-1), R_P)
   mu = max(mu, 64._R_P*epsilon(1._R_P)*mabs, tiny(1._R_P))
   rmu = 1._R_P/mu
   endfunction seth_weno_descaling_ai
endmodule seth_descaling
