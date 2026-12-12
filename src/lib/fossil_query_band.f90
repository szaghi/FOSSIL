!< Shared validation and pruning threshold for rich batch queries.
module fossil_query_band
use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
use penf, only : R8P, I4P
implicit none
private
public :: query_band_ok, search_limit2
contains
   logical function query_band_ok(n, max_distance, beyond, radius) result(ok)
   !< Validate before any pose transform or device allocation.
   integer(I4P), intent(in) :: n
   real(R8P), optional, intent(in) :: max_distance
   logical, optional, intent(out) :: beyond(:)
   real(R8P), intent(out) :: radius

   ok = .false.
   radius = huge(1._R8P)
   if (present(max_distance)) then
      if (.not. ieee_is_finite(max_distance)) return
      if (max_distance <= 0._R8P) return
      radius = max_distance
   endif
   if (present(beyond)) then
      if (size(beyond) /= n) return
      beyond = .false.
   endif
   ok = .true.
   endfunction query_band_ok

   pure function search_limit2(radius, needs_nearest) result(bound)
   !< A strict search must include every d2 whose rounded sqrt is <= radius.
   !< Pad before squaring for both rounding steps. Keep the final test in distance units.
   !< For very small bands use a normal floor, for very large ones disable pruning.
   real(R8P), intent(in) :: radius
   logical, intent(in) :: needs_nearest
   real(R8P) :: bound, padded

   bound = huge(1._R8P)
   if (needs_nearest .or. radius >= 0.5_R8P*sqrt(bound)) return
   padded = max(radius, sqrt(tiny(radius))) * (1._R8P + 8._R8P*epsilon(radius))
   bound = padded*padded
   endfunction search_limit2
endmodule fossil_query_band
