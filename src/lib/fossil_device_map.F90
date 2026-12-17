!< FOSSIL, the record of what is mapped on the device (issue #130).

module fossil_device_map
!< FOSSIL, the record of what is mapped on the device (issue #130).
!<
!< `enter_device` maps the member arrays of an object and flags it. An assignment copies the flag, not the mapping: a copy of
!< a mapped object looked mapped, and an object overwritten while mapped kept its old arrays on the device, which
!< `enter data copyin` found present and did not update (wrong answers, no message).
!<
!< Here every mapping gets a unique key, recorded with the host address and size of its arrays:
!< - An object holds its key; it is mapped only while the record has that key at the address of its arrays
!<   (`device_map_holds`). A copy has other addresses. An object restored from a copy saved before a remapping has the old
!<   key at the old address, and the record has the new one there.
!< - Before mapping, `device_map_claim` deletes the old mappings that overlap the arrays to map. They are stale: the
!<   arrays own that memory now. The deletion goes by the recorded address and size, whatever is allocated there today.
!<
!< Not cleaned: the old mapping of an object overwritten, or destroyed, while mapped, as long as nothing mapped later takes
!< its memory. It only holds device memory; `exit_device` first avoids it.
!<
!< Built without OpenACC the record works the same, and nothing is mapped. Mapping and unmapping are serialised (OpenMP
!< critical); they must not run while other threads query the same object, as before.

use, intrinsic :: iso_c_binding, only : c_int, c_intptr_t, c_ptr, c_size_t
use penf,                        only : I4P, I8P

implicit none
private
public :: device_ranges_t
public :: device_map_claim, device_map_drop, device_map_holds, device_map_record

type :: device_ranges_t
   !< The arrays of one mapping: host addresses and sizes.
   integer(I4P)                      :: n=0_I4P  !< Number of arrays.
   integer(c_intptr_t), allocatable  :: first(:) !< Address of the first byte.
   integer(c_intptr_t), allocatable  :: last(:)  !< Address of the last byte.
   contains
      procedure, pass(self) :: add !< Add an array.
endtype device_ranges_t

integer(I8P)                      :: last_key=0_I8P !< Last key given.
integer(I4P)                      :: nr=0_I4P       !< Arrays recorded.
integer(c_intptr_t), allocatable  :: r_first(:)     !< Their first bytes.
integer(c_intptr_t), allocatable  :: r_last(:)      !< Their last bytes.
integer(I8P),        allocatable  :: r_key(:)       !< Their mappings.

#ifdef _OPENACC
interface
   function c_acc_is_present(address, bytes) bind(C, name='acc_is_present') result(present_)
   !< OpenACC runtime: whether host memory is present on the device.
   import :: c_int, c_intptr_t, c_size_t
   integer(c_intptr_t), value :: address  !< Host address.
   integer(c_size_t),   value :: bytes    !< Size.
   integer(c_int)             :: present_ !< Non-zero if present.
   endfunction c_acc_is_present

   subroutine c_acc_delete(address, bytes) bind(C, name='acc_delete')
   !< OpenACC runtime: delete the device copy of host memory.
   import :: c_intptr_t, c_size_t
   integer(c_intptr_t), value :: address !< Host address.
   integer(c_size_t),   value :: bytes   !< Size.
   endsubroutine c_acc_delete
endinterface
#endif

contains
   subroutine add(self, address, elements, element_bits)
   !< Add an array: `call ranges%add(c_loc(x), size(x), storage_size(x))`; an empty one is skipped.
   class(device_ranges_t), intent(inout) :: self         !< Arrays.
   type(c_ptr),            intent(in)    :: address      !< Its host address.
   integer(I4P),           intent(in)    :: elements     !< Its size.
   integer(I4P),           intent(in)    :: element_bits !< Bits of an element.
   integer(c_intptr_t), allocatable      :: tmp(:)       !< Work.
   integer(c_intptr_t)                   :: a            !< Address.

   if (elements < 1_I4P) return
   if (.not. allocated(self%first)) allocate(self%first(32), self%last(32))
   if (self%n == size(self%first)) then
      allocate(tmp(2 * self%n)) ; tmp(1:self%n) = self%first ; call move_alloc(tmp, self%first)
      allocate(tmp(2 * self%n)) ; tmp(1:self%n) = self%last ; call move_alloc(tmp, self%last)
   endif
   a = transfer(address, a)
   self%n = self%n + 1_I4P
   self%first(self%n) = a
   self%last(self%n) = a + int(elements, c_intptr_t) * (element_bits / 8) - 1_c_intptr_t
   endsubroutine add

   subroutine device_map_claim(ranges)
   !< Delete from the device, and from the record, every recorded array that overlaps one of `ranges`.
   type(device_ranges_t), intent(in) :: ranges !< Arrays about to be mapped, not mapped now.
   integer(I4P)                      :: i, k   !< Counters.

   !$omp critical (fossil_device_map)
   k = 0_I4P
   do i = 1, nr
      if (any(r_first(i) <= ranges%last(1:ranges%n) .and. ranges%first(1:ranges%n) <= r_last(i))) then
#ifdef _OPENACC
         if (c_acc_is_present(r_first(i), int(r_last(i) - r_first(i) + 1, c_size_t)) /= 0) &
            call c_acc_delete(r_first(i), int(r_last(i) - r_first(i) + 1, c_size_t))
#endif
         cycle
      endif
      k = k + 1_I4P
      r_first(k) = r_first(i) ; r_last(k) = r_last(i) ; r_key(k) = r_key(i)
   enddo
   nr = k
   !$omp end critical (fossil_device_map)
   endsubroutine device_map_claim

   subroutine device_map_record(ranges, key)
   !< Record a new mapping of `ranges`, and give its key.
   type(device_ranges_t), intent(in)  :: ranges !< Arrays just mapped.
   integer(I8P),          intent(out) :: key    !< Key of the mapping (positive).
   integer(c_intptr_t), allocatable   :: tmp(:) !< Work.
   integer(I8P),        allocatable   :: keys(:) !< Work.
   integer(I4P)                       :: m      !< New size.

   !$omp critical (fossil_device_map)
   if (.not. allocated(r_first)) allocate(r_first(64), r_last(64), r_key(64))
   m = nr + ranges%n
   if (m > size(r_first)) then
      allocate(tmp(2 * m)) ; tmp(1:nr) = r_first(1:nr) ; call move_alloc(tmp, r_first)
      allocate(tmp(2 * m)) ; tmp(1:nr) = r_last(1:nr) ; call move_alloc(tmp, r_last)
      allocate(keys(2 * m)) ; keys(1:nr) = r_key(1:nr) ; call move_alloc(keys, r_key)
   endif
   last_key = last_key + 1_I8P
   key = last_key
   r_first(nr + 1:m) = ranges%first(1:ranges%n)
   r_last(nr + 1:m) = ranges%last(1:ranges%n)
   r_key(nr + 1:m) = key
   nr = m
   !$omp end critical (fossil_device_map)
   endsubroutine device_map_record

   subroutine device_map_drop(key)
   !< Forget a mapping that has been deleted from the device.
   integer(I8P), intent(in) :: key  !< Its key.
   integer(I4P)             :: i, k !< Counters.

   !$omp critical (fossil_device_map)
   k = 0_I4P
   do i = 1, nr
      if (r_key(i) == key) cycle
      k = k + 1_I4P
      r_first(k) = r_first(i) ; r_last(k) = r_last(i) ; r_key(k) = r_key(i)
   enddo
   nr = k
   !$omp end critical (fossil_device_map)
   endsubroutine device_map_drop

   function device_map_holds(address, key) result(holds)
   !< Whether the record has the mapping `key` with an array at `address`: the object holding that key and that array is
   !< mapped, with these contents.
   type(c_ptr),  intent(in) :: address !< Host address of an array of the object.
   integer(I8P), intent(in) :: key     !< Its key.
   logical                  :: holds   !< Mapped.
   integer(c_intptr_t)      :: a       !< Address.
   integer(I4P)             :: i       !< Counter.

   holds = .false.
   if (key < 1_I8P) return
   a = transfer(address, a)
   do i = 1, nr
      if (r_key(i) == key .and. r_first(i) == a) then
         holds = .true. ; return
      endif
   enddo
   endfunction device_map_holds
endmodule fossil_device_map
