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
!< - A mapping is recorded with its owner, the address of the object's key. An object overwritten while mapped leaves its
!<   old arrays on the device: `device_map_claim` and `device_map_purge` (`enter_device`, `exit_device`) delete every older
!<   mapping of the same owner.
!<
!< Not cleaned: the mapping of an object overwritten or destroyed while mapped, until that object is entered or exited. Its
!< host memory is free, so a temporary array of a later device call can land there, be found present and not be copied:
!< wrong answers again. Call `exit_device` before overwriting or destroying a mapped object, or `enter_device` right after.
!<
!< Built without OpenACC the record works the same, and nothing is mapped. Mapping and unmapping are serialised (OpenMP
!< critical); they must not run while other threads query the same object, as before.

use, intrinsic :: iso_c_binding, only : c_int, c_intptr_t, c_ptr, c_size_t
use penf,                        only : I4P, I8P

implicit none
private
public :: device_ranges_t
public :: device_map_claim, device_map_drop, device_map_holds, device_map_purge, device_map_record, device_map_size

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
integer(c_intptr_t), allocatable  :: r_owner(:)     !< Their objects.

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

   subroutine device_map_claim(ranges, owner)
   !< Before an object is mapped: delete from the device, and from the record, every recorded array that overlaps one of
   !< `ranges`, and every older mapping of the object.
   type(device_ranges_t), intent(in) :: ranges !< Arrays about to be mapped, not mapped now.
   type(c_ptr),           intent(in) :: owner  !< Address of the object's key.

   !$omp critical (fossil_device_map)
   call forget(ranges, owner, .true.)
   !$omp end critical (fossil_device_map)
   endsubroutine device_map_claim

   subroutine device_map_purge(owner)
   !< Delete from the device, and from the record, every mapping of an object that is not mapped now: what it left there when
   !< it was overwritten.
   type(c_ptr), intent(in) :: owner !< Address of the object's key.
   type(device_ranges_t)   :: none  !< No arrays.

   !$omp critical (fossil_device_map)
   call forget(none, owner, .true.)
   !$omp end critical (fossil_device_map)
   endsubroutine device_map_purge

   subroutine device_map_record(ranges, owner, key)
   !< Record a new mapping of `ranges`, and give its key. Older records of the same memory are dropped (arrays moved from
   !< one object to another with their mapping, `move_alloc`); any other older mapping of the object is deleted.
   type(device_ranges_t), intent(in)  :: ranges  !< Arrays just mapped.
   type(c_ptr),           intent(in)  :: owner   !< Address of the object's key.
   integer(I8P),          intent(out) :: key     !< Key of the mapping (positive).
   integer(c_intptr_t), allocatable   :: tmp(:)  !< Work.
   integer(I8P),        allocatable   :: keys(:) !< Work.
   integer(c_intptr_t)                :: o       !< Owner.
   integer(I4P)                       :: m       !< New size.

   !$omp critical (fossil_device_map)
   call forget(ranges, owner, .false.)
   if (.not. allocated(r_first)) allocate(r_first(64), r_last(64), r_key(64), r_owner(64))
   m = nr + ranges%n
   if (m > size(r_first)) then
      allocate(tmp(2 * m)) ; tmp(1:nr) = r_first(1:nr) ; call move_alloc(tmp, r_first)
      allocate(tmp(2 * m)) ; tmp(1:nr) = r_last(1:nr) ; call move_alloc(tmp, r_last)
      allocate(tmp(2 * m)) ; tmp(1:nr) = r_owner(1:nr) ; call move_alloc(tmp, r_owner)
      allocate(keys(2 * m)) ; keys(1:nr) = r_key(1:nr) ; call move_alloc(keys, r_key)
   endif
   last_key = last_key + 1_I8P
   key = last_key
   o = transfer(owner, o)
   r_first(nr + 1:m) = ranges%first(1:ranges%n)
   r_last(nr + 1:m) = ranges%last(1:ranges%n)
   r_key(nr + 1:m) = key
   r_owner(nr + 1:m) = o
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
      r_first(k) = r_first(i) ; r_last(k) = r_last(i) ; r_key(k) = r_key(i) ; r_owner(k) = r_owner(i)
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

   function device_map_size() result(n)
   !< Number of arrays recorded: 0 when every mapped object has been released (a check for leaks).
   integer(I4P) :: n !< Arrays.

   n = nr
   endfunction device_map_size

   ! private
   subroutine forget(ranges, owner, from_device)
   !< Drop the recorded arrays that overlap one of `ranges`, deleting them from the device too if asked, and those of the
   !< other mappings of `owner`, deleting them from the device.
   type(device_ranges_t), intent(in) :: ranges      !< Arrays.
   type(c_ptr),           intent(in) :: owner       !< Address of the object's key.
   logical,               intent(in) :: from_device !< Delete the overlapping ones from the device.
   integer(c_intptr_t)               :: o           !< Owner.
   integer(I4P)                      :: i, k        !< Counters.
   logical                           :: overlaps    !< The array overlaps one of `ranges`.

   o = transfer(owner, o)
   k = 0_I4P
   do i = 1, nr
      overlaps = .false.
      if (ranges%n > 0_I4P) overlaps = any(r_first(i) <= ranges%last(1:ranges%n) .and. ranges%first(1:ranges%n) <= r_last(i))
      if (overlaps .or. r_owner(i) == o) then
#ifdef _OPENACC
         if (from_device .or. .not. overlaps) then
            if (c_acc_is_present(r_first(i), int(r_last(i) - r_first(i) + 1, c_size_t)) /= 0) &
               call c_acc_delete(r_first(i), int(r_last(i) - r_first(i) + 1, c_size_t))
         endif
#endif
         cycle
      endif
      k = k + 1_I4P
      r_first(k) = r_first(i) ; r_last(k) = r_last(i) ; r_key(k) = r_key(i) ; r_owner(k) = r_owner(i)
   enddo
   nr = k
   endsubroutine forget
endmodule fossil_device_map
