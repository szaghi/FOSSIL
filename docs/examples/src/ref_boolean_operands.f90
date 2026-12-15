!run ref_boolean_operands ref_boolean_operands
!< Run example of the reference page "Boolean operations": an operand that crosses itself (two overlapping unit cubes in
!< one surface), the check and the repair before the boolean, and what the boolean returns without them.
program ref_boolean_operands
use fossil, only : surface_stl_object, intersection_pair_t, BOOL_DIFFERENCE, BOOL_STATUS_OK
use penf,   only : I4P, R8P
use vecfor, only : vector_R8P
implicit none
type(surface_stl_object)               :: body, tool, part
type(intersection_pair_t), allocatable :: pairs(:)
integer(I4P)                           :: status

call body%load_from_file(file_name='cube-01.stl', guess_format=.true.)
tool = body ; part = body
call part%translate(delta=vector_R8P(0.3_R8P, 0.35_R8P, 0.4_R8P)) ; call part%analyze
call body%merge_solids(other=part) ; call body%analyze      ! two overlapping cubes: body crosses itself
call tool%translate(delta=vector_R8P(0.15_R8P, 0.15_R8P, 0.75_R8P)) ; call tool%analyze
part = body
call part%boolean(other=tool, op=BOOL_DIFFERENCE, status=status)      ! unchecked: OK, but not a solid
print '(A,I0,A,F8.5,A,L1)', 'unchecked: status ', status, ', volume ', part%get_volume(), ', manifold ', part%is_manifold()
!region check
call body%find_self_intersections(pairs=pairs)                        ! the precondition of boolean: no pair
print '(A,I0,A)', 'body: ', size(pairs), ' self-intersecting facet pairs'
if (size(pairs) > 0) then
   call body%resolve_self_intersections(status=status)                ! body becomes its outer surface
   if (status /= BOOL_STATUS_OK) error stop 'body cannot be repaired'
endif
call body%boolean(other=tool, op=BOOL_DIFFERENCE, status=status)
!endregion check
call body%find_self_intersections(pairs=pairs)
print '(A,I0,A,F8.5,A,L1,A,I0,A)', 'repaired:  status ', status, ', volume ', body%get_volume(), ', manifold ', &
      body%is_manifold(), ', ', size(pairs), ' self-intersecting pairs'
endprogram ref_boolean_operands
