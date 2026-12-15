call body%find_self_intersections(pairs=pairs)                        ! the precondition of boolean: no pair
print '(A,I0,A)', 'body: ', size(pairs), ' self-intersecting facet pairs'
if (size(pairs) > 0) then
   call body%resolve_self_intersections(status=status)                ! body becomes its outer surface
   if (status /= BOOL_STATUS_OK) error stop 'body cannot be repaired'
endif
call body%boolean(other=tool, op=BOOL_DIFFERENCE, status=status)
