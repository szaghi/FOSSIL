plate = input                                                    ! a square plate with a round hole, 1440 facets
print '(A,I4,A,F7.5)', 'input:    ', plate%get_facets_number(), ' facets, area ', plate%get_area()
call plate%isotropic_remesh(target_length=0.16_R8P, iterations=5_I4P, status=status)
if (status /= REM_STATUS_OK) error stop 'remesh failed'
print '(A,I4,A,F7.5)', 'remeshed: ', plate%get_facets_number(), ' facets, area ', plate%get_area()
call input%deviation(other=plate, lower=there)
call plate%deviation(other=input, lower=back)
print '(A,F6.4,A,F6.4,A)', 'input to result ', there, ', result to input ', back, ' (bound 0.07 L = 0.0112)'
