call dragon%load_from_file(file_name='dragon.stl', guess_format=.true.)
light = dragon
tol = 1.e-2_R8P * dragon_diagonal()
call light%decimate(target_facets=100_I4P, max_error=tol, status=status)   ! stops at max_error: DEC_STATUS_NO_PROGRESS
call light%deviation(other=dragon, upper=upper)                            ! certified by decimate: at most max_error
call dragon%deviation(other=light, lower=lower, upper=back)                ! the other side: check it yourself
print '(A,I0,A,I0,A)', 'dragon: ', dragon%get_facets_number(), ' -> ', light%get_facets_number(), ' facets'
print '(A,F5.2,A)', '  result to input: at most ', upper / tol, ' max_error'
print '(A,F5.2,A,F5.2,A)', '  input to result: ', lower / tol, ' .. ', back / tol, ' max_error'
