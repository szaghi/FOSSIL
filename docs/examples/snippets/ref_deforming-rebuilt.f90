allocate(f(body%get_facets_number()))                        ! the same facets, deformed and built from scratch
call rebuilt%load_from_file(file_name='cube-01.stl', guess_format=.true.)
do i = 1, rebuilt%get_facets_number()
   p => rebuilt%facet_at(i) ; f(i) = p
   do k = 1, 3
      y = onto_sphere([f(i)%vertex(k)%x, f(i)%vertex(k)%y, f(i)%vertex(k)%z])
      f(i)%vertex(k) = vector_R8P(y(1), y(2), y(3))
   enddo
enddo
call rebuilt%adopt_facets(facets=f)
do i = 1, 8
   points(i) = vector_R8P(0.5_R8P + 0.9_R8P * cos(i * 0.7_R8P), 0.5_R8P + 0.6_R8P * sin(i * 1.3_R8P), 0.1_R8P * i)
enddo
call body%distance_many(points, d1, is_signed=.true., is_square_root=.true.)
call rebuilt%distance_many(points, d2, is_signed=.true., is_square_root=.true.)
print '(A,L1,A,I0,A)', 'distances equal to the rebuilt surface bit for bit: ', all(d1 == d2), ' (', count(d1 < 0), &
      ' of 8 points inside)'
