call body%load_from_file(file_name='cube-01.stl', guess_format=.true.)
pool => body%get_vertex_pool()
allocate(positions(3, pool%vertex_count()))
do vid = 1, pool%vertex_count()                              ! every vertex onto the sphere of radius R about the centre
   c = pool%coord(vid)
   positions(:, vid) = onto_sphere([c%x, c%y, c%z])
enddo
call body%update_vertices(positions, status=status)          ! the same facets, new positions: no rebuild
print '(A,I0,A,I0,A,L1)', 'vertices ', pool%vertex_count(), ', facets ', body%get_facets_number(), ', status OK ', &
      status == STATUS_OK
print '(A,F8.5,A,F8.5,A)', 'volume ', body%get_volume(), ' (sphere ', 4._R8P / 3._R8P * PI * R ** 3, ')'
