v0 = body%get_volume()
pose = pose_from_axis_angle([0._R8P, 0._R8P, 1._R8P], PI / 5._R8P, [0.3_R8P, 0._R8P, 0._R8P])
do vid = 1, pool%vertex_count()                              ! a rigid motion given as positions
   positions(:, vid) = to_world(pose, positions(:, vid))
enddo
call body%update_vertices(positions)
print '(A,F8.5,A,ES9.2)', 'after the pose: volume ', body%get_volume(), ', change ', body%get_volume() - v0
call body%update_vertices(positions(:, 2:), status=status)  ! a wrong shape: refused, the surface unchanged
print '(A,L1,A,F8.5)', 'wrong shape refused: ', status /= STATUS_OK, ', volume still ', body%get_volume()
