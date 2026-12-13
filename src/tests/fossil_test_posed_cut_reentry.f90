!< FOSSIL test: copies of a surface stay independent of the original (issue #122).
program fossil_test_posed_cut_reentry
!< FOSSIL test: copies of a surface stay independent of the original (issue #122).
!<
!< nvfortran 26.9 copied the allocatable components of `facet_object%vertex_nearby` by address when a surface was
!< copied: the copy shared the original's nearby lists, so the copy's cleanup freed the original's lists. The second
!< posed merge of the same bodies then read freed memory and aborted with `free(): invalid pointer`. This test replays
!< the failing call sequence of issue #122 and checks the results; under gfortran it is an ordinary regression.
!< Host only, so the NVIDIA build needs no GPU.
!<
!< 1. `merge_posed_bodies` of two posed copies of `cube-01.stl`, then `cut_cells_3d_bodies` of the same bodies three
!<    times: every call returns STATUS_OK and the cut equals, bit for bit, the cut of the copies moved by `move` and
!<    merged by `merge_solids`; the merged facets equal that copy's facet count.
!< 2. A copy of a body dropped at the end of a procedure, then `analyze` of the body (which releases its nearby lists)
!<    and the cut again: the same cut bit for bit.
use fossil,                   only : surface_stl_object, cut_cells_3d_t, cut_cells_3d, cut_cells_3d_bodies, &
                                     merge_posed_bodies, rigid_pose_t, pose_from_axis_angle, STATUS_OK
use fossil_cut_cells_compare, only : cut_cells_3d_mismatches
use penf,                     only : I4P, R8P

implicit none

type(surface_stl_object)  :: bodies(2), merged, reference
type(rigid_pose_t)        :: poses(2)
type(cut_cells_3d_t)      :: cut, cut_reference
integer(I4P), allocatable :: body_id(:), sub_body_id(:)
real(R8P)                 :: x(9), yz(9)
integer(I4P)              :: i, status, mismatches
logical                   :: ok

ok = .true.
do i = 1, 2
   call bodies(i)%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
enddo
poses(1) = pose_from_axis_angle([0.3_R8P, 0.2_R8P, 1._R8P], 0.25_R8P, [-1.8_R8P, 0._R8P, 0._R8P])
poses(2) = pose_from_axis_angle([1._R8P, 0.1_R8P, 0.4_R8P], -0.5_R8P, [1.8_R8P, 0.03_R8P, 0._R8P])
x = [(real(i, R8P), i = -4, 4)]
yz = [(0.5_R8P * i, i = -4, 4)]

! case 1: the sequence of issue #122
call merge_posed_bodies(bodies, poses, merged, body_id, sub_body_id, status=status)
call check('merge status', status == STATUS_OK)
do i = 1, 3
   call cut_cells_3d_bodies(bodies, poses, x, yz, yz, cut, status=status)
   call check('cut status, call '//char(48 + i), status == STATUS_OK)
   if (i == 1) then
      call reference_cut(bodies, poses, reference, cut_reference)
      call check('merged facets', merged%get_facets_number() == reference%get_facets_number())
   endif
   mismatches = cut_cells_3d_mismatches(cut_reference, cut)
   print '(A,I0,A,I0)', '   call ', i, ': mismatches against the moved + merged copy ', mismatches
   call check('cut equal to the reference', mismatches == 0_I4P)
enddo

! case 2: a dropped copy, then analyze of the original
call drop_copy(bodies(1))
call bodies(1)%analyze
call cut_cells_3d_bodies(bodies, poses, x, yz, yz, cut, status=status)
call check('cut status after a dropped copy', status == STATUS_OK)
mismatches = cut_cells_3d_mismatches(cut_reference, cut)
print '(A,I0)', '   after a dropped copy: mismatches against the reference ', mismatches
call check('cut equal to the reference after a dropped copy', mismatches == 0_I4P)

print '(A,L1)', 'Are all tests passed? ', ok
if (.not. ok) error stop 1

contains
   subroutine check(label, pass)
   !< Record one check.
   character(*), intent(in) :: label !< Check.
   logical,      intent(in) :: pass  !< Its result.

   if (.not. pass) then
      print '(A,A)', 'FAILED: ', label
      ok = .false.
   endif
   endsubroutine check

   subroutine reference_cut(s, q, m, c)
   !< The cut of the copies of s moved by q and merged in order.
   type(surface_stl_object), intent(in)    :: s(:) !< Bodies.
   type(rigid_pose_t),       intent(in)    :: q(:) !< Poses.
   type(surface_stl_object), intent(inout) :: m    !< Merged copy.
   type(cut_cells_3d_t),     intent(inout) :: c    !< Its cut.
   type(surface_stl_object)                :: b    !< Second copy.
   integer(I4P)                            :: st   !< Status.

   m = s(1) ; call m%move(q(1))
   b = s(2) ; call b%move(q(2))
   call m%merge_solids(b)
   call cut_cells_3d(m, x, yz, yz, c, status=st)
   call check('reference cut status', st == STATUS_OK)
   endsubroutine reference_cut

   subroutine drop_copy(s)
   !< A copy of s, released on return.
   type(surface_stl_object), intent(in) :: s    !< Body.
   type(surface_stl_object)             :: copy !< Copy.

   copy = s
   call check('copy facets', copy%get_facets_number() == s%get_facets_number())
   endsubroutine drop_copy
endprogram fossil_test_posed_cut_reentry
