!run ck_segments_visible ck_segments_visible
!< Cookbook recipe "Visible cloud of a ghost point": the fluid nodes within 5h of a foot point that it can see, by one
!< batched call on the CPU and the same call on the GPU, the two results equal.
program ck_segments_visible
!region cloud
use fossil, only : surface_stl_object
use penf,   only : I4P, R8P
use vecfor, only : vector_R8P
implicit none
real(R8P), parameter     :: h = 0.1_R8P
type(surface_stl_object) :: bodies, second
real(R8P)                :: foot(3), x(3)
real(R8P), allocatable   :: a(:,:), b(:,:)
logical,   allocatable   :: visible(:), on_gpu(:)
integer(I4P)             :: i, j, k, n, st

call bodies%load_from_file(file_name='cube-01.stl', guess_format=.true.)  ! [0, 1]^3
second = bodies
call second%translate(x=1.2_R8P)                                         ! a second cube across a gap of 0.2
call bodies%merge_solids(second)
call bodies%analyze
foot = [1._R8P, 0.08_R8P, 0.92_R8P]                                       ! a foot point on the face x = 1
allocate(a(3, 0), b(3, 0))
do k = -5, 5 ; do j = -5, 5 ; do i = -5, 5                                ! fluid nodes within 5h of the foot
   x = foot + h * [real(i, R8P) + 0.5_R8P, real(j, R8P), real(k, R8P)]
   if (norm2(x - foot) > 5._R8P * h) cycle
   if (bodies%is_point_inside(point=vector_R8P(x(1), x(2), x(3)))) cycle
   a = reshape([a, foot], [3, size(a, 2) + 1]) ; b = reshape([b, x], [3, size(b, 2) + 1])
enddo ; enddo ; enddo
n = size(b, 2)
allocate(visible(n), on_gpu(n))
call bodies%segments_visible(a, b, visible, status=st)                   ! foot -> node crosses no facet?
!endregion cloud
!region device
call bodies%enter_device
call bodies%segments_visible(a, b, on_gpu, device=.true.)                ! the same, on the device
call bodies%exit_device
!endregion device
print '(A,I0,A,I0,A,I0)', 'status ', st, ', cloud nodes ', n, ', visible ', count(visible)
print '(A,L1)', 'device = host: ', all(visible .eqv. on_gpu)
endprogram ck_segments_visible
