!< Regression oracle for closed rich-query bands (#121), also run on the GPU by both benches.
module fossil_band_checks
use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf
use fossil, only : curve_object, surface_stl_object, SIGN_PSEUDO_NORMAL, SIGN_FAST_WINDING_NUMBER, STATUS_OK, &
                   STATUS_INVALID_INPUT, AABB_TREE_OCTREE, pose_from_axis_angle, pose_2d, rigid_pose_t, rigid_pose_2d_t
use fossil_aabb_tree_object, only : AABB_USE_BRUTE_FORCE
use vecfor, only : vector_R8P
use penf, only : R8P, I4P, I8P
implicit none
private
public :: check_band
integer, parameter :: n=8
contains
   subroutine check_band(dim)
   integer, intent(in) :: dim
   type(surface_stl_object) :: s
   type(curve_object) :: c
   type(vector_R8P) :: p(n)
   type(rigid_pose_t) :: pose3
   type(rigid_pose_2d_t) :: pose2
   real(R8P) :: x(3,n), uv(2,n), d(n), ref(n), radius, invalid(4), radii(6)
   real(R8P) :: cp(dim,n), nn(dim,n), cp2(dim,n), fd(n), pk(dim-1,n), pd(dim,dim-1,n), curv(dim-1,n)
   real(R8P) :: fields(32,n), expected(32,n)
   integer(I4P) :: ids(5,n), ids_ref(5,n), algo, st, i, j, mode, backend
   logical :: amb(n), amb_ref(n), far(n), outside, signed_query
   logical :: cpu_far(n,6,3)
   real(R8P) :: cpu_distance(n,6,3)
   integer(I4P) :: cpu_ids(5,n,6,3)

   x(1,:)=[-0.25_R8P,0.5_R8P,0.125_R8P,1.25_R8P,2._R8P,1._R8P,1.3_R8P,-0.75_R8P]
   x(2,:)=[0.35_R8P,0.5_R8P,0.625_R8P,1.25_R8P,2._R8P,0.5_R8P,1.4_R8P,0.75_R8P]
   x(3,:)=0.5_R8P ; x(3,5)=2._R8P
   uv=x(:2,:)
   do i=1,n
      p(i)=vector_R8P(x(1,i),x(2,i),x(3,i))
   enddo
   if (dim==3) then
      call s%query_many(p,d,max_distance=0.25_R8P,beyond=far)
      if (any(far) .or. any(d/=huge(1._R8P))) error stop 'empty surface'
      call s%load_from_file(file_name='src/tests/cube-02.stl',guess_format=.true.)
      call s%build_features()
      call s%build_curvature()
      call s%enter_device
   else
      call c%query_many(uv,d,max_distance=0.25_R8P,beyond=far)
      if (any(far) .or. any(d/=huge(1._R8P))) error stop 'empty curve'
      call c%adopt_loops(u=[0._R8P,1._R8P,1._R8P,0._R8P],v=[0._R8P,0._R8P,1._R8P,1._R8P],loop_sizes=[4_I4P])
      call c%build_curvature()
      call c%enter_device
   endif
   invalid=[-1._R8P,0._R8P,ieee_value(0._R8P,ieee_quiet_nan),ieee_value(0._R8P,ieee_positive_inf)]
   do backend=1,2
      do mode=1,3
         signed_query=mode/=1
         algo=merge(SIGN_FAST_WINDING_NUMBER,SIGN_PSEUDO_NORMAL,mode==3)
         do i=1,4
            call query(invalid(i),far)
            if (st/=STATUS_INVALID_INPUT) error stop 'invalid radius accepted'
         enddo
         call query(0.25_R8P,far(:n-1))
         if (st/=STATUS_INVALID_INPUT) error stop 'invalid mask accepted'
         call query(mask=far)
         if (any(far) .or. st/=STATUS_OK) error stop 'no band'
         ref=d ; expected=fields ; ids_ref=ids ; amb_ref=amb
         radii=[0.25_R8P,nearest(abs(ref(4)),-1._R8P),abs(ref(4)),nearest(abs(ref(4)),1._R8P), &
                tiny(1._R8P),huge(1._R8P)]
         do j=1,size(radii)
            radius=radii(j)
            call query(radius,far)
            if (st/=STATUS_OK) error stop 'valid radius rejected'
            if (backend==1) then
               cpu_far(:,j,mode)=far
               cpu_distance(:,j,mode)=d
               cpu_ids(:,:,j,mode)=ids
            else
               if (any(far .neqv. cpu_far(:,j,mode)) .or. any(ids/=cpu_ids(:,:,j,mode))) error stop 'device flags'
               if (any(abs(d-cpu_distance(:,j,mode))>spacing(cpu_distance(:,j,mode)))) error stop 'device distance'
            endif
            do i=1,n
               outside=abs(ref(i))>radius
               if (far(i).neqv.outside) error stop 'band membership'
               if (outside) then
                  if (d(i)/=sign(radius,ref(i)) .or. any(ids(:,i)/=0) .or. amb(i)) error stop 'far sign or ID'
                  if (any(cp(:,i)/=x(:dim,i)) .or. any(nn(:,i)/=0) .or. fd(i)/=huge(radius)) error stop 'far geometry'
                  if (backend==1 .and. any(cp2(:,i)/=x(:dim,i))) error stop 'far second foot'
                  if (any(pk(:,i)/=0) .or. any(pd(:,:,i)/=0) .or. any(curv(:,i)/=0)) error stop 'far curvature'
               else
                  if (any(ids(:,i)/=ids_ref(:,i)) .or. (amb(i).neqv.amb_ref(i))) error stop 'near ID'
                  if (any(transfer(fields(:,i),[0_I8P])/=transfer(expected(:,i),[0_I8P]))) error stop 'near bits'
               endif
            enddo
         enddo
         pose2=pose_2d(0.23_R8P,[9._R8P,8._R8P])
         pose3=pose_from_axis_angle([1._R8P,0._R8P,0._R8P],0.23_R8P,[9._R8P,8._R8P,7._R8P])
         call query(0.25_R8P,far,pose2,pose3)
         if (.not.all(far) .or. any(cp/=x(:dim,:))) error stop 'posed sentinel'
      enddo
   enddo
   if (dim==3) then
      call s%exit_device
      call s%analyze(aabb_tree_kind=AABB_TREE_OCTREE)
      do j=1,2
         if (j==2) call s%aabb%set_use_index(AABB_USE_BRUTE_FORCE)
         call s%query_many(p,ref,is_signed=.false.)
         call s%query_many(p,d,is_signed=.false.,max_distance=0.25_R8P,beyond=far)
         if (any(far .neqv. (ref>0.25_R8P)) .or. any(d/=min(ref,0.25_R8P))) error stop 'fallback'
      enddo
   else
      call c%exit_device
   endif
   print *, 'band checks passed, dimension',dim
   contains
      subroutine query(r,mask,q2,q3)
      real(R8P), optional, intent(in) :: r
      logical, intent(out) :: mask(:)
      type(rigid_pose_2d_t), optional, intent(in) :: q2
      type(rigid_pose_t), optional, intent(in) :: q3
      integer :: i_field
      ids=0 ; cp2=0 ; curv=0 ; amb=.false.
      if (dim==3) then
         if (backend==1) then
            call s%query_many(p,d,cp,ids(1,:),ids(2,:),ids(3,:),nn,ids(4,:), &
                 is_signed=signed_query,sign_algorithm=algo,feature_distances=fd,patches=ids(5,:), &
                 principal_curvatures=pk,principal_directions=pd,pose=q3,status=st,max_distance=r,beyond=mask, &
                 ambiguous=amb,second_foot_points=cp2,curvatures=curv)
         else
            call s%query_many_device(p,d,cp,ids(1,:),ids(2,:),ids(3,:),nn,ids(4,:), &
                 is_signed=signed_query,sign_algorithm=algo,feature_distances=fd,patches=ids(5,:), &
                 principal_curvatures=pk,principal_directions=pd,pose=q3,status=st,max_distance=r,beyond=mask)
         endif
      else
         if (backend==1) then
            call c%query_many(uv,d,cp,ids(1,:),ids(2,:),nn,ids(4,:), &
                 is_signed=signed_query,sign_algorithm=algo,feature_distances=fd,patches=ids(5,:), &
                 principal_curvatures=pk,principal_directions=pd,pose=q2,status=st,max_distance=r,beyond=mask, &
                 ambiguous=amb,second_foot_points=cp2,curvatures=curv(1,:))
         else
            call c%query_many_device(uv,d,cp,ids(1,:),ids(2,:),nn,ids(4,:), &
                 is_signed=signed_query,sign_algorithm=algo,feature_distances=fd,patches=ids(5,:), &
                 principal_curvatures=pk,principal_directions=pd,pose=q2,status=st,max_distance=r,beyond=mask)
         endif
      endif
      if (st/=STATUS_OK) return
      do i_field=1,n
         fields(:,i_field)=reshape([d(i_field),cp(:,i_field),nn(:,i_field),fd(i_field),cp2(:,i_field), &
                           curv(:,i_field),pk(:,i_field),reshape(pd(:,:,i_field),[dim*(dim-1)])],[32],pad=[0._R8P])
      enddo
      endsubroutine query
   endsubroutine check_band
endmodule fossil_band_checks
