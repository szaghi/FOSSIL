!< Opt-in rich-query benchmark. Shared deterministic blocks for host and OpenACC (#121).
module fossil_band_bench
use fossil_band_checks, only : check_band
use fossil, only : surface_stl_object, curve_object, SIGN_PSEUDO_NORMAL, SIGN_FAST_WINDING_NUMBER
use penf, only : R8P, I4P, I8P
use vecfor, only : vector_R8P
implicit none
private
public :: band_bench
contains
   subroutine band_bench(surface, curve)
   !< One geometry at a time. The unit square and cube have a wall at x=0.
   type(surface_stl_object), optional, intent(inout) :: surface
   type(curve_object), optional, intent(inout) :: curve
   integer, parameter :: n=4096, reps=7
   real(R8P), parameter :: scale=2._R8P
   real(R8P), allocatable :: x(:,:), cp(:,:), nn(:,:), d(:), ref(:), reach(:), pn(:)
   type(vector_R8P), allocatable :: p(:)
   type(vector_R8P) :: a, b
   real(R8P) :: lo(3), hi(3), length, h, times(reps), u(3)
   integer(I4P) :: dim, i, j, level, layout, mode, backend, outputs, algo, side
   integer(I4P), allocatable :: id(:), body(:)
   integer(I8P) :: start, finish, rate
   logical :: signed_query, far(n), selected(n), original(n), tie(n), tie_ref(n)
   real(R8P) :: radii(5), cutoff, paired(reps,2), delta(reps), cp0(3,n), nn0(3,n), host(n)
   real(R8P) :: feet2(3,n), feet_ref(3,n)
   integer(I4P) :: k, pass, which, ns, idx(n), extra(n), local_id(n)
   integer(I4P) :: id0(n), body0(n)
   logical :: combined

   call check_band(merge(3,2,present(surface)))
   lo=0._R8P ; hi=0._R8P
   if (present(surface)) then
      dim=3 ; side=16
      a=surface%get_bmin() ; b=surface%get_bmax()
      lo=[a%x,a%y,a%z] ; hi=[b%x,b%y,b%z]
      call surface%enter_device
   else
      dim=2 ; side=64
      lo(:2)=curve%get_bmin() ; hi(:2)=curve%get_bmax()
      call curve%enter_device
   endif
   length=maxval(hi-lo)
   allocate(p(n),x(dim,n),cp(dim,n),nn(dim,n),d(n),ref(n),reach(n),pn(n),id(n),body(n))
   print *, 'dimension, points, scale',dim,n,scale
   do layout=1,2
      do i=1,n
         j=i-1
         u=([mod(j,side),mod(j/side,side),mod(j/side**2,side)]+0.5_R8P)/side
         level=j/(n/2)
         h=length/(side*2**level)
         reach(i)=scale*3._R8P*h
         u=lo+(hi-lo)*(1.5_R8P*u-0.25_R8P)
         ! Two levels of wall blocks including one ghost layer at either end.
         if (layout==2) u(1)=lo(1)+(mod(j,side)-side/2+0.5_R8P)*h
         x(:,i)=u(:dim)
         p(i)=vector_R8P(u(1),u(2),u(3))
      enddo
      radii=[0.01_R8P*length,0.05_R8P*length,0.10_R8P*length,0.25_R8P*length,maxval(reach)/scale]
      do backend=1,3
         if (backend==3) then
            !$acc enter data copyin(x) create(cp, nn, d, id, body, extra, local_id)
         endif
         do mode=1,3
            signed_query=mode/=1
            algo=merge(SIGN_FAST_WINDING_NUMBER,SIGN_PSEUDO_NORMAL,mode==3)
            do outputs=merge(3,1,backend==3),3
               combined=.false.
               call run_query
               if (backend==3) then
                  !$acc update self(d,cp,nn,id,body)
               endif
               ref=d
               if (outputs>=2) then
                  cp0(:dim,:)=cp ; nn0(:dim,:)=nn
               endif
               if (outputs==3) then
                  id0=id ; body0=body
               endif
               if (mode==2 .and. outputs==1) pn=d
               if (mode==3 .and. outputs==1) print *, 'PN/FWN sign differences',count((pn<0) .neqv. (d<0))
               if (mode==2 .and. outputs==2) then
                  do level=0,1
                     i=1+level*n/2 ; j=i+n/2-1
                     print *, 'level,reach,near,deep,outside',level,reach(i), &
                        count(ref(i:j)<0 .and. -scale*ref(i:j)<=reach(i)),count(-scale*ref(i:j)>reach(i)),count(ref(i:j)>0)
                  enddo
               endif
               do j=1,reps
                  call system_clock(start,rate)
                  call run_query
                  !$acc wait
                  call system_clock(finish)
                  times(j)=real(finish-start,R8P)/rate
               enddo
               print *, 'base',layout,backend,mode,outputs,median(times)
               do k=1,size(radii)
                  cutoff=radii(k)
                  combined=k==5 .and. mode==2 .and. outputs==2
                  if (combined) then
                     original=ref<0 .and. -scale*ref<=reach
                     call tie_query(original)
                     tie_ref=tie ; feet_ref=feet2
                  endif
                  call run_query(cutoff,far)
                  if (backend==3) then
                     !$acc update self(d,cp,nn,id,body)
                     far=id==0
                  endif
                  if (any(far .neqv. (abs(ref)>cutoff))) error stop 'band mask'
                  if (any(d/=sign(min(abs(ref),cutoff),ref))) error stop 'band distance'
                  if (outputs>=2) then
                     do i=1,n
                        if (far(i)) then
                           if (any(cp(:,i)/=x(:,i)) .or. any(nn(:,i)/=0)) error stop 'far foot'
                        else
                           if (any(cp(:,i)/=cp0(:dim,i)) .or. any(nn(:,i)/=nn0(:dim,i))) error stop 'near foot'
                        endif
                     enddo
                  endif
                  if (outputs==3) then
                     if (any(id/=merge(0,id0,far)) .or. any(body/=merge(0,body0,far))) error stop 'band ids'
                  endif
                  if (combined) then
                     selected=.not.far .and. d<0 .and. -scale*d<=reach
                     if (any(selected .neqv. original)) error stop 'tie candidates'
                     call tie_query(selected)
                     if (any(tie .neqv. tie_ref) .or. any(feet2/=feet_ref)) error stop 'tie query'
                     print *, 'tie candidates, clipped false positives avoided',count(selected), &
                        count(far .and. d<0 .and. -scale*d<=reach)
                  endif
                  do j=1,reps
                     do pass=1,2
                        which=merge(pass,3-pass,mod(j,2)==1)
                        call system_clock(start)
                        if (which==1) then
                           call run_query
                           if (combined) call tie_query(d<0 .and. -scale*d<=reach)
                        else
                           call run_query(cutoff,far)
                           if (combined) call tie_query(.not.far .and. d<0 .and. -scale*d<=reach)
                        endif
                        !$acc wait
                        call system_clock(finish)
                        paired(j,which)=real(finish-start,R8P)/rate
                     enddo
                  enddo
                  delta=paired(:,1)-paired(:,2)
                  print *, 'band',layout,backend,mode,outputs,k,count(abs(ref)>cutoff),median(paired(:,1)), &
                           median(paired(:,2)),median(delta),2*median(abs(delta-median(delta))), &
                           median(paired(:,1))/median(paired(:,2))
               enddo
            enddo
         enddo
         if (backend==3) then
            !$acc exit data delete(x,cp,nn,d,id,body,extra,local_id)
         endif
      enddo
   enddo
   if (present(surface)) then
      call surface%exit_device
   else
      call curve%exit_device
   endif
   contains
      subroutine tie_query(take)
      logical, intent(in) :: take(n)
      integer :: m
      ns=count(take)
      tie=.false. ; feet2=0._R8P
      if (ns==0) return
      idx(:ns)=pack([(m,m=1,n)],take)
      if (present(surface)) then
         call surface%query_many(p(idx(:ns)),host(:ns),ambiguous=tie(:ns),second_foot_points=feet2(:,:ns))
      else
         call curve%query_many(x(:,idx(:ns)),host(:ns),ambiguous=tie(:ns),second_foot_points=feet2(:2,:ns))
      endif
      endsubroutine tie_query

      subroutine run_query(r,mask)
      real(R8P), optional, intent(in) :: r
      logical, optional, intent(out) :: mask(:)
      if (backend==3) then
         if (present(surface)) then
            call surface%query_points_present(n,x,signed_query,mode==3,d,cp,nn,id,extra,local_id,body,r)
         else
            call curve%query_present(n,x,signed_query,mode==3,d,cp,id,extra,nn,body,r)
         endif
         return
      endif
      if (present(surface)) then
         if (backend==1) then
            select case(outputs)
            case(1)
               call surface%query_many(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask)
            case(2)
               call surface%query_many(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask, &
                    closest_points=cp,normals=nn)
            case(3)
               call surface%query_many(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask, &
                    closest_points=cp,normals=nn,facets=id,bodies=body)
            end select
         else
            select case(outputs)
            case(1)
               call surface%query_many_device(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask)
            case(2)
               call surface%query_many_device(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask, &
                    closest_points=cp,normals=nn)
            case(3)
               call surface%query_many_device(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask, &
                    closest_points=cp,normals=nn,facets=id,bodies=body)
            end select
         endif
      else
         if (backend==1) then
            select case(outputs)
            case(1)
               call curve%query_many(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask)
            case(2)
               call curve%query_many(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask, &
                    closest_points=cp,normals=nn)
            case(3)
               call curve%query_many(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask, &
                    closest_points=cp,normals=nn,segments=id,bodies=body)
            end select
         else
            select case(outputs)
            case(1)
               call curve%query_many_device(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask)
            case(2)
               call curve%query_many_device(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask, &
                    closest_points=cp,normals=nn)
            case(3)
               call curve%query_many_device(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    max_distance=r,beyond=mask, &
                    closest_points=cp,normals=nn,segments=id,bodies=body)
            end select
         endif
      endif
      endsubroutine run_query
   endsubroutine band_bench

   pure function median(values) result(m)
   real(R8P), intent(in) :: values(:)
   real(R8P) :: m, sorted(size(values))
   integer :: i,j
   sorted=values
   do i=2,size(values)
      j=i
      do while (j>1)
         if (sorted(j)>=sorted(j-1)) exit
         m=sorted(j) ; sorted(j)=sorted(j-1) ; sorted(j-1)=m
         j=j-1
      enddo
   enddo
   m=sorted((size(values)+1)/2)
   endfunction median
endmodule fossil_band_bench
