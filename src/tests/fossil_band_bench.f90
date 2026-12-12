!< Opt-in rich-query benchmark. Shared deterministic blocks for host and OpenACC (#121).
module fossil_band_bench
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
   logical :: signed_query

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
      do backend=1,2
         do mode=1,3
            signed_query=mode/=1
            algo=merge(SIGN_FAST_WINDING_NUMBER,SIGN_PSEUDO_NORMAL,mode==3)
            do outputs=1,3
               call run_query
               ref=d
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
            enddo
         enddo
      enddo
   enddo
   if (present(surface)) then
      call surface%exit_device
   else
      call curve%exit_device
   endif
   contains
      subroutine run_query
      if (present(surface)) then
         if (backend==1) then
            select case(outputs)
            case(1)
               call surface%query_many(p,d,is_signed=signed_query,sign_algorithm=algo)
            case(2)
               call surface%query_many(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    closest_points=cp,normals=nn)
            case(3)
               call surface%query_many(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    closest_points=cp,normals=nn,facets=id,bodies=body)
            end select
         else
            select case(outputs)
            case(1)
               call surface%query_many_device(p,d,is_signed=signed_query,sign_algorithm=algo)
            case(2)
               call surface%query_many_device(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    closest_points=cp,normals=nn)
            case(3)
               call surface%query_many_device(p,d,is_signed=signed_query,sign_algorithm=algo, &
                    closest_points=cp,normals=nn,facets=id,bodies=body)
            end select
         endif
      else
         if (backend==1) then
            select case(outputs)
            case(1)
               call curve%query_many(x,d,is_signed=signed_query,sign_algorithm=algo)
            case(2)
               call curve%query_many(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    closest_points=cp,normals=nn)
            case(3)
               call curve%query_many(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    closest_points=cp,normals=nn,segments=id,bodies=body)
            end select
         else
            select case(outputs)
            case(1)
               call curve%query_many_device(x,d,is_signed=signed_query,sign_algorithm=algo)
            case(2)
               call curve%query_many_device(x,d,is_signed=signed_query,sign_algorithm=algo, &
                    closest_points=cp,normals=nn)
            case(3)
               call curve%query_many_device(x,d,is_signed=signed_query,sign_algorithm=algo, &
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
