!< FOSSIL test: assignments into a device-mapped result (issue #130, step 1.3).
!<
!< The six types whose results may stay on the device: 2-D and 3-D cut cells, piece links, wall terms, closure table, load
!< samples. Their writers release the mapped arrays first; a plain assignment does not. For each type, with `first` and
!< `second` of the same shape and other values:
!< 1. mapped, overwritten by `second`, mapped again, copied back by `update_host`: every array equals `second` (up to v3.5.0
!<    the device kept the old arrays, and `update_host` brought them back over the new ones);
!< 2. saved, overwritten by `second` and mapped again, restored from the saved copy: every array equals `first`, after
!<    `update_host` and after `enter_device` and `update_host` (it is taken for mapped only when its arrays are back at the
!<    address where its old mapping, with these values, still stands).
!< With gfortran nothing is mapped, and the flags alone are tested; the values by the same program built with nvfortran.
program fossil_test_resident_copies

use fossil, only : surface_stl_object, curve_object, cut_cells_2d_t, cut_cells_3d_t, cut_links_t, cut_walls_3d_t, cut_cells_3d, &
                   ib_closure_t, fd_closure_3d, ib_closure_mismatches, load_samples_t, load_samples_3d, &
                   load_samples_mismatches, STATUS_OK
use fossil_device_map, only : device_map_size
use penf,   only : I4P, R8P

implicit none

type(surface_stl_object) :: cube            !< Body.
type(curve_object)       :: disc            !< Curve.
type(cut_cells_3d_t)     :: cut             !< 3-D cut.
type(cut_links_t)        :: links           !< Its links.
type(cut_walls_3d_t)     :: walls           !< Its walls.
type(cut_cells_2d_t)     :: cut2            !< 2-D cut.
type(ib_closure_t)       :: closure         !< Closure table.
type(load_samples_t)     :: samples         !< Load samples.
real(R8P)                :: x(8), u(24), v(24) !< Cell edges, disc.
integer(I4P)             :: bad(2, 6), st(5), left, i !< Mismatches, statuses, arrays left mapped, counter.

call cube%load_from_file(file_name='src/tests/cube-01.stl', guess_format=.true.)
do i = 1, 8
   x(i) = -0.33_R8P + 0.237_R8P * (i - 1)
enddo
do i = 1, 24
   u(i) = 0.5_R8P + 0.4_R8P * cos(i * atan(1._R8P) / 3._R8P) ; v(i) = 0.5_R8P + 0.4_R8P * sin(i * atan(1._R8P) / 3._R8P)
enddo
call disc%adopt_loops(u=u, v=v, loop_sizes=[24_I4P])
call cut_cells_3d(cube, x, x, x, cut, status=st(1), links=links, walls=walls)
call disc%cut_cells(x=x, y=x, cut=cut2, status=st(2))
call fd_closure_3d(cube, x, x, x, [2_I4P, 2_I4P, 2_I4P], closure, status=st(3), lengths=[0.1_R8P, 0.2_R8P])
call load_samples_3d(cube, samples=samples, status=st(4))
st(5) = merge(STATUS_OK, 1_I4P, closure%n > 0_I4P .and. samples%n > 0_I4P .and. walls%n > 0_I4P .and. size(links%area) > 0)

call case_cut_2d(cut2, bad(:, 1))
call case_cut_3d(cut, bad(:, 2))
call case_links(links, bad(:, 3))
call case_walls(walls, bad(:, 4))
call case_closure(closure, bad(:, 5))
call case_samples(samples, bad(:, 6))
print '(A,6I6)', 'overwritten, then mapped again: cut 2-D, cut 3-D, links, walls, closure, samples: ', bad(1, :)
print '(A,6I6)', 'restored from a saved copy:     cut 2-D, cut 3-D, links, walls, closure, samples: ', bad(2, :)
left = device_map_size()
print '(A,I0)', 'arrays left mapped: ', left
print '(A,L1)', 'Are all tests passed? ', all(bad == 0) .and. all(st == STATUS_OK) .and. left == 0_I4P
if (.not. (all(bad == 0) .and. all(st == STATUS_OK) .and. left == 0_I4P)) error stop 1

contains
   subroutine case_cut_2d(first, bad)
   !< The two cases on 2-D cut cells.
   type(cut_cells_2d_t), intent(in)  :: first            !< Cut cells.
   integer(I4P),         intent(out) :: bad(2)           !< Mismatches.
   type(cut_cells_2d_t)              :: a, second, saved !< Mapped, other values, copy.

   second = first
   second%alpha = second%alpha + 1._R8P ; second%centroid = second%centroid + 1._R8P
   second%wet_normal = second%wet_normal + 1._R8P ; second%piece_area = second%piece_area + 1._R8P
   second%piece_iv_hi = second%piece_iv_hi + 1._R8P ; second%piece_cell = second%piece_cell + 1_I4P
   a = first ; call a%enter_device
   saved = a
   a = second ; call a%enter_device ; call a%update_host
   bad(1) = differ(a, second)
   a = saved ; call a%update_host
   bad(2) = differ(a, first)
   call a%enter_device ; call a%update_host
   bad(2) = bad(2) + differ(a, first)
   call a%exit_device
   endsubroutine case_cut_2d

   pure function differ(a, b) result(n)
   !< Elements of the changed arrays that differ.
   type(cut_cells_2d_t), intent(in) :: a, b !< Cut cells.
   integer(I4P)                     :: n    !< Differences.

   n = count(a%alpha /= b%alpha, kind=I4P) + count(a%centroid /= b%centroid, kind=I4P) + &
       count(a%wet_normal /= b%wet_normal, kind=I4P) + count(a%piece_area /= b%piece_area, kind=I4P) + &
       count(a%piece_iv_hi /= b%piece_iv_hi, kind=I4P) + count(a%piece_cell /= b%piece_cell, kind=I4P)
   endfunction differ

   subroutine case_cut_3d(first, bad)
   !< The two cases on 3-D cut cells.
   type(cut_cells_3d_t), intent(in)  :: first            !< Cut cells.
   integer(I4P),         intent(out) :: bad(2)           !< Mismatches.
   type(cut_cells_3d_t)              :: a, second, saved !< Mapped, other values, copy.

   second = first
   second%alpha = second%alpha + 1._R8P ; second%centroid = second%centroid + 1._R8P
   second%face_x = second%face_x + 1._R8P ; second%piece_volume = second%piece_volume + 1._R8P
   second%piece_face = second%piece_face + 1._R8P ; second%piece_cell = second%piece_cell + 1_I4P
   a = first ; call a%enter_device
   saved = a
   a = second ; call a%enter_device ; call a%update_host
   bad(1) = differ_3d(a, second)
   a = saved ; call a%update_host
   bad(2) = differ_3d(a, first)
   call a%enter_device ; call a%update_host
   bad(2) = bad(2) + differ_3d(a, first)
   call a%exit_device
   endsubroutine case_cut_3d

   pure function differ_3d(a, b) result(n)
   !< Elements of the changed arrays that differ.
   type(cut_cells_3d_t), intent(in) :: a, b !< Cut cells.
   integer(I4P)                     :: n    !< Differences.

   n = count(a%alpha /= b%alpha, kind=I4P) + count(a%centroid /= b%centroid, kind=I4P) + &
       count(a%face_x /= b%face_x, kind=I4P) + count(a%piece_volume /= b%piece_volume, kind=I4P) + &
       count(a%piece_face /= b%piece_face, kind=I4P) + count(a%piece_cell /= b%piece_cell, kind=I4P)
   endfunction differ_3d

   subroutine case_links(first, bad)
   !< The two cases on piece links.
   type(cut_links_t), intent(in)  :: first            !< Links.
   integer(I4P),      intent(out) :: bad(2)           !< Mismatches.
   type(cut_links_t)              :: a, second, saved !< Mapped, other values, copy.

   second = first
   second%start = second%start + 1_I4P ; second%piece = second%piece + 1_I4P ; second%face = second%face + 1_I4P
   second%area = second%area + 1._R8P
   a = first ; call a%enter_device
   saved = a
   a = second ; call a%enter_device ; call a%update_host
   bad(1) = differ_links(a, second)
   a = saved ; call a%update_host
   bad(2) = differ_links(a, first)
   call a%enter_device ; call a%update_host
   bad(2) = bad(2) + differ_links(a, first)
   call a%exit_device
   endsubroutine case_links

   pure function differ_links(a, b) result(n)
   !< Elements that differ.
   type(cut_links_t), intent(in) :: a, b !< Links.
   integer(I4P)                  :: n    !< Differences.

   n = count(a%start /= b%start, kind=I4P) + count(a%piece /= b%piece, kind=I4P) + count(a%face /= b%face, kind=I4P) + &
       count(a%area /= b%area, kind=I4P)
   endfunction differ_links

   subroutine case_walls(first, bad)
   !< The two cases on wall terms.
   type(cut_walls_3d_t), intent(in)  :: first            !< Wall terms.
   integer(I4P),         intent(out) :: bad(2)           !< Mismatches.
   type(cut_walls_3d_t)              :: a, second, saved !< Mapped, other values, copy.

   second = first
   second%cell_start = second%cell_start + 1_I4P ; second%facet = second%facet + 1_I4P
   second%area = second%area + 1._R8P ; second%centroid = second%centroid + 1._R8P
   a = first ; call a%enter_device
   saved = a
   a = second ; call a%enter_device ; call a%update_host
   bad(1) = differ_walls(a, second)
   a = saved ; call a%update_host
   bad(2) = differ_walls(a, first)
   call a%enter_device ; call a%update_host
   bad(2) = bad(2) + differ_walls(a, first)
   call a%exit_device
   endsubroutine case_walls

   pure function differ_walls(a, b) result(n)
   !< Elements of the changed arrays that differ.
   type(cut_walls_3d_t), intent(in) :: a, b !< Wall terms.
   integer(I4P)                     :: n    !< Differences.

   n = count(a%cell_start /= b%cell_start, kind=I4P) + count(a%facet /= b%facet, kind=I4P) + &
       count(a%area /= b%area, kind=I4P) + count(a%centroid /= b%centroid, kind=I4P)
   endfunction differ_walls

   subroutine case_closure(first, bad)
   !< The two cases on a closure table.
   type(ib_closure_t), intent(in)  :: first            !< Table.
   integer(I4P),       intent(out) :: bad(2)           !< Mismatches.
   type(ib_closure_t)              :: a, second, saved !< Mapped, other values, copy.

   second = first
   second%points = second%points + 1._R8P ; second%distance = second%distance + 1._R8P ; second%foot = second%foot + 1._R8P
   second%probe = second%probe + 1._R8P ; second%element = second%element + 1_I4P
   a = first ; call a%enter_device
   saved = a
   a = second ; call a%enter_device ; call a%update_host
   bad(1) = ib_closure_mismatches(a, second)
   a = saved ; call a%update_host
   bad(2) = ib_closure_mismatches(a, first)
   call a%enter_device ; call a%update_host
   bad(2) = bad(2) + ib_closure_mismatches(a, first)
   call a%exit_device
   endsubroutine case_closure

   subroutine case_samples(first, bad)
   !< The two cases on load samples.
   type(load_samples_t), intent(in)  :: first            !< Samples.
   integer(I4P),         intent(out) :: bad(2)           !< Mismatches.
   type(load_samples_t)              :: a, second, saved !< Mapped, other values, copy.

   second = first
   second%points = second%points + 1._R8P ; second%weight = second%weight + 1._R8P ; second%normal = second%normal + 1._R8P
   second%element = second%element + 1_I4P
   a = first ; call a%enter_device
   saved = a
   a = second ; call a%enter_device ; call a%update_host
   bad(1) = load_samples_mismatches(a, second)
   a = saved ; call a%update_host
   bad(2) = load_samples_mismatches(a, first)
   call a%enter_device ; call a%update_host
   bad(2) = bad(2) + load_samples_mismatches(a, first)
   call a%exit_device
   endsubroutine case_samples
endprogram fossil_test_resident_copies
