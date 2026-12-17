!< FOSSIL, curvilinear structured blocks: vertices, topology records and their detection (issue #71).
module fossil_curvilinear_block
!< FOSSIL, curvilinear structured blocks: vertices, topology records and their detection (issue #71).
!<
!< A block of ni x nj x nk vertices (2-D: ni x nj) stored as structure-of-arrays x(ni, nj, nk), y, z (2-D: u, v).
!< Cell (i, j, k) is spanned by the vertices i..i+1, j..j+1, k..k+1. Faces are numbered 1 to 6 (-i, +i, -j, +j, -k,
!< +k; 1 to 4 in 2-D). Design: docs/guide/advanced/curvilinear-blocks.md.
!<
!< Topology records (`topo_record_t`) live on the faces, over a vertex range: a named physical boundary
!< (TOPO_BOUNDARY), an abutting range (TOPO_ABUT: coincident vertex by vertex with a range of a face of this block or
!< another one), a periodic range (TOPO_PERIODIC: the same after the rigid motion x -> R x + t) or a singular face
!< (TOPO_SINGULAR: collapsed along direction `collapsed`). An abutting or periodic record maps the vertex p to
!< donor_begin + M (p - begin), M(:, d) = sign(T(d)) e_|T(d)| (the CGNS transform), off the face too: one layer outside
!< this block maps to the donor's first interior layer.
!<
!< `detect_topology` (`detect_topology_2d`) proposes the records of a set of blocks: boundary vertices sorted by x
!< and matched in a window of the tolerance (exact coincidence by default), singular faces first, then each uncovered
!< vertex whose image is unique, with unique images of its face neighbours, seeds a transform that grows to the
!< largest rectangle of the face on which every vertex maps onto a coincident vertex.
use, intrinsic :: iso_c_binding, only : c_loc
use penf, only : I4P, I8P, R8P
use fossil_device_map,     only : device_ranges_t, device_map_claim, device_map_drop, device_map_holds, device_map_purge, &
   device_map_record
use fossil_block_geometry, only : hex_volume, hex_centroid, bilinear_face_vector, quad_area, quad_centroid, hex_validity, &
                                  quad_validity
use fossil_block_locate,   only : cell_bvh_t, build_cell_bvh, locate_point_3d_oac, locate_point_2d_oac, LOC_INSIDE, &
                                  LOC_OUTSIDE, newton_3d_oac, inverse_2d_oac, XI_TOL
use fossil_block_geometry, only : CELL_VALID, CELL_SINGULAR
use fossil_predicates,     only : orient2d_xy
use fossil_block_stencil,  only : lagrange_weights, centred_start, STENCIL_CENTRED, STENCIL_SHIFTED, STENCIL_REDUCED, &
                                  STENCIL_FAILED, STENCIL_MAX
use fossil_block_geometry, only : trilinear_point, bilinear_point, hex_shape_metrics, quad_shape_metrics, HEX_FACES

implicit none
private
public :: curvilinear_block_t, curvilinear_block_2d_t, topo_record_t
public :: detect_topology, detect_topology_2d, record_map, locate_in_blocks, locate_in_blocks_2d
public :: TOPO_BOUNDARY, TOPO_ABUT, TOPO_PERIODIC, TOPO_SINGULAR
public :: BLOCK_STATUS_OK, BLOCK_STATUS_BAD_INPUT

integer(I4P), parameter :: TOPO_BOUNDARY = 1_I4P !< Named physical boundary.
integer(I4P), parameter :: TOPO_ABUT     = 2_I4P !< Abutting range (seam, cut, interface).
integer(I4P), parameter :: TOPO_PERIODIC = 3_I4P !< Periodic range (rigid motion).
integer(I4P), parameter :: TOPO_SINGULAR = 4_I4P !< Singular face (collapsed along one direction).

integer(I4P), parameter :: BLOCK_STATUS_OK        = 0_I4P !< Success.
integer(I4P), parameter :: BLOCK_STATUS_BAD_INPUT = 1_I4P !< Bad sizes or non-finite coordinates.

type :: topo_record_t
   !< A topology record on a face of a block.
   integer(I4P)      :: kind = 0_I4P                  !< TOPO_*.
   integer(I4P)      :: face = 0_I4P                  !< Face 1..6 (1..4 in 2-D).
   integer(I4P)      :: lo(3) = 1_I4P                 !< Vertex range, low corner (normal index fixed).
   integer(I4P)      :: hi(3) = 1_I4P                 !< Vertex range, high corner.
   character(len=32) :: name = ''                     !< Name (boundary patches).
   integer(I4P)      :: donor_block = 0_I4P           !< Donor block (index in the set).
   integer(I4P)      :: donor_face = 0_I4P            !< Donor face.
   integer(I4P)      :: begin(3) = 1_I4P              !< A vertex of this range...
   integer(I4P)      :: donor_begin(3) = 1_I4P        !< ...and its image on the donor.
   integer(I4P)      :: transform(3) = [1, 2, 3]      !< CGNS transform.
   integer(I4P)      :: collapsed = 0_I4P             !< Singular: the collapsed direction.
   real(R8P)         :: rotation(3, 3) = reshape([1._R8P, 0._R8P, 0._R8P, 0._R8P, 1._R8P, 0._R8P, 0._R8P, 0._R8P, 1._R8P], &
                                                 [3, 3]) !< Periodic: donor point = rotation x + translation.
   real(R8P)         :: translation(3) = 0._R8P       !< Periodic translation.
endtype topo_record_t

type :: curvilinear_block_t
   !< Curvilinear structured block in 3-D.
   integer(I4P)                     :: ni = 0_I4P, nj = 0_I4P, nk = 0_I4P !< Vertices per direction.
   integer(I4P)                     :: id = 1_I4P             !< Index in its set (detect_topology).
   character(len=:),    allocatable :: name                   !< Block name.
   real(R8P),           allocatable :: x(:,:,:), y(:,:,:), z(:,:,:) !< Vertices.
   integer(I4P)                     :: nrec = 0_I4P           !< Number of records.
   type(topo_record_t), allocatable :: rec(:)                 !< Topology records [nrec].
   integer(I4P),        allocatable :: cell_status(:)         !< Cell validity, linear cell index (build_search).
   real(R8P)                        :: orient = 1._R8P        !< Handedness (build_search).
   type(cell_bvh_t)                 :: search                 !< Cell-box hierarchy (build_search).
   logical                          :: on_device = .false.    !< Set by enter_device; an assignment copies it: ask
                                                              !< `get_is_on_device` (issue #130).
   integer(I8P)                     :: device_key = 0_I8P     !< Its mapping in `fossil_device_map` (issue #130).
   real(R8P),           allocatable :: flat_x(:), flat_y(:), flat_z(:) !< Flat vertex copies (device).
   contains
      procedure, pass(self) :: initialize => initialize_3d    !< Set the vertices.
      procedure, pass(self) :: destroy => destroy_3d          !< Reset.
      procedure, pass(self) :: add_record => add_record_3d    !< Append a record.
      procedure, pass(self) :: cells_number => cells_number_3d !< Number of cells.
      procedure, pass(self) :: corners => corners_3d          !< Corners of a cell.
      procedure, pass(self) :: geometry => geometry_3d        !< Exact cell geometry.
      procedure, pass(self) :: orientation => orientation_3d  !< Handedness (sign of the block volume).
      procedure, pass(self) :: validity => validity_3d        !< Certified cell validity.
      procedure, pass(self) :: build_search => build_search_3d !< Validity, orientation and the cell-box hierarchy.
      procedure, pass(self) :: locate_many => locate_many_3d  !< Robust location of points.
      procedure, pass(self) :: locate_many_device => locate_many_device_3d !< Robust location on the device.
      procedure, pass(self) :: enter_device => enter_device_3d !< Map the search arrays to the device once.
      procedure, pass(self) :: exit_device => exit_device_3d  !< Release them.
      procedure, pass(self) :: get_is_on_device => get_is_on_device_3d !< The block is mapped on the device (#130).
      procedure, pass(self) :: stencils => stencils_3d        !< Lagrange interpolation stencils.
      procedure, pass(self) :: quality => quality_3d          !< Cell quality metrics.
endtype curvilinear_block_t

type :: curvilinear_block_2d_t
   !< Curvilinear structured block in 2-D.
   integer(I4P)                     :: ni = 0_I4P, nj = 0_I4P !< Vertices per direction.
   integer(I4P)                     :: id = 1_I4P             !< Index in its set (detect_topology).
   character(len=:),    allocatable :: name                   !< Block name.
   real(R8P),           allocatable :: u(:,:), v(:,:)         !< Vertices.
   integer(I4P)                     :: nrec = 0_I4P           !< Number of records.
   type(topo_record_t), allocatable :: rec(:)                 !< Topology records [nrec].
   integer(I4P),        allocatable :: cell_status(:)         !< Cell validity, linear cell index (build_search).
   real(R8P)                        :: orient = 1._R8P        !< Handedness (build_search).
   type(cell_bvh_t)                 :: search                 !< Cell-box hierarchy (build_search).
   logical                          :: on_device = .false.    !< Set by enter_device; an assignment copies it: ask
                                                              !< `get_is_on_device` (issue #130).
   integer(I8P)                     :: device_key = 0_I8P     !< Its mapping in `fossil_device_map` (issue #130).
   real(R8P),           allocatable :: flat_u(:), flat_v(:)   !< Flat vertex copies (device).
   contains
      procedure, pass(self) :: initialize => initialize_2d    !< Set the vertices.
      procedure, pass(self) :: destroy => destroy_2d          !< Reset.
      procedure, pass(self) :: add_record => add_record_2d    !< Append a record.
      procedure, pass(self) :: cells_number => cells_number_2d !< Number of cells.
      procedure, pass(self) :: corners => corners_2d          !< Corners of a cell.
      procedure, pass(self) :: geometry => geometry_2d        !< Exact cell geometry.
      procedure, pass(self) :: orientation => orientation_2d  !< Handedness (sign of the block area).
      procedure, pass(self) :: validity => validity_2d        !< Exact cell validity.
      procedure, pass(self) :: build_search => build_search_2d !< Validity, orientation and the cell-box hierarchy.
      procedure, pass(self) :: locate_many => locate_many_2d  !< Robust location of points.
      procedure, pass(self) :: locate_many_device => locate_many_device_2d !< Robust location on the device.
      procedure, pass(self) :: enter_device => enter_device_2d !< Map the search arrays to the device once.
      procedure, pass(self) :: exit_device => exit_device_2d  !< Release them.
      procedure, pass(self) :: get_is_on_device => get_is_on_device_2d !< The block is mapped on the device (#130).
      procedure, pass(self) :: stencils => stencils_2d        !< Lagrange interpolation stencils.
      procedure, pass(self) :: quality => quality_2d          !< Cell quality metrics.
endtype curvilinear_block_2d_t

type :: vx_t
   !< Work copy of a block's vertices for the detection (2-D: nk = 1, z = 0).
   integer(I4P)           :: n(3) = 1_I4P
   real(R8P), allocatable :: c(:,:,:,:) !< Coordinates [3, ni, nj, nk].
endtype vx_t

type :: bv_t
   !< Sorted boundary vertices of a set of blocks.
   integer(I4P)              :: m = 0_I4P
   integer(I4P), allocatable :: id(:,:)  !< [block, i, j, k] per entry, sorted by coordinates.
   real(R8P),    allocatable :: xs(:)    !< x of the sorted entries.
endtype bv_t

contains
   ! ---------------------------------------------------------------------------------------------------------- blocks
   subroutine initialize_3d(self, x, y, z, name, status)
   !< Set the vertices (arrays of the same shape, at least 2 x 2 x 2, finite).
   class(curvilinear_block_t), intent(inout)         :: self    !< Block.
   real(R8P),                  intent(in)            :: x(:,:,:), y(:,:,:), z(:,:,:) !< Vertices.
   character(*),               intent(in),  optional :: name    !< Name.
   integer(I4P),               intent(out), optional :: status  !< BLOCK_STATUS_*.
   integer(I4P)                                      :: st      !< Status.

   call self%exit_device ! the mapped arrays are replaced (issue #130)
   call self%destroy
   st = BLOCK_STATUS_OK
   if (any(shape(x) < 2) .or. any(shape(y) /= shape(x)) .or. any(shape(z) /= shape(x))) then
      st = BLOCK_STATUS_BAD_INPUT
   elseif (.not. (all(abs(x) <= huge(1._R8P)) .and. all(abs(y) <= huge(1._R8P)) .and. all(abs(z) <= huge(1._R8P)))) then
      st = BLOCK_STATUS_BAD_INPUT
   endif
   if (st == BLOCK_STATUS_OK) then
      self%ni = size(x, 1, I4P) ; self%nj = size(x, 2, I4P) ; self%nk = size(x, 3, I4P)
      self%x = x ; self%y = y ; self%z = z
      allocate(self%rec(0))
      self%name = 'block' ; if (present(name)) self%name = name
   endif
   if (present(status)) status = st
   endsubroutine initialize_3d

   subroutine initialize_2d(self, u, v, name, status)
   !< Set the vertices (arrays of the same shape, at least 2 x 2, finite).
   class(curvilinear_block_2d_t), intent(inout)         :: self   !< Block.
   real(R8P),                     intent(in)            :: u(:,:), v(:,:) !< Vertices.
   character(*),                  intent(in),  optional :: name   !< Name.
   integer(I4P),                  intent(out), optional :: status !< BLOCK_STATUS_*.
   integer(I4P)                                         :: st     !< Status.

   call self%exit_device ! the mapped arrays are replaced (issue #130)
   call self%destroy
   st = BLOCK_STATUS_OK
   if (any(shape(u) < 2) .or. any(shape(v) /= shape(u))) then
      st = BLOCK_STATUS_BAD_INPUT
   elseif (.not. (all(abs(u) <= huge(1._R8P)) .and. all(abs(v) <= huge(1._R8P)))) then
      st = BLOCK_STATUS_BAD_INPUT
   endif
   if (st == BLOCK_STATUS_OK) then
      self%ni = size(u, 1, I4P) ; self%nj = size(u, 2, I4P)
      self%u = u ; self%v = v
      allocate(self%rec(0))
      self%name = 'block' ; if (present(name)) self%name = name
   endif
   if (present(status)) status = st
   endsubroutine initialize_2d

   elemental subroutine destroy_3d(self)
   !< Reset.
   class(curvilinear_block_t), intent(inout) :: self  !< Block.
   type(curvilinear_block_t)                 :: fresh !< Reset value.

   select type(self)
   type is(curvilinear_block_t)
      self = fresh
   endselect
   endsubroutine destroy_3d

   elemental subroutine destroy_2d(self)
   !< Reset.
   class(curvilinear_block_2d_t), intent(inout) :: self  !< Block.
   type(curvilinear_block_2d_t)                 :: fresh !< Reset value.

   select type(self)
   type is(curvilinear_block_2d_t)
      self = fresh
   endselect
   endsubroutine destroy_2d

   pure subroutine add_record_3d(self, rec)
   !< Append a record.
   class(curvilinear_block_t), intent(inout) :: self !< Block.
   type(topo_record_t),        intent(in)    :: rec  !< Record.

   if (.not. allocated(self%rec)) allocate(self%rec(0))
   self%rec = [self%rec, rec] ; self%nrec = size(self%rec, kind=I4P)
   endsubroutine add_record_3d

   pure subroutine add_record_2d(self, rec)
   !< Append a record.
   class(curvilinear_block_2d_t), intent(inout) :: self !< Block.
   type(topo_record_t),           intent(in)    :: rec  !< Record.

   if (.not. allocated(self%rec)) allocate(self%rec(0))
   self%rec = [self%rec, rec] ; self%nrec = size(self%rec, kind=I4P)
   endsubroutine add_record_2d

   elemental integer(I4P) function cells_number_3d(self) result(n)
   !< Number of cells.
   class(curvilinear_block_t), intent(in) :: self !< Block.

   n = max(self%ni - 1_I4P, 0_I4P) * max(self%nj - 1_I4P, 0_I4P) * max(self%nk - 1_I4P, 0_I4P)
   endfunction cells_number_3d

   elemental integer(I4P) function cells_number_2d(self) result(n)
   !< Number of cells.
   class(curvilinear_block_2d_t), intent(in) :: self !< Block.

   n = max(self%ni - 1_I4P, 0_I4P) * max(self%nj - 1_I4P, 0_I4P)
   endfunction cells_number_2d

   pure function record_map(rec, p) result(q)
   !< Image of the vertex index p (on or off the face) through an abutting or periodic record.
   type(topo_record_t), intent(in) :: rec  !< Record.
   integer(I4P),        intent(in) :: p(3) !< Vertex index.
   integer(I4P)                    :: q(3) !< Donor vertex index.
   integer(I4P)                    :: d    !< Direction.

   q = rec%donor_begin
   do d = 1, 3
      q(abs(rec%transform(d))) = q(abs(rec%transform(d))) + sign(1_I4P, rec%transform(d)) * (p(d) - rec%begin(d))
   enddo
   endfunction record_map

   ! -------------------------------------------------------------------------------------------------------- geometry
   pure function corners_3d(self, i, j, k) result(c)
   !< Corners of cell (i, j, k): corner (a, b, e) at 1 + a + 2 b + 4 e.
   class(curvilinear_block_t), intent(in) :: self    !< Block.
   integer(I4P),               intent(in) :: i, j, k !< Cell.
   real(R8P)                              :: c(3, 8) !< Corners.
   integer(I4P)                           :: a, b, e !< Corner bits.

   do e = 0, 1
      do b = 0, 1
         do a = 0, 1
            c(:, 1 + a + 2 * b + 4 * e) = [self%x(i + a, j + b, k + e), self%y(i + a, j + b, k + e), &
                                           self%z(i + a, j + b, k + e)]
         enddo
      enddo
   enddo
   endfunction corners_3d

   pure function corners_2d(self, i, j) result(c)
   !< Corners of cell (i, j): corner (a, b) at 1 + a + 2 b.
   class(curvilinear_block_2d_t), intent(in) :: self    !< Block.
   integer(I4P),                  intent(in) :: i, j    !< Cell.
   real(R8P)                                 :: c(2, 4) !< Corners.

   c(:, 1) = [self%u(i, j), self%v(i, j)] ; c(:, 2) = [self%u(i + 1, j), self%v(i + 1, j)]
   c(:, 3) = [self%u(i, j + 1), self%v(i, j + 1)] ; c(:, 4) = [self%u(i + 1, j + 1), self%v(i + 1, j + 1)]
   endfunction corners_2d

   pure function vtx(self, i, j, k) result(p)
   !< Vertex (i, j, k).
   class(curvilinear_block_t), intent(in) :: self    !< Block.
   integer(I4P),               intent(in) :: i, j, k !< Vertex.
   real(R8P)                              :: p(3)    !< Coordinates.

   p = [self%x(i, j, k), self%y(i, j, k), self%z(i, j, k)]
   endfunction vtx

   subroutine geometry_3d(self, volume, centroid, face_i, face_j, face_k)
   !< Exact cell geometry: volumes, centroids, and the area vectors of the i, j, k faces, oriented towards +i, +j, +k
   !< (outward on the high faces of a right-handed cell). Cell (i, j, k) is bounded by face_i(:, i..i+1, j, k), etc.
   class(curvilinear_block_t), intent(in)                         :: self            !< Block.
   real(R8P), allocatable,     intent(out), optional              :: volume(:,:,:)   !< Volumes [ni-1, nj-1, nk-1].
   real(R8P), allocatable,     intent(out), optional              :: centroid(:,:,:,:) !< Centroids [3, cells].
   real(R8P), allocatable,     intent(out), optional              :: face_i(:,:,:,:) !< i faces [3, ni, nj-1, nk-1].
   real(R8P), allocatable,     intent(out), optional              :: face_j(:,:,:,:) !< j faces [3, ni-1, nj, nk-1].
   real(R8P), allocatable,     intent(out), optional              :: face_k(:,:,:,:) !< k faces [3, ni-1, nj-1, nk].
   integer(I4P)                                                   :: i, j, k, ni, nj, nk !< Counters.

   ni = self%ni ; nj = self%nj ; nk = self%nk
   if (present(volume)) then
      allocate(volume(ni - 1, nj - 1, nk - 1))
      do k = 1, nk - 1
         do j = 1, nj - 1
            do i = 1, ni - 1
               volume(i, j, k) = hex_volume(self%corners(i, j, k))
            enddo
         enddo
      enddo
   endif
   if (present(centroid)) then
      allocate(centroid(3, ni - 1, nj - 1, nk - 1))
      do k = 1, nk - 1
         do j = 1, nj - 1
            do i = 1, ni - 1
               centroid(:, i, j, k) = hex_centroid(self%corners(i, j, k))
            enddo
         enddo
      enddo
   endif
   if (present(face_i)) then
      allocate(face_i(3, ni, nj - 1, nk - 1))
      do k = 1, nk - 1
         do j = 1, nj - 1
            do i = 1, ni
               face_i(:, i, j, k) = bilinear_face_vector(vtx(self, i, j, k), vtx(self, i, j + 1, k), &
                                                         vtx(self, i, j + 1, k + 1), vtx(self, i, j, k + 1))
            enddo
         enddo
      enddo
   endif
   if (present(face_j)) then
      allocate(face_j(3, ni - 1, nj, nk - 1))
      do k = 1, nk - 1
         do j = 1, nj
            do i = 1, ni - 1
               face_j(:, i, j, k) = bilinear_face_vector(vtx(self, i, j, k), vtx(self, i, j, k + 1), &
                                                         vtx(self, i + 1, j, k + 1), vtx(self, i + 1, j, k))
            enddo
         enddo
      enddo
   endif
   if (present(face_k)) then
      allocate(face_k(3, ni - 1, nj - 1, nk))
      do k = 1, nk
         do j = 1, nj - 1
            do i = 1, ni - 1
               face_k(:, i, j, k) = bilinear_face_vector(vtx(self, i, j, k), vtx(self, i + 1, j, k), &
                                                         vtx(self, i + 1, j + 1, k), vtx(self, i, j + 1, k))
            enddo
         enddo
      enddo
   endif
   endsubroutine geometry_3d

   subroutine geometry_2d(self, area, centroid, face_i, face_j)
   !< Exact cell geometry: areas, centroids, and the normals (length = edge length) of the i and j edges, oriented
   !< towards +i, +j.
   class(curvilinear_block_2d_t), intent(in)            :: self            !< Block.
   real(R8P), allocatable,        intent(out), optional :: area(:,:)       !< Areas [ni-1, nj-1].
   real(R8P), allocatable,        intent(out), optional :: centroid(:,:,:) !< Centroids [2, cells].
   real(R8P), allocatable,        intent(out), optional :: face_i(:,:,:)   !< i edges [2, ni, nj-1].
   real(R8P), allocatable,        intent(out), optional :: face_j(:,:,:)   !< j edges [2, ni-1, nj].
   integer(I4P)                                         :: i, j, ni, nj    !< Counters.

   ni = self%ni ; nj = self%nj
   if (present(area)) then
      allocate(area(ni - 1, nj - 1))
      do j = 1, nj - 1
         do i = 1, ni - 1
            area(i, j) = quad_area(self%corners(i, j))
         enddo
      enddo
   endif
   if (present(centroid)) then
      allocate(centroid(2, ni - 1, nj - 1))
      do j = 1, nj - 1
         do i = 1, ni - 1
            centroid(:, i, j) = quad_centroid(self%corners(i, j))
         enddo
      enddo
   endif
   if (present(face_i)) then
      allocate(face_i(2, ni, nj - 1))
      do j = 1, nj - 1
         do i = 1, ni
            face_i(:, i, j) = [self%v(i, j + 1) - self%v(i, j), -(self%u(i, j + 1) - self%u(i, j))]
         enddo
      enddo
   endif
   if (present(face_j)) then
      allocate(face_j(2, ni - 1, nj))
      do j = 1, nj
         do i = 1, ni - 1
            face_j(:, i, j) = [-(self%v(i + 1, j) - self%v(i, j)), self%u(i + 1, j) - self%u(i, j)]
         enddo
      enddo
   endif
   endsubroutine geometry_2d

   real(R8P) function orientation_3d(self) result(o)
   !< Handedness: +1 if the block volume (sum of the cell volumes) is >= 0, else -1.
   class(curvilinear_block_t), intent(in) :: self    !< Block.
   real(R8P)                              :: vol     !< Volume.
   integer(I4P)                           :: i, j, k !< Counters.

   vol = 0._R8P
   do k = 1, self%nk - 1
      do j = 1, self%nj - 1
         do i = 1, self%ni - 1
            vol = vol + hex_volume(self%corners(i, j, k))
         enddo
      enddo
   enddo
   o = merge(1._R8P, -1._R8P, vol >= 0._R8P)
   endfunction orientation_3d

   real(R8P) function orientation_2d(self) result(o)
   !< Handedness: +1 if the block area (sum of the cell areas) is >= 0, else -1.
   class(curvilinear_block_2d_t), intent(in) :: self !< Block.
   real(R8P)                                 :: ar   !< Area.
   integer(I4P)                              :: i, j !< Counters.

   ar = 0._R8P
   do j = 1, self%nj - 1
      do i = 1, self%ni - 1
         ar = ar + quad_area(self%corners(i, j))
      enddo
   enddo
   o = merge(1._R8P, -1._R8P, ar >= 0._R8P)
   endfunction orientation_2d

   subroutine validity_3d(self, status, min_jacobian, orientation)
   !< Certified validity of every cell (CELL_*) and the certified lower bound of det J times the block orientation.
   class(curvilinear_block_t), intent(in)            :: self             !< Block.
   integer(I4P), allocatable,  intent(out)           :: status(:,:,:)    !< CELL_* [ni-1, nj-1, nk-1].
   real(R8P),    allocatable,  intent(out), optional :: min_jacobian(:,:,:) !< Lower bound of orient det J.
   real(R8P),                  intent(in),  optional :: orientation      !< Orientation (default: the block's).
   real(R8P)                                         :: o, jm            !< Orientation, bound.
   integer(I4P)                                      :: i, j, k          !< Counters.

   o = 0._R8P ; if (present(orientation)) o = sign(1._R8P, orientation)
   if (o == 0._R8P) o = self%orientation()
   allocate(status(self%ni - 1, self%nj - 1, self%nk - 1))
   if (present(min_jacobian)) allocate(min_jacobian(self%ni - 1, self%nj - 1, self%nk - 1))
   do k = 1, self%nk - 1
      do j = 1, self%nj - 1
         do i = 1, self%ni - 1
            call hex_validity(self%corners(i, j, k), o, status(i, j, k), jm)
            if (present(min_jacobian)) min_jacobian(i, j, k) = jm
         enddo
      enddo
   enddo
   endsubroutine validity_3d

   subroutine validity_2d(self, status, min_jacobian, orientation)
   !< Exact validity of every cell (CELL_*) and the minimum of det J times the block orientation (at a corner).
   class(curvilinear_block_2d_t), intent(in)            :: self             !< Block.
   integer(I4P), allocatable,     intent(out)           :: status(:,:)      !< CELL_* [ni-1, nj-1].
   real(R8P),    allocatable,     intent(out), optional :: min_jacobian(:,:) !< min of orient det J.
   real(R8P),                     intent(in),  optional :: orientation      !< Orientation (default: the block's).
   real(R8P)                                            :: o, jm            !< Orientation, minimum.
   integer(I4P)                                         :: i, j             !< Counters.

   o = 0._R8P ; if (present(orientation)) o = sign(1._R8P, orientation)
   if (o == 0._R8P) o = self%orientation()
   allocate(status(self%ni - 1, self%nj - 1))
   if (present(min_jacobian)) allocate(min_jacobian(self%ni - 1, self%nj - 1))
   do j = 1, self%nj - 1
      do i = 1, self%ni - 1
         call quad_validity(self%corners(i, j), o, status(i, j), jm)
         if (present(min_jacobian)) min_jacobian(i, j) = jm
      enddo
   enddo
   endsubroutine validity_2d

   ! -------------------------------------------------------------------------------------------------------- location
   subroutine build_search_3d(self)
   !< Cell validity, block orientation and the hierarchy over the cell boxes (needed by the location).
   class(curvilinear_block_t), intent(inout) :: self      !< Block.
   integer(I4P),  allocatable                :: st(:,:,:) !< Validity.
   real(R8P),     allocatable                :: lo(:,:), hi(:,:) !< Cell boxes.
   real(R8P)                                 :: c(3, 8)   !< Corners.
   integer(I4P)                              :: i, j, k, n !< Counters.

   call self%exit_device ! the mapped arrays are rebuilt (issue #130)
   self%orient = self%orientation()
   call self%validity(st, orientation=self%orient)
   self%cell_status = reshape(st, [size(st)])
   allocate(lo(3, size(st)), hi(3, size(st))) ; n = 0_I4P
   do k = 1, self%nk - 1
      do j = 1, self%nj - 1
         do i = 1, self%ni - 1
            n = n + 1_I4P ; c = self%corners(i, j, k)
            lo(:, n) = minval(c, dim=2) ; hi(:, n) = maxval(c, dim=2)
         enddo
      enddo
   enddo
   call build_cell_bvh(lo, hi, self%search)
   endsubroutine build_search_3d

   subroutine build_search_2d(self)
   !< Cell validity, block orientation and the hierarchy over the cell boxes (needed by the location).
   class(curvilinear_block_2d_t), intent(inout) :: self    !< Block.
   integer(I4P),  allocatable                   :: st(:,:) !< Validity.
   real(R8P),     allocatable                   :: lo(:,:), hi(:,:) !< Cell boxes.
   real(R8P)                                    :: c(2, 4) !< Corners.
   integer(I4P)                                 :: i, j, n !< Counters.

   call self%exit_device ! the mapped arrays are rebuilt (issue #130)
   self%orient = self%orientation()
   call self%validity(st, orientation=self%orient)
   self%cell_status = reshape(st, [size(st)])
   allocate(lo(2, size(st)), hi(2, size(st))) ; n = 0_I4P
   do j = 1, self%nj - 1
      do i = 1, self%ni - 1
         n = n + 1_I4P ; c = self%corners(i, j)
         lo(:, n) = minval(c, dim=2) ; hi(:, n) = maxval(c, dim=2)
      enddo
   enddo
   call build_cell_bvh(lo, hi, self%search)
   endsubroutine build_search_2d

   subroutine locate_many_3d(self, px, py, pz, cell, xi, status, walk, start, jumps, fallbacks)
   !< Location of the points (build_search first): cell (i, j, k) (0 if outside), xi, LOC_* status. Robust path by
   !< default; walk=.true. walks from `start` (cells [3, n]) or, without it, from the previous point's cell, and
   !< returns what the robust path returns (it falls back to it whenever the walk cannot settle the answer).
   class(curvilinear_block_t), intent(in)            :: self          !< Block.
   real(R8P),                  intent(in)            :: px(:), py(:), pz(:) !< Points.
   integer(I4P), allocatable,  intent(out)           :: cell(:,:)     !< Cells [3, n].
   real(R8P),    allocatable,  intent(out)           :: xi(:,:)       !< Local coordinates [3, n].
   integer(I4P), allocatable,  intent(out)           :: status(:)     !< LOC_* [n].
   logical,                    intent(in),  optional :: walk          !< Walk from a start cell.
   integer(I4P),               intent(in),  optional :: start(:,:)    !< Start cells [3, n].
   integer(I4P),               intent(out), optional :: jumps         !< Cells crossed by the walks.
   integer(I4P),               intent(out), optional :: fallbacks     !< Points handed to the robust path.
   integer(I4P)                                      :: n, c, c0, nj, nf !< Counters.
   logical                                           :: walking, done !< Flags.

   walking = .false. ; if (present(walk)) walking = walk
   nj = 0_I4P ; nf = 0_I4P ; c = 0_I4P
   allocate(cell(3, size(px)), xi(3, size(px)), status(size(px)))
   do n = 1, size(px, kind=I4P)
      done = .false.
      if (walking) then
         c0 = c
         if (present(start)) c0 = 0_I4P
         if (present(start)) then
            if (all(start(:, n) >= 1) .and. start(1, n) < self%ni .and. start(2, n) < self%nj .and. start(3, n) < self%nk) &
               c0 = start(1, n) + (self%ni - 1_I4P) * (start(2, n) - 1_I4P + (self%nj - 1_I4P) * (start(3, n) - 1_I4P))
         endif
         if (c0 > 0) then
            call walk_3d(self, [px(n), py(n), pz(n)], c0, c, xi(:, n), done, nj)
            if (done) status(n) = LOC_INSIDE
         endif
         if (.not. done) nf = nf + 1_I4P
      endif
      if (.not. done) call locate_point_3d_oac([px(n), py(n), pz(n)], self%ni, self%nj, self%x, self%y, self%z, self%cell_status, &
                               self%search%nnode, self%search%node_lo, self%search%node_hi, self%search%left, &
                               self%search%right, self%search%first, self%search%last, self%search%order, &
                               self%search%cell_lo, self%search%cell_hi, c, xi(:, n), status(n))
      cell(:, n) = linear_to_ijk(c, self%ni, self%nj)
      if (status(n) /= LOC_INSIDE) c = 0_I4P
   enddo
   if (present(jumps)) jumps = nj
   if (present(fallbacks)) fallbacks = nf
   endsubroutine locate_many_3d

   subroutine locate_many_2d(self, pu, pv, cell, xi, status, walk, start, jumps, fallbacks)
   !< Location of the points (build_search first): cell (i, j) (0 if outside), xi, LOC_* status; walk as in 3-D.
   class(curvilinear_block_2d_t), intent(in)            :: self      !< Block.
   real(R8P),                     intent(in)            :: pu(:), pv(:) !< Points.
   integer(I4P), allocatable,     intent(out)           :: cell(:,:) !< Cells [2, n].
   real(R8P),    allocatable,     intent(out)           :: xi(:,:)   !< Local coordinates [2, n].
   integer(I4P), allocatable,     intent(out)           :: status(:) !< LOC_* [n].
   logical,                       intent(in),  optional :: walk      !< Walk from a start cell.
   integer(I4P),                  intent(in),  optional :: start(:,:) !< Start cells [2, n].
   integer(I4P),                  intent(out), optional :: jumps     !< Cells crossed by the walks.
   integer(I4P),                  intent(out), optional :: fallbacks !< Points handed to the robust path.
   integer(I4P)                                         :: n, c, c0, nj, nf !< Counters.
   logical                                              :: walking, done !< Flags.

   walking = .false. ; if (present(walk)) walking = walk
   nj = 0_I4P ; nf = 0_I4P ; c = 0_I4P
   allocate(cell(2, size(pu)), xi(2, size(pu)), status(size(pu)))
   do n = 1, size(pu, kind=I4P)
      done = .false.
      if (walking) then
         c0 = c
         if (present(start)) then
            c0 = 0_I4P
            if (all(start(:, n) >= 1) .and. start(1, n) < self%ni .and. start(2, n) < self%nj) &
               c0 = start(1, n) + (self%ni - 1_I4P) * (start(2, n) - 1_I4P)
         endif
         if (c0 > 0) then
            call walk_2d(self, [pu(n), pv(n)], c0, c, xi(:, n), done, nj)
            if (done) status(n) = LOC_INSIDE
         endif
         if (.not. done) nf = nf + 1_I4P
      endif
      if (.not. done) call locate_point_2d_oac([pu(n), pv(n)], self%ni, self%u, self%v, self%cell_status, self%orient, &
                               self%search%nnode, self%search%node_lo, self%search%node_hi, self%search%left, &
                               self%search%right, self%search%first, self%search%last, self%search%order, &
                               self%search%cell_lo, self%search%cell_hi, c, xi(:, n), status(n))
      cell(:, n) = 0_I4P
      if (c > 0) cell(:, n) = [mod(c - 1_I4P, self%ni - 1_I4P) + 1_I4P, (c - 1_I4P) / (self%ni - 1_I4P) + 1_I4P]
      if (status(n) /= LOC_INSIDE) c = 0_I4P
   enddo
   if (present(jumps)) jumps = nj
   if (present(fallbacks)) fallbacks = nf
   endsubroutine locate_many_2d

   subroutine enter_device_3d(self)
   !< Map the location arrays to the device (after build_search) until exit_device: flat vertex copies, cell
   !< validity and the hierarchy (member arrays, never self; issue #20).
   !< No-op if already mapped. A copy of a mapped block, and a mapped block overwritten by an assignment, are mapped
   !< afresh, after the old mappings that overlap their arrays are deleted (issue #130).
   class(curvilinear_block_t), intent(inout), target :: self   !< Block.
   type(device_ranges_t) :: ranges !< The arrays to map.

   if (self%get_is_on_device()) return
   call self%exit_device ! a copy of a mapped block: the flag only
   self%flat_x = reshape(self%x, [size(self%x)]) ; self%flat_y = reshape(self%y, [size(self%y)])
   self%flat_z = reshape(self%z, [size(self%z)])
   call ranges%add(c_loc(self%flat_x), size(self%flat_x), storage_size(self%flat_x))
   call ranges%add(c_loc(self%flat_y), size(self%flat_y), storage_size(self%flat_y))
   call ranges%add(c_loc(self%flat_z), size(self%flat_z), storage_size(self%flat_z))
   call ranges%add(c_loc(self%cell_status), size(self%cell_status), storage_size(self%cell_status))
   call ranges%add(c_loc(self%search%node_lo), size(self%search%node_lo), storage_size(self%search%node_lo))
   call ranges%add(c_loc(self%search%node_hi), size(self%search%node_hi), storage_size(self%search%node_hi))
   call ranges%add(c_loc(self%search%left), size(self%search%left), storage_size(self%search%left))
   call ranges%add(c_loc(self%search%right), size(self%search%right), storage_size(self%search%right))
   call ranges%add(c_loc(self%search%first), size(self%search%first), storage_size(self%search%first))
   call ranges%add(c_loc(self%search%last), size(self%search%last), storage_size(self%search%last))
   call ranges%add(c_loc(self%search%order), size(self%search%order), storage_size(self%search%order))
   call ranges%add(c_loc(self%search%cell_lo), size(self%search%cell_lo), storage_size(self%search%cell_lo))
   call ranges%add(c_loc(self%search%cell_hi), size(self%search%cell_hi), storage_size(self%search%cell_hi))
   call device_map_claim(ranges, c_loc(self%device_key))
   !$acc enter data copyin(self%flat_x, self%flat_y, self%flat_z, self%cell_status, self%search%node_lo, &
   !$acc                   self%search%node_hi, self%search%left, self%search%right, self%search%first, &
   !$acc                   self%search%last, self%search%order, self%search%cell_lo, self%search%cell_hi)
   call device_map_record(ranges, c_loc(self%device_key), self%device_key)
   self%on_device = .true.
   endsubroutine enter_device_3d

   subroutine exit_device_3d(self)
   !< Release the device copies of enter_device. No-op if not mapped; on a copy of a mapped block it only clears the flag.
   class(curvilinear_block_t), intent(inout), target :: self !< Block.

   if (self%get_is_on_device()) then
      !$acc exit data delete(self%flat_x, self%flat_y, self%flat_z, self%cell_status, self%search%node_lo, &
      !$acc                  self%search%node_hi, self%search%left, self%search%right, self%search%first, &
      !$acc                  self%search%last, self%search%order, self%search%cell_lo, self%search%cell_hi)
      call device_map_drop(self%device_key)
   endif
   call device_map_purge(c_loc(self%device_key)) ! what the object left when overwritten while mapped (issue #130)
   if (allocated(self%flat_x)) deallocate(self%flat_x, self%flat_y, self%flat_z)
   self%on_device = .false. ; self%device_key = 0_I8P
   endsubroutine exit_device_3d

   function get_is_on_device_3d(self) result(mapped)
   !< Whether `enter_device` mapped this block and the mapping is current (issue #130): false for a copy of a mapped block,
   !< and for a mapped block since overwritten by an assignment.
   class(curvilinear_block_t), intent(in), target :: self   !< Block.
   logical :: mapped !< On the device.

   mapped = .false.
   if (.not. self%on_device .or. .not. allocated(self%flat_x)) return
   mapped = device_map_holds(c_loc(self%flat_x), self%device_key)
   endfunction get_is_on_device_3d

   subroutine enter_device_2d(self)
   !< Map the location arrays to the device (after build_search) until exit_device.
   !< No-op if already mapped. A copy of a mapped block, and a mapped block overwritten by an assignment, are mapped
   !< afresh, after the old mappings that overlap their arrays are deleted (issue #130).
   class(curvilinear_block_2d_t), intent(inout), target :: self   !< Block.
   type(device_ranges_t) :: ranges !< The arrays to map.

   if (self%get_is_on_device()) return
   call self%exit_device ! a copy of a mapped block: the flag only
   self%flat_u = reshape(self%u, [size(self%u)]) ; self%flat_v = reshape(self%v, [size(self%v)])
   call ranges%add(c_loc(self%flat_u), size(self%flat_u), storage_size(self%flat_u))
   call ranges%add(c_loc(self%flat_v), size(self%flat_v), storage_size(self%flat_v))
   call ranges%add(c_loc(self%cell_status), size(self%cell_status), storage_size(self%cell_status))
   call ranges%add(c_loc(self%search%node_lo), size(self%search%node_lo), storage_size(self%search%node_lo))
   call ranges%add(c_loc(self%search%node_hi), size(self%search%node_hi), storage_size(self%search%node_hi))
   call ranges%add(c_loc(self%search%left), size(self%search%left), storage_size(self%search%left))
   call ranges%add(c_loc(self%search%right), size(self%search%right), storage_size(self%search%right))
   call ranges%add(c_loc(self%search%first), size(self%search%first), storage_size(self%search%first))
   call ranges%add(c_loc(self%search%last), size(self%search%last), storage_size(self%search%last))
   call ranges%add(c_loc(self%search%order), size(self%search%order), storage_size(self%search%order))
   call ranges%add(c_loc(self%search%cell_lo), size(self%search%cell_lo), storage_size(self%search%cell_lo))
   call ranges%add(c_loc(self%search%cell_hi), size(self%search%cell_hi), storage_size(self%search%cell_hi))
   call device_map_claim(ranges, c_loc(self%device_key))
   !$acc enter data copyin(self%flat_u, self%flat_v, self%cell_status, self%search%node_lo, self%search%node_hi, &
   !$acc                   self%search%left, self%search%right, self%search%first, self%search%last, &
   !$acc                   self%search%order, self%search%cell_lo, self%search%cell_hi)
   call device_map_record(ranges, c_loc(self%device_key), self%device_key)
   self%on_device = .true.
   endsubroutine enter_device_2d

   subroutine exit_device_2d(self)
   !< Release the device copies of enter_device. No-op if not mapped; on a copy of a mapped block it only clears the flag.
   class(curvilinear_block_2d_t), intent(inout), target :: self !< Block.

   if (self%get_is_on_device()) then
      !$acc exit data delete(self%flat_u, self%flat_v, self%cell_status, self%search%node_lo, self%search%node_hi, &
      !$acc                  self%search%left, self%search%right, self%search%first, self%search%last, &
      !$acc                  self%search%order, self%search%cell_lo, self%search%cell_hi)
      call device_map_drop(self%device_key)
   endif
   call device_map_purge(c_loc(self%device_key)) ! what the object left when overwritten while mapped (issue #130)
   if (allocated(self%flat_u)) deallocate(self%flat_u, self%flat_v)
   self%on_device = .false. ; self%device_key = 0_I8P
   endsubroutine exit_device_2d

   function get_is_on_device_2d(self) result(mapped)
   !< Whether `enter_device` mapped this block and the mapping is current (issue #130): false for a copy of a mapped block,
   !< and for a mapped block since overwritten by an assignment.
   class(curvilinear_block_2d_t), intent(in), target :: self   !< Block.
   logical :: mapped !< On the device.

   mapped = .false.
   if (.not. self%on_device .or. .not. allocated(self%flat_u)) return
   mapped = device_map_holds(c_loc(self%flat_u), self%device_key)
   endfunction get_is_on_device_2d

   subroutine locate_many_device_3d(self, px, py, pz, cell, xi, status)
   !< The robust location on the device (OpenACC; serial without it), bit-identical to `locate_many`. With
   !< enter_device done the mapped arrays are used in place (top-level pointer aliases, issue #20); otherwise the
   !< block is entered and left around the call.
   class(curvilinear_block_t), intent(inout), target :: self    !< Block.
   real(R8P),                  intent(in)            :: px(:), py(:), pz(:) !< Points.
   integer(I4P), allocatable,  intent(out)           :: cell(:,:) !< Cells [3, n].
   real(R8P),    allocatable,  intent(out)           :: xi(:,:)   !< Local coordinates [3, n].
   integer(I4P), allocatable,  intent(out)           :: status(:) !< LOC_* [n].
   real(R8P),    pointer     :: vx(:), vy(:), vz(:), nlo(:,:), nhi(:,:), clo(:,:), chi(:,:) !< Aliases.
   integer(I4P), pointer     :: cst(:), lft(:), rgt(:), fst(:), lst(:), ord(:) !< Aliases.
   real(R8P),    allocatable :: qx(:), qy(:), qz(:), xs(:,:) !< Points, results.
   integer(I4P), allocatable :: lin(:), sts(:) !< Results.
   integer(I4P)              :: n, m, ni, nj, nnode !< Counters.
   real(R8P)                 :: p3(3)       !< Point.
   logical                   :: entered     !< Entered here.

   entered = .not. self%get_is_on_device()
   if (entered) call self%enter_device
   n = size(px, kind=I4P) ; ni = self%ni ; nj = self%nj ; nnode = self%search%nnode
   vx => self%flat_x ; vy => self%flat_y ; vz => self%flat_z ; cst => self%cell_status
   nlo => self%search%node_lo ; nhi => self%search%node_hi ; lft => self%search%left ; rgt => self%search%right
   fst => self%search%first ; lst => self%search%last ; ord => self%search%order
   clo => self%search%cell_lo ; chi => self%search%cell_hi
   qx = px ; qy = py ; qz = pz
   allocate(lin(n), xs(3, n), sts(n))
   !$acc data copyin(qx, qy, qz) copyout(lin, xs, sts)
   !$acc parallel loop private(p3) present(vx, vy, vz, cst, nlo, nhi, lft, rgt, fst, lst, ord, clo, chi)
   do m = 1, n
      p3(1) = qx(m) ; p3(2) = qy(m) ; p3(3) = qz(m)
      call locate_point_3d_oac(p3, ni, nj, vx, vy, vz, cst, nnode, nlo, nhi, lft, rgt, fst, lst, ord, clo, chi, &
                               lin(m), xs(:, m), sts(m))
   enddo
   !$acc end data
   if (entered) call self%exit_device
   allocate(cell(3, n))
   do m = 1, n
      cell(:, m) = linear_to_ijk(lin(m), self%ni, self%nj)
   enddo
   call move_alloc(xs, xi) ; call move_alloc(sts, status)
   endsubroutine locate_many_device_3d

   subroutine locate_many_device_2d(self, pu, pv, cell, xi, status)
   !< The robust 2-D location on the device (OpenACC; serial without it), bit-identical to `locate_many`.
   class(curvilinear_block_2d_t), intent(inout), target :: self    !< Block.
   real(R8P),                     intent(in)            :: pu(:), pv(:) !< Points.
   integer(I4P), allocatable,     intent(out)           :: cell(:,:) !< Cells [2, n].
   real(R8P),    allocatable,     intent(out)           :: xi(:,:)   !< Local coordinates [2, n].
   integer(I4P), allocatable,     intent(out)           :: status(:) !< LOC_* [n].
   real(R8P),    pointer     :: vu(:), vv(:), nlo(:,:), nhi(:,:), clo(:,:), chi(:,:) !< Aliases.
   integer(I4P), pointer     :: cst(:), lft(:), rgt(:), fst(:), lst(:), ord(:) !< Aliases.
   real(R8P),    allocatable :: qu(:), qv(:), xs(:,:) !< Points, results.
   integer(I4P), allocatable :: lin(:), sts(:) !< Results.
   integer(I4P)              :: n, m, ni, nnode !< Counters.
   real(R8P)                 :: o, p2(2)    !< Orientation, point.
   logical                   :: entered     !< Entered here.

   entered = .not. self%get_is_on_device()
   if (entered) call self%enter_device
   n = size(pu, kind=I4P) ; ni = self%ni ; nnode = self%search%nnode ; o = self%orient
   vu => self%flat_u ; vv => self%flat_v ; cst => self%cell_status
   nlo => self%search%node_lo ; nhi => self%search%node_hi ; lft => self%search%left ; rgt => self%search%right
   fst => self%search%first ; lst => self%search%last ; ord => self%search%order
   clo => self%search%cell_lo ; chi => self%search%cell_hi
   qu = pu ; qv = pv
   allocate(lin(n), xs(2, n), sts(n))
   !$acc data copyin(qu, qv) copyout(lin, xs, sts)
   !$acc parallel loop private(p2) present(vu, vv, cst, nlo, nhi, lft, rgt, fst, lst, ord, clo, chi)
   do m = 1, n
      p2(1) = qu(m) ; p2(2) = qv(m)
      call locate_point_2d_oac(p2, ni, vu, vv, cst, o, nnode, nlo, nhi, lft, rgt, fst, lst, ord, clo, chi, &
                               lin(m), xs(:, m), sts(m))
   enddo
   !$acc end data
   if (entered) call self%exit_device
   allocate(cell(2, n)) ; cell = 0_I4P
   do m = 1, n
      if (lin(m) > 0) cell(:, m) = [mod(lin(m) - 1_I4P, ni - 1_I4P) + 1_I4P, (lin(m) - 1_I4P) / (ni - 1_I4P) + 1_I4P]
   enddo
   call move_alloc(xs, xi) ; call move_alloc(sts, status)
   endsubroutine locate_many_device_2d

   subroutine walk_3d(self, p, c0, cell, xi, done, jumps)
   !< Stencil jumping from cell c0: Newton in the current cell, then a jump towards the largest excursion of xi out of
   !< [0, 1], across abutting records of this block. On a containing cell, the tie rule is settled among the cells
   !< sharing a vertex with it. done = .false. (the robust path decides) on: a cell that is not valid, Newton not
   !< converged in a containing cell, a cycle, the step limit, a block face without an abutting record to this block,
   !< a containing cell whose xi touches the block boundary, or a neighbour that is not valid.
   class(curvilinear_block_t), intent(in)    :: self    !< Block.
   real(R8P),                  intent(in)    :: p(3)    !< Point.
   integer(I4P),               intent(in)    :: c0      !< Start cell (linear).
   integer(I4P),               intent(out)   :: cell    !< Cell (linear).
   real(R8P),                  intent(out)   :: xi(3)   !< Local coordinates.
   logical,                    intent(out)   :: done    !< The walk settled the answer.
   integer(I4P),               intent(inout) :: jumps   !< Jump counter.
   integer(I4P)                              :: ijk(3), nc(3), seen(16), step, a, d, c, best, w(3), cand(3) !< Work.
   integer(I4P)                              :: m1, m2, m3      !< Neighbour offsets.
   real(R8P)                                 :: q(3), qb(3), ex  !< Local coordinates, excursion.
   logical                                   :: conv, inside, ok !< Flags.

   done = .false. ; cell = 0_I4P ; xi = 0._R8P ; seen = 0_I4P
   nc = [self%ni - 1_I4P, self%nj - 1_I4P, self%nk - 1_I4P]
   c = c0
   do step = 1, 2_I4P * sum(nc) + 8_I4P
      if (any(seen == c)) return
      seen(mod(step - 1_I4P, 16_I4P) + 1_I4P) = c
      if (self%cell_status(c) /= CELL_VALID .and. self%cell_status(c) /= CELL_SINGULAR) return
      ijk = linear_to_ijk(c, self%ni, self%nj)
      call newton_3d_oac(self%corners(ijk(1), ijk(2), ijk(3)), p, q, conv)
      inside = all(q >= -XI_TOL) .and. all(q <= 1._R8P + XI_TOL)
      if (inside) then
         if (.not. conv) return
         ! the tie rule among the cells sharing a vertex
         do a = 1, 3
            if ((ijk(a) == 1 .and. q(a) <= XI_TOL) .or. (ijk(a) == nc(a) .and. q(a) >= 1._R8P - XI_TOL)) return
         enddo
         best = c ; xi = q
         do m3 = -1, 1
            do m2 = -1, 1
               do m1 = -1, 1
                  w = [m1, m2, m3] ; cand = ijk + w
                  if (any(cand < 1) .or. any(cand > nc)) cycle
                  d = cand(1) + nc(1) * (cand(2) - 1_I4P + nc(2) * (cand(3) - 1_I4P))
                  if (d == c) cycle
                  if (self%cell_status(d) /= CELL_VALID .and. self%cell_status(d) /= CELL_SINGULAR) return
                  if (d > best) cycle
                  call newton_3d_oac(self%corners(cand(1), cand(2), cand(3)), p, qb, ok)
                  if (all(qb >= -XI_TOL) .and. all(qb <= 1._R8P + XI_TOL)) then
                     if (.not. ok) return
                     best = d ; xi = qb
                  endif
               enddo
            enddo
         enddo
         cell = best ; done = .true. ; return
      endif
      ! jump
      a = 1_I4P ; ex = -1._R8P
      do d = 1, 3
         if (max(-q(d), q(d) - 1._R8P) > ex) then
            ex = max(-q(d), q(d) - 1._R8P) ; a = d
         endif
      enddo
      w = 0_I4P ; w(a) = merge(-1_I4P, 1_I4P, q(a) < 0._R8P)
      cand = ijk + w
      if (cand(a) < 1 .or. cand(a) > nc(a)) then
         if (.not. cross_record_3d(self, ijk, a, w(a), cand)) return
      endif
      c = cand(1) + nc(1) * (cand(2) - 1_I4P + nc(2) * (cand(3) - 1_I4P))
      jumps = jumps + 1_I4P
   enddo
   endsubroutine walk_3d

   logical function cross_record_3d(self, ijk, a, s, cand) result(ok)
   !< The cell across the block face (direction a, side s) from cell ijk, through an abutting record to this block.
   class(curvilinear_block_t), intent(in)  :: self    !< Block.
   integer(I4P),               intent(in)  :: ijk(3), a, s !< Cell, direction, side.
   integer(I4P),               intent(out) :: cand(3) !< Cell across.
   integer(I4P)                            :: f, r, v0(3), v1(3), q0(3), q1(3) !< Work.

   ok = .false. ; cand = 0_I4P
   f = 2_I4P * a - merge(1_I4P, 0_I4P, s < 0)
   v0 = ijk ; v1 = ijk + 1_I4P ; v0(a) = merge(ijk(a) - 1_I4P, ijk(a) + 1_I4P, s < 0) ; v1(a) = v0(a) + 1_I4P
   do r = 1, self%nrec
      if (self%rec(r)%kind /= TOPO_ABUT .or. self%rec(r)%face /= f .or. self%rec(r)%donor_block /= self%id) cycle
      if (any((ijk < self%rec(r)%lo .or. ijk + 1_I4P > self%rec(r)%hi) .and. [1, 2, 3] /= a)) cycle
      q0 = record_map(self%rec(r), v0) ; q1 = record_map(self%rec(r), v1)
      cand = min(q0, q1)
      ok = all(cand >= 1) .and. cand(1) < self%ni .and. cand(2) < self%nj .and. cand(3) < self%nk
      if (ok) return
   enddo
   endfunction cross_record_3d

   subroutine walk_2d(self, p, c0, cell, xi, done, jumps)
   !< The 2-D walk (as walk_3d): exact containment by orient2d, xi of outside points from the bilinear inverse.
   class(curvilinear_block_2d_t), intent(in)    :: self  !< Block.
   real(R8P),                     intent(in)    :: p(2)  !< Point.
   integer(I4P),                  intent(in)    :: c0    !< Start cell (linear).
   integer(I4P),                  intent(out)   :: cell  !< Cell (linear).
   real(R8P),                     intent(out)   :: xi(2) !< Local coordinates.
   logical,                       intent(out)   :: done  !< The walk settled the answer.
   integer(I4P),                  intent(inout) :: jumps !< Jump counter.
   integer(I4P)                                 :: ij(2), nc(2), seen(16), step, a, d, c, w(2), cand(2), cq !< Work.
   integer(I4P)                                 :: m1, m2 !< Neighbour offsets.
   real(R8P)                                    :: q(2), ex !< Local coordinates, excursion.
   integer(I4P)                                 :: st    !< Robust answer in a neighbourhood.
   logical                                      :: found, on_edge(4) !< Flags.

   done = .false. ; cell = 0_I4P ; xi = 0._R8P ; seen = 0_I4P
   nc = [self%ni - 1_I4P, self%nj - 1_I4P]
   c = c0
   do step = 1, 2_I4P * sum(nc) + 8_I4P
      if (any(seen == c)) return
      seen(mod(step - 1_I4P, 16_I4P) + 1_I4P) = c
      if (self%cell_status(c) /= CELL_VALID .and. self%cell_status(c) /= CELL_SINGULAR) return
      ij = [mod(c - 1_I4P, nc(1)) + 1_I4P, (c - 1_I4P) / nc(1) + 1_I4P]
      if (contains_2d(self, ij, p, on_edge)) then
         if ((ij(1) == 1 .and. on_edge(4)) .or. (ij(1) == nc(1) .and. on_edge(2)) .or. &
             (ij(2) == 1 .and. on_edge(1)) .or. (ij(2) == nc(2) .and. on_edge(3))) return
         ! the tie rule among the cells sharing a vertex: the first one containing p
         do m2 = -1, 1
            do m1 = -1, 1
               w = [m1, m2] ; cand = ij + w
               if (any(cand < 1) .or. any(cand > nc)) cycle
               d = cand(1) + nc(1) * (cand(2) - 1_I4P)
               if (self%cell_status(d) /= CELL_VALID .and. self%cell_status(d) /= CELL_SINGULAR) return
            enddo
         enddo
         do m2 = -1, 1
            do m1 = -1, 1
               w = [m1, m2] ; cand = ij + w
               if (any(cand < 1) .or. any(cand > nc)) cycle
               if (.not. contains_2d(self, cand, p, on_edge)) cycle
               cq = cand(1) + nc(1) * (cand(2) - 1_I4P)
               call locate_point_2d_oac(p, self%ni, self%u, self%v, self%cell_status, self%orient, &
                                        1_I4P, self%search%cell_lo(:, cq), self%search%cell_hi(:, cq), [0_I4P], [0_I4P], &
                                        [1_I4P], [1_I4P], [cq], self%search%cell_lo, self%search%cell_hi, d, xi, st)
               cell = d ; done = st == LOC_INSIDE ; return
            enddo
         enddo
         return
      endif
      call inverse_2d_oac(self%corners(ij(1), ij(2)), p, q, found)
      a = 1_I4P ; ex = -1._R8P
      do d = 1, 2
         if (max(-q(d), q(d) - 1._R8P) > ex) then
            ex = max(-q(d), q(d) - 1._R8P) ; a = d
         endif
      enddo
      if (ex <= 0._R8P) return ! inverse inside but containment false: let the robust path decide
      w = 0_I4P ; w(a) = merge(-1_I4P, 1_I4P, q(a) < 0._R8P)
      cand = ij + w
      if (cand(a) < 1 .or. cand(a) > nc(a)) then
         if (.not. cross_record_2d(self, ij, a, w(a), cand)) return
      endif
      c = cand(1) + nc(1) * (cand(2) - 1_I4P)
      jumps = jumps + 1_I4P
   enddo
   endsubroutine walk_2d

   logical function contains_2d(self, ij, p, on_edge) result(yes)
   !< Exact closed containment of p in the valid cell ij; on_edge: p on edge eta = 0, xi = 1, eta = 1, xi = 0.
   class(curvilinear_block_2d_t), intent(in)  :: self       !< Block.
   integer(I4P),                  intent(in)  :: ij(2)      !< Cell.
   real(R8P),                     intent(in)  :: p(2)       !< Point.
   logical,                       intent(out) :: on_edge(4) !< On an edge.
   real(R8P)                                  :: cc(2, 4), o(4) !< Corners, orientations.

   cc = self%corners(ij(1), ij(2))
   o(1) = self%orient * orient2d_xy(cc(1, 1), cc(2, 1), cc(1, 2), cc(2, 2), p(1), p(2))
   o(2) = self%orient * orient2d_xy(cc(1, 2), cc(2, 2), cc(1, 4), cc(2, 4), p(1), p(2))
   o(3) = self%orient * orient2d_xy(cc(1, 4), cc(2, 4), cc(1, 3), cc(2, 3), p(1), p(2))
   o(4) = self%orient * orient2d_xy(cc(1, 3), cc(2, 3), cc(1, 1), cc(2, 1), p(1), p(2))
   yes = all(o >= 0._R8P) ; on_edge = o == 0._R8P
   endfunction contains_2d

   logical function cross_record_2d(self, ij, a, s, cand) result(ok)
   !< The cell across the block edge (direction a, side s) from cell ij, through an abutting record to this block.
   class(curvilinear_block_2d_t), intent(in)  :: self    !< Block.
   integer(I4P),                  intent(in)  :: ij(2), a, s !< Cell, direction, side.
   integer(I4P),                  intent(out) :: cand(2) !< Cell across.
   integer(I4P)                               :: f, r, b, v0(3), v1(3), q0(3), q1(3) !< Work.

   ok = .false. ; cand = 0_I4P
   f = 2_I4P * a - merge(1_I4P, 0_I4P, s < 0) ; b = 3_I4P - a
   v0 = [ij(1), ij(2), 1_I4P] ; v1 = [ij(1) + 1_I4P, ij(2) + 1_I4P, 1_I4P]
   v0(a) = merge(ij(a) - 1_I4P, ij(a) + 1_I4P, s < 0) ; v1(a) = v0(a) + 1_I4P
   do r = 1, self%nrec
      if (self%rec(r)%kind /= TOPO_ABUT .or. self%rec(r)%face /= f .or. self%rec(r)%donor_block /= self%id) cycle
      if (ij(b) < self%rec(r)%lo(b) .or. ij(b) + 1_I4P > self%rec(r)%hi(b)) cycle
      q0 = record_map(self%rec(r), v0) ; q1 = record_map(self%rec(r), v1)
      cand = min(q0(1:2), q1(1:2))
      ok = all(cand >= 1) .and. cand(1) < self%ni .and. cand(2) < self%nj
      if (ok) return
   enddo
   endfunction cross_record_2d

   pure function linear_to_ijk(c, ni, nj) result(ijk)
   !< Cell (i, j, k) of the linear index c (0 -> 0).
   integer(I4P), intent(in) :: c, ni, nj !< Linear index, vertices in i, j.
   integer(I4P)             :: ijk(3)    !< Cell.

   ijk = 0_I4P
   if (c < 1) return
   ijk(1) = mod(c - 1_I4P, ni - 1_I4P) + 1_I4P
   ijk(2) = mod((c - 1_I4P) / (ni - 1_I4P), nj - 1_I4P) + 1_I4P
   ijk(3) = (c - 1_I4P) / ((ni - 1_I4P) * (nj - 1_I4P)) + 1_I4P
   endfunction linear_to_ijk

   subroutine locate_in_blocks(blocks, px, py, pz, block, cell, xi, status)
   !< Location over a set of blocks (each with build_search done): the first block whose cell contains the point
   !< (LOC_INSIDE) wins; else the first block with another status than LOC_OUTSIDE.
   type(curvilinear_block_t),  intent(in)  :: blocks(:)     !< Blocks.
   real(R8P),                  intent(in)  :: px(:), py(:), pz(:) !< Points.
   integer(I4P), allocatable,  intent(out) :: block(:)      !< Block [n] (0 if outside every block).
   integer(I4P), allocatable,  intent(out) :: cell(:,:)     !< Cells [3, n].
   real(R8P),    allocatable,  intent(out) :: xi(:,:)       !< Local coordinates [3, n].
   integer(I4P), allocatable,  intent(out) :: status(:)     !< LOC_* [n].
   integer(I4P), allocatable               :: bc(:,:), bs(:) !< One block's results.
   real(R8P),    allocatable               :: bx(:,:)       !< One block's xi.
   integer(I4P)                            :: b, n          !< Counters.

   allocate(block(size(px)), cell(3, size(px)), xi(3, size(px)), status(size(px)))
   block = 0_I4P ; cell = 0_I4P ; xi = 0._R8P ; status = LOC_OUTSIDE
   do b = 1, size(blocks, kind=I4P)
      call blocks(b)%locate_many(px, py, pz, bc, bx, bs)
      do n = 1, size(px, kind=I4P)
         if (status(n) == LOC_INSIDE .or. bs(n) == LOC_OUTSIDE) cycle
         if (status(n) /= LOC_OUTSIDE .and. bs(n) /= LOC_INSIDE) cycle
         block(n) = b ; cell(:, n) = bc(:, n) ; xi(:, n) = bx(:, n) ; status(n) = bs(n)
      enddo
   enddo
   endsubroutine locate_in_blocks

   subroutine locate_in_blocks_2d(blocks, pu, pv, block, cell, xi, status)
   !< Location over a set of 2-D blocks (each with build_search done), as `locate_in_blocks`.
   type(curvilinear_block_2d_t), intent(in)  :: blocks(:)   !< Blocks.
   real(R8P),                    intent(in)  :: pu(:), pv(:) !< Points.
   integer(I4P), allocatable,    intent(out) :: block(:)    !< Block [n] (0 if outside every block).
   integer(I4P), allocatable,    intent(out) :: cell(:,:)   !< Cells [2, n].
   real(R8P),    allocatable,    intent(out) :: xi(:,:)     !< Local coordinates [2, n].
   integer(I4P), allocatable,    intent(out) :: status(:)   !< LOC_* [n].
   integer(I4P), allocatable                 :: bc(:,:), bs(:) !< One block's results.
   real(R8P),    allocatable                 :: bx(:,:)     !< One block's xi.
   integer(I4P)                              :: b, n        !< Counters.

   allocate(block(size(pu)), cell(2, size(pu)), xi(2, size(pu)), status(size(pu)))
   block = 0_I4P ; cell = 0_I4P ; xi = 0._R8P ; status = LOC_OUTSIDE
   do b = 1, size(blocks, kind=I4P)
      call blocks(b)%locate_many(pu, pv, bc, bx, bs)
      do n = 1, size(pu, kind=I4P)
         if (status(n) == LOC_INSIDE .or. bs(n) == LOC_OUTSIDE) cycle
         if (status(n) /= LOC_OUTSIDE .and. bs(n) /= LOC_INSIDE) cycle
         block(n) = b ; cell(:, n) = bc(:, n) ; xi(:, n) = bx(:, n) ; status(n) = bs(n)
      enddo
   enddo
   endsubroutine locate_in_blocks_2d

   ! -------------------------------------------------------------------------------------------------------- stencils
   subroutine stencils_3d(self, cell, xi, q, nodes, weights, status, order_matched, reduce, xi_matched)
   !< Tensor-product Lagrange stencils of width q on the vertices, per located point (cell, xi): nodes [3, q^3, n]
   !< (vertex indices of this block, beyond a face mapped through its abutting or periodic records to this block),
   !< weights [q^3, n] (unused slots: weight 0), STENCIL_* status. Centred, shifted one-sided at a physical boundary
   !< (reduce=.true.: narrowed first). order_matched (default .true.): for a width > 2, xi is recomputed by Newton on
   !< the isoparametric map of the stencil's own vertices, from the trilinear xi.
   class(curvilinear_block_t), intent(in)            :: self           !< Block.
   integer(I4P),               intent(in)            :: cell(:,:)      !< Cells [3, n] (0: not located).
   real(R8P),                  intent(in)            :: xi(:,:)        !< Local coordinates [3, n].
   integer(I4P),               intent(in)            :: q              !< Width (2..STENCIL_MAX).
   integer(I4P), allocatable,  intent(out)           :: nodes(:,:,:)   !< Nodes [3, q^3, n].
   real(R8P),    allocatable,  intent(out)           :: weights(:,:)   !< Weights [q^3, n].
   integer(I4P), allocatable,  intent(out)           :: status(:)      !< STENCIL_* [n].
   logical,                    intent(in),  optional :: order_matched  !< Order-matched xi (default .true.).
   logical,                    intent(in),  optional :: reduce         !< Narrow instead of shifting.
   real(R8P),    allocatable,  intent(out), optional :: xi_matched(:,:) !< Index coordinates s = i + xi used [3, n].
   integer(I4P)                                      :: n, qq(3), st0(3), a, m1, m2, m3, slot, it, nv(3) !< Work.
   integer(I4P)                                      :: nd(3, STENCIL_MAX, STENCIL_MAX, STENCIL_MAX) !< Mapped nodes.
   real(R8P)                                         :: sh(3, STENCIL_MAX, STENCIL_MAX, STENCIL_MAX) !< Their shifts.
   real(R8P)                                         :: sc(3), w(STENCIL_MAX, 3), dw(STENCIL_MAX, 3), p(3), x(3), jac(3, 3) !< Work.
   real(R8P)                                         :: r(3), d(3), det, wt !< Newton.
   logical                                           :: om, red, ok, marked(3) !< Flags.

   om = .true. ; if (present(order_matched)) om = order_matched
   red = .false. ; if (present(reduce)) red = reduce
   nv = [self%ni, self%nj, self%nk]
   allocate(nodes(3, q ** 3, size(cell, 2)), weights(q ** 3, size(cell, 2)), status(size(cell, 2)))
   nodes = 1_I4P ; weights = 0._R8P ; status = STENCIL_FAILED
   if (present(xi_matched)) then
      allocate(xi_matched(3, size(cell, 2))) ; xi_matched = 0._R8P
   endif
   if (q < 2 .or. q > STENCIL_MAX) return
   do n = 1, size(cell, 2, I4P)
      if (any(cell(:, n) < 1)) cycle
      qq = q ; status(n) = STENCIL_CENTRED
      do a = 1, 3
         st0(a) = centred_start(cell(a, n), xi(a, n), qq(a))
      enddo
      do it = 1, 4
         call map_tensor_3d(self, st0, qq, nd, sh, marked)
         if (.not. any(marked)) exit
         do a = 1, 3
            if (.not. marked(a)) cycle
            if (red) then
               do while (qq(a) > 2 .and. (st0(a) < 1 .or. st0(a) + qq(a) - 1 > nv(a)))
                  qq(a) = qq(a) - 1_I4P ; st0(a) = centred_start(cell(a, n), xi(a, n), qq(a))
               enddo
               if (qq(a) < q) status(n) = STENCIL_REDUCED
            endif
            qq(a) = min(qq(a), nv(a))
            if (st0(a) < 1 .or. st0(a) + qq(a) - 1 > nv(a)) then
               st0(a) = max(1_I4P, min(st0(a), nv(a) - qq(a) + 1_I4P))
               if (status(n) == STENCIL_CENTRED) status(n) = STENCIL_SHIFTED
            endif
         enddo
      enddo
      if (any(marked)) then
         status(n) = STENCIL_FAILED ; cycle
      endif
      sc = real(cell(:, n), R8P) + xi(:, n)
      if (om .and. any(qq > 2)) then
         p = trilinear_point(self%corners(cell(1, n), cell(2, n), cell(3, n)), xi(:, n))
         do it = 1, 20
            do a = 1, 3
               call lagrange_weights(qq(a), st0(a), sc(a), w(:, a), dw(:, a))
            enddo
            x = 0._R8P ; jac = 0._R8P
            do m3 = 1, qq(3)
               do m2 = 1, qq(2)
                  do m1 = 1, qq(1)
                     r = [self%x(nd(1, m1, m2, m3), nd(2, m1, m2, m3), nd(3, m1, m2, m3)), &
                          self%y(nd(1, m1, m2, m3), nd(2, m1, m2, m3), nd(3, m1, m2, m3)), &
                          self%z(nd(1, m1, m2, m3), nd(2, m1, m2, m3), nd(3, m1, m2, m3))] - sh(:, m1, m2, m3)
                     x = x + w(m1, 1) * w(m2, 2) * w(m3, 3) * r
                     jac(:, 1) = jac(:, 1) + dw(m1, 1) * w(m2, 2) * w(m3, 3) * r
                     jac(:, 2) = jac(:, 2) + w(m1, 1) * dw(m2, 2) * w(m3, 3) * r
                     jac(:, 3) = jac(:, 3) + w(m1, 1) * w(m2, 2) * dw(m3, 3) * r
                  enddo
               enddo
            enddo
            r = x - p
            det = jac(1, 1) * (jac(2, 2) * jac(3, 3) - jac(3, 2) * jac(2, 3)) &
                + jac(2, 1) * (jac(3, 2) * jac(1, 3) - jac(1, 2) * jac(3, 3)) &
                + jac(3, 1) * (jac(1, 2) * jac(2, 3) - jac(2, 2) * jac(1, 3))
            if (det == 0._R8P) exit
            d(1) = (r(1) * (jac(2, 2) * jac(3, 3) - jac(3, 2) * jac(2, 3)) + r(2) * (jac(3, 2) * jac(1, 3) - &
                    jac(1, 2) * jac(3, 3)) + r(3) * (jac(1, 2) * jac(2, 3) - jac(2, 2) * jac(1, 3))) / det
            d(2) = (jac(1, 1) * (r(2) * jac(3, 3) - r(3) * jac(2, 3)) + jac(2, 1) * (r(3) * jac(1, 3) - &
                    r(1) * jac(3, 3)) + jac(3, 1) * (r(1) * jac(2, 3) - r(2) * jac(1, 3))) / det
            d(3) = (jac(1, 1) * (jac(2, 2) * r(3) - jac(3, 2) * r(2)) + jac(2, 1) * (jac(3, 2) * r(1) - &
                    jac(1, 2) * r(3)) + jac(3, 1) * (jac(1, 2) * r(2) - jac(2, 2) * r(1))) / det
            sc = sc - d
            if (maxval(abs(d)) <= 1e-14_R8P * maxval(abs(sc))) exit
         enddo
      endif
      do a = 1, 3
         call lagrange_weights(qq(a), st0(a), sc(a), w(:, a))
      enddo
      slot = 0_I4P
      do m3 = 1, qq(3)
         do m2 = 1, qq(2)
            do m1 = 1, qq(1)
               slot = slot + 1_I4P ; wt = w(m1, 1) * w(m2, 2) * w(m3, 3)
               nodes(:, slot, n) = nd(:, m1, m2, m3) ; weights(slot, n) = wt
            enddo
         enddo
      enddo
      if (present(xi_matched)) xi_matched(:, n) = sc
   enddo
   endsubroutine stencils_3d

   subroutine map_tensor_3d(self, st0, qq, nd, sh, marked)
   !< Map every node of the tensor stencil into the block (through records to this block); marked(a): a node beyond
   !< a face of direction a without a record.
   class(curvilinear_block_t), intent(in)  :: self      !< Block.
   integer(I4P),               intent(in)  :: st0(3), qq(3) !< Starts, widths.
   integer(I4P),               intent(out) :: nd(:,:,:,:) !< Mapped nodes [3, q, q, q].
   real(R8P),                  intent(out) :: sh(:,:,:,:) !< Coordinate shifts of the mapped nodes.
   logical,                    intent(out) :: marked(3) !< Directions to shift.
   integer(I4P)                            :: m1, m2, m3, a !< Counters.
   logical                                 :: ok        !< Mapped.

   marked = .false.
   do m3 = 1, qq(3)
      do m2 = 1, qq(2)
         do m1 = 1, qq(1)
            nd(:, m1, m2, m3) = st0 + [m1, m2, m3] - 1_I4P
            call map_vertex_3d(self, nd(:, m1, m2, m3), sh(:, m1, m2, m3), ok, a)
            if (.not. ok) marked(a) = .true.
         enddo
      enddo
   enddo
   endsubroutine map_tensor_3d

   subroutine map_vertex_3d(self, m, shift, ok, bad)
   !< Map the vertex index m into the block through the records to this block (up to three crossings); shift: the
   !< donor coordinates minus the shift give the node's position (periodic translations); bad: the direction that
   !< could not be crossed.
   class(curvilinear_block_t), intent(in)    :: self   !< Block.
   integer(I4P),               intent(inout) :: m(3)   !< Vertex index.
   real(R8P),                  intent(out)   :: shift(3) !< Accumulated translation.
   logical,                    intent(out)   :: ok     !< Mapped.
   integer(I4P),               intent(out)   :: bad    !< Direction not crossed.
   integer(I4P)                              :: nv(3), it, a, f, r, b !< Work.
   logical                                   :: crossed !< A record applied.

   nv = [self%ni, self%nj, self%nk] ; shift = 0._R8P ; ok = .true. ; bad = 0_I4P
   do it = 1, 3
      a = 0_I4P
      do b = 1, 3
         if (m(b) < 1 .or. m(b) > nv(b)) then
            a = b ; exit
         endif
      enddo
      if (a == 0) return
      f = 2_I4P * a - merge(1_I4P, 0_I4P, m(a) < 1)
      crossed = .false.
      do r = 1, self%nrec
         associate(rc => self%rec(r))
            if ((rc%kind /= TOPO_ABUT .and. rc%kind /= TOPO_PERIODIC) .or. rc%face /= f .or. rc%donor_block /= self%id) &
               cycle
            if (any((m < rc%lo .or. m > rc%hi) .and. [1, 2, 3] /= a)) cycle
            m = record_map(rc, m)
            if (rc%kind == TOPO_PERIODIC) shift = shift + rc%translation
            crossed = .true.
         endassociate
         exit
      enddo
      if (.not. crossed) then
         ok = .false. ; bad = a ; return
      endif
   enddo
   ok = all(m >= 1 .and. m <= nv)
   if (.not. ok) bad = maxloc(merge(1, 0, m < 1 .or. m > nv), dim=1)
   endsubroutine map_vertex_3d

   subroutine stencils_2d(self, cell, xi, q, nodes, weights, status, order_matched, reduce, xi_matched)
   !< The 2-D stencils (as stencils_3d): nodes [2, q^2, n], weights [q^2, n].
   class(curvilinear_block_2d_t), intent(in)            :: self           !< Block.
   integer(I4P),                  intent(in)            :: cell(:,:)      !< Cells [2, n] (0: not located).
   real(R8P),                     intent(in)            :: xi(:,:)        !< Local coordinates [2, n].
   integer(I4P),                  intent(in)            :: q              !< Width (2..STENCIL_MAX).
   integer(I4P), allocatable,     intent(out)           :: nodes(:,:,:)   !< Nodes [2, q^2, n].
   real(R8P),    allocatable,     intent(out)           :: weights(:,:)   !< Weights [q^2, n].
   integer(I4P), allocatable,     intent(out)           :: status(:)      !< STENCIL_* [n].
   logical,                       intent(in),  optional :: order_matched  !< Order-matched xi (default .true.).
   logical,                       intent(in),  optional :: reduce         !< Narrow instead of shifting.
   real(R8P),    allocatable,     intent(out), optional :: xi_matched(:,:) !< Index coordinates used [2, n].
   integer(I4P)                                         :: n, qq(2), st0(2), a, m1, m2, slot, it, nv(2) !< Work.
   integer(I4P)                                         :: nd(2, STENCIL_MAX, STENCIL_MAX) !< Mapped nodes.
   real(R8P)                                            :: sh(2, STENCIL_MAX, STENCIL_MAX) !< Their shifts.
   real(R8P)                                            :: sc(2), w(STENCIL_MAX, 2), dw(STENCIL_MAX, 2), p(2), x(2) !< Work.
   real(R8P)                                            :: jac(2, 2), r(2), det !< Newton.
   logical                                              :: om, red, marked(2) !< Flags.

   om = .true. ; if (present(order_matched)) om = order_matched
   red = .false. ; if (present(reduce)) red = reduce
   nv = [self%ni, self%nj]
   allocate(nodes(2, q ** 2, size(cell, 2)), weights(q ** 2, size(cell, 2)), status(size(cell, 2)))
   nodes = 1_I4P ; weights = 0._R8P ; status = STENCIL_FAILED
   if (present(xi_matched)) then
      allocate(xi_matched(2, size(cell, 2))) ; xi_matched = 0._R8P
   endif
   if (q < 2 .or. q > STENCIL_MAX) return
   do n = 1, size(cell, 2, I4P)
      if (any(cell(:, n) < 1)) cycle
      qq = q ; status(n) = STENCIL_CENTRED
      do a = 1, 2
         st0(a) = centred_start(cell(a, n), xi(a, n), qq(a))
      enddo
      do it = 1, 4
         call map_tensor_2d(self, st0, qq, nd, sh, marked)
         if (.not. any(marked)) exit
         do a = 1, 2
            if (.not. marked(a)) cycle
            if (red) then
               do while (qq(a) > 2 .and. (st0(a) < 1 .or. st0(a) + qq(a) - 1 > nv(a)))
                  qq(a) = qq(a) - 1_I4P ; st0(a) = centred_start(cell(a, n), xi(a, n), qq(a))
               enddo
               if (qq(a) < q) status(n) = STENCIL_REDUCED
            endif
            qq(a) = min(qq(a), nv(a))
            if (st0(a) < 1 .or. st0(a) + qq(a) - 1 > nv(a)) then
               st0(a) = max(1_I4P, min(st0(a), nv(a) - qq(a) + 1_I4P))
               if (status(n) == STENCIL_CENTRED) status(n) = STENCIL_SHIFTED
            endif
         enddo
      enddo
      if (any(marked)) then
         status(n) = STENCIL_FAILED ; cycle
      endif
      sc = real(cell(:, n), R8P) + xi(:, n)
      if (om .and. any(qq > 2)) then
         p = bilinear_point(self%corners(cell(1, n), cell(2, n)), xi(:, n))
         do it = 1, 20
            do a = 1, 2
               call lagrange_weights(qq(a), st0(a), sc(a), w(:, a), dw(:, a))
            enddo
            x = 0._R8P ; jac = 0._R8P
            do m2 = 1, qq(2)
               do m1 = 1, qq(1)
                  r = [self%u(nd(1, m1, m2), nd(2, m1, m2)), self%v(nd(1, m1, m2), nd(2, m1, m2))] - sh(:, m1, m2)
                  x = x + w(m1, 1) * w(m2, 2) * r
                  jac(:, 1) = jac(:, 1) + dw(m1, 1) * w(m2, 2) * r
                  jac(:, 2) = jac(:, 2) + w(m1, 1) * dw(m2, 2) * r
               enddo
            enddo
            r = x - p
            det = jac(1, 1) * jac(2, 2) - jac(1, 2) * jac(2, 1)
            if (det == 0._R8P) exit
            r = [(jac(2, 2) * r(1) - jac(1, 2) * r(2)) / det, (-jac(2, 1) * r(1) + jac(1, 1) * r(2)) / det]
            sc = sc - r
            if (maxval(abs(r)) <= 1e-14_R8P * maxval(abs(sc))) exit
         enddo
      endif
      do a = 1, 2
         call lagrange_weights(qq(a), st0(a), sc(a), w(:, a))
      enddo
      slot = 0_I4P
      do m2 = 1, qq(2)
         do m1 = 1, qq(1)
            slot = slot + 1_I4P
            nodes(:, slot, n) = nd(:, m1, m2) ; weights(slot, n) = w(m1, 1) * w(m2, 2)
         enddo
      enddo
      if (present(xi_matched)) xi_matched(:, n) = sc
   enddo
   endsubroutine stencils_2d

   subroutine map_tensor_2d(self, st0, qq, nd, sh, marked)
   !< Map every node of the 2-D tensor stencil into the block (see map_tensor_3d).
   class(curvilinear_block_2d_t), intent(in)  :: self      !< Block.
   integer(I4P),                  intent(in)  :: st0(2), qq(2) !< Starts, widths.
   integer(I4P),                  intent(out) :: nd(:,:,:) !< Mapped nodes [2, q, q].
   real(R8P),                     intent(out) :: sh(:,:,:) !< Coordinate shifts.
   logical,                       intent(out) :: marked(2) !< Directions to shift.
   integer(I4P)                               :: m1, m2, a, m(3), nv(2), it, f, r, b !< Work.
   real(R8P)                                  :: shift(2) !< Translation.
   logical                                    :: crossed, ok !< Flags.

   marked = .false. ; nv = [self%ni, self%nj]
   do m2 = 1, qq(2)
      do m1 = 1, qq(1)
         m = [st0(1) + m1 - 1_I4P, st0(2) + m2 - 1_I4P, 1_I4P] ; shift = 0._R8P ; ok = .true.
         do it = 1, 2
            a = 0_I4P
            do b = 1, 2
               if (m(b) < 1 .or. m(b) > nv(b)) then
                  a = b ; exit
               endif
            enddo
            if (a == 0) exit
            f = 2_I4P * a - merge(1_I4P, 0_I4P, m(a) < 1)
            crossed = .false.
            do r = 1, self%nrec
               associate(rc => self%rec(r))
                  if ((rc%kind /= TOPO_ABUT .and. rc%kind /= TOPO_PERIODIC) .or. rc%face /= f .or. &
                      rc%donor_block /= self%id) cycle
                  if (m(3 - a) < rc%lo(3 - a) .or. m(3 - a) > rc%hi(3 - a)) cycle
                  m = record_map(rc, m)
                  if (rc%kind == TOPO_PERIODIC) shift = shift + rc%translation(1:2)
                  crossed = .true.
               endassociate
               exit
            enddo
            if (.not. crossed) then
               ok = .false. ; marked(a) = .true. ; exit
            endif
         enddo
         if (ok .and. any(m(1:2) < 1 .or. m(1:2) > nv)) then
            ok = .false. ; marked(maxloc(merge(1, 0, m(1:2) < 1 .or. m(1:2) > nv), dim=1)) = .true.
         endif
         nd(:, m1, m2) = m(1:2) ; sh(:, m1, m2) = shift
         if (.not. ok) nd(:, m1, m2) = 1_I4P
      enddo
   enddo
   endsubroutine map_tensor_2d

   ! --------------------------------------------------------------------------------------------------------- quality
   subroutine quality_3d(self, skewness, orthogonality, aspect, warp, min_jacobian)
   !< Cell quality metrics [ni-1, nj-1, nk-1] (definitions in fossil_block_geometry): equiangle skewness; orthogonality =
   !< min over the six faces of cos(outward area vector, d), d from the cell centroid to the neighbour's (to the face's
   !< vertex mean on the block boundary); aspect ratio; warp (degrees); min_jacobian = certified lower bound of det J
   !< (times the orientation) over the mean det J (the volume).
   class(curvilinear_block_t), intent(in)            :: self               !< Block.
   real(R8P), allocatable,     intent(out), optional :: skewness(:,:,:)    !< Equiangle skewness.
   real(R8P), allocatable,     intent(out), optional :: orthogonality(:,:,:) !< Orthogonality.
   real(R8P), allocatable,     intent(out), optional :: aspect(:,:,:)      !< Aspect ratio.
   real(R8P), allocatable,     intent(out), optional :: warp(:,:,:)        !< Warp (degrees).
   real(R8P), allocatable,     intent(out), optional :: min_jacobian(:,:,:) !< Scaled certified min det J.
   real(R8P), allocatable                            :: vol(:,:,:), cen(:,:,:,:), fi(:,:,:,:), fj(:,:,:,:), fk(:,:,:,:)
   real(R8P), allocatable                            :: jm(:,:,:)          !< Bounds.
   integer(I4P), allocatable                         :: st(:,:,:)          !< Validity.
   real(R8P)                                         :: c(3, 8), sk, asp, wp, o, area(3), d(3), cosmin !< Work.
   integer(I4P)                                      :: i, j, k, f, a, nc(3), nb(3) !< Counters.

   nc = [self%ni - 1_I4P, self%nj - 1_I4P, self%nk - 1_I4P] ; o = self%orientation()
   if (present(skewness)) allocate(skewness(nc(1), nc(2), nc(3)))
   if (present(aspect)) allocate(aspect(nc(1), nc(2), nc(3)))
   if (present(warp)) allocate(warp(nc(1), nc(2), nc(3)))
   if (present(skewness) .or. present(aspect) .or. present(warp)) then
      do k = 1, nc(3)
         do j = 1, nc(2)
            do i = 1, nc(1)
               call hex_shape_metrics(self%corners(i, j, k), sk, asp, wp)
               if (present(skewness)) skewness(i, j, k) = sk
               if (present(aspect)) aspect(i, j, k) = asp
               if (present(warp)) warp(i, j, k) = wp
            enddo
         enddo
      enddo
   endif
   if (present(min_jacobian)) then
      call self%geometry(volume=vol) ; call self%validity(st, jm, orientation=o)
      min_jacobian = jm / max(o * vol, tiny(1._R8P))
   endif
   if (present(orthogonality)) then
      call self%geometry(centroid=cen, face_i=fi, face_j=fj, face_k=fk)
      allocate(orthogonality(nc(1), nc(2), nc(3)))
      do k = 1, nc(3)
         do j = 1, nc(2)
            do i = 1, nc(1)
               c = self%corners(i, j, k) ; cosmin = 1._R8P
               do f = 1, 6
                  a = (f + 1_I4P) / 2_I4P
                  select case(f)
                  case(1) ; area = -fi(:, i, j, k)
                  case(2) ; area = fi(:, i + 1, j, k)
                  case(3) ; area = -fj(:, i, j, k)
                  case(4) ; area = fj(:, i, j + 1, k)
                  case(5) ; area = -fk(:, i, j, k)
                  case(6) ; area = fk(:, i, j, k + 1)
                  endselect
                  area = o * area
                  nb = [i, j, k] ; nb(a) = nb(a) + merge(-1_I4P, 1_I4P, mod(f, 2_I4P) == 1_I4P)
                  if (nb(a) >= 1 .and. nb(a) <= nc(a)) then
                     d = cen(:, nb(1), nb(2), nb(3)) - cen(:, i, j, k)
                  else
                     d = 0.25_R8P * (c(:, HEX_FACES(1, f)) + c(:, HEX_FACES(2, f)) + c(:, HEX_FACES(3, f)) + &
                                     c(:, HEX_FACES(4, f))) - cen(:, i, j, k)
                  endif
                  if (norm2(area) > 0._R8P .and. norm2(d) > 0._R8P) &
                     cosmin = min(cosmin, dot_product(area, d) / (norm2(area) * norm2(d)))
               enddo
               orthogonality(i, j, k) = cosmin
            enddo
         enddo
      enddo
   endif
   endsubroutine quality_3d

   subroutine quality_2d(self, skewness, orthogonality, aspect, min_jacobian)
   !< Cell quality metrics [ni-1, nj-1] as quality_3d (edges for faces; min_jacobian = min corner det J / area).
   class(curvilinear_block_2d_t), intent(in)            :: self               !< Block.
   real(R8P), allocatable,        intent(out), optional :: skewness(:,:)      !< Equiangle skewness.
   real(R8P), allocatable,        intent(out), optional :: orthogonality(:,:) !< Orthogonality.
   real(R8P), allocatable,        intent(out), optional :: aspect(:,:)        !< Aspect ratio.
   real(R8P), allocatable,        intent(out), optional :: min_jacobian(:,:)  !< Scaled min det J.
   real(R8P), allocatable                               :: ar(:,:), cen(:,:,:), ei(:,:,:), ej(:,:,:), jm(:,:) !< Geometry.
   integer(I4P), allocatable                            :: st(:,:)            !< Validity.
   integer(I4P), parameter                              :: EDGE(2, 4) = reshape([1, 3, 2, 4, 1, 2, 3, 4], [2, 4]) !< -i, +i, -j, +j.
   real(R8P)                                            :: c(2, 4), sk, asp, o, nrm(2), d(2), cosmin !< Work.
   integer(I4P)                                         :: i, j, f, a, nc(2), nb(2) !< Counters.

   nc = [self%ni - 1_I4P, self%nj - 1_I4P] ; o = self%orientation()
   if (present(skewness)) allocate(skewness(nc(1), nc(2)))
   if (present(aspect)) allocate(aspect(nc(1), nc(2)))
   if (present(skewness) .or. present(aspect)) then
      do j = 1, nc(2)
         do i = 1, nc(1)
            call quad_shape_metrics(self%corners(i, j), sk, asp)
            if (present(skewness)) skewness(i, j) = sk
            if (present(aspect)) aspect(i, j) = asp
         enddo
      enddo
   endif
   if (present(min_jacobian)) then
      call self%geometry(area=ar) ; call self%validity(st, jm, orientation=o)
      min_jacobian = jm / max(o * ar, tiny(1._R8P))
   endif
   if (present(orthogonality)) then
      call self%geometry(centroid=cen, face_i=ei, face_j=ej)
      allocate(orthogonality(nc(1), nc(2)))
      do j = 1, nc(2)
         do i = 1, nc(1)
            c = self%corners(i, j) ; cosmin = 1._R8P
            do f = 1, 4
               a = (f + 1_I4P) / 2_I4P
               select case(f)
               case(1) ; nrm = -ei(:, i, j)
               case(2) ; nrm = ei(:, i + 1, j)
               case(3) ; nrm = -ej(:, i, j)
               case(4) ; nrm = ej(:, i, j + 1)
               endselect
               nrm = o * nrm
               nb = [i, j] ; nb(a) = nb(a) + merge(-1_I4P, 1_I4P, mod(f, 2_I4P) == 1_I4P)
               if (nb(a) >= 1 .and. nb(a) <= nc(a)) then
                  d = cen(:, nb(1), nb(2)) - cen(:, i, j)
               else
                  d = 0.5_R8P * (c(:, EDGE(1, f)) + c(:, EDGE(2, f))) - cen(:, i, j)
               endif
               if (norm2(nrm) > 0._R8P .and. norm2(d) > 0._R8P) &
                  cosmin = min(cosmin, dot_product(nrm, d) / (norm2(nrm) * norm2(d)))
            enddo
            orthogonality(i, j) = cosmin
         enddo
      enddo
   endif
   endsubroutine quality_2d

   ! ------------------------------------------------------------------------------------------------------- detection
   subroutine detect_topology(blocks, tolerance, translations)
   !< Propose the topology records of a set of 3-D blocks (appended to each block's records).
   type(curvilinear_block_t), intent(inout)        :: blocks(:)         !< Blocks.
   real(R8P),                 intent(in), optional :: tolerance         !< Coincidence in the max norm (default exact).
   real(R8P),                 intent(in), optional :: translations(:,:) !< Periodic translations [3, nt].
   type(vx_t),          allocatable                :: vx(:)             !< Work copies.
   type(topo_record_t), allocatable                :: found(:)          !< Records found.
   integer(I4P),        allocatable                :: owner(:)          !< Their blocks.
   integer(I4P)                                    :: b, r              !< Counters.

   allocate(vx(size(blocks)))
   do b = 1, size(blocks, kind=I4P)
      blocks(b)%id = b
      vx(b)%n = [blocks(b)%ni, blocks(b)%nj, blocks(b)%nk]
      allocate(vx(b)%c(3, vx(b)%n(1), vx(b)%n(2), vx(b)%n(3)))
      vx(b)%c(1,:,:,:) = blocks(b)%x ; vx(b)%c(2,:,:,:) = blocks(b)%y ; vx(b)%c(3,:,:,:) = blocks(b)%z
   enddo
   call detect_core(vx, 3_I4P, tolerance, translations, found, owner)
   do r = 1, size(found, kind=I4P)
      call blocks(owner(r))%add_record(found(r))
   enddo
   endsubroutine detect_topology

   subroutine detect_topology_2d(blocks, tolerance, translations)
   !< Propose the topology records of a set of 2-D blocks (appended to each block's records).
   type(curvilinear_block_2d_t), intent(inout)        :: blocks(:)         !< Blocks.
   real(R8P),                    intent(in), optional :: tolerance         !< Coincidence in the max norm (default exact).
   real(R8P),                    intent(in), optional :: translations(:,:) !< Periodic translations [2, nt].
   type(vx_t),          allocatable                   :: vx(:)             !< Work copies.
   type(topo_record_t), allocatable                   :: found(:)          !< Records found.
   integer(I4P),        allocatable                   :: owner(:)          !< Their blocks.
   real(R8P),           allocatable                   :: t3(:,:)           !< Translations in 3-D.
   integer(I4P)                                       :: b, r              !< Counters.

   allocate(vx(size(blocks)))
   do b = 1, size(blocks, kind=I4P)
      blocks(b)%id = b
      vx(b)%n = [blocks(b)%ni, blocks(b)%nj, 1_I4P]
      allocate(vx(b)%c(3, vx(b)%n(1), vx(b)%n(2), 1))
      vx(b)%c(1,:,:,1) = blocks(b)%u ; vx(b)%c(2,:,:,1) = blocks(b)%v ; vx(b)%c(3,:,:,1) = 0._R8P
   enddo
   if (present(translations)) then
      allocate(t3(3, size(translations, 2))) ; t3 = 0._R8P ; t3(1:2,:) = translations(1:2,:)
      call detect_core(vx, 2_I4P, tolerance, t3, found, owner)
   else
      call detect_core(vx, 2_I4P, tolerance, found=found, owner=owner)
   endif
   do r = 1, size(found, kind=I4P)
      call blocks(owner(r))%add_record(found(r))
   enddo
   endsubroutine detect_topology_2d

   subroutine detect_core(vx, dm, tolerance, translations, found, owner)
   !< Detection on work copies: singular faces, then abutting ranges, then periodic ranges per translation (+ and -).
   type(vx_t),                       intent(in)           :: vx(:)             !< Blocks.
   integer(I4P),                     intent(in)           :: dm                !< Dimension.
   real(R8P),                        intent(in), optional :: tolerance         !< Coincidence tolerance.
   real(R8P),                        intent(in), optional :: translations(:,:) !< Translations [3, nt].
   type(topo_record_t), allocatable, intent(out)          :: found(:)          !< Records.
   integer(I4P),        allocatable, intent(out)          :: owner(:)          !< Their blocks.
   type(bv_t)                                             :: bv                !< Boundary vertices.
   type(topo_record_t)                                    :: rec               !< A record.
   logical,             allocatable                       :: covered(:,:,:)    !< Covered vertices of a face.
   real(R8P)                                              :: tol, shift(3)     !< Tolerance, translation.
   integer(I4P)                                           :: b, f, a, pass, nt !< Counters.

   tol = 0._R8P ; if (present(tolerance)) tol = max(tolerance, 0._R8P)
   nt = 0_I4P ; if (present(translations)) nt = size(translations, 2, I4P)
   allocate(found(0), owner(0))
   call boundary_vertices(vx, dm, bv)
   do b = 1, size(vx, kind=I4P)
      do f = 1, 2_I4P * dm
         call face_cover(vx(b)%n, f, covered)
         ! singular: every vertex line along an in-face direction collapses
         do a = 1, dm
            if (a == (f + 1_I4P) / 2_I4P) cycle
            if (face_collapses(vx(b), f, a, tol)) then
               rec = topo_record_t()
               rec%kind = TOPO_SINGULAR ; rec%face = f ; rec%collapsed = a
               call face_range(vx(b)%n, f, rec%lo, rec%hi)
               found = [found, rec] ; owner = [owner, b]
               covered = .true.
            endif
         enddo
         do pass = 0, 2_I4P * nt
            shift = 0._R8P
            if (pass > 0) shift = translations(:, (pass + 1_I4P) / 2_I4P) * merge(1._R8P, -1._R8P, mod(pass, 2_I4P) == 1)
            call face_ranges(vx, dm, bv, tol, b, f, shift, pass > 0, covered, found, owner)
         enddo
      enddo
   enddo
   endsubroutine detect_core

   subroutine face_ranges(vx, dm, bv, tol, b, f, shift, periodic, covered, found, owner)
   !< Abutting (periodic) ranges of face f of block b: seeds in index order, each grown to its largest rectangle.
   type(vx_t),                       intent(in)    :: vx(:)          !< Blocks.
   integer(I4P),                     intent(in)    :: dm, b, f       !< Dimension, block, face.
   type(bv_t),                       intent(in)    :: bv             !< Boundary vertices.
   real(R8P),                        intent(in)    :: tol, shift(3)  !< Tolerance, translation.
   logical,                          intent(in)    :: periodic       !< Periodic pass.
   logical,             allocatable, intent(inout) :: covered(:,:,:) !< Covered vertices (face bounds).
   type(topo_record_t), allocatable, intent(inout) :: found(:)       !< Records.
   integer(I4P),        allocatable, intent(inout) :: owner(:)       !< Their blocks.
   type(topo_record_t)                             :: rec            !< Record.
   integer(I4P)                                    :: lo(3), hi(3), p(3), i, j, k !< Work.
   logical                                         :: ok             !< Seed accepted.

   call face_range(vx(b)%n, f, lo, hi)
   do k = lo(3), hi(3)
      do j = lo(2), hi(2)
         do i = lo(1), hi(1)
            if (covered(i, j, k)) cycle
            p = [i, j, k]
            call seed_record(vx, dm, bv, tol, b, f, p, shift, rec, ok)
            if (.not. ok) cycle
            call grow_record(vx, dm, tol, b, f, shift, rec)
            if (count(rec%hi(1:dm) > rec%lo(1:dm)) < dm - 1_I4P) cycle ! a range without a cell face
            covered(rec%lo(1):rec%hi(1), rec%lo(2):rec%hi(2), rec%lo(3):rec%hi(3)) = .true.
            rec%kind = merge(TOPO_PERIODIC, TOPO_ABUT, periodic) ; rec%translation = shift
            found = [found, rec] ; owner = [owner, b]
         enddo
      enddo
   enddo
   endsubroutine face_ranges

   subroutine seed_record(vx, dm, bv, tol, b, f, p, shift, rec, ok)
   !< Transform seeded at vertex p of face f: unique image of p and of one face neighbour per in-face direction.
   type(vx_t),          intent(in)  :: vx(:)          !< Blocks.
   integer(I4P),        intent(in)  :: dm, b, f, p(3) !< Dimension, block, face, vertex.
   type(bv_t),          intent(in)  :: bv             !< Boundary vertices.
   real(R8P),           intent(in)  :: tol, shift(3)  !< Tolerance, translation.
   type(topo_record_t), intent(out) :: rec            !< Record (transform, begin, donor).
   logical,             intent(out) :: ok             !< Seed accepted.
   integer(I4P)                     :: t(4), tn(4), nd, a, s, c, dd(3), used(3), nb, side_a, side_b, e !< Work.
   logical                          :: uniq           !< Unique image.

   ok = .false. ; rec = topo_record_t()
   call unique_image(vx, bv, tol, b, p, shift, t, uniq)
   if (.not. uniq) return
   nd = (f + 1_I4P) / 2_I4P
   used = 0_I4P ; rec%transform = [1, 2, 3]
   do a = 1, dm
      if (a == nd) cycle
      dd = 0_I4P
      do s = 1, -1, -2
         e = p(a) + s
         if (e < 1 .or. e > vx(b)%n(a)) cycle
         dd(a) = s
         call unique_image(vx, bv, tol, b, p + dd, shift, tn, uniq)
         if (.not. uniq .or. tn(1) /= t(1)) cycle
         if (count(tn(2:4) /= t(2:4)) /= 1 .or. sum(abs(tn(2:4) - t(2:4))) /= 1) cycle
         do c = 1, 3
            if (tn(1 + c) /= t(1 + c)) exit
         enddo
         if (any(used == c)) cycle
         used(a) = c ; rec%transform(a) = c * s * (tn(1 + c) - t(1 + c))
         exit
      enddo
      if (used(a) == 0_I4P) return
   enddo
   ! donor normal: the direction no in-face direction maps to
   nb = 0_I4P
   do c = 1, dm
      if (all(used /= c)) nb = c
   enddo
   if (nb == 0_I4P) return
   if (t(1 + nb) == 1_I4P) then
      side_b = 1_I4P
   elseif (t(1 + nb) == vx(t(1))%n(nb)) then
      side_b = 2_I4P
   else
      return
   endif
   side_a = 2_I4P - mod(f, 2_I4P)
   rec%transform(nd) = nb * merge(1_I4P, -1_I4P, side_a /= side_b)
   if (dm == 2_I4P) rec%transform(3) = 3_I4P
   rec%face = f ; rec%donor_block = t(1) ; rec%donor_face = 2_I4P * (nb - 1_I4P) + side_b
   rec%begin = p ; rec%donor_begin = t(2:4) ; rec%lo = p ; rec%hi = p
   ok = .true.
   endsubroutine seed_record

   subroutine grow_record(vx, dm, tol, b, f, shift, rec)
   !< Grow the record's range, one line at a time on each side, while every vertex of the new line maps onto a
   !< coincident vertex (inside the donor, not onto itself).
   type(vx_t),          intent(in)    :: vx(:)         !< Blocks.
   integer(I4P),        intent(in)    :: dm, b, f      !< Dimension, block, face.
   real(R8P),           intent(in)    :: tol, shift(3) !< Tolerance, translation.
   type(topo_record_t), intent(inout) :: rec           !< Record.
   integer(I4P)                       :: a, s, nd, lo(3), hi(3) !< Work.
   logical                            :: grown         !< A side moved.

   nd = (f + 1_I4P) / 2_I4P
   grown = .true.
   do while (grown)
      grown = .false.
      do a = 1, dm
         if (a == nd) cycle
         do s = -1, 1, 2
            lo = rec%lo ; hi = rec%hi
            if (s < 0) then
               if (lo(a) == 1_I4P) cycle
               lo(a) = lo(a) - 1_I4P ; hi(a) = lo(a)
            else
               if (hi(a) == vx(b)%n(a)) cycle
               hi(a) = hi(a) + 1_I4P ; lo(a) = hi(a)
            endif
            if (line_maps(vx, tol, b, shift, rec, lo, hi)) then
               if (s < 0) then
                  rec%lo(a) = lo(a)
               else
                  rec%hi(a) = hi(a)
               endif
               grown = .true.
            endif
         enddo
      enddo
   enddo
   endsubroutine grow_record

   logical function line_maps(vx, tol, b, shift, rec, lo, hi) result(ok)
   !< Every vertex of the range [lo, hi] maps onto a coincident donor vertex, other than itself.
   type(vx_t),          intent(in) :: vx(:)          !< Blocks.
   real(R8P),           intent(in) :: tol, shift(3)  !< Tolerance, translation.
   integer(I4P),        intent(in) :: b, lo(3), hi(3) !< Block, range.
   type(topo_record_t), intent(in) :: rec            !< Record.
   integer(I4P)                    :: i, j, k, q(3)  !< Work.

   ok = .false.
   do k = lo(3), hi(3)
      do j = lo(2), hi(2)
         do i = lo(1), hi(1)
            q = record_map(rec, [i, j, k])
            if (any(q < 1) .or. any(q > vx(rec%donor_block)%n)) return
            if (rec%donor_block == b .and. all(q == [i, j, k])) return
            if (.not. coincide(vx(b)%c(:, i, j, k) + shift, vx(rec%donor_block)%c(:, q(1), q(2), q(3)), tol)) return
         enddo
      enddo
   enddo
   ok = .true.
   endfunction line_maps

   subroutine unique_image(vx, bv, tol, b, p, shift, t, uniq)
   !< The boundary vertices coinciding with vertex p of block b moved by shift, other than p itself: unique or not.
   type(vx_t),   intent(in)  :: vx(:)          !< Blocks.
   type(bv_t),   intent(in)  :: bv             !< Boundary vertices.
   real(R8P),    intent(in)  :: tol, shift(3)  !< Tolerance, translation.
   integer(I4P), intent(in)  :: b, p(3)        !< Block, vertex.
   integer(I4P), intent(out) :: t(4)           !< The image [block, i, j, k].
   logical,      intent(out) :: uniq           !< Exactly one image.
   real(R8P)                 :: c(3)           !< Moved point.
   integer(I4P)              :: e, first, n    !< Work.

   t = 0_I4P ; n = 0_I4P
   c = vx(b)%c(:, p(1), p(2), p(3)) + shift
   first = lower_bound(bv%xs, c(1) - tol)
   do e = first, bv%m
      if (bv%xs(e) > c(1) + tol) exit
      if (bv%id(1, e) == b .and. all(bv%id(2:4, e) == p)) cycle
      if (.not. coincide(c, vx(bv%id(1, e))%c(:, bv%id(2, e), bv%id(3, e), bv%id(4, e)), tol)) cycle
      if (n > 0 .and. all(bv%id(:, e) == t)) cycle
      n = n + 1_I4P ; t = bv%id(:, e)
      if (n > 1) exit
   enddo
   uniq = n == 1_I4P
   endsubroutine unique_image

   logical function face_collapses(v, f, a, tol) result(yes)
   !< Every vertex line of face f along direction a has coincident vertices.
   type(vx_t),   intent(in) :: v          !< Block.
   integer(I4P), intent(in) :: f, a       !< Face, direction.
   real(R8P),    intent(in) :: tol        !< Tolerance.
   integer(I4P)             :: lo(3), hi(3), i, j, k, q(3) !< Work.

   yes = .false.
   if (v%n(a) < 2) return
   call face_range(v%n, f, lo, hi)
   hi(a) = hi(a) - 1_I4P
   do k = lo(3), hi(3)
      do j = lo(2), hi(2)
         do i = lo(1), hi(1)
            q = [i, j, k] ; q(a) = q(a) + 1_I4P
            if (.not. coincide(v%c(:, i, j, k), v%c(:, q(1), q(2), q(3)), tol)) return
         enddo
      enddo
   enddo
   yes = .true.
   endfunction face_collapses

   pure subroutine face_range(n, f, lo, hi)
   !< Vertex range of face f.
   integer(I4P), intent(in)  :: n(3), f    !< Vertices per direction, face.
   integer(I4P), intent(out) :: lo(3), hi(3) !< Range.
   integer(I4P)              :: nd         !< Normal direction.

   nd = (f + 1_I4P) / 2_I4P
   lo = 1_I4P ; hi = n
   if (mod(f, 2_I4P) == 1_I4P) then
      hi(nd) = 1_I4P
   else
      lo(nd) = n(nd)
   endif
   endsubroutine face_range

   subroutine face_cover(n, f, covered)
   !< Covered flags of face f, all false.
   integer(I4P),         intent(in)  :: n(3), f      !< Vertices per direction, face.
   logical, allocatable, intent(out) :: covered(:,:,:) !< Flags over the whole block index box (face slice used).
   integer(I4P)                      :: lo(3), hi(3) !< Range.

   call face_range(n, f, lo, hi)
   allocate(covered(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3))) ; covered = .false.
   endsubroutine face_cover

   pure logical function coincide(p, q, tol) result(yes)
   !< Coincidence in the max norm (exact when tol = 0).
   real(R8P), intent(in) :: p(3), q(3), tol !< Points, tolerance.

   if (tol > 0._R8P) then
      yes = maxval(abs(p - q)) <= tol
   else
      yes = all(p == q)
   endif
   endfunction coincide

   subroutine boundary_vertices(vx, dm, bv)
   !< Every boundary vertex once (block, i, j, k), sorted by x (ties by y, z, then identity).
   type(vx_t),   intent(in)  :: vx(:)  !< Blocks.
   integer(I4P), intent(in)  :: dm     !< Dimension.
   type(bv_t),   intent(out) :: bv     !< Sorted boundary vertices.
   integer(I4P), allocatable :: ids(:,:), perm(:), tmp(:) !< Work.
   real(R8P),    allocatable :: key(:,:) !< Sort keys.
   integer(I4P)              :: b, i, j, k, m, nb !< Counters.
   logical                   :: on   !< On the boundary.

   nb = 0_I4P
   do b = 1, size(vx, kind=I4P)
      nb = nb + product(vx(b)%n) - product(max(vx(b)%n(1:dm) - 2_I4P, 0_I4P))
   enddo
   allocate(ids(4, nb), key(3, nb)) ; m = 0_I4P
   do b = 1, size(vx, kind=I4P)
      do k = 1, vx(b)%n(3)
         do j = 1, vx(b)%n(2)
            do i = 1, vx(b)%n(1)
               on = i == 1 .or. i == vx(b)%n(1) .or. j == 1 .or. j == vx(b)%n(2)
               if (dm == 3_I4P) on = on .or. k == 1 .or. k == vx(b)%n(3)
               if (.not. on) cycle
               m = m + 1_I4P ; ids(:, m) = [b, i, j, k] ; key(:, m) = vx(b)%c(:, i, j, k)
            enddo
         enddo
      enddo
   enddo
   allocate(perm(m), tmp(m)) ; perm = [(i, i = 1, m)]
   call merge_sort(key, ids, perm, tmp, 1_I4P, m)
   bv%m = m ; bv%id = ids(:, perm) ; bv%xs = key(1, perm)
   endsubroutine boundary_vertices

   recursive subroutine merge_sort(key, ids, perm, tmp, lo, hi)
   !< Stable merge sort of perm(lo:hi) by (key, ids).
   real(R8P),    intent(in)    :: key(:,:)  !< Keys [3, m].
   integer(I4P), intent(in)    :: ids(:,:)  !< Identities [4, m].
   integer(I4P), intent(inout) :: perm(:), tmp(:) !< Permutation, work.
   integer(I4P), intent(in)    :: lo, hi    !< Range.
   integer(I4P)                :: mid, a, b, o !< Work.

   if (hi <= lo) return
   mid = (lo + hi) / 2_I4P
   call merge_sort(key, ids, perm, tmp, lo, mid)
   call merge_sort(key, ids, perm, tmp, mid + 1_I4P, hi)
   a = lo ; b = mid + 1_I4P ; o = lo
   do while (a <= mid .and. b <= hi)
      if (precedes(key(:, perm(b)), ids(:, perm(b)), key(:, perm(a)), ids(:, perm(a)))) then
         tmp(o) = perm(b) ; b = b + 1_I4P
      else
         tmp(o) = perm(a) ; a = a + 1_I4P
      endif
      o = o + 1_I4P
   enddo
   do while (a <= mid)
      tmp(o) = perm(a) ; a = a + 1_I4P ; o = o + 1_I4P
   enddo
   do while (b <= hi)
      tmp(o) = perm(b) ; b = b + 1_I4P ; o = o + 1_I4P
   enddo
   perm(lo:hi) = tmp(lo:hi)
   endsubroutine merge_sort

   pure logical function precedes(ka, ia, kb, ib) result(yes)
   !< Lexicographic order of (key, identity).
   real(R8P),    intent(in) :: ka(3), kb(3) !< Keys.
   integer(I4P), intent(in) :: ia(4), ib(4) !< Identities.
   integer(I4P)             :: d            !< Component.

   do d = 1, 3
      if (ka(d) /= kb(d)) then
         yes = ka(d) < kb(d) ; return
      endif
   enddo
   do d = 1, 4
      if (ia(d) /= ib(d)) then
         yes = ia(d) < ib(d) ; return
      endif
   enddo
   yes = .false.
   endfunction precedes

   pure integer(I4P) function lower_bound(xs, v) result(e)
   !< First entry with xs(e) >= v (size + 1 if none).
   real(R8P), intent(in) :: xs(:) !< Sorted values.
   real(R8P), intent(in) :: v     !< Value.
   integer(I4P)          :: lo, hi, mid !< Bisection.

   lo = 1_I4P ; hi = size(xs, kind=I4P) + 1_I4P
   do while (lo < hi)
      mid = (lo + hi) / 2_I4P
      if (xs(mid) < v) then
         lo = mid + 1_I4P
      else
         hi = mid
      endif
   enddo
   e = lo
   endfunction lower_bound
endmodule fossil_curvilinear_block
