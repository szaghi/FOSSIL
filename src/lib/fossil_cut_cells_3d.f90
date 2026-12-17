!< FOSSIL, 3-D cut cells of a surface on a rectilinear block (issue #40 steps 4-5).
module fossil_cut_cells_3d
!< FOSSIL, 3-D cut cells of a surface on a rectilinear block (issue #40 steps 4-5).
!<
!< Faces (step 4). The solid part of every cell face of the block is a 2-D problem: the section of
!< the surface by the grid plane (`slice_surface` with `on_plane_low`: the plane at x_i + eps, a
!< vertex on it counts as below, the rule of the line crossings and of the 2-D cut cells), cut by
!< the 2-D cut-cell machinery on the block of the two other axes. Each grid plane is sliced once,
!< so the two cells that share a face see the same fluid fraction and centroid.
!<
!< In-plane axes follow `slice_surface` (cyclic): planes x = x_i are cut on (y, z), planes y = y_j on
!< (z, x), planes z = z_k on (x, y). The crossing points of the sections are canonical rounded
!< constructions; decisions on them are made on those rounded coordinates, the same in every
!< kernel. A face whose section does not close (an open surface) is flagged.
!<
!< Cells (step 5). Every triangle is clipped to every cell it overlaps (Sutherland-Hodgman with the
!< same rule: a point on the plane x_i belongs to the cell below it, the crossing points canonical),
!< by the x, y, z planes in turn, except a facet nearly parallel to a y or z plane (`flat_axis`), clipped
!< along that axis first (issue #107: its rounded crossings fell onto the plane, against the section).
!< The solid volume and first moments of S n C follow from the divergence theorem over the boundary
!< of S n C: the clipped triangles (outward normal of the solid) and the solid parts of the six cell
!< faces (outward normal of the cell, areas from the faces above): V = 1/3 oint x . n dA,
!< M_x = 1/2 oint x^2 n_x dA, ..., each cell in coordinates local to its lower corner (no loss of
!< accuracy far from the origin). The fluid volume, centroid and the wetted area, centroid and
!< normal integral follow. A cell with a face not closed is flagged and gets no measures.
!<
!< Pieces (issue #40). The connected fluid pieces of every cell, by a union-find over the parts of
!< the boundary of the fluid: the clipped wall polygons (with on-plane flags from the coordinates: a
!< vertex on a cell plane lies on that face, two flags of two axes put it on a cell edge) and the fluid
!< intervals of the 12 cell edges. Since issue #70 the corner states are the exact parities of the
!< perturbed nodes (`edge_fractions`) and the piercings of an edge its exact crossings under the global
!< perturbation (`tri_line_hit_oac`, kept when `line_crossing_before` puts them between the perturbed
!< corners), so the states alternate from one corner to the other; crossings at one rounded position are
!< reordered by that alternation. Before #70 the piercings were the polygon vertices on the edge, one per
!< incident facet at a mesh edge or vertex on it, and lattice bodies flagged up to 38 cells each.
!< Joins: polygons sharing a vertex (the clipped points of a shared mesh edge are bit-identical),
!< a piercing with the fluid interval next to it, the fluid intervals at a fluid corner, and a solid
!< island traced on a face (a loop of wall polygon edges on the face that touches no cell edge, the
!< fluid outside it) with the nearest trace, or the fluid interval of the face edge, a ray in +u
!< from its rightmost point reaches. Every set that touches the cell boundary is the outer boundary
!< of one fluid piece; a closed wall set inside the cell adds a piece only if it bounds a void
!< (negative solid volume). So a passage narrower than the cell (the fluid on the cell boundary in
!< two disks joined inside) is one piece, and a thin plate across the cell gives two. The count needs
!< a closed surface in the cell: a cell that a boundary edge of the mesh (an edge of one facet)
!< overlaps, a cell whose fraction is outside [0, 1] (an open surface corrupts the parity of the
!< faces beyond the cells it flags), a cell without triangles whose fraction is not 0 or 1, and a
!< cell whose edge states do not close get -1. A surface on the high plane of a cell lies inside that cell, so the open face
!< bounds a zero-volume fluid piece there (as in 2-D).
!<
!< Piece measures (issue #40). Per piece: fluid volume and centroid, wetted area, centroid and
!< normal integral, and the fluid fraction of each of the six cell faces (`piece_*`, the pieces of
!< a cell at first_piece .. first_piece + pieces - 1). Walls: the divergence-theorem terms of every
!< clipped polygon go to its set. Faces: Green's theorem per set over the fluid edge intervals and
!< the trace segments, oriented by the polygon winding (fluid on the left on a high face, on the right
!< on a low face). Volume and moments follow from the high faces and the walls. An inclusion (a closed
!< wall set of positive solid volume) goes to the set around it, found by a +x ray. A single-piece
!< cell takes the cell totals; zero-volume pieces are kept, with their volume (0), for a solver to drop.
!< Traces are read on the perturbed face plane (issue #70): a polygon lying in the face plane bounds the
!< fluid only if its solid lies beyond the face, and then not along the cell edges (the edge intervals
!< carry the boundary there); a facet ending on the face plane counts there only if the facet across its
!< edge on the plane crosses it. A multi-piece cell is trusted only if its split closes (`split_closes`:
!< face sums equal the plane sections, volumes add up, every piece closes per axis), else -1: on 1.57
!< million cells of lattice bodies 19 remain (947 before #70), where a facet touches the cell along a
!< segment of a cell edge only, so its trace on the face is missing.
!<
!< Kernels (issue #100). The cells are per-cell kernels on plain arrays (the `!$acc routine seq` form of #20, for the
!< device in WP2 step 3c): `cell_totals_3d` (clipped triangles and totals, a gather over the cell's candidates),
!< `cell_pieces_3d` (pieces and measures, count then fill, on a workspace slice sized by `cell_pieces_sizes` from the
!< cell's candidates and edge piercings), `single_piece_3d`. The candidates are binned by bounding box, then kept only if
!< the box-triangle test says they touch the cell (`cell_candidates_3d`); the exact edge piercings come from
!< `cell_piercings` (exact orient3d). Moments, quadrature and the links' intervals take the same kernels.
!< `cut_cells_3d_device` (WP2 step 3c) runs them on the device, with `cell_piercings`, the node states and edge
!< fractions (`edge_fractions_dev`: one thread per grid line, the crossings sorted as `surface%line_crossings`) and the
!< prefix sums there; the candidates, the open cells and the slicing stay on the host; no moments, quadrature (the links
!< since step 5, the labelled wall terms since #109 WP2 step 05).
use, intrinsic :: iso_c_binding,   only : c_loc
use, intrinsic :: iso_fortran_env, only : stderr => error_unit
use fossil_device_map, only : device_ranges_t, device_map_claim, device_map_drop, device_map_holds, device_map_purge, &
   device_map_record
use fossil_aabb_node_object,   only : aabb_node_object
use fossil_aabb_tree_object,   only : facet_distance_payload, AABB_TREE_SAH_BVH
use fossil_box_predicates,     only : box_triangle_overlap
use fossil_box_query,          only : box_tolerance
use fossil_curve_object,       only : curve_object, cut_cells_2d_t, cut_cells_2d_blocks_t, cut_cells_device_many
use fossil_curve_slice,        only : slice_planes_t, slice_planes_prepare, slice_surface_plane, slice_surface_planes, &
                                     slice_triangles_layout, slice_triangles_kernel
use fossil_cut_cells_2d,       only : chunk_offsets_dev, cut_cell_2d_walk, cut_cell_2d_one_sizes, cut_cell_2d_one_count
use fossil_cut_graph,          only : cut_links_t, links_face_id, links_face_bases, links_piece_count_3d, &
                                      links_piece_fill_3d, cut_links_reset, links_take
use fossil_cut_moments,        only : MOMENTS_MAX, mono_count, mono_exponents, triangle_moments, segment_green_moments, &
                                      cell_moments, tet_rule, triangle_rule, tensor_rule
use fossil_facet_object,       only : facet_object
use fossil_line_query,         only : line_crossing_before, tri_line_hit_oac, bvh_line_crossings_oac, bvh_line_count_oac
use fossil_predicates,         only : orient2d_xy
use fossil_rigid_pose,         only : rigid_pose_t, to_world
use fossil_surface_stl_object, only : surface_stl_object, STATUS_OK, STATUS_INVALID_INPUT
use penf,                      only : I4P, I8P, R8P

implicit none
private
public :: cut_cells_3d_t, cut_cells_3d, cut_cells_3d_device, cut_cells_3d_sections, cut_cells_3d_reset
! the wall terms of a cut, labelled by piece and facet (issue #106 step 3: the smallest faces of an overset interface)
public :: cut_walls_3d_t, cut_walls_reset
! the clipped polygon of one wall term, for the exact moment of a linear pressure (#109 WP2 step 05, `fossil_cut_loads`)
public :: cut_wall_polygon_3d
! the device stages (issue #100 step 3c), public for the benches and the twin test (not re-exported by `fossil`)
public :: cut_cells_3d_nodes_device
! the node states alone on the host (the twin of `cut_cells_3d_nodes_device`), for the ghost points (#109 WP1 step 03)
public :: cut_cells_3d_nodes
! the node states left on the device for the resident closure table (#109 WP1 step 04)
public :: cut_cells_3d_nodes_present
! the node states on a tree given as arrays, device and host (#109 WP1 step 06: the posed closure table)
public :: cut_cells_3d_nodes_tree_present, cut_cells_3d_nodes_tree
! the inputs of the piece links (issue #100 step 5), for the link stage and the benches (not re-exported by `fossil`)
public :: cut_link_inputs_3d_t, cut_cells_3d_link_inputs_device, cut_cells_3d_link_inputs, link_inputs_reset
! the piece links on the device (issue #100 step 5), the stage of `cut_cells_3d_device(..., links=)`, for the benches
public :: cut_links_3d_device
! one cell at a pose with its pieces' boundary features, for the piece map of a time step (issue #102 step 2)
public :: cut_cell_3d_pieces, cut_cell_3d_totals, cut_cell_3d_face
! their one-cell kernels on a workspace, for the piece map on the device (issue #105)
public :: cut_cell_3d_one_sizes, cut_cell_3d_one_count, cut_cell_3d_one_pieces, cut_cell_3d_one_totals
public :: cut_cell_3d_face_sizes, cut_cell_3d_face_count, cut_cell_3d_face_measures

integer(I4P), parameter :: MONO2_MAX = 15_I4P !< mono_count(2, MOMENTS_MAX): moments per face, at most.
integer(I4P), parameter :: MONO3_MAX = 35_I4P !< mono_count(3, MOMENTS_MAX): moments per piece, at most.
real(R8P),    parameter :: FLAT_TAU = 1.e-3_R8P !< Slope below which a facet is clipped along its flat axis first (#107).
integer(I4P), parameter :: SCAN_CHUNK = 64_I4P !< Entries per chunk of the device prefix sums (`scan_dev`, #100).
integer(I4P), parameter :: CK_NONE = 0_I4P, CK_EMPTY = 1_I4P, CK_QUIET = 2_I4P, CK_CUT = 3_I4P !< Cell kinds (the
                                                     !< `K_*` of `cut_pieces_3d`), device path (#100 step 3c).

type :: cut_cells_3d_t
   !< Cut-cell geometry of a 3-D block (fluid = outside the solid).
   !<
   !< Resident on the device (issue #100 step 3c). `cut_cells_3d_device(..., resident=.true.)` leaves the outputs
   !< mapped (OpenACC unstructured data) and never writes their host copies (the faces' neither since step 4): until
   !< `update_host` the host arrays hold garbage (nx, ny, nz, np, moments_order are set). `on_device` says so. The mapped outputs
   !< are the face arrays (face_x/_y/_z, their centroids, pieces and closed flags), alpha, centroid, wet_area,
   !< wet_centroid, wet_normal, closed, pieces, first_piece, the piece arrays piece_cell, piece_volume, piece_centroid,
   !< piece_wet_area, piece_wet_centroid, piece_wet_normal, piece_face, node_in and, if computed, edge_x/_y/_z (moments,
   !< quadrature and links are host-only); of an alpha-only cut (`alpha_only`: alpha allocated, face_x not), alpha
   !< alone. A device consumer reads them through pointer aliases with `present` (the #20
   !< rule: member arrays, never the object). `enter_device` maps a host result, `update_host` brings the device values
   !< back, `exit_device` releases the device copies (call it before a resident cut goes out of scope or is
   !< deallocated). Every routine that writes a cut (`cut_cells_3d`, `cut_cells_3d_device`, `cut_cells_3d_sections`,
   !< `cut_coarsen_3d`) releases it first (`cut_cells_3d_reset`). A routine that reads one on the host needs
   !< `update_host` first. A copy `b = a` of a resident cut is not resident: the type-bound procedures recognise it
   !< (`device_key`, its mapping in `fossil_device_map`). Built without OpenACC the procedures only set the flag.
   integer(I4P)              :: nx = 0_I4P, ny = 0_I4P, nz = 0_I4P !< Cells.
   real(R8P),    allocatable :: face_x(:,:,:)      !< Fluid fraction of the faces x = x_i [nx+1, ny, nz].
   real(R8P),    allocatable :: face_y(:,:,:)      !< Fluid fraction of the faces y = y_j [nx, ny+1, nz].
   real(R8P),    allocatable :: face_z(:,:,:)      !< Fluid fraction of the faces z = z_k [nx, ny, nz+1].
   real(R8P),    allocatable :: face_x_centroid(:,:,:,:) !< Fluid centroid of the x faces [3, nx+1, ny, nz].
   real(R8P),    allocatable :: face_y_centroid(:,:,:,:) !< Fluid centroid of the y faces [3, nx, ny+1, nz].
   real(R8P),    allocatable :: face_z_centroid(:,:,:,:) !< Fluid centroid of the z faces [3, nx, ny, nz+1].
   integer(I4P), allocatable :: face_x_pieces(:,:,:) !< Fluid pieces of the x faces.
   integer(I4P), allocatable :: face_y_pieces(:,:,:) !< Fluid pieces of the y faces.
   integer(I4P), allocatable :: face_z_pieces(:,:,:) !< Fluid pieces of the z faces.
   logical,      allocatable :: face_x_closed(:,:,:) !< The x face section closed.
   logical,      allocatable :: face_y_closed(:,:,:) !< The y face section closed.
   logical,      allocatable :: face_z_closed(:,:,:) !< The z face section closed.
   real(R8P),    allocatable :: alpha(:,:,:)        !< Fluid volume fraction [nx, ny, nz] (-1 if not closed).
   real(R8P),    allocatable :: centroid(:,:,:,:)   !< Fluid centroid [3, nx, ny, nz].
   real(R8P),    allocatable :: wet_area(:,:,:)     !< Wetted area [nx, ny, nz].
   real(R8P),    allocatable :: wet_centroid(:,:,:,:) !< Wetted centroid [3, nx, ny, nz].
   real(R8P),    allocatable :: wet_normal(:,:,:,:) !< Integral of the outward (solid to fluid) normal over the wall [3, ...].
   logical,      allocatable :: closed(:,:,:)       !< All six faces of the cell closed.
   integer(I4P), allocatable :: pieces(:,:,:)       !< Fluid pieces per cell [nx, ny, nz] (-1 if not closed).
   integer(I4P), allocatable :: first_piece(:,:,:)  !< Index of the first piece of the cell [nx, ny, nz].
   integer(I4P)              :: np = 0_I4P          !< Pieces in the block.
   integer(I4P), allocatable :: piece_cell(:,:)     !< Cell of each piece [3, np].
   real(R8P),    allocatable :: piece_volume(:)     !< Fluid volume of each piece [np].
   real(R8P),    allocatable :: piece_centroid(:,:) !< Fluid centroid of each piece [3, np] (cell centre if no volume).
   real(R8P),    allocatable :: piece_wet_area(:)   !< Wetted area of each piece [np].
   real(R8P),    allocatable :: piece_wet_centroid(:,:) !< Wetted centroid of each piece [3, np].
   real(R8P),    allocatable :: piece_wet_normal(:,:) !< Outward (solid to fluid) normal integral of each piece [3, np].
   real(R8P),    allocatable :: piece_face(:,:)     !< Fluid fraction of the cell faces per piece [6 (-x, +x, -y, +y, -z, +z), np].
   real(R8P),    allocatable :: edge_x(:,:,:)       !< Fluid fraction of the cell edges along x [nx, ny+1, nz+1] (issue #70,
                                                    !< with `edges=.true.`; edge_y, edge_z likewise).
   real(R8P),    allocatable :: edge_y(:,:,:)       !< Fluid fraction of the cell edges along y [nx+1, ny, nz+1].
   real(R8P),    allocatable :: edge_z(:,:,:)       !< Fluid fraction of the cell edges along z [nx+1, ny+1, nz].
   logical,      allocatable :: node_in(:,:,:)      !< Grid node inside the solid [nx+1, ny+1, nz+1] (perturbed, exact).
   integer(I4P)              :: moments_order = 0_I4P !< Order of the moments computed (issue #70; 0: none).
   real(R8P),    allocatable :: piece_moments(:,:)  !< int X^a Y^b Z^c dV of each piece [mono_count(3, p), np].
   real(R8P),    allocatable :: piece_wall_moments(:,:) !< int X^a Y^b Z^c dA over the wall of each piece [mono_count(3, p), np].
   real(R8P),    allocatable :: piece_face_moments(:,:,:) !< Fluid moments of the six faces per piece [mono_count(2, p), 6, np]
                                                    !< (in-face coordinates in cyclic order: x faces (Y, Z), y (Z, X), z (X, Y)).
   real(R8P),    allocatable :: face_x_moments(:,:,:,:) !< Fluid moments of the x faces [mono_count(2, p), nx+1, ny, nz].
   real(R8P),    allocatable :: face_y_moments(:,:,:,:) !< Fluid moments of the y faces [mono_count(2, p), nx, ny+1, nz].
   real(R8P),    allocatable :: face_z_moments(:,:,:,:) !< Fluid moments of the z faces [mono_count(2, p), nx, ny, nz+1].
   integer(I4P), allocatable :: quad_start(:)       !< Volume rule of piece p: quad_start(p) .. quad_start(p + 1) - 1 (#70).
   real(R8P),    allocatable :: quad_point(:,:)     !< Its points [3, nq].
   real(R8P),    allocatable :: quad_weight(:)      !< Its weights (signed: cones over the boundary).
   integer(I4P), allocatable :: quad_status(:)      !< 0: the weights add up to the piece volume (1e-12 of the cell), 1: not.
   integer(I4P), allocatable :: wall_quad_start(:)  !< Wall rule of piece p (positive weights).
   real(R8P),    allocatable :: wall_quad_point(:,:) !< Its points [3, nw].
   real(R8P),    allocatable :: wall_quad_weight(:) !< Its weights.
   logical                   :: on_device = .false. !< The outputs are mapped on the device (issue #100 step 3c).
   integer(I8P)              :: device_key = 0      !< Its mapping in `fossil_device_map` (issue #130).
   contains
      procedure, pass(self) :: enter_device => cut3_enter_device !< Map the outputs to the device (copyin).
      procedure, pass(self) :: update_host  => cut3_update_host  !< Copy the mapped outputs back to the host.
      procedure, pass(self) :: exit_device  => cut3_exit_device  !< Release the device copies.
endtype cut_cells_3d_t

type :: cut_link_inputs_3d_t
   !< The inputs of the piece links of a 3-D cut (issue #100 step 5), made on the device by
   !< `cut_cells_3d_link_inputs_device` with the cut, bit for bit what `cut_cells_3d(..., links=)` hands to its links
   !< (`cut_cells_3d_link_inputs` gives them on the host):
   !< - the fluid edge intervals of the pieces of the multi-piece cells (`cut_pieces_3d`'s piv_*): cells in order, each
   !<   cell's intervals in the order of its kernel; interval w belongs to piece piv_piece(w) (a global piece index),
   !<   lies on cell edge piv_edge(w) (1-12, `edge_index`) over [piv_lo(w), piv_hi(w)]. The intervals of cell c (linear
   !<   index i + nx ((j - 1) + ny (k - 1))) are cell_iv_start(c) .. cell_iv_start(c + 1) - 1 (one-piece cells: none);
   !< - the plane sections with their pieces and fluid edge intervals, as the blocks of `cut_cells_device_many`: sec_x
   !<   holds the nx + 1 planes x = x_i (block i, cut on (y, z)), sec_y the planes y = y_j (on (z, x)), sec_z the planes
   !<   z = z_k (on (x, y)); block b is `curve%cut_cells(..., intervals=.true.)` of the section, bit for bit (the
   !<   `px`, `py`, `pz` of `cut_cells_3d`; layout and numbering in `cut_cells_2d_blocks_t`).
   !< Resident (`on_device`): the interval arrays and cell_iv_start are mapped and the three sections are resident
   !< (`cut_cells_2d_blocks_t`); the host copies are garbage until `update_host`; `exit_device` releases them all (before
   !< the result goes out of scope). Do not copy a resident result. Every writer releases it first.
   integer(I4P)                :: niv = 0_I4P          !< Intervals.
   integer(I4P), allocatable   :: cell_iv_start(:)     !< First interval of each cell [nx ny nz + 1].
   integer(I4P), allocatable   :: piv_piece(:)         !< Piece of each interval [niv].
   integer(I4P), allocatable   :: piv_edge(:)          !< Cell edge of each interval (1-12) [niv].
   real(R8P),    allocatable   :: piv_lo(:), piv_hi(:) !< Range of each interval along its edge [niv].
   type(cut_cells_2d_blocks_t) :: sec_x, sec_y, sec_z  !< Plane sections x = x_i, y = y_j, z = z_k.
   logical                     :: on_device = .false.  !< The outputs are mapped on the device.
   contains
      procedure, pass(self) :: update_host => link_inputs_update_host !< Copy the mapped outputs back to the host.
      procedure, pass(self) :: exit_device => link_inputs_exit_device !< Release the device copies.
endtype cut_link_inputs_3d_t

type :: cut_walls_3d_t
   !< The wall terms of a 3-D cut, labelled (issue #106 step 3; `cut_cells_3d(..., walls=)`; on the device
   !< `cut_cells_3d_device(..., walls=)`, the same terms bit for bit, #109 WP2 step 05).
   !<
   !< One term per (cell, facet) whose clipped polygon in the cell has 3 vertices or more: the polygon the cut cells
   !< clip (Sutherland-Hodgman with the low-side rule, canonical crossings), its divergence-theorem terms added fan by
   !< fan from zero in coordinates local to the cell's low corner (`tri_terms`, the kernels' own arithmetic). Terms are
   !< in cell order (linear index c = i + nx ((j - 1) + ny (k - 1))), each cell's in increasing facet order: the order
   !< in which `cell_totals_3d` (one piece) and the piece kernel (several pieces) add them into wet_normal. So, per
   !< piece, the sum of its terms' `area` in that order is `piece_wet_normal` to round-off, bit for bit when every
   !< polygon of the piece but its first is one fan triangle (the same additions in the same order); the association
   !< differs otherwise. The piece of a term is the kernel's: in a multi-piece cell, the piece of the polygon's wall set
   !< (an inclusion's set: the set around it), read from the kernel's workspace after its fill pass; in a one-piece cell
   !< its piece; 0 in a cell without trusted pieces (pieces <= 0: untrusted, -1, or no fluid) or for a set the kernel
   !< counts in no piece (none known).
   !<
   !< Resident on the device (#109 WP2 step 05, the model of `cut_links_t`). `cut_cells_3d_device(..., walls=,
   !< resident=.true.)` leaves cell_start, piece, facet, area, wet_area and centroid mapped (OpenACC unstructured data) and
   !< never writes their host copies: until `update_host` they hold garbage (n is set). `on_device` says so. A device
   !< consumer passes the member arrays to its stage routine (the #20 rule: member arrays, never the object).
   !< `enter_device` maps a host result, `update_host` brings the device values back, `exit_device` releases the device
   !< copies (call it before resident terms go out of scope or are deallocated). Every routine that writes the terms
   !< (`cut_cells_3d`, `cut_cells_3d_device`) releases them first (`cut_walls_reset`). A copy `b = a` of resident terms is
   !< not resident: the type-bound procedures recognise it (`device_key`, its mapping in `fossil_device_map`).
   !< Built without OpenACC the procedures only set the flag.
   integer(I4P)              :: n = 0_I4P          !< Terms.
   integer(I4P), allocatable :: cell_start(:)      !< Terms of cell c: cell_start(c) .. cell_start(c + 1) - 1 [nx ny nz + 1].
   integer(I4P), allocatable :: piece(:)           !< Piece of each term (0: none) [n].
   integer(I4P), allocatable :: facet(:)           !< Facet of each term [n].
   real(R8P),    allocatable :: area(:,:)          !< Vector area, outward of the solid (solid to fluid) [3, n].
   real(R8P),    allocatable :: wet_area(:)        !< Area (the sum of the fans' areas) [n].
   real(R8P),    allocatable :: centroid(:,:)      !< Centroid (area-weighted fan centroids; the vertex mean if no area)
                                                   !< [3, n].
   logical                   :: on_device = .false. !< The arrays are mapped on the device (#109 WP2 step 05).
   integer(I8P)              :: device_key = 0     !< Its mapping in `fossil_device_map` (issue #130).
   contains
      procedure, pass(self) :: enter_device => walls_enter_device !< Map the arrays to the device (copyin).
      procedure, pass(self) :: update_host  => walls_update_host  !< Copy the mapped arrays back to the host.
      procedure, pass(self) :: exit_device  => walls_exit_device  !< Release the device copies.
endtype cut_walls_3d_t

contains
   subroutine cut_cells_3d(surface, x, y, z, cut, status, links, edges, moments_order, quadrature, device_sections, walls)
   !< Cut cells of `surface` on the block with cell edges x(nx+1), y(ny+1), z(nz+1) (issue #40).
   !<
   !< Step 4: the face fluid fractions, centroids and pieces of every grid face (see the module
   !< notes). `status = STATUS_INVALID_INPUT` on bad edges.
   !<
   !< `device_sections = .true.` (issue #100 step 3b; default .false.) cuts the plane sections on the device, batched
   !< per axis (`sections_device`), with the same bits; it applies only without `links`, `moments_order` > 0 and
   !< `quadrature` (else the sections stay on the host).
   !<
   !< `walls` (issue #106 step 3) returns the wall terms labelled by piece and facet (`cut_walls_3d_t`); every other output
   !< is the same, bit for bit (the terms are read beside the kernels, never fed back). Resident terms are released first
   !< (`cut_walls_reset`).
   type(surface_stl_object), intent(in)            :: surface    !< Surface.
   real(R8P),                intent(in)            :: x(:), y(:), z(:) !< Cell edges (strictly increasing).
   type(cut_cells_3d_t),     intent(inout)         :: cut        !< Cut cells (released from the device, reset).
   integer(I4P),             intent(out), optional :: status     !< STATUS_OK or STATUS_INVALID_INPUT.
   type(cut_links_t),        intent(inout), optional :: links    !< Links between the pieces (issue #70; released, reset).
   logical,                  intent(in),  optional :: edges      !< Also the fluid fractions of the cell edges (issue #70).
   integer(I4P),             intent(in),  optional :: moments_order !< Moments of the pieces up to this order (0-4, #70).
   logical,                  intent(in),  optional :: quadrature !< Quadrature rules on the pieces and their walls (#70).
   logical,                  intent(in),  optional :: device_sections !< The plane sections on the device (#100 step 3b).
   type(cut_walls_3d_t),     intent(inout), optional :: walls    !< The wall terms, labelled (#106 step 3; released, reset).
   type(cut_cells_2d_t), allocatable :: px(:), py(:), pz(:) !< Plane sections kept for the links.
   logical              :: all_edges !< Edge fractions asked.
   integer(I4P)         :: mo, nm2   !< Moment order, 2-D moments per face.
   logical              :: qd        !< Quadrature asked.
   integer(I4P),         allocatable :: piv_piece(:), piv_edge(:) !< Fluid edge intervals of the pieces of multi-piece
   real(R8P),            allocatable :: piv_lo(:), piv_hi(:)      !< cells: piece, cell edge (1-12), range.
   integer(I4P)         :: nx, ny, nz, i, j, k, st, f, m, c, nf !< Work.
   real(R8P),    allocatable :: tri(:,:,:), nrm(:,:) !< Triangles [3, 3, nf], normals [3, nf].
   integer(I4P), allocatable :: cnt(:), kstart(:), klst(:) !< Candidates of the cells (see `cell_candidates_3d`).
   type(facet_object), pointer :: fp      !< Facet.
   logical              :: dsec   !< The sections on the device.

   call cut_cells_3d_reset(cut)
   if (present(links)) call cut_links_reset(links)
   if (present(walls)) call cut_walls_reset(walls)
   if (present(status)) status = STATUS_OK
   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   if (nx < 1 .or. ny < 1 .or. nz < 1) then
      if (present(status)) status = STATUS_INVALID_INPUT
      return
   endif
   if (any(x(2:) <= x(:nx)) .or. any(y(2:) <= y(:ny)) .or. any(z(2:) <= z(:nz))) then
      if (present(status)) status = STATUS_INVALID_INPUT
      return
   endif
   cut%nx = nx ; cut%ny = ny ; cut%nz = nz
   allocate(cut%face_x(nx + 1, ny, nz), cut%face_y(nx, ny + 1, nz), cut%face_z(nx, ny, nz + 1))
   allocate(cut%face_x_centroid(3, nx + 1, ny, nz), cut%face_y_centroid(3, nx, ny + 1, nz), &
            cut%face_z_centroid(3, nx, ny, nz + 1))
   allocate(cut%face_x_pieces(nx + 1, ny, nz), cut%face_y_pieces(nx, ny + 1, nz), cut%face_z_pieces(nx, ny, nz + 1))
   allocate(cut%face_x_closed(nx + 1, ny, nz), cut%face_y_closed(nx, ny + 1, nz), cut%face_z_closed(nx, ny, nz + 1))
   mo = 0_I4P ; if (present(moments_order)) mo = max(0_I4P, min(MOMENTS_MAX, moments_order))
   qd = .false. ; if (present(quadrature)) qd = quadrature
   if (present(links) .or. qd) allocate(px(nx + 1), py(ny + 1), pz(nz + 1))
   cut%moments_order = mo ; nm2 = 0_I4P ; if (mo > 0_I4P) nm2 = mono_count(2_I4P, mo)
   allocate(cut%face_x_moments(nm2, nx + 1, ny, nz), cut%face_y_moments(nm2, nx, ny + 1, nz), &
            cut%face_z_moments(nm2, nx, ny, nz + 1))
   ! the plane sections: faces of every grid plane
   dsec = .false. ; if (present(device_sections)) dsec = device_sections
   if (dsec .and. .not. (present(links) .or. qd .or. mo > 0_I4P)) then
      call sections_device(surface, x, y, z, cut)
   else
      call sections_host(surface, x, y, z, cut, present(links), mo, qd, nm2, px, py, pz)
   endif
   ! grid nodes (issue #70), and the cell edges if asked: exact crossings along the grid lines
   all_edges = .false. ; if (present(edges)) all_edges = edges ! no short-circuit in Fortran: never edges if absent
   call edge_fractions(surface, x, y, z, cut, all_edges)
   ! cells (issue #100): the candidate facets of every cell (`cell_candidates_3d`: bounding-box binning, then the box
   ! test), then per cell the clipped triangles, the faces and the totals (`cell_totals_3d`). Before #100 a facet loop
   ! scattered the clipped triangles into the cells; the gather adds the same terms to each cell in the same order (its
   ! facets in increasing order, the fan of each in order), so the bits are the same; a candidate the box test drops has
   ! no clipped polygon in the cell (see `cell_candidates_3d`).
   nf = surface%get_facets_number()
   allocate(tri(3, 3, nf), nrm(3, nf))
   do f = 1, nf
      fp => surface%facet_at(f)
      do m = 1, 3
         tri(:, m, f) = [fp%vertex(m)%x, fp%vertex(m)%y, fp%vertex(m)%z]
      enddo
      nrm(:, f) = cross3(tri(:, 2, f) - tri(:, 1, f), tri(:, 3, f) - tri(:, 1, f))
   enddo
   call cell_candidates_3d(x, y, z, nf, tri, nrm, cnt, kstart, klst)
   allocate(cut%alpha(nx, ny, nz), cut%centroid(3, nx, ny, nz), cut%wet_area(nx, ny, nz), cut%wet_centroid(3, nx, ny, nz), &
            cut%wet_normal(3, nx, ny, nz), cut%closed(nx, ny, nz))
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
            call cell_totals_3d(nf, tri, kstart(c + 1) - kstart(c), klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), &
                                z(k), z(k + 1), cut%face_x(i + 1, j, k), cut%face_y(i, j + 1, k), cut%face_z(i, j, k + 1), &
                                cut%face_x_closed(i, j, k), cut%face_x_closed(i + 1, j, k), cut%face_y_closed(i, j, k), &
                                cut%face_y_closed(i, j + 1, k), cut%face_z_closed(i, j, k), cut%face_z_closed(i, j, k + 1), &
                                cut%alpha(i, j, k), cut%centroid(1, i, j, k), cut%wet_area(i, j, k), &
                                cut%wet_centroid(1, i, j, k), cut%wet_normal(1, i, j, k), cut%closed(i, j, k))
         enddo
      enddo
   enddo
   if (present(links)) then
      call cut_pieces_3d(x, y, z, cut, nf, tri, nrm, cnt, kstart, klst, mo, qd, piv_piece, piv_edge, piv_lo, piv_hi, px, py, pz, &
                         walls)
      call links_3d(cut, x, y, z, px, py, pz, piv_piece, piv_edge, piv_lo, piv_hi, links)
   else
      if (qd) then
         call cut_pieces_3d(x, y, z, cut, nf, tri, nrm, cnt, kstart, klst, mo, qd, px=px, py=py, pz=pz, walls=walls)
      else
         call cut_pieces_3d(x, y, z, cut, nf, tri, nrm, cnt, kstart, klst, mo, qd, walls=walls)
      endif
   endif
   endsubroutine cut_cells_3d

   subroutine cell_candidates_3d(x, y, z, nf, tri, nrm, cnt, kstart, klst)
   !< Candidate facets of every cell (issue #100): `cnt(c)` facets whose bounding box overlaps cell c (the binning of
   !< #40, kept for the cells' classification), and among them, in increasing order, the ones that touch the closed cell
   !< box (`klst(kstart(c) : kstart(c + 1) - 1)`). The test is `box_triangle_overlap`, conservative: inflated by `tol`
   !< it never misses a contact. A dropped facet has no clipped polygon in the cell (the clip keeps points of the closed
   !< box only, up to round-off far below tol), no piercing of a cell edge (a crossing between the perturbed corners lies
   !< on the closed edge) and no edge shared with a trace (`across_crosses`: the facet would contain the trace). Its atom
   !< in `cell_pieces_core` would be a singleton never counted, and the root of every set is its least atom, so the
   !< pieces, their order and every sum (over the kept polygons in list order) are those of the full list. The
   !< inflation covers the round-off of the projections over the grid and the surface; a facet whose computed normal is
   !< small next to its edges (|n|_1 < 1e-2 e_max^2: the spread of its vertices along that axis could exceed the
   !< inflation) is kept without the test.
   real(R8P),                 intent(in)  :: x(:), y(:), z(:) !< Cell edges.
   integer(I4P),              intent(in)  :: nf               !< Facets.
   real(R8P),                 intent(in)  :: tri(3, 3, nf)    !< Triangles.
   real(R8P),                 intent(in)  :: nrm(3, nf)       !< Their normals (not unit).
   integer(I4P), allocatable, intent(out) :: cnt(:)           !< Bounding-box candidates per cell [ncell + 1].
   integer(I4P), allocatable, intent(out) :: kstart(:)        !< Kept candidates of cell c: kstart(c) .. kstart(c + 1) - 1.
   integer(I4P), allocatable, intent(out) :: klst(:)          !< Kept candidates [their number + 1].
   integer(I4P), allocatable :: start(:), lst(:)              !< Bounding-box candidates (CSR).
   logical,      allocatable :: thin(:)                       !< Facets kept without the box test.
   real(R8P)                 :: tol, emax2                    !< Box test inflation, longest squared edge.
   integer(I4P)              :: nx, ny, nz, f, m, i, j, k, il, ih, jl, jh, kl, kh, c, w !< Work.

   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   allocate(cnt(nx * ny * nz + 1)) ; cnt = 0_I4P
   do m = 1, 2 ! count, then fill
      if (m == 2) then
         allocate(start(nx * ny * nz + 1), lst(sum(cnt)))
         start(1) = 1_I4P
         do c = 1, nx * ny * nz
            start(c + 1) = start(c) + cnt(c)
         enddo
         cnt = 0_I4P
      endif
      do f = 1, nf
         il = max(1_I4P, col_of(minval(tri(1, :, f)), x)) ; ih = min(nx, col_of(maxval(tri(1, :, f)), x))
         jl = max(1_I4P, col_of(minval(tri(2, :, f)), y)) ; jh = min(ny, col_of(maxval(tri(2, :, f)), y))
         kl = max(1_I4P, col_of(minval(tri(3, :, f)), z)) ; kh = min(nz, col_of(maxval(tri(3, :, f)), z))
         do k = kl, kh
            do j = jl, jh
               do i = il, ih
                  c = i + nx * ((j - 1) + ny * (k - 1))
                  if (m == 2) lst(start(c) + cnt(c)) = f
                  cnt(c) = cnt(c) + 1_I4P
               enddo
            enddo
         enddo
      enddo
   enddo
   allocate(thin(nf))
   tol = box_tolerance([min(x(1), minval(tri(1, :, :))), min(y(1), minval(tri(2, :, :))), min(z(1), minval(tri(3, :, :)))], &
                       [max(x(nx + 1), maxval(tri(1, :, :))), max(y(ny + 1), maxval(tri(2, :, :))), &
                        max(z(nz + 1), maxval(tri(3, :, :)))])
   do f = 1, nf
      emax2 = max(sum((tri(:, 2, f) - tri(:, 1, f)) ** 2), sum((tri(:, 3, f) - tri(:, 2, f)) ** 2), &
                  sum((tri(:, 1, f) - tri(:, 3, f)) ** 2))
      thin(f) = sum(abs(nrm(:, f))) < 1.e-2_R8P * emax2
   enddo
   allocate(kstart(nx * ny * nz + 1), klst(size(lst) + 1)) ; klst = 0_I4P
   w = 0_I4P
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1) + ny * (k - 1))
            kstart(c) = w + 1_I4P
            do m = start(c), start(c + 1) - 1_I4P
               f = lst(m)
               if (thin(f) .or. box_triangle_overlap([x(i), y(j), z(k)], [x(i + 1), y(j + 1), z(k + 1)], tri(:, 1, f), &
                                                     tri(:, 2, f), tri(:, 3, f), tol)) then
                  w = w + 1_I4P ; klst(w) = f
               endif
            enddo
         enddo
      enddo
   enddo
   kstart(nx * ny * nz + 1) = w + 1_I4P
   endsubroutine cell_candidates_3d

   subroutine cell_totals_3d(nf, tri, nt, lst, x0, x1, y0, y1, z0, z1, fx1, fy1, fz1, cx0, cx1, cy0, cy1, cz0, cz1, alpha, &
                             centroid, wet_area, wet_centroid, wet_normal, closed)
   !< Kernel (issue #100): the cell [x0, x1] x [y0, y1] x [z0, z1] from its facets lst (increasing): the clipped
   !< triangles (Sutherland-Hodgman, a point on a plane belongs to the cell below it), their divergence-theorem terms in
   !< coordinates local to the low corner, then with the solid parts of the +x, +y, +z faces (the low faces are at local
   !< 0) the solid volume and moments; the fluid fraction and centroid, the wetted area, centroid and normal integral.
   !< A cell with a face not closed gets alpha = -1 (see the module notes).
   !$acc routine seq
   integer(I4P), intent(in)  :: nf                     !< Facets.
   real(R8P),    intent(in)  :: tri(3, 3, nf)          !< Triangles.
   integer(I4P), intent(in)  :: nt                     !< Facets of the cell.
   integer(I4P), intent(in)  :: lst(nt)                !< Their indexes (increasing).
   real(R8P),    intent(in)  :: x0, x1, y0, y1, z0, z1 !< Cell.
   real(R8P),    intent(in)  :: fx1, fy1, fz1          !< Fluid fractions of the faces +x, +y, +z.
   logical,      intent(in)  :: cx0, cx1, cy0, cy1, cz0, cz1 !< The faces closed.
   real(R8P),    intent(out) :: alpha                  !< Fluid fraction (-1 if not closed).
   real(R8P),    intent(out) :: centroid(3)            !< Fluid centroid.
   real(R8P),    intent(out) :: wet_area               !< Wetted area.
   real(R8P),    intent(out) :: wet_centroid(3)        !< Wetted centroid.
   real(R8P),    intent(out) :: wet_normal(3)          !< Wall normal integral.
   logical,      intent(out) :: closed                 !< All six faces closed.
   real(R8P)                 :: acc(11), poly(3, 16), c0(3), c1(3), h(3), sq(3), vc, vs, ms(3), d1(3), d2(3), d3(3), s !< Work.
   integer(I4P)              :: q, np, m, a            !< Work.

   acc = 0._R8P
   c0(1) = x0 ; c0(2) = y0 ; c0(3) = z0 ; c1(1) = x1 ; c1(2) = y1 ; c1(3) = z1
   do q = 1, nt
      poly(:, 1:3) = tri(:, :, lst(q)) ; np = 3_I4P
      call clip_cell(poly, np, c0, c1, flat_axis(tri(:, :, lst(q))))
      if (np < 3_I4P) cycle
      do m = 2, np - 1 ! fan, local coordinates
         d1 = poly(:, 1) - c0 ; d2 = poly(:, m) - c0 ; d3 = poly(:, m + 1) - c0
         call tri_terms(d1, d2, d3, acc)
      enddo
   enddo
   h(1) = x1 - x0 ; h(2) = y1 - y0 ; h(3) = z1 - z0
   vc = h(1) * h(2) * h(3)
   closed = cx0 .and. cx1 .and. cy0 .and. cy1 .and. cz0 .and. cz1
   ! +x, +y, +z faces (local coordinate h); the -x, -y, -z faces are at local 0 and add nothing
   sq(1) = (1._R8P - fx1) * h(2) * h(3) ; sq(2) = (1._R8P - fy1) * h(3) * h(1) ; sq(3) = (1._R8P - fz1) * h(1) * h(2)
   s = 0._R8P
   do a = 1, 3 ! sum(h * sq), in its order
      s = s + h(a) * sq(a)
   enddo
   vs = acc(1) + s / 3._R8P
   do a = 1, 3
      ms(a) = acc(1 + a) + 0.5_R8P * h(a) * h(a) * sq(a)
   enddo
   wet_area = acc(5)
   do a = 1, 3
      wet_normal(a) = acc(8 + a)
      wet_centroid(a) = c0(a) + 0.5_R8P * h(a)
      if (acc(5) > 0._R8P) wet_centroid(a) = c0(a) + acc(5 + a) / acc(5)
      centroid(a) = c0(a) + 0.5_R8P * h(a)
   enddo
   if (.not. closed) then
      alpha = -1._R8P
      return
   endif
   alpha = (vc - vs) / vc
   ! no facet and the three faces agree (all solid or all fluid): vs is then vc, or 0, in exact arithmetic, but the face
   ! sum rounds differently from vc and left +-1.3e-16 on solid cells (issue #103): take the fraction exactly. Faces
   ! that disagree (an open surface) keep their fraction, which marks the cell untrusted.
   if (nt == 0_I4P .and. fx1 == fy1 .and. fx1 == fz1 .and. (fx1 == 0._R8P .or. fx1 == 1._R8P)) alpha = fx1
   if (vc - vs > 0._R8P .and. alpha > 0._R8P) then ! a solid cell keeps the cell centre (vc - vs was round-off)
      do a = 1, 3
         centroid(a) = c0(a) + (vc * 0.5_R8P * h(a) - ms(a)) / (vc - vs)
      enddo
   endif
   endsubroutine cell_totals_3d

   subroutine wall_terms_clip(fill, nf, tri, nt, lst, x0, x1, y0, y1, z0, z1, piece, ncap, nw, wpc, wfc, wav, wwa, wcen)
   !< Kernel (issue #106 step 3; routine seq since #109 WP2 step 05, shared by the host and the device paths): the wall
   !< terms of one cell by the clip of `cell_totals_3d` (same calls, same order), each polygon's fans added from zero (see
   !< `cut_walls_3d_t`), all with the piece `piece`. nw = the cell's terms (polygons of 3 vertices or more); with fill
   !< they are written at 1..nw of the slices (count pass: fill false, the slices are not touched; nw <= nt <= ncap).
   !$acc routine seq
   logical,      intent(in)    :: fill                   !< Write the terms (else count them).
   integer(I4P), intent(in)    :: nf                     !< Facets.
   real(R8P),    intent(in)    :: tri(3, 3, nf)          !< Triangles.
   integer(I4P), intent(in)    :: nt                     !< Facets of the cell.
   integer(I4P), intent(in)    :: lst(nt)                !< Their indexes (increasing).
   real(R8P),    intent(in)    :: x0, x1, y0, y1, z0, z1 !< Cell.
   integer(I4P), intent(in)    :: piece                  !< Piece of every term (0: none).
   integer(I4P), intent(in)    :: ncap                   !< Size of the slices.
   integer(I4P), intent(out)   :: nw                     !< Terms of the cell.
   integer(I4P), intent(inout) :: wpc(ncap), wfc(ncap)   !< Pieces, facets.
   real(R8P),    intent(inout) :: wav(3, ncap), wwa(ncap), wcen(3, ncap) !< Vector areas, areas, centroids.
   real(R8P)                   :: poly(3, 16), c0(3), c1(3) !< Polygon, low and high corners.
   integer(I4P)                :: q, np, m, a            !< Work.

   c0(1) = x0 ; c0(2) = y0 ; c0(3) = z0 ; c1(1) = x1 ; c1(2) = y1 ; c1(3) = z1
   nw = 0_I4P
   do q = 1, nt
      do m = 1, 3
         do a = 1, 3
            poly(a, m) = tri(a, m, lst(q))
         enddo
      enddo
      np = 3_I4P
      call clip_cell(poly, np, c0, c1, flat_axis(tri(1, 1, lst(q))))
      if (np < 3_I4P) cycle
      nw = nw + 1_I4P
      if (.not. fill) cycle
      wpc(nw) = piece ; wfc(nw) = lst(q)
      call polygon_terms(np, poly, c0, wav(1, nw), wwa(nw), wcen(1, nw))
   enddo
   endsubroutine wall_terms_clip

   subroutine wall_terms_sets(fill, nt, lst, c0, pv, pn, na, parent, tgt, pid, p0, ncap, nw, wpc, wfc, wav, wwa, wcen)
   !< Kernel (issue #106 step 3; routine seq since #109 WP2 step 05): the wall terms of a multi-piece cell from the
   !< workspace of its kernel after the fill pass: the polygons pv(:, 1:pn(q), q) clipped by `cell_pieces_core`, each
   !< with the piece of its set as `piece_measures` reads it (the root, or the inclusion's target; pid 0: no piece), in
   !< polygon order. nw = the cell's terms; with fill they are written at 1..nw of the slices (nw <= nt <= ncap).
   !$acc routine seq
   logical,      intent(in)    :: fill                   !< Write the terms (else count them).
   integer(I4P), intent(in)    :: nt                     !< Polygons.
   integer(I4P), intent(in)    :: lst(nt)                !< Their facets.
   real(R8P),    intent(in)    :: c0(3)                  !< Cell low corner.
   real(R8P),    intent(in)    :: pv(3, 16, nt)          !< Polygons.
   integer(I4P), intent(in)    :: pn(nt)                 !< Their vertices (0: no polygon).
   integer(I4P), intent(in)    :: na                     !< Atoms.
   integer(I4P), intent(in)    :: parent(na), tgt(na), pid(na) !< Union-find, inclusion targets, piece ids.
   integer(I4P), intent(in)    :: p0                     !< Pieces before the cell's.
   integer(I4P), intent(in)    :: ncap                   !< Size of the slices.
   integer(I4P), intent(out)   :: nw                     !< Terms of the cell.
   integer(I4P), intent(inout) :: wpc(ncap), wfc(ncap)   !< Pieces, facets.
   real(R8P),    intent(inout) :: wav(3, ncap), wwa(ncap), wcen(3, ncap) !< Vector areas, areas, centroids.
   integer(I4P)                :: q, r                   !< Work.

   nw = 0_I4P
   do q = 1, nt
      if (pn(q) == 0_I4P) cycle
      nw = nw + 1_I4P
      if (.not. fill) cycle
      r = uf_find(na, parent, q) ; if (tgt(r) /= 0_I4P) r = tgt(r)
      wfc(nw) = lst(q) ; wpc(nw) = 0_I4P
      if (pid(r) /= 0_I4P) wpc(nw) = p0 + pid(r)
      call polygon_terms(pn(q), pv(1, 1, q), c0, wav(1, nw), wwa(nw), wcen(1, nw))
   enddo
   endsubroutine wall_terms_sets

   pure subroutine polygon_terms(np, poly, c0, av, ar, cen)
   !< A clipped polygon's divergence-theorem terms added fan by fan from zero in coordinates local to c0 (`tri_terms`, as
   !< the kernels add them): vector area, area and centroid (the vertex mean if the area is 0). Routine seq since #109
   !< WP2 step 05: scalar loops, the operations of the former array expressions in their order (the vertex mean adds
   !< from zero in vertex order, as gfortran's `sum(dim=2)`), so the host terms keep their bits.
   !$acc routine seq
   integer(I4P), intent(in)  :: np          !< Vertices.
   real(R8P),    intent(in)  :: poly(3, 16) !< Polygon.
   real(R8P),    intent(in)  :: c0(3)       !< Local origin.
   real(R8P),    intent(out) :: av(3), ar, cen(3) !< Vector area, area, centroid.
   real(R8P)                 :: acc(11), d1(3), d2(3), d3(3), s !< Work.
   integer(I4P)              :: m, a        !< Fan, axis.

   do a = 1, 11
      acc(a) = 0._R8P
   enddo
   do m = 2, np - 1
      do a = 1, 3
         d1(a) = poly(a, 1) - c0(a) ; d2(a) = poly(a, m) - c0(a) ; d3(a) = poly(a, m + 1) - c0(a)
      enddo
      call tri_terms(d1, d2, d3, acc)
   enddo
   do a = 1, 3
      av(a) = acc(8 + a)
   enddo
   ar = acc(5)
   if (ar > 0._R8P) then
      do a = 1, 3
         cen(a) = c0(a) + acc(5 + a) / ar
      enddo
   else
      do a = 1, 3
         s = 0._R8P
         do m = 1, np
            s = s + poly(a, m)
         enddo
         cen(a) = s / np
      enddo
   endif
   endsubroutine polygon_terms

   subroutine cut_pieces_3d(x, y, z, cut, nf, tri, nrm, cnt, kstart, klst, mo, qd, piv_piece, piv_edge, piv_lo, piv_hi, &
                            px, py, pz, walls)
   !< Fluid pieces of every cell (see the module notes); with piv_*, the fluid edge intervals of the pieces of every
   !< multi-piece cell (issue #70, for the links).
   !<
   !< Count, then fill (issue #100). Every cell is classified: no count (-1), a cell without candidates (fluid or solid
   !< by its fraction), a cell whose candidates all miss it (the box test) with equal corner states (one piece or none,
   !< what `cell_pieces_core` gives on an empty list), or a cut cell. A cut cell gets its exact edge piercings
   !< (`cell_piercings`, host: exact orient3d), a workspace sized from its candidates and piercings
   !< (`cell_pieces_sizes`) and the count pass of `cell_pieces_3d`: its pieces and the numbers of its intervals and rule
   !< points. Prefix sums over the cells in order give every cell its first piece, interval and rule points; the fill
   !< writes the outputs in place: the cell totals for a single piece, the fill pass of `cell_pieces_3d` (the same
   !< kernel on the same inputs, the same bits) where the kernel's pieces are needed (several pieces, or one with moments
   !< or quadrature), and the plane-section cones of the quadrature. No buffer grows; the outputs are those of the
   !< cell-by-cell loop with growing buffers that this replaces, bit for bit and in the same order.
   !<
   !< With `walls` (issue #106 step 3), the labelled wall terms (`cut_walls_3d_t`): in the fill loop, a multi-piece
   !< cut cell's from the kernel's workspace right after its fill pass (`wall_terms_sets`), every other cell's by the
   !< clip of `cell_totals_3d` (`wall_terms_clip`). Nothing they compute is fed back.
   real(R8P),                intent(in)    :: x(:), y(:), z(:) !< Cell edges.
   type(cut_cells_3d_t),     intent(inout) :: cut        !< Cut cells (alpha, closed set).
   integer(I4P),             intent(in)    :: nf         !< Facets.
   real(R8P),                intent(in)    :: tri(3, 3, nf), nrm(3, nf) !< Triangles, normals.
   integer(I4P),             intent(in)    :: cnt(*), kstart(*), klst(*) !< Candidates (see `cell_candidates_3d`).
   integer(I4P),             intent(in)    :: mo         !< Moment order (0: none).
   logical,                  intent(in)    :: qd         !< Quadrature rules.
   integer(I4P), allocatable, intent(out), optional :: piv_piece(:), piv_edge(:) !< Intervals: piece, cell edge.
   real(R8P),    allocatable, intent(out), optional :: piv_lo(:), piv_hi(:)      !< Intervals: range.
   type(cut_cells_2d_t),     intent(in),  optional :: px(:), py(:), pz(:) !< Plane sections (with boundaries, for qd).
   type(cut_walls_3d_t),     intent(inout), optional :: walls    !< Labelled wall terms (issue #106 step 3; reset).
   integer(I4P), parameter     :: K_NONE = 0_I4P, K_EMPTY = 1_I4P, K_QUIET = 2_I4P, K_CUT = 3_I4P !< Cell kinds.
   integer(I4P), allocatable   :: kind_(:)                !< Kind of each cell.
   integer(I4P), allocatable   :: civ(:), cq(:), cw(:), cq1(:), cns(:) !< Per cell: intervals, rule points, wall rule
                                                          !< points, wall cones of a single piece, section cones.
   integer(I4P), allocatable   :: ivo(:), qo(:), wo(:)    !< Intervals, rule points, wall rule points before each cell.
   integer(I4P)                :: nm2, nm3                !< Moments per face, per piece.
   integer(I4P), allocatable   :: e2(:,:), e3(:,:)        !< Their exponents.
   real(R8P),    allocatable   :: secm(:,:)               !< Section moments of the six faces of a cell [nm2, 6].
   real(R8P),    allocatable   :: pmom(:,:), pwmom(:,:), pfmom(:,:,:) !< Piece moments: volume, wall, faces.
   integer(I4P), allocatable   :: ivp(:), ive(:)          !< Intervals of the multi-piece cells: piece, cell edge.
   real(R8P),    allocatable   :: ivl(:), ivh(:)          !< Their ranges.
   real(R8P),    allocatable   :: qpt(:,:), qwt(:), wpt(:,:), wwt(:) !< Rules: volume points, weights; wall.
   integer(I4P), allocatable   :: qcnt(:), wcnt(:)        !< Rule points per piece.
   integer(I4P), allocatable   :: pce(:), pcq(:), pcen(:) !< Piercings of a cell: edge, candidate, entering (1).
   real(R8P),    allocatable   :: pct(:)                  !< Their positions.
   real(R8P),    allocatable   :: rw(:)                   !< Real workspace of a cell.
   integer(I4P), allocatable   :: iw(:)                   !< Integer workspace of a cell.
   integer(I4P)                :: nx, ny, nz, m, i, j, k, c, np, nt, npc, nrw, niw, q, kd !< Work.
   integer(I4P)                :: ncell, npt, nivt, nqt, nwt, nivc, nqc, nwc, qwn1, p0, m3, ns, ntmax !< Work.
   real(R8P)                   :: c0(3), c1(3)            !< Cell corners.
   logical,      allocatable   :: open_cell(:,:,:)        !< Cells a mesh boundary edge overlaps.
   real(R8P)                   :: h(3), tpt(3, 27), tw(27), faces(6), zero(MONO3_MAX) !< Work.
   integer(I4P)                :: cs(8)                   !< Corner states.
   logical                     :: want_iv                 !< Intervals asked.
   logical                     :: wl                      !< Wall terms asked.
   integer(I4P)                :: nw, nwk, ro(14), io(20) !< Wall terms so far, of a cell, a cell's workspace layout.
   integer(I4P), allocatable   :: wcs(:), wpc(:), wfc(:)  !< Wall terms: cell starts, pieces, facets.
   real(R8P),    allocatable   :: wav(:,:), wwa(:), wcen(:,:) !< Wall terms: vector areas, areas, centroids.

   nx = cut%nx ; ny = cut%ny ; nz = cut%nz ; ncell = nx * ny * nz
   want_iv = present(piv_piece)
   allocate(cut%pieces(nx, ny, nz), cut%first_piece(nx, ny, nz))
   nm2 = 0_I4P ; nm3 = 0_I4P
   if (mo > 0_I4P) then
      nm2 = mono_count(2_I4P, mo) ; nm3 = mono_count(3_I4P, mo) ; e2 = mono_exponents(2_I4P, mo) ; e3 = mono_exponents(3_I4P, mo)
   else
      allocate(e2(2, 0), e3(3, 0))
   endif
   allocate(secm(nm2, 6)) ; zero = 0._R8P
   ! mesh boundary edges (one facet): the cells they overlap get no count
   call open_cells_3d(x, y, z, nf, tri, open_cell)
   ! 1. classify and count; corner states: the exact inside flags of the perturbed nodes (issue #70, `edge_fractions`)
   allocate(kind_(ncell), civ(ncell), cq(ncell), cw(ncell), cq1(ncell), cns(ncell))
   kind_ = K_NONE ; civ = 0_I4P ; cq = 0_I4P ; cw = 0_I4P ; cq1 = 0_I4P ; cns = 0_I4P
   ntmax = 1_I4P
   do c = 1, ncell
      ntmax = max(ntmax, kstart(c + 1) - kstart(c))
   enddo
   allocate(pce(12 * ntmax), pcq(12 * ntmax), pcen(12 * ntmax), pct(12 * ntmax)) ! at most 12 nt piercings
   ! zero-size outputs for the count pass (it writes none)
   allocate(rw(1), iw(1), pmom(nm3, 0), pwmom(nm3, 0), pfmom(nm2, 6, 0), ivp(0), ive(0), ivl(0), ivh(0), qpt(3, 0), qwt(0), &
            wpt(3, 0), wwt(0), qcnt(0), wcnt(0))
   allocate(cut%piece_volume(0), cut%piece_centroid(3, 0), cut%piece_wet_area(0), cut%piece_wet_centroid(3, 0), &
            cut%piece_wet_normal(3, 0), cut%piece_face(6, 0))
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1) + ny * (k - 1))
            if (.not. cut%closed(i, j, k) .or. open_cell(i, j, k) .or. cut%alpha(i, j, k) < -1.e-12_R8P .or. &
                cut%alpha(i, j, k) > 1._R8P + 1.e-12_R8P) then
               cut%pieces(i, j, k) = -1_I4P
            elseif (cnt(c) == 0_I4P .and. abs(cut%alpha(i, j, k) - anint(cut%alpha(i, j, k))) > 1.e-12_R8P) then
               cut%pieces(i, j, k) = -1_I4P
            elseif (cnt(c) == 0_I4P) then
               cut%pieces(i, j, k) = merge(1_I4P, 0_I4P, cut%alpha(i, j, k) > 0.5_R8P) ; kind_(c) = K_EMPTY
            else
               do q = 1, 8
                  cs(q) = merge(0_I4P, 1_I4P, cut%node_in(i + mod(q - 1, 2), j + mod((q - 1) / 2, 2), k + (q - 1) / 4))
               enddo
               nt = kstart(c + 1) - kstart(c)
               if (nt == 0_I4P .and. all(cs == cs(1))) then ! what the kernel gives on an empty list
                  cut%pieces(i, j, k) = cs(1) ; kind_(c) = K_QUIET
               else
                  kind_(c) = K_CUT ; c0 = [x(i), y(j), z(k)] ; c1 = [x(i + 1), y(j + 1), z(k + 1)]
                  call cell_piercings(.true., nf, tri, nt, klst(kstart(c):kstart(c + 1) - 1), c0, c1, size(pce, kind=I4P), npc, &
                                     pce, pcq, pct, pcen)
                  call cell_pieces_sizes(nt, npc, nm2, nm3, qd, nrw, niw)
                  if (nrw > size(rw)) then
                     deallocate(rw) ; allocate(rw(nrw))
                  endif
                  if (niw > size(iw)) then
                     deallocate(iw) ; allocate(iw(niw))
                  endif
                  faces = [cut%face_x(i, j, k), cut%face_x(i + 1, j, k), cut%face_y(i, j, k), cut%face_y(i, j + 1, k), &
                           cut%face_z(i, j, k), cut%face_z(i, j, k + 1)]
                  call cell_pieces_3d(.false., nf, tri, nrm, nt, klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), z(k), &
                                      z(k + 1), cs, cut%alpha(i, j, k), faces, npc, pce, pcq, pct, pcen, nm2, nm3, e2, e3, &
                                      qd, want_iv, secm, nrw, rw, niw, iw, np, nivc, nqc, nwc, qwn1, &
                                      0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, cut%piece_volume, &
                                      cut%piece_centroid, cut%piece_wet_area, cut%piece_wet_centroid, cut%piece_wet_normal, &
                                      cut%piece_face, pmom, pwmom, pfmom, ivp, ive, ivl, ivh, qpt, qwt, wpt, wwt, qcnt, wcnt)
                  cut%pieces(i, j, k) = np
                  if (np > 1_I4P) then
                     if (want_iv) civ(c) = nivc
                     cq(c) = nqc ; cw(c) = nwc
                  elseif (np == 1_I4P) then
                     cq1(c) = qwn1 ; cw(c) = nwc
                  endif
               endif
            endif
            np = cut%pieces(i, j, k)
            if (np < 1_I4P .or. .not. qd) cycle
            ! section cones of a single piece; the rule points of the cell
            if (np == 1_I4P .and. kind_(c) /= K_EMPTY) cns(c) = section_cones_count(px, py, pz, i, j, k)
            select case (kind_(c))
            case (K_EMPTY) ; cq(c) = 27_I4P
            case (K_QUIET) ; cq(c) = cns(c)
            case default
               if (np == 1_I4P) cq(c) = cq1(c) + cns(c)
            endselect
         enddo
      enddo
   enddo
   ! 2. prefix sums over the cells in order
   allocate(ivo(ncell), qo(ncell), wo(ncell))
   npt = 0_I4P ; nivt = 0_I4P ; nqt = 0_I4P ; nwt = 0_I4P
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1) + ny * (k - 1))
            cut%first_piece(i, j, k) = npt + 1_I4P ; ivo(c) = nivt ; qo(c) = nqt ; wo(c) = nwt
            npt = npt + max(0_I4P, cut%pieces(i, j, k))
            nivt = nivt + civ(c) ; nqt = nqt + cq(c) ; nwt = nwt + cw(c)
         enddo
      enddo
   enddo
   ! 3. fill
   cut%np = npt
   deallocate(cut%piece_volume, cut%piece_centroid, cut%piece_wet_area, cut%piece_wet_centroid, cut%piece_wet_normal, &
              cut%piece_face)
   allocate(cut%piece_cell(3, npt), cut%piece_volume(npt), cut%piece_centroid(3, npt), cut%piece_wet_area(npt), &
            cut%piece_wet_centroid(3, npt), cut%piece_wet_normal(3, npt), cut%piece_face(6, npt))
   deallocate(pmom, pwmom, pfmom, ivp, ive, ivl, ivh, qpt, qwt, wpt, wwt, qcnt, wcnt)
   allocate(pmom(nm3, npt), pwmom(nm3, npt), pfmom(nm2, 6, npt), ivp(nivt), ive(nivt), ivl(nivt), ivh(nivt))
   if (qd) then
      allocate(qpt(3, nqt), qwt(nqt), wpt(3, nwt), wwt(nwt), qcnt(npt), wcnt(npt))
   else
      allocate(qpt(3, 0), qwt(0), wpt(3, 0), wwt(0), qcnt(0), wcnt(0))
   endif
   wl = present(walls) ; nw = 0_I4P
   if (wl) then ! at most one term per kept candidate (+ 1: every slice start inside the arrays)
      call cut_walls_reset(walls)
      allocate(wcs(ncell + 1), wpc(kstart(ncell + 1)), wfc(kstart(ncell + 1)), wav(3, kstart(ncell + 1)), &
               wwa(kstart(ncell + 1)), wcen(3, kstart(ncell + 1)))
   endif
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1) + ny * (k - 1))
            np = cut%pieces(i, j, k)
            if (wl) then ! every cell but a multi-piece cut cell (after its fill pass, below): the clip of the totals
               wcs(c) = nw + 1_I4P
               nt = kstart(c + 1) - kstart(c)
               if (.not. (kind_(c) == K_CUT .and. np > 1_I4P) .and. nt > 0_I4P) then
                  call wall_terms_clip(.true., nf, tri, nt, klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), z(k), z(k + 1), &
                                       merge(cut%first_piece(i, j, k), 0_I4P, np == 1_I4P), nt, nwk, wpc(nw + 1), &
                                       wfc(nw + 1), wav(1, nw + 1), wwa(nw + 1), wcen(1, nw + 1))
                  nw = nw + nwk
               endif
            endif
            if (np < 1_I4P) cycle
            p0 = cut%first_piece(i, j, k) - 1_I4P ; kd = kind_(c)
            do m = 1, np
               cut%piece_cell(1, p0 + m) = i ; cut%piece_cell(2, p0 + m) = j ; cut%piece_cell(3, p0 + m) = k
            enddo
            h = [x(i + 1) - x(i), y(j + 1) - y(j), z(k + 1) - z(k)]
            if (np == 1_I4P) & ! measures: the cell totals for a single piece (exact), else the per-piece ones (kernel)
               call single_piece_3d(h(1), h(2), h(3), cut%alpha(i, j, k), cut%centroid(1, i, j, k), cut%wet_area(i, j, k), &
                                    cut%wet_centroid(1, i, j, k), cut%wet_normal(1, i, j, k), cut%face_x(i, j, k), &
                                    cut%face_x(i + 1, j, k), cut%face_y(i, j, k), cut%face_y(i, j + 1, k), &
                                    cut%face_z(i, j, k), cut%face_z(i, j, k + 1), cut%piece_volume(p0 + 1), &
                                    cut%piece_centroid(1, p0 + 1), cut%piece_wet_area(p0 + 1), &
                                    cut%piece_wet_centroid(1, p0 + 1), cut%piece_wet_normal(1, p0 + 1), &
                                    cut%piece_face(1, p0 + 1))
            ! moments (issue #70): faces from the plane sections for a single piece, else per piece; volumes by the
            ! divergence theorem along x from the wall terms and the two x faces
            if (nm3 > 0_I4P) then
               if (kd == K_EMPTY) then ! a fluid cell
                  pmom(:, p0 + 1) = cell_moments(e3, product(h)) ; pwmom(:, p0 + 1) = 0._R8P
                  pfmom(:, 1, p0 + 1) = cell_moments(e2, h(2) * h(3)) ; pfmom(:, 2, p0 + 1) = pfmom(:, 1, p0 + 1)
                  pfmom(:, 3, p0 + 1) = cell_moments(e2, h(3) * h(1)) ; pfmom(:, 4, p0 + 1) = pfmom(:, 3, p0 + 1)
                  pfmom(:, 5, p0 + 1) = cell_moments(e2, h(1) * h(2)) ; pfmom(:, 6, p0 + 1) = pfmom(:, 5, p0 + 1)
               elseif (np == 1_I4P) then
                  call section_face_moments(cut, i, j, k, nm2, secm)
                  pfmom(:, :, p0 + 1) = secm
                  if (kd == K_QUIET) then ! no wall
                     pwmom(:, p0 + 1) = 0._R8P
                     call volume_moments_k(nm3, nm2, zero, secm(:, 1), secm(:, 2), h(1), e2, e3, pmom(:, p0 + 1))
                  endif
               endif
            endif
            ! quadrature (issue #70): a fluid cell takes the tensor rule, a cut cell its cones
            if (qd) then
               if (kd == K_EMPTY) then
                  call tensor_rule([x(i), y(j), z(k)], [x(i + 1), y(j + 1), z(k + 1)], tpt, tw)
                  qpt(:, qo(c) + 1:qo(c) + 27) = tpt ; qwt(qo(c) + 1:qo(c) + 27) = tw
                  qcnt(p0 + 1) = 27_I4P ; wcnt(p0 + 1) = 0_I4P
               elseif (np == 1_I4P) then ! the wall cones (kernel), then cones over the exact section faces
                  ns = qo(c) + cq1(c)
                  do m3 = 1, 6
                     select case ((m3 + 1) / 2)
                     case (1) ; call face_cones(px(i + mod(m3 + 1, 2)), x, y, z, [i, j, k], m3, qpt, qwt, ns)
                     case (2) ; call face_cones(py(j + mod(m3 + 1, 2)), x, y, z, [i, j, k], m3, qpt, qwt, ns)
                     case default ; call face_cones(pz(k + mod(m3 + 1, 2)), x, y, z, [i, j, k], m3, qpt, qwt, ns)
                     endselect
                  enddo
                  qcnt(p0 + 1) = cq1(c) + cns(c) ; wcnt(p0 + 1) = cw(c)
               endif
            endif
            ! the kernel's pieces: several pieces, or one with moments or quadrature
            if (kd == K_CUT .and. (np > 1_I4P .or. nm3 > 0_I4P .or. qd)) then
               do q = 1, 8
                  cs(q) = merge(0_I4P, 1_I4P, cut%node_in(i + mod(q - 1, 2), j + mod((q - 1) / 2, 2), k + (q - 1) / 4))
               enddo
               nt = kstart(c + 1) - kstart(c) ; c0 = [x(i), y(j), z(k)] ; c1 = [x(i + 1), y(j + 1), z(k + 1)]
               call cell_piercings(.true., nf, tri, nt, klst(kstart(c):kstart(c + 1) - 1), c0, c1, size(pce, kind=I4P), npc, &
                                     pce, pcq, pct, pcen)
               call cell_pieces_sizes(nt, npc, nm2, nm3, qd, nrw, niw)
               if (nrw > size(rw)) then
                  deallocate(rw) ; allocate(rw(nrw))
               endif
               if (niw > size(iw)) then
                  deallocate(iw) ; allocate(iw(niw))
               endif
               faces = [cut%face_x(i, j, k), cut%face_x(i + 1, j, k), cut%face_y(i, j, k), cut%face_y(i, j + 1, k), &
                        cut%face_z(i, j, k), cut%face_z(i, j, k + 1)]
               call cell_pieces_3d(.true., nf, tri, nrm, nt, klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), z(k), &
                                   z(k + 1), cs, cut%alpha(i, j, k), faces, npc, pce, pcq, pct, pcen, nm2, nm3, e2, e3, &
                                   qd, want_iv, secm, nrw, rw, niw, iw, np, nivc, nqc, nwc, qwn1, &
                                   p0, ivo(c), qo(c), wo(c), npt, nivt, nqt, nwt, size(qcnt, kind=I4P), cut%piece_volume, &
                                   cut%piece_centroid, cut%piece_wet_area, cut%piece_wet_centroid, cut%piece_wet_normal, &
                                   cut%piece_face, pmom, pwmom, pfmom, ivp, ive, ivl, ivh, qpt, qwt, wpt, wwt, qcnt, wcnt)
               if (wl .and. np > 1_I4P) then ! the kernel's polygons and sets, still in its workspace
                  call cell_pieces_layout(nt, npc, nm2, nm3, qd, ro, io)
                  call wall_terms_sets(.true., nt, klst(kstart(c)), c0, rw(ro(1)), iw(io(2)), nt + 20_I4P + npc, iw(io(6)), &
                                       iw(io(10)), iw(io(11)), p0, nt, nwk, wpc(nw + 1), wfc(nw + 1), wav(1, nw + 1), &
                                       wwa(nw + 1), wcen(1, nw + 1))
                  nw = nw + nwk
               endif
            endif
         enddo
      enddo
   enddo
   if (wl) then
      wcs(ncell + 1) = nw + 1_I4P
      walls%n = nw
      call move_alloc(wcs, walls%cell_start)
      allocate(walls%piece(nw), walls%facet(nw), walls%area(3, nw), walls%wet_area(nw), walls%centroid(3, nw))
      walls%piece = wpc(1:nw) ; walls%facet = wfc(1:nw) ; walls%area = wav(:, 1:nw) ; walls%wet_area = wwa(1:nw)
      walls%centroid = wcen(:, 1:nw)
   endif
   if (nm3 > 0_I4P) then
      call move_alloc(pmom, cut%piece_moments) ; call move_alloc(pwmom, cut%piece_wall_moments)
      call move_alloc(pfmom, cut%piece_face_moments)
   endif
   if (qd) then
      allocate(cut%quad_start(npt + 1), cut%wall_quad_start(npt + 1), cut%quad_status(npt))
      cut%quad_start(1) = 1_I4P ; cut%wall_quad_start(1) = 1_I4P
      do m3 = 1, npt
         cut%quad_start(m3 + 1) = cut%quad_start(m3) + qcnt(m3) ; cut%wall_quad_start(m3 + 1) = cut%wall_quad_start(m3) + wcnt(m3)
      enddo
      call move_alloc(qpt, cut%quad_point) ; call move_alloc(qwt, cut%quad_weight)
      call move_alloc(wpt, cut%wall_quad_point) ; call move_alloc(wwt, cut%wall_quad_weight)
      do m3 = 1, npt
         h = [x(cut%piece_cell(1, m3) + 1) - x(cut%piece_cell(1, m3)), y(cut%piece_cell(2, m3) + 1) - y(cut%piece_cell(2, m3)), &
              z(cut%piece_cell(3, m3) + 1) - z(cut%piece_cell(3, m3))]
         cut%quad_status(m3) = merge(0_I4P, 1_I4P, abs(sum(cut%quad_weight(cut%quad_start(m3):cut%quad_start(m3 + 1) - 1)) - &
                                                     cut%piece_volume(m3)) <= 1.e-12_R8P * product(h))
      enddo
   endif
   if (want_iv) then
      call move_alloc(ivp, piv_piece) ; call move_alloc(ive, piv_edge) ; call move_alloc(ivl, piv_lo)
      call move_alloc(ivh, piv_hi)
   endif
   endsubroutine cut_pieces_3d

   subroutine cut_cell_3d_pieces(tl, x0, x1, y0, y1, z0, z1, cs, alpha, faces, measures, np, apiece, cpiece, pvol, pfc, &
                                 pfm)
   !< The fluid pieces of the single cell [x0, x1] x [y0, y1] x [z0, z1] cut by the triangles tl(:, :, 1:n) (issue #102
   !< step 2, the piece map of a time step), with the boundary features of every piece: the piece next to each triangle's
   !< clipped polygon (a planar facet clipped to a convex cell bounds exactly one piece; an inclusion takes the piece
   !< around it) and the piece of each fluid corner.
   !<
   !< The triangles are the candidates of the cell in increasing facet order (any superset of the facets that touch the
   !< closed cell: a candidate that misses the cell is a singleton atom never counted, and set roots are least atoms), the
   !< corner states cs exact (0 solid, 1 fluid; corners in the order 1 + bx + 2 by + 4 bz). The normals, the piercings
   !< (`cell_piercings`) and the kernel (`cell_pieces_3d`) are those of `cut_pieces_3d`, so with the triangles, corner
   !< states, alpha and face fractions of a `cut_cells_3d` call the pieces, their order and (several pieces) their
   !< measures are those of that call, bit for bit. alpha and faces enter only the trust test of a multi-piece split
   !< (`split_closes`): fractions of -1 make every multi-piece cell -1. np = -1: the cell is not trusted (no
   !< features).
   !< With `measures` and several pieces: pvol(np), the face fractions pfc(6, np) (-x, +x, -y, +y, -z, +z) and the face
   !< moments of order 1 pfm(3, 6, np) (int 1, X, Y over each face, in-face coordinates in cyclic order, X = (x - x_c) / h,
   !< see `fossil_cut_moments`); one piece takes the cell totals (the caller's). Since issue #105 the device kernels
   !< (`cut_cell_3d_one_count`, `cut_cell_3d_one_pieces`) on a host workspace, bit for bit.
   real(R8P),                 intent(in)  :: tl(:,:,:)              !< Triangles [3, 3, n].
   real(R8P),                 intent(in)  :: x0, x1, y0, y1, z0, z1 !< Cell.
   integer(I4P),              intent(in)  :: cs(8)                  !< Corner states (0 solid, 1 fluid).
   real(R8P),                 intent(in)  :: alpha, faces(6)        !< Cell and face fluid fractions (split test).
   logical,                   intent(in)  :: measures               !< Measures of several pieces.
   integer(I4P),              intent(out) :: np                     !< Pieces (-1: not trusted).
   integer(I4P), allocatable, intent(out) :: apiece(:)              !< Piece next to each triangle (0: none) [n].
   integer(I4P),              intent(out) :: cpiece(8)              !< Piece of each corner (0: solid).
   real(R8P),    allocatable, intent(out) :: pvol(:), pfc(:,:), pfm(:,:,:) !< Measures (measures, np > 1).
   real(R8P),    allocatable :: rw(:)          !< Workspace.
   integer(I4P), allocatable :: iw(:)          !< Workspace.
   integer(I4P)              :: n, npc, nrw, niw, npo !< Work.

   ! the kernels of the device path (issue #105): the count pass of the piercings, then the evaluation on a workspace
   n = size(tl, 3, kind=I4P)
   allocate(iw(max(1_I4P, n)))
   call cut_cell_3d_one_count(n, tl, x0, x1, y0, y1, z0, z1, size(iw, kind=I4P), iw, npc)
   call cut_cell_3d_one_sizes(n, npc, measures, nrw, niw, npo)
   deallocate(iw)
   allocate(rw(nrw), iw(niw), apiece(n), pvol(npo), pfc(6, npo), pfm(merge(3_I4P, 0_I4P, measures), 6, npo))
   call cut_cell_3d_one_pieces(n, tl, x0, x1, y0, y1, z0, z1, cs, alpha, faces, measures, npc, nrw, rw, niw, iw, np, apiece, &
                               cpiece, npo, pvol, pfc, pfm)
   endsubroutine cut_cell_3d_pieces

   pure integer(I4P) function atom_piece(a, nt, na, parent, tgt, pid) result(p)
   !< Piece of atom a of a cell left by `cell_pieces_core` (0: none): its set's id, or the id of the set around it (an
   !< inclusion, `piece_ids`).
   !$acc routine seq
   integer(I4P), intent(in) :: a, nt, na          !< Atom, polygons, atoms.
   integer(I4P), intent(in) :: parent(na)         !< Union-find.
   integer(I4P), intent(in) :: tgt(na), pid(na)   !< Inclusion targets, piece ids.
   integer(I4P)             :: r                  !< Root.

   r = uf_find(na, parent, a)
   if (r <= nt) then
      if (tgt(r) /= 0_I4P) r = tgt(r)
   endif
   p = pid(r)
   endfunction atom_piece

   subroutine cut_cell_3d_totals(tl, x0, x1, y0, y1, z0, z1, fx1, fy1, fz1, alpha, closed)
   !< The fluid fraction of the single cell [x0, x1] x [y0, y1] x [z0, z1] cut by the triangles tl(:, :, 1:n) (its
   !< candidates, increasing facet order), from the fluid fractions of its +x, +y, +z faces (`cell_totals_3d`; issue #102
   !< step 2: the trust test of a multi-piece split at an instant within the step). The faces are taken as closed.
   !< Since issue #105 the device kernel `cut_cell_3d_one_totals` on a host workspace.
   real(R8P),    intent(in)  :: tl(:,:,:)              !< Triangles [3, 3, n].
   real(R8P),    intent(in)  :: x0, x1, y0, y1, z0, z1 !< Cell.
   real(R8P),    intent(in)  :: fx1, fy1, fz1          !< Fluid fractions of the +x, +y, +z faces.
   real(R8P),    intent(out) :: alpha                  !< Fluid fraction.
   logical,      intent(out) :: closed                 !< All faces closed.
   integer(I4P), allocatable :: iw(:)                  !< Workspace.
   integer(I4P)              :: n                      !< Triangles.

   ! the kernel of the device path (issue #105) on a host workspace
   n = size(tl, 3, kind=I4P)
   allocate(iw(max(1_I4P, n)))
   call cut_cell_3d_one_totals(n, tl, x0, x1, y0, y1, z0, z1, fx1, fy1, fz1, size(iw, kind=I4P), iw, alpha, closed)
   endsubroutine cut_cell_3d_totals

   subroutine cut_cell_3d_face(tl, axis, level, u0, u1, v0, v1, flags, closed, alpha, centroid)
   !< The fluid fraction and centroid of the face [u0, u1] x [v0, v1] (in-plane axes in cyclic order) of the plane
   !< x(axis) = level cut by the triangles tl(:, :, 1:n), with the face's corner flags (issue #105: the face sections of
   !< the 3-D piece map, `slice_triangles` + `cut_cell_2d_measures` bit for bit): the kernels `cut_cell_3d_face_count`
   !< and `cut_cell_3d_face_measures` on a host workspace. closed false: the face does not close (no measures).
   real(R8P),    intent(in)  :: tl(:,:,:)      !< Triangles [3, 3, n].
   integer(I4P), intent(in)  :: axis           !< Face normal axis.
   real(R8P),    intent(in)  :: level          !< Face plane.
   real(R8P),    intent(in)  :: u0, u1, v0, v1 !< Face.
   logical,      intent(in)  :: flags(4)       !< Corners inside the solid: (u0,v0), (u1,v0), (u1,v1), (u0,v1).
   logical,      intent(out) :: closed         !< The face boundary closed.
   real(R8P),    intent(out) :: alpha          !< Fluid fraction.
   real(R8P),    intent(out) :: centroid(2)    !< Fluid centroid (the face centre without fluid).
   real(R8P),    allocatable :: rw(:)          !< Workspace.
   integer(I4P), allocatable :: iw(:)          !< Workspace.
   integer(I4P)              :: n, nv, nxs, nps, nrw, niw !< Work.

   n = size(tl, 3, kind=I4P)
   call cut_cell_3d_face_sizes(n, 0_I4P, 0_I4P, nrw, niw)
   allocate(rw(nrw), iw(niw))
   call cut_cell_3d_face_count(n, tl, axis, level, u0, u1, v0, v1, nrw, rw, niw, iw, nv, nxs, nps)
   call cut_cell_3d_face_sizes(n, nxs, nps, nrw, niw)
   deallocate(rw, iw) ; allocate(rw(nrw), iw(niw))
   call cut_cell_3d_face_measures(n, tl, axis, level, u0, u1, v0, v1, flags(1), flags(2), flags(3), flags(4), nxs, nps, nrw, &
                                  rw, niw, iw, closed, alpha, centroid)
   endsubroutine cut_cell_3d_face

   ! One-cell kernels (issue #105, the piece map on the device): `cut_cell_3d_pieces`, `cut_cell_3d_totals` and the face
   ! sections of the map as routine-seq kernels on a workspace, each with its sizes and, where a bound from the
   ! candidates would be wasteful, a count pass (the piercings, the face's crossings). No allocation, plain arrays.

   pure subroutine cut_cell_3d_face_sizes(n, nxs, nps, nrw, niw)
   !< Workspace of a face evaluation (`cut_cell_3d_face_count`, `cut_cell_3d_face_measures`) with n triangles, and nxs
   !< crossings and nps wall pieces of the face's section (the count pass; 0, 0 for the count pass itself): the section
   !< (`slice_triangles_layout`, 8 n + 1 reals and integers), then the one-cell workspace (`cut_cell_2d_one_sizes`).
   !$acc routine seq
   integer(I4P), intent(in)  :: n, nxs, nps   !< Triangles, crossings, wall pieces.
   integer(I4P), intent(out) :: nrw, niw      !< Reals, integers.
   integer(I4P)              :: ru, rv, inx, nrs, nis, nr2, ni2 !< Parts.

   call slice_triangles_layout(n, ru, rv, inx, nrs, nis)
   call cut_cell_2d_one_sizes(nxs, nps, nr2, ni2)
   nrw = nrs + nr2 ; niw = nis + ni2
   endsubroutine cut_cell_3d_face_sizes

   subroutine cut_cell_3d_face_count(n, tri, axis, level, u0, u1, v0, v1, nrw, rw, niw, iw, nv, nxs, nps)
   !< Kernel (issue #105), count pass of a face: the section of the triangles by the face plane x(axis) = level
   !< (`slice_triangles_kernel`, the cut cells' on-plane rule) and the count pass of its walk over the face
   !< [u0, u1] x [v0, v1] (in-plane axes in cyclic order): nv section vertices, nxs crossings, nps wall pieces.
   !$acc routine seq
   integer(I4P), intent(in)    :: n               !< Triangles.
   real(R8P),    intent(in)    :: tri(3, 3, n)    !< Triangles.
   integer(I4P), intent(in)    :: axis            !< Face normal axis.
   real(R8P),    intent(in)    :: level           !< Face plane.
   real(R8P),    intent(in)    :: u0, u1, v0, v1  !< Face.
   integer(I4P), intent(in)    :: nrw, niw        !< Workspace sizes (at least `cut_cell_3d_face_sizes(n, 0, 0)`).
   real(R8P),    intent(inout) :: rw(nrw)         !< Real workspace.
   integer(I4P), intent(inout) :: iw(niw)         !< Integer workspace.
   integer(I4P), intent(out)   :: nv, nxs, nps    !< Section vertices, crossings, wall pieces.
   integer(I4P) :: ru, rv, inx, nrs, nis, id1(1), id2(1), id3(1), id4(2, 1) !< Work.
   real(R8P)    :: rd1(1), rd2(2, 1), rd3(4, 1)   !< Work.

   call slice_triangles_layout(n, ru, rv, inx, nrs, nis)
   call slice_triangles_kernel(n, tri, axis, level, nrs, rw, nis, iw, nv)
   call cut_cell_2d_walk(nv, rw(ru), rw(rv), iw(inx), u0, u1, v0, v1, .false., 0_I4P, 0_I4P, nxs, nps, id1, rd1, id2, rd2, &
                         id3, rd3, id4)
   endsubroutine cut_cell_3d_face_count

   subroutine cut_cell_3d_face_measures(n, tri, axis, level, u0, u1, v0, v1, f00, f10, f11, f01, nxs, nps, nrw, rw, niw, &
                                        iw, closed, alpha, centroid)
   !< Kernel (issue #105): the fluid fraction and centroid of the face [u0, u1] x [v0, v1] of the plane x(axis) = level
   !< cut by the triangles, with its corner flags (inside the solid; corners (u0,v0), (u1,v0), (u1,v1), (u0,v1)): the
   !< section (`slice_triangles_kernel`), then the one-cell evaluation (`cut_cell_2d_one_count`) with the counts nxs, nps
   !< of `cut_cell_3d_face_count`. Bit for bit `slice_triangles` + `cut_cell_2d_measures`. closed false: no measures.
   !$acc routine seq
   integer(I4P), intent(in)    :: n               !< Triangles.
   real(R8P),    intent(in)    :: tri(3, 3, n)    !< Triangles.
   integer(I4P), intent(in)    :: axis            !< Face normal axis.
   real(R8P),    intent(in)    :: level           !< Face plane.
   real(R8P),    intent(in)    :: u0, u1, v0, v1  !< Face.
   logical,      intent(in)    :: f00, f10, f11, f01 !< Corners inside the solid.
   integer(I4P), intent(in)    :: nxs, nps        !< Crossings, wall pieces (`cut_cell_3d_face_count`).
   integer(I4P), intent(in)    :: nrw, niw        !< Workspace sizes (`cut_cell_3d_face_sizes(n, nxs, nps)`).
   real(R8P),    intent(inout) :: rw(nrw)         !< Real workspace.
   integer(I4P), intent(inout) :: iw(niw)         !< Integer workspace.
   logical,      intent(out)   :: closed          !< The face boundary closed.
   real(R8P),    intent(out)   :: alpha, centroid(2) !< Fluid fraction and centroid.
   integer(I4P) :: ru, rv, inx, nrs, nis, nv, np  !< Work.

   call slice_triangles_layout(n, ru, rv, inx, nrs, nis)
   call slice_triangles_kernel(n, tri, axis, level, nrs, rw, nis, iw, nv)
   call cut_cell_2d_one_count(nv, rw(ru), rw(rv), iw(inx), u0, u1, v0, v1, f00, f10, f11, f01, nxs, nps, nrw - nrs, &
                              rw(nrs + 1_I4P), niw - nis, iw(nis + 1_I4P), closed, alpha, centroid, np)
   endsubroutine cut_cell_3d_face_measures

   pure subroutine cut_cell_3d_one_layout(n, npc, measures, ro, io, npo)
   !< Start of each part of a one-cell evaluation's workspace (issue #105; sizes in `cut_cell_3d_one_sizes`), with
   !< nm2 = 3, nm3 = 4 moments with measures (order 1), else 0, and npo = n + 20 + npc pieces with measures, else 0.
   !< Reals: normals(3, n), piercing positions(npc), the kernel's unreturned piece outputs (centroids(3, npo), wetted
   !< areas(npo), wetted centroids(3, npo), wall normals(3, npo), moments(nm3, npo), wall moments(nm3, npo)), section
   !< moments(nm2, 6), then the kernel workspace (`cell_pieces_sizes`). Integers: candidates(n), piercing edges(npc),
   !< triangles(npc), entering flags(npc), then the kernel workspace. ro(11), io(6): the total sizes + 1.
   !$acc routine seq
   integer(I4P), intent(in)  :: n, npc        !< Triangles, piercings.
   logical,      intent(in)  :: measures      !< Measures of several pieces.
   integer(I4P), intent(out) :: ro(11), io(6) !< Starts.
   integer(I4P), intent(out) :: npo           !< Piece capacity of the outputs.
   integer(I4P)              :: nm2, nm3, nrc, nic !< Work.

   nm2 = 0_I4P ; nm3 = 0_I4P ; npo = 0_I4P
   if (measures) then
      nm2 = 3_I4P ; nm3 = 4_I4P ; npo = n + 20_I4P + npc ! mono_count(2, 1), mono_count(3, 1)
   endif
   call cell_pieces_sizes(n, npc, nm2, nm3, .false., nrc, nic)
   ro(1) = 1_I4P ; ro(2) = ro(1) + 3_I4P * n ; ro(3) = ro(2) + npc ; ro(4) = ro(3) + 3_I4P * npo ; ro(5) = ro(4) + npo
   ro(6) = ro(5) + 3_I4P * npo ; ro(7) = ro(6) + 3_I4P * npo ; ro(8) = ro(7) + nm3 * npo ; ro(9) = ro(8) + nm3 * npo
   ro(10) = ro(9) + 6_I4P * nm2 ; ro(11) = ro(10) + nrc
   io(1) = 1_I4P ; io(2) = io(1) + n ; io(3) = io(2) + npc ; io(4) = io(3) + npc ; io(5) = io(4) + npc
   io(6) = io(5) + nic
   endsubroutine cut_cell_3d_one_layout

   pure subroutine cut_cell_3d_one_sizes(n, npc, measures, nrw, niw, npo)
   !< Workspace of `cut_cell_3d_one_pieces` for n triangles and npc piercings (`cut_cell_3d_one_count`), issue #105:
   !<    nrw = 3 n + npc + npo (11 + 2 nm3) + 6 nm2 + nrw_k reals,  niw = n + 3 npc + niw_k integers
   !< (nrw_k, niw_k of `cell_pieces_sizes`), and npo, the piece capacity of its outputs pvol, pfc, pfm.
   !$acc routine seq
   integer(I4P), intent(in)  :: n, npc        !< Triangles, piercings.
   logical,      intent(in)  :: measures      !< Measures of several pieces.
   integer(I4P), intent(out) :: nrw, niw, npo !< Reals, integers, piece capacity.
   integer(I4P)              :: ro(11), io(6) !< Layout.

   call cut_cell_3d_one_layout(n, npc, measures, ro, io, npo)
   nrw = ro(11) - 1_I4P ; niw = io(6) - 1_I4P
   endsubroutine cut_cell_3d_one_sizes

   subroutine cut_cell_3d_one_count(n, tri, x0, x1, y0, y1, z0, z1, niw, iw, npc)
   !< Kernel (issue #105), count pass of a one-cell evaluation: the exact piercings of the cell's 12 edges by the
   !< triangles (`cell_piercings` without fill; a bound from the triangles, 12 n, overshoots ~50 times). iw: at least n
   !< integers of scratch (the candidate list).
   !$acc routine seq
   integer(I4P), intent(in)    :: n                      !< Triangles.
   real(R8P),    intent(in)    :: tri(3, 3, n)           !< Triangles.
   real(R8P),    intent(in)    :: x0, x1, y0, y1, z0, z1 !< Cell.
   integer(I4P), intent(in)    :: niw                    !< Scratch size (>= n).
   integer(I4P), intent(inout) :: iw(niw)                !< Scratch.
   integer(I4P), intent(out)   :: npc                    !< Piercings.
   integer(I4P) :: q, id1(1), id2(1), id3(1)             !< Work.
   real(R8P)    :: c0(3), c1(3), rd1(1)                  !< Work.

   do q = 1_I4P, n
      iw(q) = q
   enddo
   c0(1) = x0 ; c0(2) = y0 ; c0(3) = z0 ; c1(1) = x1 ; c1(2) = y1 ; c1(3) = z1
   call cell_piercings(.false., n, tri, n, iw, c0, c1, 0_I4P, npc, id1, id2, rd1, id3)
   endsubroutine cut_cell_3d_one_count

   subroutine cut_cell_3d_one_pieces(n, tri, x0, x1, y0, y1, z0, z1, cs, alpha, faces, measures, npc, nrw, rw, niw, iw, &
                                     np, apiece, cpiece, npo, pvol, pfc, pfm)
   !< Kernel (issue #105): `cut_cell_3d_pieces` on a workspace (`cut_cell_3d_one_sizes` with the npc of
   !< `cut_cell_3d_one_count`): the normals, the piercings (`cell_piercings`), the kernel (`cell_pieces_3d`, order-1
   !< exponents as constants), then the features (`atom_piece`). Outputs as `cut_cell_3d_pieces`; pvol, pfc, pfm of
   !< capacity npo (written with measures and several pieces). np = -1: the cell is not trusted.
   !$acc routine seq
   integer(I4P), intent(in)    :: n                      !< Triangles.
   real(R8P),    intent(in)    :: tri(3, 3, n)           !< Triangles (the candidates, increasing facet order).
   real(R8P),    intent(in)    :: x0, x1, y0, y1, z0, z1 !< Cell.
   integer(I4P), intent(in)    :: cs(8)                  !< Corner states (0 solid, 1 fluid).
   real(R8P),    intent(in)    :: alpha, faces(6)        !< Cell and face fluid fractions (split test).
   logical,      intent(in)    :: measures               !< Measures of several pieces.
   integer(I4P), intent(in)    :: npc                    !< Piercings (`cut_cell_3d_one_count`).
   integer(I4P), intent(in)    :: nrw, niw               !< Workspace sizes (`cut_cell_3d_one_sizes`).
   real(R8P),    intent(inout) :: rw(nrw)                !< Real workspace.
   integer(I4P), intent(inout) :: iw(niw)                !< Integer workspace.
   integer(I4P), intent(out)   :: np                     !< Pieces (-1: not trusted).
   integer(I4P), intent(out)   :: apiece(n)              !< Piece next to each triangle (0: none).
   integer(I4P), intent(out)   :: cpiece(8)              !< Piece of each corner (0: solid).
   integer(I4P), intent(in)    :: npo                    !< Piece capacity (`cut_cell_3d_one_sizes`).
   real(R8P),    intent(inout) :: pvol(npo), pfc(6, npo), pfm(3, 6, npo) !< Measures (measures, np > 1).
   integer(I4P) :: ro(11), io(6), cro(14), cio(20), mo, nm2, nm3, q, k, nc, na, nivc, nqc, nwc, qwn1, e2(2, 3), e3(3, 4), &
                   id1(1), id2(1), id3(1), id4(1) !< Work.
   real(R8P)    :: c0(3), c1(3), d1(3), d2(3), rd1(1), rd2(1), rd3(3, 1), rd4(1), rd5(3, 1), rd6(1) !< Work.

   do k = 1_I4P, nrw
      rw(k) = 0._R8P
   enddo
   do k = 1_I4P, niw
      iw(k) = 0_I4P
   enddo
   do q = 1_I4P, n
      apiece(q) = 0_I4P
   enddo
   do q = 1_I4P, 8_I4P
      cpiece(q) = 0_I4P
   enddo
   call cut_cell_3d_one_layout(n, npc, measures, ro, io, mo)
   do q = 1_I4P, n
      iw(io(1) + q - 1_I4P) = q
      do k = 1_I4P, 3_I4P
         d1(k) = tri(k, 2, q) - tri(k, 1, q) ; d2(k) = tri(k, 3, q) - tri(k, 1, q)
      enddo
      rw(ro(1) + 3_I4P * q - 3_I4P) = d1(2) * d2(3) - d1(3) * d2(2) ! cross3
      rw(ro(1) + 3_I4P * q - 2_I4P) = d1(3) * d2(1) - d1(1) * d2(3)
      rw(ro(1) + 3_I4P * q - 1_I4P) = d1(1) * d2(2) - d1(2) * d2(1)
   enddo
   c0(1) = x0 ; c0(2) = y0 ; c0(3) = z0 ; c1(1) = x1 ; c1(2) = y1 ; c1(3) = z1
   call cell_piercings(.true., n, tri, n, iw(io(1)), c0, c1, npc, k, iw(io(2)), iw(io(3)), rw(ro(2)), iw(io(4)))
   if (k /= npc .or. mo /= npo) then ! cannot happen: the count pass of the same cell
      np = -1_I4P ; return
   endif
   nm2 = 0_I4P ; nm3 = 0_I4P
   do k = 1_I4P, 3_I4P ! mono_exponents(2, 1): 1, X, Y
      e2(1, k) = 0_I4P ; e2(2, k) = 0_I4P
   enddo
   e2(1, 2) = 1_I4P ; e2(2, 3) = 1_I4P
   do k = 1_I4P, 4_I4P ! mono_exponents(3, 1): 1, X, Y, Z
      e3(1, k) = 0_I4P ; e3(2, k) = 0_I4P ; e3(3, k) = 0_I4P
   enddo
   e3(1, 2) = 1_I4P ; e3(2, 3) = 1_I4P ; e3(3, 4) = 1_I4P
   if (measures) then
      nm2 = 3_I4P ; nm3 = 4_I4P
   endif
   call cell_pieces_3d(measures, n, tri, rw(ro(1)), n, iw(io(1)), x0, x1, y0, y1, z0, z1, cs, alpha, faces, npc, iw(io(2)), &
                       iw(io(3)), rw(ro(2)), iw(io(4)), nm2, nm3, e2, e3, .false., .false., rw(ro(9)), ro(11) - ro(10), &
                       rw(ro(10)), io(6) - io(5), iw(io(5)), np, nivc, nqc, nwc, qwn1, 0_I4P, 0_I4P, 0_I4P, 0_I4P, npo, &
                       0_I4P, 0_I4P, 0_I4P, 0_I4P, pvol, rw(ro(3)), rw(ro(4)), rw(ro(5)), rw(ro(6)), pfc, rw(ro(7)), &
                       rw(ro(8)), pfm, id1, id2, rd1, rd2, rd3, rd4, rd5, rd6, id3, id4)
   if (np < 1_I4P) return
   ! the features, from the kernel's workspace: vertex counts, union-find, inclusion targets, piece ids
   call cell_pieces_layout(n, npc, nm2, nm3, .false., cro, cio)
   nc = io(5) - 1_I4P ; na = n + 20_I4P + npc
   do q = 1_I4P, n
      if (iw(nc + cio(2) + q - 1_I4P) > 0_I4P) apiece(q) = atom_piece(q, n, na, iw(nc + cio(6)), iw(nc + cio(10)), &
                                                                      iw(nc + cio(11)))
   enddo
   do q = 1_I4P, 8_I4P
      if (cs(q) == 1_I4P) cpiece(q) = atom_piece(n + q, n, na, iw(nc + cio(6)), iw(nc + cio(10)), iw(nc + cio(11)))
   enddo
   endsubroutine cut_cell_3d_one_pieces

   subroutine cut_cell_3d_one_totals(n, tri, x0, x1, y0, y1, z0, z1, fx1, fy1, fz1, niw, iw, alpha, closed)
   !< Kernel (issue #105): `cut_cell_3d_totals` on a workspace (iw: at least n integers, the candidate list): the cell's
   !< fluid fraction from its +x, +y, +z face fractions (`cell_totals_3d`, faces taken as closed).
   !$acc routine seq
   integer(I4P), intent(in)    :: n                      !< Triangles.
   real(R8P),    intent(in)    :: tri(3, 3, n)           !< Triangles (the candidates, increasing facet order).
   real(R8P),    intent(in)    :: x0, x1, y0, y1, z0, z1 !< Cell.
   real(R8P),    intent(in)    :: fx1, fy1, fz1          !< Fluid fractions of the +x, +y, +z faces.
   integer(I4P), intent(in)    :: niw                    !< Scratch size (>= n).
   integer(I4P), intent(inout) :: iw(niw)                !< Scratch.
   real(R8P),    intent(out)   :: alpha                  !< Fluid fraction.
   logical,      intent(out)   :: closed                 !< All faces closed.
   real(R8P)                   :: cen(3), wa, wc(3), wn(3) !< Other measures (unused).
   integer(I4P)                :: q                      !< Work.

   do q = 1_I4P, n
      iw(q) = q
   enddo
   call cell_totals_3d(n, tri, n, iw, x0, x1, y0, y1, z0, z1, fx1, fy1, fz1, .true., .true., .true., .true., .true., &
                       .true., alpha, cen, wa, wc, wn, closed)
   endsubroutine cut_cell_3d_one_totals

   subroutine cell_piercings(fill, nf, tri, nt, lst, c0, c1, ncap, npc, pce, pcq, pct, pcen)
   !< Exact crossings of the 12 edges of the cell [c0, c1] by its candidates lst (issue #70): a crossing belongs to the
   !< edge when it lies after the perturbed low corner and before the perturbed high one (`line_crossing_before`), so
   !< the corner states and the crossings of every edge agree. Raw, in the order edge, then candidate: edge, candidate
   !< (position in lst), the kernel's position along the edge, entering (1) or leaving (0); `cell_pieces_core` clamps
   !< the position to the edge or takes the clipped polygon's vertex on it (issue #100: the exact tests before the
   !< kernel, which does the rest). A device kernel since issue #100 step 3c (the device `orient3d`): without fill it
   !< only counts (the arrays, of ncap entries, are not touched), with fill it writes the npc <= ncap piercings.
   !$acc routine seq
   logical,      intent(in)    :: fill          !< Write the piercings (else count them).
   integer(I4P), intent(in)    :: nf            !< Facets.
   real(R8P),    intent(in)    :: tri(3, 3, nf) !< Triangles.
   integer(I4P), intent(in)    :: nt            !< Candidates of the cell.
   integer(I4P), intent(in)    :: lst(nt)       !< Their indexes.
   real(R8P),    intent(in)    :: c0(3), c1(3)  !< Cell corners.
   integer(I4P), intent(in)    :: ncap          !< Capacity of the arrays (>= the piercings with fill; at most 12 nt).
   integer(I4P), intent(out)   :: npc           !< Piercings.
   integer(I4P), intent(inout) :: pce(ncap), pcq(ncap), pcen(ncap) !< Edge, candidate, entering.
   real(R8P),    intent(inout) :: pct(ncap)     !< Position.
   integer(I4P)                :: e, a, kk, q   !< Work.
   real(R8P)                   :: la, lb, tc    !< Edge line, kernel parameter.
   logical                     :: hit, en       !< Crossing, entering.

   npc = 0_I4P
   do e = 1, 12
      a = (e - 1_I4P) / 4_I4P + 1_I4P ; kk = mod(e - 1_I4P, 4_I4P) ! edge axis, sides
      la = merge(c1(mod(a, 3_I4P) + 1_I4P), c0(mod(a, 3_I4P) + 1_I4P), mod(kk, 2_I4P) == 1_I4P)
      lb = merge(c1(mod(a + 1_I4P, 3_I4P) + 1_I4P), c0(mod(a + 1_I4P, 3_I4P) + 1_I4P), kk / 2_I4P == 1_I4P)
      do q = 1, nt
         call tri_line_hit_oac(tri(1, 1, lst(q)), a, la, lb, hit, tc, en) ! the facet's 9 coordinates in sequence
         if (.not. hit) cycle
         if (line_crossing_before(tri(1, 1, lst(q)), a, la, lb, c0(a), en)) cycle
         if (.not. line_crossing_before(tri(1, 1, lst(q)), a, la, lb, c1(a), en)) cycle
         npc = npc + 1_I4P
         if (fill) then
            pce(npc) = e ; pcq(npc) = q ; pct(npc) = tc ; pcen(npc) = merge(1_I4P, 0_I4P, en)
         endif
      enddo
   enddo
   endsubroutine cell_piercings

   pure subroutine cell_pieces_sizes(nt, npc, nm2, nm3, qd, nrw, niw)
   !< Workspace of `cell_pieces_3d` for a cell with nt candidates, npc piercings, nm2 / nm3 moments per face / piece and
   !< the quadrature flag qd (issue #100). With the atoms NA = nt + 8 + npc + 12 (polygons, corners, at most npc + 12
   !< fluid edge intervals NI), the polygon vertices MM = 16 nt and, with qd, the face segments NS = 48 nt + 2 NI (a
   !< polygon edge lies on at most three faces, an interval on two):
   !<    nrw = 48 nt + npc + 2 NI + NA (35 + 2 nm3 + 6 nm2) + 4 MM + 6 NS + 1 reals,
   !<    niw = 17 nt + 3 npc + 2 NI + 4 NA + 3 MM + 2 NS + 2 + (qd: 5 NA) + 1 integers
   !< (layout in `cell_pieces_layout`; the + 1 keeps every slice start inside the slice when the last parts are empty).
   !< Every count of the cell is bounded by its part, so nothing can overflow.
   !$acc routine seq
   integer(I4P), intent(in)  :: nt, npc, nm2, nm3 !< Candidates, piercings, moments per face, per piece.
   logical,      intent(in)  :: qd                !< Quadrature.
   integer(I4P), intent(out) :: nrw, niw          !< Reals, integers.
   integer(I4P)              :: ro(14), io(20)    !< Layout.

   call cell_pieces_layout(nt, npc, nm2, nm3, qd, ro, io)
   nrw = ro(14) ; niw = io(20)
   endsubroutine cell_pieces_sizes

   pure subroutine cell_pieces_layout(nt, npc, nm2, nm3, qd, ro, io)
   !< Start of each part of a cell's workspace (sizes in `cell_pieces_sizes`; ro(14), io(20): the sizes).
   !< Reals: polygons pv(3, 16, nt), piercing positions(npc), interval ranges lo(NI), hi(NI), solid volumes(NA), sort
   !< keys and face segments (4, MM), wall terms(11, NA), face areas(6, NA), measures(17, NA), wall divergence moments
   !< (nm3, NA), wall moments(nm3, NA), face moments(nm2, 6, NA), oriented face segments(6, NS).
   !< Integers: vertex flags(16, nt), vertex counts(nt), piercing edge, polygon, entering(npc), union-find parents(NA),
   !< interval edge(NI), atom(NI), touch flags(NA), inclusion targets(NA), piece ids(NA), sort and segment work(3, MM),
   !< segment face(NS), set(NS), rule starts(NA + 1), wall rule starts(NA + 1), wall cones(NA), fill pointers(NA, NA).
   !$acc routine seq
   integer(I4P), intent(in)  :: nt, npc, nm2, nm3 !< Candidates, piercings, moments per face, per piece.
   logical,      intent(in)  :: qd                !< Quadrature.
   integer(I4P), intent(out) :: ro(14), io(20)    !< Starts (the last: total size).
   integer(I4P)              :: na, ni, mm, ns, nr !< Atoms, intervals, vertices, segments, rule parts.

   na = nt + 20_I4P + npc ; ni = npc + 12_I4P ; mm = 16_I4P * nt
   ns = 0_I4P ; nr = 0_I4P
   if (qd) then
      ns = 48_I4P * nt + 2_I4P * ni ; nr = na
   endif
   ro(1) = 1_I4P
   ro(2) = ro(1) + 48_I4P * nt ; ro(3) = ro(2) + npc ; ro(4) = ro(3) + ni ; ro(5) = ro(4) + ni ; ro(6) = ro(5) + na
   ro(7) = ro(6) + 4_I4P * mm ; ro(8) = ro(7) + 11_I4P * na ; ro(9) = ro(8) + 6_I4P * na ; ro(10) = ro(9) + 17_I4P * na
   ro(11) = ro(10) + nm3 * na ; ro(12) = ro(11) + nm3 * na ; ro(13) = ro(12) + 6_I4P * nm2 * na
   ro(14) = ro(13) + 6_I4P * ns + 1_I4P
   io(1) = 1_I4P
   io(2) = io(1) + 16_I4P * nt ; io(3) = io(2) + nt ; io(4) = io(3) + npc ; io(5) = io(4) + npc ; io(6) = io(5) + npc
   io(7) = io(6) + na ; io(8) = io(7) + ni ; io(9) = io(8) + ni ; io(10) = io(9) + na ; io(11) = io(10) + na
   io(12) = io(11) + na ; io(13) = io(12) + 3_I4P * mm ; io(14) = io(13) + ns ; io(15) = io(14) + ns
   io(16) = io(15) + nr + 1_I4P ; io(17) = io(16) + nr + 1_I4P
   io(18) = io(17) + nr ; io(19) = io(18) + nr ; io(20) = io(19) + nr + 1_I4P
   endsubroutine cell_pieces_layout

   subroutine cell_pieces_3d(fill, nf, tri, nrm, nt, lst, x0, x1, y0, y1, z0, z1, cs, alpha, faces, npc, pce, pcq, pct, &
                             pcen, nm2, nm3, e2, e3, qd, want_iv, secm, nrw, rw, niw, iw, npieces, nivc, nqc, nwc, qwn1, &
                             p0, iv0, q0, w0, npo, nivo, nqo, nwo, nqcd, pvol, pcen_, pwa, pwc, pwn, pfc, pmom, pwmom, pfmom, &
                             ivp, ive, ivl, ivh, qpt, qwt, wpt, wwt, qcnt, wcnt)
   !< Kernel (issue #100): the fluid pieces of the cut cell [x0, x1] x [y0, y1] x [z0, z1] with candidates lst and
   !< piercings (pce, pcq, pct, pcen) from `cell_piercings`, on its workspace (rw, iw; `cell_pieces_sizes`). Count pass
   !< (fill false): npieces (-1 if the boundary states do not close or a multi-piece split does not close, see
   !< `split_closes`), the cell's fluid edge intervals for the links (nivc, several pieces), its rule points nqc and wall
   !< rule points nwc, and the wall cones of a single piece qwn1. Fill pass: the same, and the outputs written at the
   !< cell's offsets (pieces p0 + 1.., intervals iv0 + 1.., rule points q0 + 1.., wall rule points w0 + 1..): with
   !< several pieces their measures, moments, intervals and rules; with one (its measures are the cell totals, its faces
   !< the plane sections) its volume and wall moments, its wall cones and wall rule.
   !$acc routine seq
   logical,      intent(in)    :: fill                   !< Fill pass.
   integer(I4P), intent(in)    :: nf                     !< Facets.
   real(R8P),    intent(in)    :: tri(3, 3, nf), nrm(3, nf) !< Triangles, normals.
   integer(I4P), intent(in)    :: nt                     !< Candidates of the cell.
   integer(I4P), intent(in)    :: lst(nt)                !< Their indexes.
   real(R8P),    intent(in)    :: x0, x1, y0, y1, z0, z1 !< Cell.
   integer(I4P), intent(in)    :: cs(8)                  !< Corner states (0 solid, 1 fluid), exact.
   real(R8P),    intent(in)    :: alpha, faces(6)        !< Cell fraction, face fractions (-x, +x, -y, +y, -z, +z).
   integer(I4P), intent(in)    :: npc                    !< Piercings.
   integer(I4P), intent(in)    :: pce(npc), pcq(npc), pcen(npc) !< Their edges, candidates, entering flags.
   real(R8P),    intent(in)    :: pct(npc)               !< Their positions.
   integer(I4P), intent(in)    :: nm2, nm3               !< Moments per face, per piece (0: none).
   integer(I4P), intent(in)    :: e2(2, nm2), e3(3, nm3) !< Their exponents.
   logical,      intent(in)    :: qd, want_iv            !< Quadrature, intervals.
   real(R8P),    intent(in)    :: secm(nm2, 6)           !< Section moments of the six faces (a single piece).
   integer(I4P), intent(in)    :: nrw, niw               !< Workspace sizes.
   real(R8P),    intent(inout) :: rw(nrw)                !< Real workspace.
   integer(I4P), intent(inout) :: iw(niw)                !< Integer workspace.
   integer(I4P), intent(out)   :: npieces, nivc, nqc, nwc, qwn1 !< Pieces, intervals, rule points, wall rule points, wall cones.
   integer(I4P), intent(in)    :: p0, iv0, q0, w0        !< Pieces, intervals, rule points, wall rule points before the cell's.
   integer(I4P), intent(in)    :: npo, nivo, nqo, nwo, nqcd !< Sizes of the outputs.
   real(R8P),    intent(inout) :: pvol(npo), pcen_(3, npo), pwa(npo), pwc(3, npo), pwn(3, npo), pfc(6, npo) !< Measures.
   real(R8P),    intent(inout) :: pmom(nm3, npo), pwmom(nm3, npo), pfmom(nm2, 6, npo) !< Moments.
   integer(I4P), intent(inout) :: ivp(nivo), ive(nivo)   !< Intervals: piece, cell edge.
   real(R8P),    intent(inout) :: ivl(nivo), ivh(nivo)   !< Intervals: range.
   real(R8P),    intent(inout) :: qpt(3, nqo), qwt(nqo), wpt(3, nwo), wwt(nwo) !< Rules.
   integer(I4P), intent(inout) :: qcnt(nqcd), wcnt(nqcd) !< Rule points per piece.
   integer(I4P)                :: ro(14), io(20), na, ni, mm, ns, nr !< Layout.

   call cell_pieces_layout(nt, npc, nm2, nm3, qd, ro, io)
   na = nt + 20_I4P + npc ; ni = npc + 12_I4P ; mm = 16_I4P * nt
   ns = 0_I4P ; nr = 0_I4P
   if (qd) then
      ns = 48_I4P * nt + 2_I4P * ni ; nr = na
   endif
   call cell_pieces_core(fill, nf, tri, nrm, nt, lst, x0, x1, y0, y1, z0, z1, cs, alpha, faces, npc, pce, pcq, pct, pcen, &
                         nm2, nm3, e2, e3, qd, want_iv, secm, na, ni, mm, ns, nr, &
                         rw(ro(1)), rw(ro(2)), rw(ro(3)), rw(ro(4)), rw(ro(5)), rw(ro(6)), rw(ro(7)), rw(ro(8)), rw(ro(9)), &
                         rw(ro(10)), rw(ro(11)), rw(ro(12)), rw(ro(13)), &
                         iw(io(1)), iw(io(2)), iw(io(3)), iw(io(4)), iw(io(5)), iw(io(6)), iw(io(7)), iw(io(8)), iw(io(9)), &
                         iw(io(10)), iw(io(11)), iw(io(12)), iw(io(13)), iw(io(14)), iw(io(15)), iw(io(16)), iw(io(17)), &
                         iw(io(18)), iw(io(19)), &
                         npieces, nivc, nqc, nwc, qwn1, p0, iv0, q0, w0, npo, nivo, nqo, nwo, nqcd, pvol, pcen_, pwa, pwc, &
                         pwn, pfc, pmom, pwmom, pfmom, ivp, ive, ivl, ivh, qpt, qwt, wpt, wwt, qcnt, wcnt)
   endsubroutine cell_pieces_3d

   subroutine cell_pieces_core(fill, nf, tri, nrm, nt, lst, x0, x1, y0, y1, z0, z1, cs, alpha, faces, npc, pce, pcq, pct, &
                               pcen, nm2, nm3, e2, e3, qd, want_iv, secm, na, ni, mm, ns, nr, &
                               pv, pt, ivl_, ivh_, vol, keyw, wt, fa, pm, wvm, wwm, fmm, fsg, &
                               pfl, pn, pe, pp, pen, parent, ive_, iva, touch, tgt, pid, iwk, fsf, fsr, qst, wst, qwn, fq, fw, &
                               npieces, nivc, nqc, nwc, qwn1, p0, iv0, q0, w0, npo, nivo, nqo, nwo, nqcd, pvol, pcen_, pwa, &
                               pwc, pwn, pfc, pmom, pwmom, pfmom, ivp, ive, ivl, ivh, qpt, qwt, wpt, wwt, qcnt, wcnt)
   !< `cell_pieces_3d` on the workspace parts (see `cell_pieces_layout`). Fluid pieces of the cell cut by the candidates
   !< lst (see the module notes): atoms are the clipped polygons 1..nt, the corners nt+1..nt+8 and the fluid edge
   !< intervals after them, joined by a union-find whose roots are the least atoms of their sets.
   !<
   !< The corner states cs and the crossings of the 12 cell edges are exact under the global perturbation (issue #70):
   !< a crossing belongs to the edge when it lies after the perturbed low corner and before the perturbed high one
   !< (`cell_piercings`), so the corner states and the crossings of every edge agree. Before #70 the piercings were the
   !< clipped polygon vertices on two planes, and a mesh edge or vertex on a cell edge (lattice bodies) gave one
   !< piercing per incident facet: the states did not alternate.
   !$acc routine seq
   logical,      intent(in)    :: fill                   !< Fill pass.
   integer(I4P), intent(in)    :: nf                     !< Facets.
   real(R8P),    intent(in)    :: tri(3, 3, nf), nrm(3, nf) !< Triangles, normals.
   integer(I4P), intent(in)    :: nt                     !< Candidates.
   integer(I4P), intent(in)    :: lst(nt)                !< Their indexes.
   real(R8P),    intent(in)    :: x0, x1, y0, y1, z0, z1 !< Cell.
   integer(I4P), intent(in)    :: cs(8)                  !< Corner states.
   real(R8P),    intent(in)    :: alpha, faces(6)        !< Cell and face fractions.
   integer(I4P), intent(in)    :: npc                    !< Piercings.
   integer(I4P), intent(in)    :: pce(npc), pcq(npc), pcen(npc) !< Edges, candidates, entering.
   real(R8P),    intent(in)    :: pct(npc)               !< Positions.
   integer(I4P), intent(in)    :: nm2, nm3               !< Moments per face, per piece.
   integer(I4P), intent(in)    :: e2(2, nm2), e3(3, nm3) !< Exponents.
   logical,      intent(in)    :: qd, want_iv            !< Quadrature, intervals.
   real(R8P),    intent(in)    :: secm(nm2, 6)           !< Section moments of the faces.
   integer(I4P), intent(in)    :: na, ni, mm, ns, nr     !< Atoms, intervals, polygon vertices, face segments, rule pieces.
   real(R8P),    intent(inout) :: pv(3, 16, nt)          !< Polygons.
   real(R8P),    intent(inout) :: pt(npc)                !< Piercing positions.
   real(R8P),    intent(inout) :: ivl_(ni), ivh_(ni)     !< Fluid intervals: range.
   real(R8P),    intent(inout) :: vol(na)                !< Solid volume of closed wall sets.
   real(R8P),    intent(inout) :: keyw(4 * mm)           !< Sort keys, face segment end points.
   real(R8P),    intent(inout) :: wt(11, na), fa(6, na)  !< Wall terms, face fluid areas (per root).
   real(R8P),    intent(inout) :: pm(17, na)             !< Measures (per piece).
   real(R8P),    intent(inout) :: wvm(nm3, na), wwm(nm3, na), fmm(nm2, 6, na) !< Moments: wall divergence, wall, faces.
   real(R8P),    intent(inout) :: fsg(6, ns)             !< Quadrature: oriented face segments.
   integer(I4P), intent(inout) :: pfl(16, nt), pn(nt)    !< Vertex flags, vertex counts.
   integer(I4P), intent(inout) :: pe(npc), pp(npc), pen(npc) !< Piercings: edge, polygon (0: none in the cell), entering.
   integer(I4P), intent(inout) :: parent(na)             !< Union-find.
   integer(I4P), intent(inout) :: ive_(ni), iva(ni)      !< Fluid intervals: edge, atom.
   integer(I4P), intent(inout) :: touch(na), tgt(na), pid(na) !< Touch flags, inclusion targets, piece ids.
   integer(I4P), intent(inout) :: iwk(3 * mm)            !< Sort and face segment work.
   integer(I4P), intent(inout) :: fsf(ns), fsr(ns)       !< Segment face and set.
   integer(I4P), intent(inout) :: qst(nr + 1), wst(nr + 1) !< Rule starts (per piece).
   integer(I4P), intent(inout) :: qwn(nr), fq(nr), fw(nr) !< Wall cones per piece, fill pointers.
   integer(I4P), intent(out)   :: npieces, nivc, nqc, nwc, qwn1 !< Counts.
   integer(I4P), intent(in)    :: p0, iv0, q0, w0, npo, nivo, nqo, nwo, nqcd !< Offsets, output sizes.
   real(R8P),    intent(inout) :: pvol(npo), pcen_(3, npo), pwa(npo), pwc(3, npo), pwn(3, npo), pfc(6, npo) !< Measures.
   real(R8P),    intent(inout) :: pmom(nm3, npo), pwmom(nm3, npo), pfmom(nm2, 6, npo) !< Moments.
   integer(I4P), intent(inout) :: ivp(nivo), ive(nivo)   !< Intervals: piece, edge.
   real(R8P),    intent(inout) :: ivl(nivo), ivh(nivo)   !< Intervals: range.
   real(R8P),    intent(inout) :: qpt(3, nqo), qwt(nqo), wpt(3, nwo), wwt(nwo) !< Rules.
   integer(I4P), intent(inout) :: qcnt(nqcd), wcnt(nqcd) !< Rule points per piece.
   integer(I4P), parameter     :: NCORN = 8_I4P          !< Corner atoms follow the polygons.
   real(R8P)                   :: c0(3), c1(3), d0(3), e1(3), e2v(3), cr(3), h3(3) !< Cell corners, work.
   integer(I4P)                :: cstate(8)              !< Corner states: -1 unknown, 0 solid, 1 fluid.
   integer(I4P)                :: q, v, w, e, a, natom, niv, nc, npv, cpp, nn, nfs !< Work.
   real(R8P)                   :: tt                     !< Crossing position.
   logical                     :: ok, any_fl, measures   !< Consistency, work, measures needed.

   c0(1) = x0 ; c0(2) = y0 ; c0(3) = z0 ; c1(1) = x1 ; c1(2) = y1 ; c1(3) = z1
   nivc = 0_I4P ; nqc = 0_I4P ; nwc = 0_I4P ; qwn1 = 0_I4P
   do q = 1, nt
      pv(:, 1:3, q) = tri(:, :, lst(q)) ; pfl(1:3, q) = 0_I4P ; npv = 3_I4P
      call clip_cell_flags(pv(:, :, q), pfl(:, q), npv, c0, c1, flat_axis(tri(:, :, lst(q))))
      pn(q) = npv ; if (npv < 3_I4P) pn(q) = 0_I4P
      ! on-plane flags from the coordinates (issue #70): a vertex made by one clip can lie exactly on a plane
      ! clipped before or after it (lattice bodies), and the traces and edge piercings need that flag too
      do v = 1, pn(q)
         pfl(v, q) = 0_I4P
         do a = 1, 3
            if (pv(a, v, q) == c0(a)) pfl(v, q) = ibset(pfl(v, q), 2_I4P * (a - 1_I4P))
            if (pv(a, v, q) == c1(a)) pfl(v, q) = ibset(pfl(v, q), 2_I4P * (a - 1_I4P) + 1_I4P)
         enddo
      enddo
   enddo
   ! piercings (issue #70): the exact crossings of `cell_piercings`, at the clipped polygon's vertex on the edge if it
   ! has one (same rounding), else at the kernel's position clamped to the edge
   do w = 1, npc
      e = pce(w) ; q = pcq(w) ; a = (e - 1_I4P) / 4_I4P + 1_I4P
      tt = min(max(pct(w), c0(a)), c1(a))
      do v = 1, pn(q)
         if (edge_of(pfl(v, q)) == e) then
            tt = pv(a, v, q) ; exit
         endif
      enddo
      pe(w) = e ; pt(w) = tt ; pen(w) = pcen(w) ; pp(w) = merge(q, 0_I4P, pn(q) > 0_I4P)
   enddo
   call sort_pierce(npc, pe, pt, pen, pp)
   ! corner states from the pierced edges, then propagation along the others
   ok = .true. ; cstate = cs ; natom = nt + NCORN ; niv = 0_I4P
   do e = 1, 12 ! check: the crossings alternate from the low corner's state to the high one's
      call walk_edge(e, .false., c0, c1, nt, npc, pe, pt, pen, pp, cstate, ok, na, parent, natom, ni, niv, ive_, iva, &
                     ivl_, ivh_)
      if (.not. ok) exit
   enddo
   do a = 1, 8
      if (cstate(a) == -1_I4P) ok = .false.
   enddo
   if (.not. ok) then
      npieces = -1_I4P ; return
   endif
   ! atoms: polygons 1..nt, corners nt+1..nt+8, intervals after
   do a = 1, na
      parent(a) = a
   enddo
   do e = 1, 12
      call walk_edge(e, .true., c0, c1, nt, npc, pe, pt, pen, pp, cstate, ok, na, parent, natom, ni, niv, ive_, iva, &
                     ivl_, ivh_)
      if (.not. ok) exit
   enddo
   if (.not. ok) then
      npieces = -1_I4P ; return
   endif
   if (nt > 0_I4P) call join_shared_vertices(nt, pv, pn, mm, keyw, iwk(1), iwk(mm + 1), na, parent)
   do a = 1, merge(3_I4P, 0_I4P, nt > 0_I4P) ! (no polygon: no trace)
      call faces_islands(a, 0_I4P, nf, nrm, nt, lst, pv, pfl, pn, mm, keyw(1), keyw(2 * mm + 1), iwk(1), iwk(mm + 1), &
                         iwk(2 * mm + 1), na, parent, ni, niv, ive_, iva, ivl_, ivh_, ok)
      if (.not. ok) exit
      call faces_islands(a, 1_I4P, nf, nrm, nt, lst, pv, pfl, pn, mm, keyw(1), keyw(2 * mm + 1), iwk(1), iwk(mm + 1), &
                         iwk(2 * mm + 1), na, parent, ni, niv, ive_, iva, ivl_, ivh_, ok)
      if (.not. ok) exit
   enddo
   if (.not. ok) then
      npieces = -1_I4P ; return
   endif
   ! count: sets touching the boundary, plus closed wall sets that bound a void
   do a = 1, natom
      touch(a) = 0_I4P ; vol(a) = 0._R8P
   enddo
   do q = 1, nt
      if (pn(q) == 0_I4P) cycle
      w = uf_find(na, parent, q)
      any_fl = .false.
      do v = 1, pn(q)
         if (pfl(v, q) /= 0_I4P) any_fl = .true.
      enddo
      if (any_fl) touch(w) = 1_I4P
      do v = 2, pn(q) - 1
         d0 = pv(:, 1, q) - c0 ; e1 = pv(:, v, q) - pv(:, 1, q) ; e2v = pv(:, v + 1, q) - pv(:, 1, q)
         call cross3_into(e1, e2v, cr)
         vol(w) = vol(w) + dot_product(d0, cr) / 6._R8P
      enddo
   enddo
   do a = 1, NCORN
      if (cstate(a) == 1_I4P) touch(uf_find(na, parent, nt + a)) = 1_I4P
   enddo
   do a = 1, niv
      touch(uf_find(na, parent, iva(a))) = 1_I4P
   enddo
   nc = 0_I4P
   do a = 1, natom
      if (uf_find(na, parent, a) /= a) cycle
      if (touch(a) == 1_I4P) then
         nc = nc + 1_I4P
      elseif (a <= nt) then
         if (pn(a) > 0_I4P .and. vol(a) < 0._R8P) nc = nc + 1_I4P
      endif
   enddo
   npieces = nc
   ! inclusions, piece ids (always: a missing target is no count); the measures where the pass needs them
   call piece_ids(nf, tri, nrm, nt, lst, c1, pv, pfl, pn, na, natom, parent, touch, vol, ni, niv, ive_, iva, ivl_, ivh_, &
                  tgt, pid, nn)
   if (nn < 0_I4P) then
      npieces = -1_I4P ; return
   endif
   measures = fill .or. npieces > 1_I4P .or. qd
   if (.not. measures) return
   call piece_measures(fill, nf, tri, nrm, nt, lst, c0, c1, nm2, nm3, e2, e3, qd, pv, pfl, pn, na, natom, parent, tgt, &
                       pid, ni, niv, ive_, iva, ivl_, ivh_, wt, fa, pm, wvm, wwm, fmm, ns, nfs, fsg, fsf, fsr, nn, qst, wst, &
                       qwn, fw, w0, nwo, wpt, wwt)
   if (npieces > 1_I4P) then ! (issue #70) trust the split only if it closes
      h3 = c1 - c0
      if (.not. split_closes(npieces, pm, h3, alpha, faces)) then
         npieces = -1_I4P ; return
      endif
   endif
   ! counts
   ! the intervals of the links in a callee (issue #100 step 5): niv was bumped by `walk_edge` and `faces_islands`
   ! (intent(inout)), and nvfortran 26.9 -O2 device code read a stale niv in this routine's own loops (#101 item 6)
   if (want_iv .and. npieces > 1_I4P) call piece_link_ivs(.false., na, parent, ni, niv, ive_, iva, ivl_, ivh_, pid, p0, iv0, &
                                                          nivo, ivp, ive, ivl, ivh, nivc)
   if (qd) then
      nqc = qst(nn + 1) - 1_I4P ; nwc = wst(nn + 1) - 1_I4P
      if (nn >= 1_I4P) qwn1 = qwn(1)
   endif
   if (.not. fill) return
   ! fill: several pieces, their measures, moments and intervals; one, its volume and wall moments; the rules
   if (npieces > 1_I4P) then
      do a = 1, nn
         pvol(p0 + a) = pm(1, a)
         pcen_(:, p0 + a) = pm(2:4, a) ; pwa(p0 + a) = pm(5, a) ; pwc(:, p0 + a) = pm(6:8, a)
         pwn(:, p0 + a) = pm(9:11, a) ; pfc(:, p0 + a) = pm(12:17, a)
      enddo
      if (want_iv) call piece_link_ivs(.true., na, parent, ni, niv, ive_, iva, ivl_, ivh_, pid, p0, iv0, nivo, ivp, ive, &
                                       ivl, ivh, cpp)
   endif
   if (nm3 > 0_I4P) then
      do q = 1, natom
         if (pid(q) == 0_I4P) cycle
         a = pid(q)
         pwmom(:, p0 + a) = wwm(:, q)
         if (npieces > 1_I4P) then
            pfmom(:, :, p0 + a) = fmm(:, :, q)
            call volume_moments_k(nm3, nm2, wvm(:, q), fmm(:, 1, q), fmm(:, 2, q), x1 - x0, e2, e3, pmom(:, p0 + a))
         else
            call volume_moments_k(nm3, nm2, wvm(:, q), secm(:, 1), secm(:, 2), x1 - x0, e2, e3, pmom(:, p0 + a))
         endif
      enddo
   endif
   if (qd) call piece_rules(npieces > 1_I4P, nt, c0, c1, pv, pn, na, parent, tgt, pid, nn, ns, nfs, fsg, fsf, fsr, qst, &
                            wst, fq, p0, q0, nqo, qpt, qwt, nqcd, qcnt, wcnt)
   endsubroutine cell_pieces_core

   subroutine piece_link_ivs(fill, na, parent, ni, niv, ive_, iva, ivl_, ivh_, pid, p0, iv0, nivo, ivp, ive, ivl, ivh, nivc)
   !< The fluid edge intervals of a multi-piece cell that belong to a piece (the links' intervals, issue #70): count them
   !< (nivc), with fill also write them at iv0 + 1.. (piece p0 + its id, cell edge, range), in interval order. Its own
   !< routine since issue #100 step 5: niv reaches it as an argument (the caller's loops read a stale niv in nvfortran
   !< 26.9 -O2 device code, #101 item 6).
   !$acc routine seq
   logical,      intent(in)    :: fill                 !< Write the intervals.
   integer(I4P), intent(in)    :: na, ni, niv          !< Atoms, interval capacity, intervals.
   integer(I4P), intent(in)    :: parent(na)           !< Union-find.
   integer(I4P), intent(in)    :: ive_(ni), iva(ni)    !< Intervals: edge, atom.
   real(R8P),    intent(in)    :: ivl_(ni), ivh_(ni)   !< Intervals: range.
   integer(I4P), intent(in)    :: pid(na)              !< Piece ids of the roots.
   integer(I4P), intent(in)    :: p0, iv0, nivo        !< Pieces, intervals before the cell's; output size.
   integer(I4P), intent(inout) :: ivp(nivo), ive(nivo) !< Intervals: piece, cell edge.
   real(R8P),    intent(inout) :: ivl(nivo), ivh(nivo) !< Intervals: range.
   integer(I4P), intent(out)   :: nivc                 !< Intervals of the pieces.
   integer(I4P)                :: a, cp, w             !< Work.

   nivc = 0_I4P ; w = iv0
   do a = 1, niv
      cp = pid(uf_find(na, parent, iva(a)))
      if (cp < 1_I4P) cycle
      nivc = nivc + 1_I4P
      if (.not. fill) cycle
      w = w + 1_I4P
      ivp(w) = p0 + cp ; ive(w) = ive_(a) ; ivl(w) = ivl_(a) ; ivh(w) = ivh_(a)
   enddo
   endsubroutine piece_link_ivs

   pure integer(I4P) function uf_find(na, parent, i) result(r)
   !< Root of atom i (the least atom of its set; no path compression: the sets are small).
   !$acc routine seq
   integer(I4P), intent(in) :: na         !< Atoms.
   integer(I4P), intent(in) :: parent(na) !< Union-find.
   integer(I4P), intent(in) :: i          !< Atom.

   r = i
   do while (parent(r) /= r)
      r = parent(r)
   enddo
   endfunction uf_find

   pure subroutine uf_unite(na, parent, i, j)
   !< Join the sets of i and j: the larger root points to the smaller.
   !$acc routine seq
   integer(I4P), intent(in)    :: na         !< Atoms.
   integer(I4P), intent(inout) :: parent(na) !< Union-find.
   integer(I4P), intent(in)    :: i, j       !< Atoms.
   integer(I4P)                :: ri, rj     !< Roots.

   ri = uf_find(na, parent, i) ; rj = uf_find(na, parent, j)
   if (ri /= rj) parent(max(ri, rj)) = min(ri, rj)
   endsubroutine uf_unite

   pure subroutine walk_edge(ed, build, c0, c1, nt, npc, pe, pt, pen, pp, cstate, ok, na, parent, natom, ni, niv, ive, iva, &
                             ivl, ivh)
   !< Walk the piercings of edge ed from its low corner's exact state. Without `build`: check that they alternate and
   !< end at the high corner's state, reordering crossings at one rounded position (a mesh edge or vertex on the cell
   !< edge: their exact order is the alternation). With `build`: the fluid interval atoms and their joins.
   !$acc routine seq
   integer(I4P), intent(in)    :: ed                   !< Edge.
   logical,      intent(in)    :: build                !< Build the intervals.
   real(R8P),    intent(in)    :: c0(3), c1(3)         !< Cell corners.
   integer(I4P), intent(in)    :: nt, npc              !< Polygons, piercings.
   integer(I4P), intent(inout) :: pe(npc), pen(npc), pp(npc) !< Piercings: edge, entering, polygon.
   real(R8P),    intent(inout) :: pt(npc)              !< Piercings: position.
   integer(I4P), intent(inout) :: cstate(8)            !< Corner states.
   logical,      intent(inout) :: ok                   !< Consistency.
   integer(I4P), intent(in)    :: na                   !< Atoms (bound).
   integer(I4P), intent(inout) :: parent(na)           !< Union-find.
   integer(I4P), intent(inout) :: natom                !< Atoms so far.
   integer(I4P), intent(in)    :: ni                   !< Intervals (bound).
   integer(I4P), intent(inout) :: niv                  !< Intervals so far.
   integer(I4P), intent(inout) :: ive(ni), iva(ni)     !< Intervals: edge, atom.
   real(R8P),    intent(inout) :: ivl(ni), ivh(ni)     !< Intervals: range.
   integer(I4P)                :: st, ii, i1, i2, prev, ax, jt, kt, cl, ch, ti !< Work.
   real(R8P)                   :: tprev, lo, hi, tr   !< Previous position, edge range, swap.

   ax = (ed - 1_I4P) / 4_I4P + 1_I4P
   lo = c0(ax) ; hi = c1(ax)
   cl = corner_of(ed, 0_I4P) ; ch = corner_of(ed, 1_I4P)
   i1 = 0_I4P ; i2 = -1_I4P
   do ii = 1, npc
      if (pe(ii) /= ed) cycle
      if (i1 == 0_I4P) i1 = ii
      i2 = ii
   enddo
   if (i1 == 0_I4P) then ! no piercing
      if (build .and. cstate(cl) == 1_I4P) then
         natom = natom + 1_I4P ; niv = niv + 1_I4P
         ive(niv) = ed ; ivl(niv) = lo ; ivh(niv) = hi ; iva(niv) = natom
         call uf_unite(na, parent, natom, nt + cl) ; call uf_unite(na, parent, natom, nt + ch)
      endif
      return
   endif
   st = cstate(cl) ! exact (issue #70); crossings at one rounded position are reordered below
   prev = nt + cl ; tprev = lo
   do ii = i1, i2
      if ((pen(ii) == 1_I4P) .neqv. (st == 1_I4P)) then ! alternation broken: repair a tie, else not closed
         jt = 0_I4P
         do kt = ii + 1_I4P, i2
            if (abs(pt(kt) - pt(ii)) > 64._R8P * spacing(max(abs(lo), abs(hi)))) exit
            if ((pen(kt) == 1_I4P) .eqv. (st == 1_I4P)) then
               jt = kt ; exit
            endif
         enddo
         if (jt == 0_I4P) then
            ok = .false. ; return
         endif
         ti = pe(ii) ; pe(ii) = pe(jt) ; pe(jt) = ti
         tr = pt(ii) ; pt(ii) = pt(jt) ; pt(jt) = tr
         ti = pen(ii) ; pen(ii) = pen(jt) ; pen(jt) = ti
         ti = pp(ii) ; pp(ii) = pp(jt) ; pp(jt) = ti
      endif
      if (build .and. st == 1_I4P) then
         natom = natom + 1_I4P ; niv = niv + 1_I4P
         ive(niv) = ed ; ivl(niv) = tprev ; ivh(niv) = pt(ii) ; iva(niv) = natom
         if (prev > 0_I4P) call uf_unite(na, parent, natom, prev) ! 0: a crossing without a polygon in the cell
         if (pp(ii) > 0_I4P) call uf_unite(na, parent, natom, pp(ii))
      endif
      st = 1_I4P - st ; prev = pp(ii) ; tprev = pt(ii)
   enddo
   if (.not. build) then ! set (or check) the high corner's state
      if (cstate(ch) == -1_I4P) then
         cstate(ch) = st
      elseif (cstate(ch) /= st) then
         ok = .false.
      endif
   endif
   if (build .and. st == 1_I4P) then
      natom = natom + 1_I4P ; niv = niv + 1_I4P
      ive(niv) = ed ; ivl(niv) = tprev ; ivh(niv) = hi ; iva(niv) = natom
      if (prev > 0_I4P) call uf_unite(na, parent, natom, prev)
      call uf_unite(na, parent, natom, nt + ch)
   endif
   endsubroutine walk_edge

   pure subroutine join_shared_vertices(nt, pv, pn, mm, key, own, idx, na, parent)
   !< Join the polygons that share a vertex (bit-identical points).
   !$acc routine seq
   integer(I4P), intent(in)    :: nt            !< Polygons.
   real(R8P),    intent(in)    :: pv(3, 16, nt) !< Polygons.
   integer(I4P), intent(in)    :: pn(nt)        !< Vertex counts.
   integer(I4P), intent(in)    :: mm            !< Vertices (bound).
   real(R8P),    intent(inout) :: key(3, mm)    !< Vertices.
   integer(I4P), intent(inout) :: own(mm), idx(mm) !< Owner polygon, sorted order.
   integer(I4P), intent(in)    :: na            !< Atoms.
   integer(I4P), intent(inout) :: parent(na)    !< Union-find.
   integer(I4P)                :: m, ii, qq, vv !< Work.

   m = 0_I4P
   do qq = 1, nt
      do vv = 1, pn(qq)
         m = m + 1_I4P ; key(:, m) = pv(:, vv, qq) ; own(m) = qq
      enddo
   enddo
   call sort_keys(3_I4P, m, key, idx)
   do ii = 2, m
      if (key(1, idx(ii)) == key(1, idx(ii - 1)) .and. key(2, idx(ii)) == key(2, idx(ii - 1)) .and. &
          key(3, idx(ii)) == key(3, idx(ii - 1))) call uf_unite(na, parent, own(idx(ii)), own(idx(ii - 1)))
   enddo
   endsubroutine join_shared_vertices

   pure subroutine faces_islands(ax, sd, nf, nrm, nt, lst, pv, pfl, pn, mm, su, sv, sp, sc, stouch, na, parent, ni, niv, &
                                 ive, iva, ivl, ivh, ok)
   !< Join every solid island traced on the face (axis ax, side sd) to the fluid around it: a loop of wall polygon edges
   !< on the face that touches no cell edge, the fluid outside it, joins the nearest trace, or the fluid interval of the
   !< face edge, a ray in +u from its rightmost point reaches.
   !$acc routine seq
   integer(I4P), intent(in)    :: ax, sd           !< Face.
   integer(I4P), intent(in)    :: nf               !< Facets.
   real(R8P),    intent(in)    :: nrm(3, nf)       !< Normals.
   integer(I4P), intent(in)    :: nt               !< Polygons.
   integer(I4P), intent(in)    :: lst(nt)          !< Their facets.
   real(R8P),    intent(in)    :: pv(3, 16, nt)    !< Polygons.
   integer(I4P), intent(in)    :: pfl(16, nt), pn(nt) !< Vertex flags, counts.
   integer(I4P), intent(in)    :: mm               !< Segments (bound).
   real(R8P),    intent(inout) :: su(2, mm), sv(2, mm) !< Segment end points in face coordinates.
   integer(I4P), intent(inout) :: sp(mm), sc(mm), stouch(mm) !< Segment polygon, component, touch flag.
   integer(I4P), intent(in)    :: na               !< Atoms.
   integer(I4P), intent(inout) :: parent(na)       !< Union-find.
   integer(I4P), intent(in)    :: ni, niv          !< Intervals: bound, number.
   integer(I4P), intent(in)    :: ive(ni), iva(ni) !< Intervals: edge, atom.
   real(R8P),    intent(in)    :: ivl(ni), ivh(ni) !< Intervals: range.
   logical,      intent(inout) :: ok               !< Consistency.
   integer(I4P)                :: bt, a1, a2, ns, ii, jj, qq, vv, best, comp, sides(3), ed, iv, l !< Work.
   real(R8P)                   :: uv(2), vv0, uc, ubest, nbest !< Work.
   logical                     :: found            !< Work.

   bt = 2_I4P * (ax - 1_I4P) + sd
   a1 = mod(ax, 3_I4P) + 1_I4P ; a2 = mod(ax + 1_I4P, 3_I4P) + 1_I4P
   ns = 0_I4P
   do qq = 1, nt
      do vv = 1, pn(qq)
         jj = mod(vv, pn(qq)) + 1
         if (.not. (btest(pfl(vv, qq), bt) .and. btest(pfl(jj, qq), bt))) cycle
         ns = ns + 1_I4P
         su(1, ns) = pv(a1, vv, qq) ; su(2, ns) = pv(a1, jj, qq) ; sv(1, ns) = pv(a2, vv, qq) ; sv(2, ns) = pv(a2, jj, qq)
         sp(ns) = qq
         stouch(ns) = 0_I4P
         if (edge_of(pfl(vv, qq)) /= 0_I4P .or. edge_of(pfl(jj, qq)) /= 0_I4P .or. &
             popcnt(pfl(vv, qq)) > 2 .or. popcnt(pfl(jj, qq)) > 2) stouch(ns) = 1_I4P
      enddo
   enddo
   if (ns == 0_I4P) return
   ! segment components by shared end points (small sets: quadratic)
   do ii = 1, ns
      sc(ii) = ii
   enddo
   do ii = 1, ns
      do jj = ii + 1, ns
         if (sc(ii) == sc(jj)) cycle
         if ((su(1, ii) == su(1, jj) .and. sv(1, ii) == sv(1, jj)) .or. (su(1, ii) == su(2, jj) .and. sv(1, ii) == sv(2, jj)) &
             .or. (su(2, ii) == su(1, jj) .and. sv(2, ii) == sv(1, jj)) .or. &
             (su(2, ii) == su(2, jj) .and. sv(2, ii) == sv(2, jj))) then
            iv = max(sc(ii), sc(jj)) ; best = min(sc(ii), sc(jj))
            do l = 1, ns
               if (sc(l) == iv) sc(l) = best
            enddo
         endif
      enddo
   enddo
   do ii = 1, ns
      found = .false.
      do l = 1, ns
         if (stouch(l) == 1_I4P .and. sc(l) == sc(ii)) found = .true.
      enddo
      if (found) stouch(ii) = 1_I4P
   enddo
   do comp = 1, ns
      ii = 0_I4P
      do l = 1, ns
         if (sc(l) == comp) then
            ii = l ; exit
         endif
      enddo
      if (ii == 0_I4P) cycle
      if (stouch(ii) == 1_I4P) cycle
      ! rightmost point of the loop and the incident segment with the largest |n_u|
      uv(1) = -huge(1._R8P) ; uv(2) = -huge(1._R8P)
      do jj = 1, ns
         if (sc(jj) /= comp) cycle
         do iv = 1, 2
            if (su(iv, jj) > uv(1) .or. (su(iv, jj) == uv(1) .and. sv(iv, jj) > uv(2))) then
               uv(1) = su(iv, jj) ; uv(2) = sv(iv, jj)
            endif
         enddo
      enddo
      best = 0_I4P ; nbest = 0._R8P
      do jj = 1, ns
         if (sc(jj) /= comp) cycle
         if (.not. ((su(1, jj) == uv(1) .and. sv(1, jj) == uv(2)) .or. (su(2, jj) == uv(1) .and. sv(2, jj) == uv(2)))) cycle
         if (abs(nrm(a1, lst(sp(jj)))) > abs(nbest)) then
            best = jj ; nbest = nrm(a1, lst(sp(jj)))
         endif
      enddo
      if (best == 0_I4P .or. nbest <= 0._R8P) cycle ! a hole (fluid inside the loop): nothing to join
      ! ray in +u from the rightmost point: the nearest trace of another set, else the face edge
      vv0 = uv(2) ; ubest = huge(1._R8P) ; qq = 0_I4P
      do jj = 1, ns
         if (sc(jj) == comp) cycle
         if ((sv(1, jj) > vv0) .eqv. (sv(2, jj) > vv0)) cycle
         uc = su(1, jj) + (vv0 - sv(1, jj)) / (sv(2, jj) - sv(1, jj)) * (su(2, jj) - su(1, jj))
         if (uc > uv(1) .and. uc < ubest) then
            ubest = uc ; qq = sp(jj)
         endif
      enddo
      if (qq /= 0_I4P) then
         call uf_unite(na, parent, sp(best), qq)
         cycle
      endif
      sides = 0_I4P ; sides(ax) = sd ; sides(a1) = 1_I4P
      ed = edge_index(a2, sides)
      qq = 0_I4P
      do jj = 1, niv
         if (ive(jj) == ed .and. ivl(jj) <= vv0 .and. vv0 <= ivh(jj)) qq = iva(jj)
      enddo
      if (qq == 0_I4P) then
         ok = .false. ; return
      endif
      call uf_unite(na, parent, sp(best), qq)
   enddo
   endsubroutine faces_islands

   pure subroutine piece_ids(nf, tri, nrm, nt, lst, c1, pv, pfl, pn, na, natom, parent, touch, vol, ni, niv, ive, iva, &
                             ivl, ivh, tgt, pid, nn)
   !< Inclusion targets and piece ids. An inclusion (a closed set of positive solid volume) goes to the set around it
   !< (`inclusion_target`; nn = -1 if one is not found); the counted sets (touching the boundary, or closed voids) get
   !< ids 1..nn in the order of their roots.
   !$acc routine seq
   integer(I4P), intent(in)    :: nf               !< Facets.
   real(R8P),    intent(in)    :: tri(3, 3, nf), nrm(3, nf) !< Triangles, normals.
   integer(I4P), intent(in)    :: nt               !< Polygons.
   integer(I4P), intent(in)    :: lst(nt)          !< Their facets.
   real(R8P),    intent(in)    :: c1(3)            !< Cell high corner.
   real(R8P),    intent(in)    :: pv(3, 16, nt)    !< Polygons.
   integer(I4P), intent(in)    :: pfl(16, nt), pn(nt) !< Vertex flags, counts.
   integer(I4P), intent(in)    :: na, natom        !< Atoms: bound, number.
   integer(I4P), intent(in)    :: parent(na)       !< Union-find.
   integer(I4P), intent(in)    :: touch(na)        !< Touch flags.
   real(R8P),    intent(in)    :: vol(na)          !< Solid volumes.
   integer(I4P), intent(in)    :: ni, niv          !< Intervals: bound, number.
   integer(I4P), intent(in)    :: ive(ni), iva(ni) !< Intervals: edge, atom.
   real(R8P),    intent(in)    :: ivl(ni), ivh(ni) !< Intervals: range.
   integer(I4P), intent(inout) :: tgt(na), pid(na) !< Inclusion targets, piece ids.
   integer(I4P), intent(out)   :: nn               !< Pieces (-1: an inclusion without a target).
   integer(I4P)                :: r, kk, guard     !< Work.

   do r = 1, natom
      tgt(r) = 0_I4P ; pid(r) = 0_I4P
   enddo
   nn = -1_I4P
   do r = 1, nt
      if (uf_find(na, parent, r) /= r .or. touch(r) == 1_I4P .or. pn(r) == 0_I4P .or. vol(r) < 0._R8P) cycle
      tgt(r) = inclusion_target(r, nf, tri, nrm, nt, lst, c1, pv, pfl, pn, na, parent, ni, niv, ive, iva, ivl, ivh)
      if (tgt(r) == 0_I4P) return
   enddo
   do r = 1, nt
      if (tgt(r) == 0_I4P) cycle
      kk = tgt(r) ; guard = 0_I4P
      do while (tgt(kk) /= 0_I4P .and. guard < natom)
         kk = tgt(kk) ; guard = guard + 1_I4P
      enddo
      tgt(r) = kk
   enddo
   nn = 0_I4P
   do r = 1, natom
      if (uf_find(na, parent, r) /= r) cycle
      if (touch(r) == 1_I4P .or. (r <= nt .and. tgt(r) == 0_I4P .and. vol(r) < 0._R8P)) then
         nn = nn + 1_I4P ; pid(r) = nn
      endif
   enddo
   endsubroutine piece_ids

   pure integer(I4P) function inclusion_target(ri, nf, tri, nrm, nt, lst, c1, pv, pfl, pn, na, parent, ni, niv, ive, iva, &
                                               ivl, ivh) result(tr)
   !< Root of the set around the inclusion ri: the nearest wall a ray in +x from its rightmost vertex hits (exact
   !< inclusive test on the projected triangle), else the fluid region where the ray leaves the cell through the +x face
   !< (the ray of `faces_islands` on that face); 0 if not found.
   !$acc routine seq
   integer(I4P), intent(in) :: ri               !< Root of the inclusion.
   integer(I4P), intent(in) :: nf               !< Facets.
   real(R8P),    intent(in) :: tri(3, 3, nf), nrm(3, nf) !< Triangles, normals.
   integer(I4P), intent(in) :: nt               !< Polygons.
   integer(I4P), intent(in) :: lst(nt)          !< Their facets.
   real(R8P),    intent(in) :: c1(3)            !< Cell high corner.
   real(R8P),    intent(in) :: pv(3, 16, nt)    !< Polygons.
   integer(I4P), intent(in) :: pfl(16, nt), pn(nt) !< Vertex flags, counts.
   integer(I4P), intent(in) :: na               !< Atoms.
   integer(I4P), intent(in) :: parent(na)       !< Union-find.
   integer(I4P), intent(in) :: ni, niv          !< Intervals: bound, number.
   integer(I4P), intent(in) :: ive(ni), iva(ni) !< Intervals: edge, atom.
   real(R8P),    intent(in) :: ivl(ni), ivh(ni) !< Intervals: range.
   real(R8P)                :: pr(3), t(3, 3), nn(3), xh, xb, o(3), ub, uc !< Work.
   integer(I4P)             :: q2, v2, j2, qb, ed, sides(3) !< Work.

   pr = -huge(1._R8P)
   do q2 = 1, nt
      if (pn(q2) == 0_I4P) cycle
      if (uf_find(na, parent, q2) /= ri) cycle
      do v2 = 1, pn(q2)
         if (pv(1, v2, q2) > pr(1)) pr = pv(:, v2, q2)
      enddo
   enddo
   xb = huge(1._R8P) ; qb = 0_I4P
   do q2 = 1, nt
      if (pn(q2) == 0_I4P) cycle
      if (uf_find(na, parent, q2) == ri) cycle
      t = tri(:, :, lst(q2)) ; nn = nrm(:, lst(q2))
      if (nn(1) == 0._R8P) cycle
      if (orient2d_xy(t(2, 1), t(3, 1), t(2, 2), t(3, 2), t(2, 3), t(3, 3)) == 0._R8P) cycle
      o(1) = orient2d_xy(t(2, 1), t(3, 1), t(2, 2), t(3, 2), pr(2), pr(3))
      o(2) = orient2d_xy(t(2, 2), t(3, 2), t(2, 3), t(3, 3), pr(2), pr(3))
      o(3) = orient2d_xy(t(2, 3), t(3, 3), t(2, 1), t(3, 1), pr(2), pr(3))
      if (.not. ((o(1) >= 0._R8P .and. o(2) >= 0._R8P .and. o(3) >= 0._R8P) .or. &
                 (o(1) <= 0._R8P .and. o(2) <= 0._R8P .and. o(3) <= 0._R8P))) cycle
      xh = t(1, 1) - (nn(2) * (pr(2) - t(2, 1)) + nn(3) * (pr(3) - t(3, 1))) / nn(1)
      if (xh > pr(1) .and. xh <= c1(1) .and. xh < xb) then
         xb = xh ; qb = q2
      endif
   enddo
   if (qb /= 0_I4P) then
      tr = uf_find(na, parent, qb) ; return
   endif
   ! the +x face, (u, v) = (y, z): the nearest trace in +u, else the fluid interval of the edge u = high
   ub = huge(1._R8P) ; qb = 0_I4P
   do q2 = 1, nt
      do v2 = 1, pn(q2)
         j2 = mod(v2, pn(q2)) + 1_I4P
         if (.not. (btest(pfl(v2, q2), 1) .and. btest(pfl(j2, q2), 1))) cycle
         if ((pv(3, v2, q2) > pr(3)) .eqv. (pv(3, j2, q2) > pr(3))) cycle
         uc = pv(2, v2, q2) + (pr(3) - pv(3, v2, q2)) / (pv(3, j2, q2) - pv(3, v2, q2)) * (pv(2, j2, q2) - pv(2, v2, q2))
         if (uc > pr(2) .and. uc < ub) then
            ub = uc ; qb = q2
         endif
      enddo
   enddo
   if (qb /= 0_I4P) then
      tr = uf_find(na, parent, qb) ; return
   endif
   sides(1) = 1_I4P ; sides(2) = 1_I4P ; sides(3) = 0_I4P ; ed = edge_index(3_I4P, sides)
   tr = 0_I4P
   do j2 = 1, niv
      if (ive(j2) == ed .and. ivl(j2) <= pr(3) .and. pr(3) <= ivh(j2)) tr = uf_find(na, parent, iva(j2))
   enddo
   endfunction inclusion_target

   pure logical function across_crosses(fi, ax, lev, nf, tri, nt, lst) result(yes)
   !< The facet of the cell across the edge of facet fi that lies on the plane x(ax) = lev has a vertex beyond the
   !< plane (x(ax) > lev); .false. if fi has no edge on the plane or no facet of the cell shares it.
   !$acc routine seq
   integer(I4P), intent(in) :: fi            !< Facet.
   integer(I4P), intent(in) :: ax            !< Plane axis.
   real(R8P),    intent(in) :: lev           !< Plane level.
   integer(I4P), intent(in) :: nf            !< Facets.
   real(R8P),    intent(in) :: tri(3, 3, nf) !< Triangles.
   integer(I4P), intent(in) :: nt            !< Candidates.
   integer(I4P), intent(in) :: lst(nt)       !< Their facets.
   integer(I4P)             :: m1, m2, g, mm, nshare, fg !< Work.

   yes = .false.
   do m1 = 1, 3
      m2 = mod(m1, 3_I4P) + 1_I4P
      if (tri(ax, m1, fi) /= lev .or. tri(ax, m2, fi) /= lev) cycle
      do g = 1, nt
         fg = lst(g)
         if (fg == fi) cycle
         nshare = 0_I4P
         do mm = 1, 3
            if ((tri(1, mm, fg) == tri(1, m1, fi) .and. tri(2, mm, fg) == tri(2, m1, fi) .and. &
                 tri(3, mm, fg) == tri(3, m1, fi)) .or. (tri(1, mm, fg) == tri(1, m2, fi) .and. &
                 tri(2, mm, fg) == tri(2, m2, fi) .and. tri(3, mm, fg) == tri(3, m2, fi))) nshare = nshare + 1_I4P
         enddo
         if (nshare == 2_I4P .and. max(tri(ax, 1, fg), tri(ax, 2, fg), tri(ax, 3, fg)) > lev) then
            yes = .true. ; return
         endif
      enddo
   enddo
   endfunction across_crosses

   subroutine piece_measures(fill, nf, tri, nrm, nt, lst, c0, c1, nm2, nm3, e2, e3, qd, pv, pfl, pn, na, natom, parent, &
                             tgt, pid, ni, niv, ive, iva, ivl, ivh, wt, fa, pm, wvm, wwm, fmm, ns, nfs, fsg, fsf, fsr, nn, &
                             qst, wst, qwn, fw, w0, nwo, wpt, wwt)
   !< Measures of the counted sets (ids 1..nn): pm(1) fluid volume, pm(2:4) centroid, pm(5) wetted area, pm(6:8) wetted
   !< centroid, pm(9:11) outward normal integral, pm(12:17) fluid fraction of the faces -x, +x, -y, +y, -z, +z.
   !<
   !< Walls: the divergence-theorem terms of every polygon go to its set (the outward normal of the fluid is minus the
   !< triangle's). Faces: the fluid area of each face by Green's theorem in face coordinates local to c0,
   !< A = oint u dv counter-clockwise seen from +e_a, over the boundary arcs of the fluid region of the face: the fluid
   !< edge intervals (an arc on a low edge, u = 0 or v = 0, adds nothing) and the trace segments. A clipped polygon lies
   !< inside the cell, so the fluid is on the left of its trace as wound on a high face and on the right on a low face:
   !< the orientation comes from the winding, no sign test. Volume and moments need the high faces only (local
   !< coordinates). With fill, the moments and the wall rule points (written at w0 + their place); with qd, the face
   !< segments of the rules (fsg, nfs) and the rule starts per piece (qst: wall cones qwn, then the segment cones; wst).
   !$acc routine seq
   logical,      intent(in)    :: fill                   !< Fill pass.
   integer(I4P), intent(in)    :: nf                     !< Facets.
   real(R8P),    intent(in)    :: tri(3, 3, nf), nrm(3, nf) !< Triangles, normals.
   integer(I4P), intent(in)    :: nt                     !< Polygons.
   integer(I4P), intent(in)    :: lst(nt)                !< Their facets.
   real(R8P),    intent(in)    :: c0(3), c1(3)           !< Cell corners.
   integer(I4P), intent(in)    :: nm2, nm3               !< Moments per face, per piece.
   integer(I4P), intent(in)    :: e2(2, nm2), e3(3, nm3) !< Exponents.
   logical,      intent(in)    :: qd                     !< Quadrature.
   real(R8P),    intent(in)    :: pv(3, 16, nt)          !< Polygons.
   integer(I4P), intent(in)    :: pfl(16, nt), pn(nt)    !< Vertex flags, counts.
   integer(I4P), intent(in)    :: na, natom              !< Atoms: bound, number.
   integer(I4P), intent(in)    :: parent(na), tgt(na), pid(na) !< Union-find, inclusion targets, piece ids.
   integer(I4P), intent(in)    :: ni, niv                !< Intervals: bound, number.
   integer(I4P), intent(in)    :: ive(ni), iva(ni)       !< Intervals: edge, atom.
   real(R8P),    intent(in)    :: ivl(ni), ivh(ni)       !< Intervals: range.
   real(R8P),    intent(inout) :: wt(11, na), fa(6, na), pm(17, na) !< Wall terms, face areas (per root), measures.
   real(R8P),    intent(inout) :: wvm(nm3, na), wwm(nm3, na), fmm(nm2, 6, na) !< Moments (per root).
   integer(I4P), intent(in)    :: ns                     !< Face segments (bound).
   integer(I4P), intent(out)   :: nfs                    !< Face segments.
   real(R8P),    intent(inout) :: fsg(6, ns)             !< Face segments.
   integer(I4P), intent(inout) :: fsf(ns), fsr(ns)       !< Their faces and sets.
   integer(I4P), intent(in)    :: nn                     !< Pieces.
   integer(I4P), intent(inout) :: qst(*), wst(*), qwn(*), fw(*) !< Rule starts, wall cones, wall fill pointers (qd).
   integer(I4P), intent(in)    :: w0, nwo                !< Wall rule points before the cell's, size of the output.
   real(R8P),    intent(inout) :: wpt(3, nwo), wwt(nwo)  !< Wall rule.
   real(R8P)                   :: cc(3), ts(3, 3), tp(3), mtmp(MONO2_MAX), h(3), pl(3), ql(3), sg, vp, mp(3), hf(3) !< Work.
   real(R8P)                   :: d1(3), d2(3), d3(3), e1(3), e2v(3), ga(2), gb(2), tp7(3, 7), tw7(7), sa(3), sb(3), s !< Work.
   integer(I4P)                :: qq, vv, jj, r, rr, ax, sd, bt, b1, b2, kk, ee, k1, k2, s1, s2, gv, kq, l, a !< Work.
   logical                     :: inplane, outside       !< Polygon in the face plane, its outward normal leaves the cell.

   h = c1 - c0
   do r = 1, natom
      wt(:, r) = 0._R8P ; fa(:, r) = 0._R8P
      if (nm3 > 0_I4P) then
         wvm(:, r) = 0._R8P ; wwm(:, r) = 0._R8P ; fmm(:, :, r) = 0._R8P
      endif
   enddo
   cc = c0 + 0.5_R8P * h
   nfs = 0_I4P
   if (qd) then ! wall cones (36 per fan triangle) and wall rule points (7) per piece, before the segments
      do kq = 1, nn + 1
         qst(kq) = 0_I4P ; wst(kq) = 0_I4P
      enddo
      do kq = 1, nn
         qwn(kq) = 0_I4P
      enddo
      do qq = 1, nt
         if (pn(qq) == 0_I4P) cycle
         rr = uf_find(na, parent, qq) ; if (tgt(rr) /= 0_I4P) rr = tgt(rr)
         if (pid(rr) /= 0_I4P) then
            qst(pid(rr) + 1) = qst(pid(rr) + 1) + 36_I4P * (pn(qq) - 2_I4P)
            qwn(pid(rr)) = qwn(pid(rr)) + 36_I4P * (pn(qq) - 2_I4P)
         endif
         if (tgt(rr) /= 0_I4P) rr = tgt(rr) ! the wall points of an inclusion follow its target once more (as before #100)
         if (pid(rr) /= 0_I4P) wst(pid(rr) + 1) = wst(pid(rr) + 1) + 7_I4P * (pn(qq) - 2_I4P)
      enddo
      wst(1) = 1_I4P
      do kq = 1, nn
         wst(kq + 1) = wst(kq + 1) + wst(kq) ; fw(kq) = wst(kq)
      enddo
   endif
   ! walls and traces
   do qq = 1, nt
      if (pn(qq) == 0_I4P) cycle
      r = uf_find(na, parent, qq) ; if (tgt(r) /= 0_I4P) r = tgt(r)
      do vv = 2, pn(qq) - 1
         d1 = pv(:, 1, qq) - c0 ; d2 = pv(:, vv, qq) - c0 ; d3 = pv(:, vv + 1, qq) - c0
         call tri_terms(d1, d2, d3, wt(:, r))
         if (qd .and. fill) then ! wall rule on the fan triangle
            rr = r ; if (tgt(rr) /= 0_I4P) rr = tgt(rr)
            if (pid(rr) /= 0_I4P) then
               call triangle_rule(pv(:, 1, qq), pv(:, vv, qq), pv(:, vv + 1, qq), tp7, tw7, .false.)
               kq = pid(rr)
               do gv = 1, 7
                  wpt(:, w0 + fw(kq)) = tp7(:, gv) ; wwt(w0 + fw(kq)) = tw7(gv) ; fw(kq) = fw(kq) + 1_I4P
               enddo
            endif
         endif
         if (fill .and. nm3 > 0_I4P) then
            ts(:, 1) = (pv(:, 1, qq) - cc) / h ; ts(:, 2) = (pv(:, vv, qq) - cc) / h ; ts(:, 3) = (pv(:, vv + 1, qq) - cc) / h
            e1 = pv(:, vv, qq) - pv(:, 1, qq) ; e2v = pv(:, vv + 1, qq) - pv(:, 1, qq)
            call cross3_into(e1, e2v, tp)
            call triangle_moments(ts(:, 1), ts(:, 2), ts(:, 3), e3, h(1) * h(2) * h(3), 0.5_R8P * norm2_3(tp), wvm(:, r), &
                                  wwm(:, r))
         endif
      enddo
      do ax = 1, 3
         b1 = mod(ax, 3_I4P) + 1_I4P ; b2 = mod(ax + 1_I4P, 3_I4P) + 1_I4P
         do sd = 0, 1
            bt = 2_I4P * (ax - 1_I4P) + sd ; sg = merge(1._R8P, -1._R8P, sd == 1_I4P)
            inplane = .true.
            do vv = 1, pn(qq)
               if (.not. btest(pfl(vv, qq), bt)) inplane = .false.
            enddo
            outside = (sd == 1_I4P .and. nrm(ax, lst(qq)) > 0._R8P) .or. (sd == 0_I4P .and. nrm(ax, lst(qq)) < 0._R8P)
            do vv = 1, pn(qq)
               jj = mod(vv, pn(qq)) + 1_I4P
               if (.not. (btest(pfl(vv, qq), bt) .and. btest(pfl(jj, qq), bt))) cycle
               ! traces on the perturbed face (issue #70): the face plane is taken at c + eps (#69)
               if (inplane) then ! the polygon lies in the face plane, just below the perturbed one
                  if (outside) exit ! solid on the cell side: the perturbed face is fluid there, no boundary
                  ! solid beyond the face: its outline bounds the fluid (it stands for the facets around it,
                  ! which cross the perturbed plane), except along the cell edges, where the fluid edge
                  ! intervals carry the boundary
                  if (iand(iand(pfl(vv, qq), pfl(jj, qq)), not(ibset(0_I4P, bt))) /= 0_I4P) cycle
               elseif (max(tri(ax, 1, lst(qq)), tri(ax, 2, lst(qq)), tri(ax, 3, lst(qq))) <= &
                       merge(c1(ax), c0(ax), sd == 1_I4P)) then
                  ! the facet ends on the face plane, which the perturbed plane does not cut: its edge on the plane
                  ! bounds the fluid only if the facet across that edge crosses the plane (that facet's polygon in
                  ! the cell is the edge alone, so this one stands for it)
                  if (.not. across_crosses(lst(qq), ax, merge(c1(ax), c0(ax), sd == 1_I4P), nf, tri, nt, lst)) cycle
               endif
               pl = pv(:, vv, qq) - c0 ; ql = pv(:, jj, qq) - c0
               fa(bt + 1, r) = fa(bt + 1, r) + sg * 0.5_R8P * (pl(b1) + ql(b1)) * (ql(b2) - pl(b2))
               if (qd) then ! the trace, counter-clockwise seen from +e_ax
                  nfs = nfs + 1_I4P ; fsf(nfs) = bt + 1_I4P ; fsr(nfs) = r
                  if (sg > 0._R8P) then
                     fsg(1:3, nfs) = pv(:, vv, qq) ; fsg(4:6, nfs) = pv(:, jj, qq)
                  else
                     fsg(1:3, nfs) = pv(:, jj, qq) ; fsg(4:6, nfs) = pv(:, vv, qq)
                  endif
               endif
               if (fill .and. nm2 > 0_I4P) then
                  mtmp(1:nm2) = 0._R8P
                  ga(1) = pl(b1) / h(b1) - 0.5_R8P ; ga(2) = pl(b2) / h(b2) - 0.5_R8P
                  gb(1) = ql(b1) / h(b1) - 0.5_R8P ; gb(2) = ql(b2) / h(b2) - 0.5_R8P
                  call segment_green_moments(ga, gb, e2, h(b1) * h(b2), mtmp(1:nm2))
                  fmm(:, bt + 1, r) = fmm(:, bt + 1, r) + sg * mtmp(1:nm2)
               endif
            enddo
         enddo
      enddo
   enddo
   ! fluid edge intervals: edge along k at sides s1 (axis k1), s2 (axis k2); on the face (k1, s1) it
   ! runs along v at u = s2 (counter-clockwise: +v at u = h); on the face (k2, s2) along u (no area)
   do jj = 1, niv
      ee = ive(jj) ; kk = (ee - 1_I4P) / 4_I4P + 1_I4P
      s1 = mod(mod(ee - 1_I4P, 4_I4P), 2_I4P) ; s2 = mod(ee - 1_I4P, 4_I4P) / 2_I4P
      k1 = mod(kk, 3_I4P) + 1_I4P ; k2 = mod(kk + 1_I4P, 3_I4P) + 1_I4P
      r = uf_find(na, parent, iva(jj))
      if (s2 == 1_I4P) fa(2 * (k1 - 1) + s1 + 1, r) = fa(2 * (k1 - 1) + s1 + 1, r) + h(k2) * (ivh(jj) - ivl(jj))
      if (fill .and. nm2 > 0_I4P) then ! moments: centred coordinates, so the edge at U = -1/2 counts too (going -V there)
         mtmp(1:nm2) = 0._R8P
         if (s2 == 1_I4P) then
            ga(1) = 0.5_R8P ; ga(2) = (ivl(jj) - cc(kk)) / h(kk) ; gb(1) = 0.5_R8P ; gb(2) = (ivh(jj) - cc(kk)) / h(kk)
         else
            ga(1) = -0.5_R8P ; ga(2) = (ivh(jj) - cc(kk)) / h(kk) ; gb(1) = -0.5_R8P ; gb(2) = (ivl(jj) - cc(kk)) / h(kk)
         endif
         call segment_green_moments(ga, gb, e2, h(k2) * h(kk), mtmp(1:nm2))
         fmm(:, 2 * (k1 - 1) + s1 + 1, r) = fmm(:, 2 * (k1 - 1) + s1 + 1, r) + mtmp(1:nm2)
      endif
      if (qd) then ! the interval bounds two faces: (k1, s1) along V at U = s2, (k2, s2) along U at V = s1
         sa = 0._R8P ; sa(kk) = ivl(jj) ; sa(k1) = merge(c1(k1), c0(k1), s1 == 1_I4P)
         sa(k2) = merge(c1(k2), c0(k2), s2 == 1_I4P) ; sb = sa ; sb(kk) = ivh(jj)
         nfs = nfs + 1_I4P ; fsf(nfs) = 2_I4P * (k1 - 1_I4P) + s1 + 1_I4P ; fsr(nfs) = r
         if (s2 == 1_I4P) then
            fsg(1:3, nfs) = sa ; fsg(4:6, nfs) = sb
         else
            fsg(1:3, nfs) = sb ; fsg(4:6, nfs) = sa
         endif
         nfs = nfs + 1_I4P ; fsf(nfs) = 2_I4P * (k2 - 1_I4P) + s2 + 1_I4P ; fsr(nfs) = r
         if (s1 == 0_I4P) then
            fsg(1:3, nfs) = sa ; fsg(4:6, nfs) = sb
         else
            fsg(1:3, nfs) = sb ; fsg(4:6, nfs) = sa
         endif
      endif
   enddo
   if (qd) then ! the segment cones per piece, then the starts
      do l = 1, nfs
         rr = uf_find(na, parent, fsr(l)) ; if (pid(rr) /= 0_I4P) qst(pid(rr) + 1) = qst(pid(rr) + 1) + 36_I4P
      enddo
      qst(1) = 1_I4P
      do kq = 1, nn
         qst(kq + 1) = qst(kq + 1) + qst(kq)
      enddo
   endif
   hf(1) = h(2) * h(3) ; hf(2) = h(3) * h(1) ; hf(3) = h(1) * h(2)
   do r = 1, natom
      if (pid(r) == 0_I4P) cycle
      kk = pid(r)
      s = 0._R8P
      do a = 1, 3 ! sum(h * fa([2, 4, 6], r)), in its order
         s = s + h(a) * fa(2 * a, r)
      enddo
      vp = s / 3._R8P - wt(1, r)
      do a = 1, 3
         mp(a) = 0.5_R8P * h(a) * h(a) * fa(2 * a, r) - wt(1 + a, r)
      enddo
      pm(1, kk) = vp
      pm(2:4, kk) = c0 + 0.5_R8P * h
      if (vp > 0._R8P) pm(2:4, kk) = c0 + mp / vp
      pm(5, kk) = wt(5, r)
      pm(6:8, kk) = c0 + 0.5_R8P * h
      if (wt(5, r) > 0._R8P) pm(6:8, kk) = c0 + wt(6:8, r) / wt(5, r)
      pm(9:11, kk) = wt(9:11, r)
      do a = 1, 6
         pm(11 + a, kk) = fa(a, r) / hf((a + 1) / 2)
      enddo
   enddo
   endsubroutine piece_measures

   pure subroutine piece_rules(multi, nt, c0, c1, pv, pn, na, parent, tgt, pid, nn, ns, nfs, fsg, fsf, fsr, qst, wst, fq, &
                               p0, q0, nqo, qpt, qwt, nqcd, qcnt, wcnt)
   !< Volume rules of the pieces (issue #70): cones from the cell centre over the fluid boundary (the wall fans reversed:
   !< their normal is the solid's; on every face the triangles from the face centre to the oriented segments), 36 points
   !< per cone (`tet_rule`), written at q0 + the piece's place (qst). A single piece takes its wall cones only (its faces:
   !< the plane sections, by the caller), several their segment cones too and their point counts.
   !$acc routine seq
   logical,      intent(in)    :: multi                  !< Several pieces.
   integer(I4P), intent(in)    :: nt                     !< Polygons.
   real(R8P),    intent(in)    :: c0(3), c1(3)           !< Cell corners.
   real(R8P),    intent(in)    :: pv(3, 16, nt)          !< Polygons.
   integer(I4P), intent(in)    :: pn(nt)                 !< Vertex counts.
   integer(I4P), intent(in)    :: na                     !< Atoms.
   integer(I4P), intent(in)    :: parent(na), tgt(na), pid(na) !< Union-find, inclusion targets, piece ids.
   integer(I4P), intent(in)    :: nn, ns, nfs            !< Pieces, segments: bound, number.
   real(R8P),    intent(in)    :: fsg(6, ns)             !< Face segments.
   integer(I4P), intent(in)    :: fsf(ns), fsr(ns)       !< Their faces and sets.
   integer(I4P), intent(in)    :: qst(nn + 1), wst(nn + 1) !< Rule starts.
   integer(I4P), intent(inout) :: fq(nn)                 !< Fill pointers.
   integer(I4P), intent(in)    :: p0, q0, nqo, nqcd      !< Pieces, rule points before the cell's; output sizes.
   real(R8P),    intent(inout) :: qpt(3, nqo), qwt(nqo)  !< Volume rules.
   integer(I4P), intent(inout) :: qcnt(nqcd), wcnt(nqcd) !< Rule points per piece.
   real(R8P)                   :: cc(3), pf(3), rp(3, 36), rw(36) !< Work.
   integer(I4P)                :: qq, vv, rr, kq, m, ft, ax_, sd_ !< Work.

   cc = c0 + 0.5_R8P * (c1 - c0)
   do kq = 1, nn
      fq(kq) = qst(kq)
   enddo
   do qq = 1, nt
      if (pn(qq) == 0_I4P) cycle
      rr = uf_find(na, parent, qq) ; if (tgt(rr) /= 0_I4P) rr = tgt(rr)
      if (pid(rr) == 0_I4P) cycle
      kq = pid(rr)
      do vv = 2, pn(qq) - 1 ! reversed: the fluid's outward normal
         call tet_rule(cc, pv(:, 1, qq), pv(:, vv + 1, qq), pv(:, vv, qq), rp, rw)
         qpt(:, q0 + fq(kq):q0 + fq(kq) + 35) = rp ; qwt(q0 + fq(kq):q0 + fq(kq) + 35) = rw ; fq(kq) = fq(kq) + 36_I4P
      enddo
   enddo
   if (.not. multi) return
   do m = 1, nfs
      rr = uf_find(na, parent, fsr(m)) ; if (pid(rr) == 0_I4P) cycle
      kq = pid(rr) ; ft = fsf(m) ; ax_ = (ft + 1_I4P) / 2_I4P ; sd_ = mod(ft + 1_I4P, 2_I4P)
      pf = cc ; pf(ax_) = merge(c1(ax_), c0(ax_), sd_ == 1_I4P)
      if (sd_ == 1_I4P) then ! high face: outward +e_ax, as the segments turn
         call tet_rule(cc, pf, fsg(1:3, m), fsg(4:6, m), rp, rw)
      else
         call tet_rule(cc, pf, fsg(4:6, m), fsg(1:3, m), rp, rw)
      endif
      qpt(:, q0 + fq(kq):q0 + fq(kq) + 35) = rp ; qwt(q0 + fq(kq):q0 + fq(kq) + 35) = rw ; fq(kq) = fq(kq) + 36_I4P
   enddo
   do kq = 1, nn
      qcnt(p0 + kq) = qst(kq + 1) - qst(kq) ; wcnt(p0 + kq) = wst(kq + 1) - wst(kq)
   enddo
   endsubroutine piece_rules

   pure subroutine sort_pierce(n, pe, pt, pen, pp)
   !< Sort piercings by edge, then position (insertion, stable).
   !$acc routine seq
   integer(I4P), intent(in)    :: n                  !< Piercings.
   integer(I4P), intent(inout) :: pe(n), pen(n), pp(n) !< Edge, entering, polygon.
   real(R8P),    intent(inout) :: pt(n)              !< Position.
   integer(I4P)                :: i, j, ve, ven, vp  !< Work.
   real(R8P)                   :: vt                 !< Work.

   do i = 2, n
      ve = pe(i) ; vt = pt(i) ; ven = pen(i) ; vp = pp(i) ; j = i - 1_I4P
      do while (j >= 1_I4P)
         if (pe(j) < ve .or. (pe(j) == ve .and. pt(j) <= vt)) exit
         pe(j + 1) = pe(j) ; pt(j + 1) = pt(j) ; pen(j + 1) = pen(j) ; pp(j + 1) = pp(j) ; j = j - 1_I4P
      enddo
      pe(j + 1) = ve ; pt(j + 1) = vt ; pen(j + 1) = ven ; pp(j + 1) = vp
   enddo
   endsubroutine sort_pierce

   pure subroutine sort_keys(nr, m, key, idx)
   !< Index heapsort of the keys key(:, 1:m), lexicographic over the nr rows.
   !$acc routine seq
   integer(I4P), intent(in)  :: nr, m       !< Rows, keys.
   real(R8P),    intent(in)  :: key(nr, m)  !< Keys.
   integer(I4P), intent(out) :: idx(m)      !< Sorted order.
   integer(I4P)              :: i, t        !< Work.

   do i = 1, m
      idx(i) = i
   enddo
   do i = m / 2_I4P, 1_I4P, -1_I4P
      call sift_keys(nr, m, key, idx, i, m)
   enddo
   do i = m, 2_I4P, -1_I4P
      t = idx(1) ; idx(1) = idx(i) ; idx(i) = t
      call sift_keys(nr, m, key, idx, 1_I4P, i - 1_I4P)
   enddo
   endsubroutine sort_keys

   pure subroutine sift_keys(nr, m, key, idx, lo, hi)
   !< Sift down idx(lo) in the heap idx(1:hi).
   !$acc routine seq
   integer(I4P), intent(in)    :: nr, m      !< Rows, keys.
   real(R8P),    intent(in)    :: key(nr, m) !< Keys.
   integer(I4P), intent(inout) :: idx(m)     !< Heap.
   integer(I4P), intent(in)    :: lo, hi     !< Root, heap end.
   integer(I4P)                :: r, c, tt   !< Work.

   r = lo
   do while (2_I4P * r <= hi)
      c = 2_I4P * r
      if (c < hi) then
         if (key_less(nr, m, key, idx(c), idx(c + 1))) c = c + 1_I4P
      endif
      if (.not. key_less(nr, m, key, idx(r), idx(c))) exit
      tt = idx(r) ; idx(r) = idx(c) ; idx(c) = tt ; r = c
   enddo
   endsubroutine sift_keys

   pure logical function key_less(nr, m, key, a, b) result(less)
   !< Lexicographic order of the keys a, b.
   !$acc routine seq
   integer(I4P), intent(in) :: nr, m      !< Rows, keys.
   real(R8P),    intent(in) :: key(nr, m) !< Keys.
   integer(I4P), intent(in) :: a, b       !< Keys compared.
   integer(I4P)             :: r          !< Row.

   less = .false.
   do r = 1, nr
      if (key(r, a) /= key(r, b)) then
         less = key(r, a) < key(r, b)
         return
      endif
   enddo
   endfunction key_less

   pure subroutine cross3_into(a, b, c)
   !< Cross product c = a x b (the formula of `cross3`).
   !$acc routine seq
   real(R8P), intent(in)  :: a(3), b(3) !< Vectors.
   real(R8P), intent(out) :: c(3)       !< a x b.

   c(1) = a(2) * b(3) - a(3) * b(2) ; c(2) = a(3) * b(1) - a(1) * b(3) ; c(3) = a(1) * b(2) - a(2) * b(1)
   endsubroutine cross3_into

   pure function norm2_3(v) result(r)
   !< norm2(v) of a 3-vector by the scaled algorithm of gfortran's norm2, written out (issue #100; the 3-D twin of
   !< `norm2_xy` in fossil_cut_cells_2d: nvfortran's device and host norm2 differ by 1 ulp; this one gives the bits of
   !< gfortran's intrinsic, checked on 4 million vectors from 1e-180 to 1e170, zeros included).
   !$acc routine seq
   real(R8P), intent(in) :: v(3)               !< Vector.
   real(R8P)             :: r                  !< Norm.
   real(R8P)             :: scale, res, a, val !< Work.
   integer(I4P)          :: i                  !< Work.

   scale = 1._R8P ; res = 0._R8P
   do i = 1, 3
      if (v(i) /= 0._R8P) then
         a = abs(v(i))
         if (a > scale) then
            val = scale / a ; res = (val * val) * res + 1._R8P ; scale = a
         else
            val = a / scale ; res = val * val + res
         endif
      endif
   enddo
   r = sqrt(res) * scale
   endfunction norm2_3

   pure subroutine volume_moments_k(nm3, nm2, wv, fm, fp, hx, e2, e3, m)
   !< Volume moments of a piece (issue #70): int X^a Y^b Z^c dV = oint h_x X^(a+1) / (a+1) Y^b Z^c n_x dA over its
   !< boundary: minus the wall terms wv (taken with the solid's normal) plus the faces x = -+ h_x / 2 (fluid moments fm,
   !< fp in (Y, Z), the outward normal -+1).
   !$acc routine seq
   integer(I4P), intent(in)  :: nm3, nm2      !< Moments per piece, per face.
   real(R8P),    intent(in)  :: wv(nm3)       !< Wall divergence terms (solid normal).
   real(R8P),    intent(in)  :: fm(nm2), fp(nm2) !< Moments of the -x and +x faces.
   real(R8P),    intent(in)  :: hx            !< Cell width along x.
   integer(I4P), intent(in)  :: e2(2, nm2), e3(3, nm3) !< Exponents.
   real(R8P),    intent(out) :: m(nm3)        !< Moments.
   integer(I4P)              :: k, l          !< Work.

   do k = 1, nm3
      m(k) = -wv(k)
      do l = 1, nm2
         if (e2(1, l) /= e3(2, k) .or. e2(2, l) /= e3(3, k)) cycle
         m(k) = m(k) + hx / (e3(1, k) + 1) * (0.5_R8P ** (e3(1, k) + 1) * fp(l) - (-0.5_R8P) ** (e3(1, k) + 1) * fm(l))
      enddo
   enddo
   endsubroutine volume_moments_k

   pure logical function split_closes(np, pm, h, alpha, faces) result(ok)
   !< The pieces pm [17, np] of a cell of size h split it consistently (issue #70): their face fractions add up to the
   !< exact face totals (the plane sections), their volumes to alpha |cell|, and every piece closes, (f+ - f-) A_a = the
   !< a component of its wall normal integral, per axis. Tolerance 1e-12 of the face area or cell volume, as the other
   !< trust tests. A face split by the traces of the clipped polygons can miss a boundary on the perturbed face plane
   !< (a facet lying in it or ending on it next to one crossing it): such a cell is not trusted.
   !$acc routine seq
   integer(I4P), intent(in) :: np        !< Pieces.
   real(R8P),    intent(in) :: pm(17, np) !< Piece measures (see `piece_measures`).
   real(R8P),    intent(in) :: h(3)      !< Cell size.
   real(R8P),    intent(in) :: alpha     !< Cell volume fraction.
   real(R8P),    intent(in) :: faces(6)  !< Face fractions (-x, +x, -y, +y, -z, +z).
   real(R8P)                :: af(3), vc, s !< Face areas, cell volume, sum.
   integer(I4P)             :: a, p      !< Work.
   real(R8P), parameter     :: TOL = 1.e-12_R8P !< Relative tolerance.

   af(1) = h(2) * h(3) ; af(2) = h(3) * h(1) ; af(3) = h(1) * h(2) ; vc = h(1) * h(2) * h(3)
   s = 0._R8P
   do p = 1, np
      s = s + pm(1, p)
   enddo
   ok = abs(s - alpha * vc) <= TOL * vc
   do a = 1, 6
      s = 0._R8P
      do p = 1, np
         s = s + pm(11 + a, p)
      enddo
      ok = ok .and. abs(s - faces(a)) <= TOL
   enddo
   do p = 1, np
      do a = 1, 3
         ok = ok .and. abs((pm(13 + 2 * (a - 1), p) - pm(12 + 2 * (a - 1), p)) * af(a) - pm(8 + a, p)) <= TOL * af(a)
      enddo
   enddo
   endfunction split_closes

   pure subroutine single_piece_3d(hx, hy, hz, alpha, centroid, wet_area, wet_centroid, wet_normal, fx0, fx1, fy0, fy1, &
                                   fz0, fz1, pvol, pcen, pwa, pwc, pwn, pfc)
   !< Kernel (issue #100): the measures of the single piece of a cell: the cell totals (exact).
   !$acc routine seq
   real(R8P), intent(in)  :: hx, hy, hz                   !< Cell size.
   real(R8P), intent(in)  :: alpha, centroid(3), wet_area, wet_centroid(3), wet_normal(3) !< Cell totals.
   real(R8P), intent(in)  :: fx0, fx1, fy0, fy1, fz0, fz1 !< Face fractions.
   real(R8P), intent(out) :: pvol, pcen(3), pwa, pwc(3), pwn(3), pfc(6) !< Piece measures.

   pvol = alpha * (hx * hy * hz)
   pcen = centroid ; pwa = wet_area ; pwc = wet_centroid ; pwn = wet_normal
   pfc(1) = fx0 ; pfc(2) = fx1 ; pfc(3) = fy0 ; pfc(4) = fy1 ; pfc(5) = fz0 ; pfc(6) = fz1
   endsubroutine single_piece_3d

   subroutine section_face_moments(cut, i, j, k, nm2, secm)
   !< The fluid moments of the six faces of cell (i, j, k) from the plane sections (-x, +x, -y, +y, -z, +z).
   type(cut_cells_3d_t), intent(in)  :: cut          !< Cut cells.
   integer(I4P),         intent(in)  :: i, j, k, nm2 !< Cell, moments per face.
   real(R8P),            intent(out) :: secm(nm2, 6) !< Moments.

   secm(:, 1) = cut%face_x_moments(:, i, j, k) ; secm(:, 2) = cut%face_x_moments(:, i + 1, j, k)
   secm(:, 3) = cut%face_y_moments(:, i, j, k) ; secm(:, 4) = cut%face_y_moments(:, i, j + 1, k)
   secm(:, 5) = cut%face_z_moments(:, i, j, k) ; secm(:, 6) = cut%face_z_moments(:, i, j, k + 1)
   endsubroutine section_face_moments

   integer(I4P) function section_cones_count(px, py, pz, i, j, k) result(n)
   !< Points of the cones over the exact section faces of cell (i, j, k) (see `face_cones`): 36 per boundary segment.
   type(cut_cells_2d_t), intent(in) :: px(:), py(:), pz(:) !< Plane sections.
   integer(I4P),         intent(in) :: i, j, k             !< Cell.
   integer(I4P)                     :: f, ic(3), ax, b1, b2, iu, iv, ip, pl !< Work.

   n = 0_I4P ; ic = [i, j, k]
   do f = 1, 6
      ax = (f + 1_I4P) / 2_I4P ; b1 = mod(ax, 3_I4P) + 1_I4P ; b2 = mod(ax + 1_I4P, 3_I4P) + 1_I4P
      iu = ic(b1) ; iv = ic(b2) ; pl = ic(ax) + mod(f + 1_I4P, 2_I4P)
      select case (ax)
      case (1)
         if (px(pl)%pieces(iu, iv) < 1_I4P) cycle
         do ip = px(pl)%first_piece(iu, iv), px(pl)%first_piece(iu, iv) + px(pl)%pieces(iu, iv) - 1_I4P
            n = n + 36_I4P * (px(pl)%piece_seg_start(ip + 1) - px(pl)%piece_seg_start(ip))
         enddo
      case (2)
         if (py(pl)%pieces(iu, iv) < 1_I4P) cycle
         do ip = py(pl)%first_piece(iu, iv), py(pl)%first_piece(iu, iv) + py(pl)%pieces(iu, iv) - 1_I4P
            n = n + 36_I4P * (py(pl)%piece_seg_start(ip + 1) - py(pl)%piece_seg_start(ip))
         enddo
      case default
         if (pz(pl)%pieces(iu, iv) < 1_I4P) cycle
         do ip = pz(pl)%first_piece(iu, iv), pz(pl)%first_piece(iu, iv) + pz(pl)%pieces(iu, iv) - 1_I4P
            n = n + 36_I4P * (pz(pl)%piece_seg_start(ip + 1) - pz(pl)%piece_seg_start(ip))
         enddo
      endselect
   enddo
   endfunction section_cones_count

   subroutine face_cones(sec, x, y, z, ic, f, pts, ws, n)
   !< Cones from the centre of cell ic over the fluid region of its face f, from the oriented boundary of the plane
   !< section sec (exact, as the face fractions): triangles from the face centre (issue #70), written at n + 1.. (36
   !< points per boundary segment; the caller sized the rule with `section_cones_count`).
   type(cut_cells_2d_t), intent(in)    :: sec              !< Plane section.
   real(R8P),            intent(in)    :: x(:), y(:), z(:) !< Cell edges.
   integer(I4P),         intent(in)    :: ic(3), f         !< Cell, face (1-6).
   real(R8P),            intent(inout) :: pts(:,:), ws(:)  !< Points, weights.
   integer(I4P),         intent(inout) :: n                !< Points so far.
   real(R8P)    :: c0(3), c1(3), cc(3), pf(3), a3(3), b3(3), rp(3, 36), rw(36) !< Work.
   integer(I4P) :: ax, sd, ip, kk, iu, iv, b1, b2      !< Work.

   ax = (f + 1_I4P) / 2_I4P ; sd = mod(f + 1_I4P, 2_I4P)
   b1 = mod(ax, 3_I4P) + 1_I4P ; b2 = mod(ax + 1_I4P, 3_I4P) + 1_I4P ; iu = ic(b1) ; iv = ic(b2)
   c0 = [x(ic(1)), y(ic(2)), z(ic(3))] ; c1 = [x(ic(1) + 1), y(ic(2) + 1), z(ic(3) + 1)] ; cc = 0.5_R8P * (c0 + c1)
   pf = cc ; pf(ax) = merge(c1(ax), c0(ax), sd == 1_I4P)
   if (sec%pieces(iu, iv) < 1_I4P) return
   do ip = sec%first_piece(iu, iv), sec%first_piece(iu, iv) + sec%pieces(iu, iv) - 1_I4P
      do kk = sec%piece_seg_start(ip), sec%piece_seg_start(ip + 1) - 1_I4P
         a3(ax) = pf(ax) ; a3(b1) = sec%piece_seg(1, kk) ; a3(b2) = sec%piece_seg(2, kk)
         b3(ax) = pf(ax) ; b3(b1) = sec%piece_seg(3, kk) ; b3(b2) = sec%piece_seg(4, kk)
         if (sd == 1_I4P) then ! high face: outward +e_ax, counter-clockwise in (u, v)
            call tet_rule(cc, pf, a3, b3, rp, rw)
         else
            call tet_rule(cc, pf, b3, a3, rp, rw)
         endif
         pts(:, n + 1:n + 36) = rp ; ws(n + 1:n + 36) = rw ; n = n + 36_I4P
      enddo
   enddo
   endsubroutine face_cones

   subroutine links_3d(cut, x, y, z, px, py, pz, piv_piece, piv_edge, piv_lo, piv_hi, links)
   !< Links between the pieces of the block (issue #70; `fossil_cut_graph`). A connected fluid region of a face lies
   !< next to one piece on each side; the regions are the pieces of the plane section's 2-D cut cell (areas from the
   !< section, the same numbers as the face fractions), matched to the 3-D pieces through the fluid edge intervals the
   !< two share (the edges of the face are cell edges). A one-piece side takes every region. A region with no fluid
   !< interval (a fluid island inside a solid trace) goes to the only piece of that side whose face area it leaves
   !< unexplained; otherwise it is counted in `unmatched` and gets no link.
   !<
   !< Flat arrays (issue #100 step 5). The faces are numbered as the face arrays of the cut (`links_face_id`: face_x,
   !< face_y, face_z; face (a, c) between cells c - e_a and c). Per interior face its slots (`links_face_capacity`: 1
   !< for two one-piece cells, else the regions of the section cell), a prefix sum, then the fill: slot (low piece, high
   !< piece, area), low piece 0 for a region without a link; the regions of a multi-piece face by `links_face_regions`
   !< (matching and `resolve` in region order, unchanged). Then the CSR per piece (`links_piece_count_3d`, prefix sum,
   !< `links_piece_fill_3d`), with no global sort.
   !<
   !< Same bits as the CSR of `build_csr` (used here before step 5): build_csr stable-sorted the directed links (p,
   !< face f, q, area) by (p, f, q) and summed the areas of equal keys in their input order (SUM: from 0, one add at a
   !< time, in that order). The directed link (p, f, q) was recorded only at the grid face f of p's cell (p in the low
   !< cell: f = 2a, its +a face; in the high cell: f = 2a - 1), so the entries of one key all come from one face, where
   !< they were recorded in region order: the slot order of that face. `links_piece_fill_3d` sums the slots of the key
   !< in slot order, from 0, and emits the keys of p by face 1..6, then q increasing: the sort order. The face order of
   !< the plane loop never mattered (no key spans two faces), so the faces may run in any order, or in parallel.
   type(cut_cells_3d_t), intent(in)  :: cut              !< Cut cells (pieces).
   real(R8P),            intent(in)  :: x(:), y(:), z(:) !< Cell edges.
   type(cut_cells_2d_t), intent(in)  :: px(:), py(:), pz(:) !< Plane sections.
   integer(I4P),         intent(in)  :: piv_piece(:), piv_edge(:) !< Fluid edge intervals of multi-piece cells.
   real(R8P),            intent(in)  :: piv_lo(:), piv_hi(:)      !< Their ranges.
   type(cut_links_t),    intent(inout) :: links          !< Links (reset by the caller).
   integer(I4P), allocatable :: ivs(:), ivo(:), fill(:)  !< Intervals by piece (CSR), work.
   integer(I4P), allocatable :: off(:)                   !< Slots of face f: off(f) + 1 .. off(f + 1).
   integer(I4P), allocatable :: spa(:), spb(:)           !< Pieces of each slot: low, high cell (spa = 0: no link).
   real(R8P),    allocatable :: sar(:)                   !< Area of each slot.
   integer(I4P) :: n(3), base(4), a, ua, va, i, j, k, c(3), ic(3), f, p, npiv, ns, nk, nreg, um !< Work.
   real(R8P)    :: af, fr                                !< Face area, face fraction.
   real(R8P)    :: e(3, 2)                               !< Low and high edges of the cell.

   links%np = cut%np ; n = [cut%nx, cut%ny, cut%nz] ; npiv = size(piv_piece, kind=I4P)
   ! intervals by piece
   allocate(ivs(cut%np + 1), ivo(npiv), fill(cut%np)) ; ivs = 0_I4P ; fill = 0_I4P
   do i = 1, npiv
      ivs(piv_piece(i) + 1) = ivs(piv_piece(i) + 1) + 1_I4P
   enddo
   ivs(1) = 1_I4P
   do i = 1, cut%np
      ivs(i + 1) = ivs(i + 1) + ivs(i)
   enddo
   do i = 1, npiv
      ivo(ivs(piv_piece(i)) + fill(piv_piece(i))) = i ; fill(piv_piece(i)) = fill(piv_piece(i)) + 1_I4P
   enddo
   ! slots per face, prefix sum
   call links_face_bases(n, base)
   allocate(off(base(4) + 1)) ; off = 0_I4P
   do a = 1, 3
      do k = merge(2_I4P, 1_I4P, a == 3_I4P), n(3)
         do j = merge(2_I4P, 1_I4P, a == 2_I4P), n(2)
            do i = merge(2_I4P, 1_I4P, a == 1_I4P), n(1)
               c = [i, j, k] ; ic = c ; ic(a) = c(a) - 1_I4P
               select case (a)
               case (1) ; fr = cut%face_x(i, j, k) ; nreg = cut%face_x_pieces(i, j, k)
               case (2) ; fr = cut%face_y(i, j, k) ; nreg = cut%face_y_pieces(i, j, k)
               case default ; fr = cut%face_z(i, j, k) ; nreg = cut%face_z_pieces(i, j, k)
               endselect
               off(links_face_id(a, c, n, base) + 1) = links_face_capacity(cut%pieces(ic(1), ic(2), ic(3)), &
                                                                             cut%pieces(i, j, k), fr, nreg)
            enddo
         enddo
      enddo
   enddo
   do f = 1, base(4)
      off(f + 1) = off(f + 1) + off(f)
   enddo
   ! slots: fill
   ns = off(base(4) + 1) ; allocate(spa(ns), spb(ns), sar(ns))
   do a = 1, 3
      ua = mod(a, 3_I4P) + 1_I4P ; va = mod(a + 1_I4P, 3_I4P) + 1_I4P
      do k = merge(2_I4P, 1_I4P, a == 3_I4P), n(3)
         do j = merge(2_I4P, 1_I4P, a == 2_I4P), n(2)
            do i = merge(2_I4P, 1_I4P, a == 1_I4P), n(1)
               c = [i, j, k] ; f = links_face_id(a, c, n, base)
               if (off(f + 1) == off(f)) cycle
               ic = c ; ic(a) = c(a) - 1_I4P
               e(:, 1) = [x(ic(1)), y(ic(2)), z(ic(3))] ; e(:, 2) = [x(ic(1) + 1), y(ic(2) + 1), z(ic(3) + 1)]
               af = (e(ua, 2) - e(ua, 1)) * (e(va, 2) - e(va, 1))
               if (cut%pieces(ic(1), ic(2), ic(3)) == 1_I4P .and. cut%pieces(i, j, k) == 1_I4P) then
                  select case (a)
                  case (1) ; fr = cut%face_x(i, j, k)
                  case (2) ; fr = cut%face_y(i, j, k)
                  case default ; fr = cut%face_z(i, j, k)
                  endselect
                  spa(off(f) + 1) = cut%first_piece(ic(1), ic(2), ic(3)) ; spb(off(f) + 1) = cut%first_piece(i, j, k)
                  sar(off(f) + 1) = fr * af
                  cycle
               endif
               nreg = off(f + 1) - off(f)
               select case (a)
               case (1)
                  call links_face_regions_host(px(i), a, ic, c, af, cut, ivs, ivo, piv_edge, piv_lo, piv_hi, nreg, &
                                               spa(off(f) + 1:off(f + 1)), spb(off(f) + 1:off(f + 1)), &
                                               sar(off(f) + 1:off(f + 1)), um)
               case (2)
                  call links_face_regions_host(py(j), a, ic, c, af, cut, ivs, ivo, piv_edge, piv_lo, piv_hi, nreg, &
                                               spa(off(f) + 1:off(f + 1)), spb(off(f) + 1:off(f + 1)), &
                                               sar(off(f) + 1:off(f + 1)), um)
               case default
                  call links_face_regions_host(pz(k), a, ic, c, af, cut, ivs, ivo, piv_edge, piv_lo, piv_hi, nreg, &
                                               spa(off(f) + 1:off(f + 1)), spb(off(f) + 1:off(f + 1)), &
                                               sar(off(f) + 1:off(f + 1)), um)
               endselect
               links%unmatched = links%unmatched + um
            enddo
         enddo
      enddo
   enddo
   ! CSR per piece: counts, prefix sum, fill
   allocate(links%start(cut%np + 1)) ; links%start = 0_I4P
   do k = 1, n(3)
      do j = 1, n(2)
         do i = 1, n(1)
            do p = cut%first_piece(i, j, k), cut%first_piece(i, j, k) + cut%pieces(i, j, k) - 1 ! none if pieces < 1
               links%start(p + 1) = links_piece_count_3d(p, [i, j, k], n, base, base(4), off, ns, spa, spb)
            enddo
         enddo
      enddo
   enddo
   links%start(1) = 1_I4P
   do p = 1, cut%np
      links%start(p + 1) = links%start(p + 1) + links%start(p)
   enddo
   nk = links%start(cut%np + 1) - 1_I4P
   allocate(links%piece(nk), links%face(nk), links%area(nk))
   do k = 1, n(3)
      do j = 1, n(2)
         do i = 1, n(1)
            do p = cut%first_piece(i, j, k), cut%first_piece(i, j, k) + cut%pieces(i, j, k) - 1
               call links_piece_fill_3d(p, [i, j, k], n, base, base(4), off, ns, spa, spb, sar, links%start(p) - 1_I4P, &
                                        nk, links%piece, links%face, links%area)
            enddo
         enddo
      enddo
   enddo
   endsubroutine links_3d

   subroutine cut_links_3d_device(cut, inputs, x, y, z, links, resident)
   !< The piece links on the device (OpenACC, issue #100 step 5), the link stage of `cut_cells_3d_device(..., links=)`:
   !< from the cut and its link inputs (`cut_cells_3d_link_inputs_device`), the links of `cut_cells_3d(..., links=)` bit
   !< for bit (np, start, piece, face, area, unmatched). cut and inputs are used where they are: resident (the arrays
   !< mapped) or on the host (copied in for the call and released). The same steps as `links_3d`, one thread per cell,
   !< face or piece (`links_3d_dev`):
   !< 1. the intervals by piece (one thread per cell: its pieces in order, each one's intervals in index order, from the
   !<    cell's first interval: the host's counting sort, the intervals coming cell by cell);
   !< 2. the slots of every face (`links_face_capacity`, one thread per face), a prefix sum;
   !< 3. the slots (one thread per face: two one-piece cells directly, else `links_face_regions` on the section of the
   !<    face's plane: matching and `links_resolve` in region order, sequential per face); unmatched summed as integers;
   !< 4. the CSR per piece: `links_piece_count_3d`, a prefix sum, `links_piece_fill_3d` (one thread per piece; the areas
   !<    of one key summed in slot order, sequentially, no reductions).
   !< The kernels are the host's, the prefix sums integer, `-gpu=nofma`: the same bits. With `resident` the links stay
   !< mapped (see `cut_links_t`), else they are copied back. A cut without pieces (np = 0) gives start = [1]. Inputs
   !< without the sections' pieces leave the links reset (a warning on stderr). Built without OpenACC the loops run on the
   !< host in order (the CI twin).
   type(cut_cells_3d_t),       intent(in), target   :: cut      !< Cut cells (resident or not).
   type(cut_link_inputs_3d_t), intent(in), target   :: inputs   !< Their link inputs (resident or not).
   real(R8P),                  intent(in)           :: x(:), y(:), z(:) !< Cell edges of the cut.
   type(cut_links_t),          intent(inout)        :: links    !< Links (released from the device and reset first).
   logical,                    intent(in), optional :: resident !< Leave the links on the device (default .false.).
   integer(I4P), target      :: phi(1, 5)          !< Placeholders of empty integer arrays.
   real(R8P),    target      :: phr(1, 11)         !< Placeholders of empty real arrays.
   integer(I4P), pointer, contiguous :: ivp(:), ive(:), xie(:), yie(:), zie(:) !< Interval pieces and edges.
   real(R8P),    pointer, contiguous :: ivl(:), ivh(:), xar(:), xil(:), xih(:), yar(:), yil(:), yih(:), zar(:), zil(:), &
                                        zih(:)  !< Interval ranges, section piece areas.
   integer(I4P), allocatable :: st(:), pc(:), fc(:) !< Links: start, piece across, face.
   real(R8P),    allocatable :: ar(:)          !< Links: area.
   integer(I4P)              :: um             !< Unmatched regions.
   logical                   :: res            !< Resident.

   call cut_links_reset(links)
   res = .false. ; if (present(resident)) res = resident
   if (.not. (allocated(cut%pieces) .and. allocated(cut%piece_face) .and. allocated(cut%face_x))) return
   if (.not. (inputs%sec_x%with_pieces .and. inputs%sec_y%with_pieces .and. inputs%sec_z%with_pieces .and. &
              allocated(inputs%cell_iv_start))) then
      write(stderr, '(A)') 'fossil cut_links_3d_device: the link inputs have no section pieces; links not computed'
      return
   endif
   links%np = cut%np
   if (cut%np < 1_I4P) then ! no pieces: start = [1] (as the host), mapped if resident
      allocate(st(1), pc(0), fc(0), ar(0)) ; st(1) = 1_I4P
      if (res) then
         !$acc enter data copyin(st, pc, fc, ar)
      endif
      call links_take(links, st, pc, fc, ar, res)
      return
   endif
   phi = 0_I4P ; phr = 0._R8P
   if (inputs%niv > 0_I4P) then
      ivp => inputs%piv_piece ; ive => inputs%piv_edge ; ivl => inputs%piv_lo ; ivh => inputs%piv_hi
   else
      ivp => phi(:, 1) ; ive => phi(:, 2) ; ivl => phr(:, 1) ; ivh => phr(:, 2)
   endif
   associate(sx => inputs%sec_x, sy => inputs%sec_y, sz => inputs%sec_z)
   if (sx%np > 0_I4P) then
      xar => inputs%sec_x%piece_area
   else
      xar => phr(:, 3)
   endif
   if (sy%np > 0_I4P) then
      yar => inputs%sec_y%piece_area
   else
      yar => phr(:, 4)
   endif
   if (sz%np > 0_I4P) then
      zar => inputs%sec_z%piece_area
   else
      zar => phr(:, 5)
   endif
   if (size(sx%piece_iv_edge) > 0) then
      xie => inputs%sec_x%piece_iv_edge ; xil => inputs%sec_x%piece_iv_lo ; xih => inputs%sec_x%piece_iv_hi
   else
      xie => phi(:, 3) ; xil => phr(:, 6) ; xih => phr(:, 7)
   endif
   if (size(sy%piece_iv_edge) > 0) then
      yie => inputs%sec_y%piece_iv_edge ; yil => inputs%sec_y%piece_iv_lo ; yih => inputs%sec_y%piece_iv_hi
   else
      yie => phi(:, 4) ; yil => phr(:, 8) ; yih => phr(:, 9)
   endif
   if (size(sz%piece_iv_edge) > 0) then
      zie => inputs%sec_z%piece_iv_edge ; zil => inputs%sec_z%piece_iv_lo ; zih => inputs%sec_z%piece_iv_hi
   else
      zie => phi(:, 5) ; zil => phr(:, 10) ; zih => phr(:, 11)
   endif
   call links_3d_dev(cut%nx, cut%ny, cut%nz, cut%np, x, y, z, cut%pieces, cut%first_piece, cut%piece_cell, cut%piece_face, &
                     cut%face_x, cut%face_y, cut%face_z, cut%face_x_pieces, cut%face_y_pieces, cut%face_z_pieces, &
                     inputs%niv, inputs%cell_iv_start, ivp, ive, ivl, ivh, &
                     sx%np, size(sx%piece_iv_edge, kind=I4P), sx%first_piece, xar, sx%piece_iv_start, xie, xil, xih, &
                     sy%np, size(sy%piece_iv_edge, kind=I4P), sy%first_piece, yar, sy%piece_iv_start, yie, yil, yih, &
                     sz%np, size(sz%piece_iv_edge, kind=I4P), sz%first_piece, zar, sz%piece_iv_start, zie, zil, zih, &
                     res, st, pc, fc, ar, um)
   endassociate
   links%unmatched = um
   call links_take(links, st, pc, fc, ar, res)
   endsubroutine cut_links_3d_device

   subroutine links_3d_dev(nx, ny, nz, np, x, y, z, pcs, fpc, pcell, pfc, fxa, fya, fza, fxp, fyp, fzp, niv, cis, ivp, ive, &
                           ivl, ivh, xnp, xnv, xfp, xar, xis, xie, xil, xih, ynp, ynv, yfp, yar, yis, yie, yil, yih, znp, &
                           znv, zfp, zar, zis, zie, zil, zih, res, lstart, lpiece, lface, larea, um)
   !< The device stages of `cut_links_3d_device` (see there) on the arrays of a cut of nx x ny x nz cells and np >= 1
   !< pieces, its niv link intervals and its three sections (x planes: blocks of ny x nz cells, xnp pieces, xnv
   !< intervals; y planes: nz x nx; z planes: nx x ny; numbering of `cut_cells_2d_blocks_t`). Empty arrays come as
   !< one-element placeholders (declared max(1, n)). The inputs are copied in unless present. The outputs are built in
   !< locals mapped by unstructured data (#101 item 8), copied back unless `res`, then moved out.
   integer(I4P), intent(in)  :: nx, ny, nz, np        !< Cells, pieces.
   real(R8P),    intent(in)  :: x(nx + 1), y(ny + 1), z(nz + 1) !< Cell edges.
   integer(I4P), intent(in)  :: pcs(nx, ny, nz), fpc(nx, ny, nz) !< Pieces and first piece of every cell.
   integer(I4P), intent(in)  :: pcell(3, np)          !< Cell of every piece.
   real(R8P),    intent(in)  :: pfc(6, np)            !< Face fractions of every piece.
   real(R8P),    intent(in)  :: fxa(nx + 1, ny, nz), fya(nx, ny + 1, nz), fza(nx, ny, nz + 1) !< Face fractions.
   integer(I4P), intent(in)  :: fxp(nx + 1, ny, nz), fyp(nx, ny + 1, nz), fzp(nx, ny, nz + 1) !< Face pieces.
   integer(I4P), intent(in)  :: niv                   !< Link intervals.
   integer(I4P), intent(in)  :: cis(nx * ny * nz + 1) !< First interval of every cell.
   integer(I4P), intent(in)  :: ivp(max(1_I4P, niv)), ive(max(1_I4P, niv)) !< Intervals: piece, cell edge.
   real(R8P),    intent(in)  :: ivl(max(1_I4P, niv)), ivh(max(1_I4P, niv)) !< Intervals: range.
   integer(I4P), intent(in)  :: xnp, xnv, ynp, ynv, znp, znv !< Pieces and intervals of the sections of each axis.
   integer(I4P), intent(in)  :: xfp(ny, nz, nx + 1), yfp(nz, nx, ny + 1), zfp(nx, ny, nz + 1) !< Section first pieces.
   real(R8P),    intent(in)  :: xar(max(1_I4P, xnp)), yar(max(1_I4P, ynp)), zar(max(1_I4P, znp)) !< Section piece areas.
   integer(I4P), intent(in)  :: xis(xnp + 1), yis(ynp + 1), zis(znp + 1) !< Section intervals by piece.
   integer(I4P), intent(in)  :: xie(max(1_I4P, xnv)), yie(max(1_I4P, ynv)), zie(max(1_I4P, znv)) !< Section interval edges.
   real(R8P),    intent(in)  :: xil(max(1_I4P, xnv)), xih(max(1_I4P, xnv)) !< x section interval ranges.
   real(R8P),    intent(in)  :: yil(max(1_I4P, ynv)), yih(max(1_I4P, ynv)) !< y section interval ranges.
   real(R8P),    intent(in)  :: zil(max(1_I4P, znv)), zih(max(1_I4P, znv)) !< z section interval ranges.
   logical,      intent(in)  :: res                   !< Leave the outputs mapped.
   integer(I4P), allocatable, intent(out) :: lstart(:), lpiece(:), lface(:) !< Links: start, piece across, face.
   real(R8P),    allocatable, intent(out) :: larea(:) !< Links: area.
   integer(I4P), intent(out) :: um                    !< Unmatched regions.
   integer(I4P), allocatable :: ivs(:), ivo(:), fcnt(:), off(:), pcnt(:), poff(:), spa(:), spb(:) !< Work.
   real(R8P),    allocatable :: sar(:)                !< Slot areas.
   integer(I4P), allocatable :: st(:), pc(:), fc(:)   !< Links: start, piece across, face.
   real(R8P),    allocatable :: ar(:)                 !< Links: area.
   integer(I4P) :: n(3), base(4), c(3), ic(3), nfc, nd, ns, nsd, nk, i, j, k, l, p, t, w, f, a, nreg, m0, npl, nph, fpl, fph
   integer(I4P) :: uf, umt                            !< Unmatched regions of a face, of the block.
   real(R8P)    :: fr, af                             !< Face fraction, face area.

   n(1) = nx ; n(2) = ny ; n(3) = nz
   call links_face_bases(n, base)
   nfc = base(4) ; nd = max(1_I4P, niv)
   allocate(ivs(np + 1), ivo(nd), fcnt(nfc), off(nfc + 1), pcnt(np), poff(np))
   !$acc data copyin(n, base, x, y, z, pcs, fpc, pcell, pfc, fxa, fya, fza, fxp, fyp, fzp, cis, ivp, ive, ivl, ivh, &
   !$acc&            xfp, xar, xis, xie, xil, xih, yfp, yar, yis, yie, yil, yih, zfp, zar, zis, zie, zil, zih) &
   !$acc&     create(ivs, ivo, fcnt, off, pcnt, poff)
   ! 1. intervals by piece
   !$acc parallel loop gang vector collapse(3) default(present) present(pcs, fpc, cis, ivp, ivs, ivo)
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            if (pcs(i, j, k) < 1_I4P) cycle
            l = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
            w = cis(l)
            do p = fpc(i, j, k), fpc(i, j, k) + pcs(i, j, k) - 1_I4P
               ivs(p) = w
               do t = cis(l), cis(l + 1) - 1_I4P
                  if (ivp(t) == p) then
                     ivo(w) = t ; w = w + 1_I4P
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   !$acc serial default(present) present(ivs)
   ivs(np + 1) = niv + 1_I4P
   !$acc end serial
   ! 2. slots per face, prefix sum
   !$acc parallel loop gang vector default(present) private(c, ic) present(n, base, pcs, fxa, fya, fza, fxp, fyp, fzp, fcnt)
   do f = 1, nfc
      call links_face_cell(f, n, base, a, c)
      fcnt(f) = 0_I4P
      if (c(a) < 2_I4P .or. c(a) > n(a)) cycle
      ic(1) = c(1) ; ic(2) = c(2) ; ic(3) = c(3) ; ic(a) = c(a) - 1_I4P
      select case (a)
      case (1) ; fr = fxa(c(1), c(2), c(3)) ; nreg = fxp(c(1), c(2), c(3))
      case (2) ; fr = fya(c(1), c(2), c(3)) ; nreg = fyp(c(1), c(2), c(3))
      case default ; fr = fza(c(1), c(2), c(3)) ; nreg = fzp(c(1), c(2), c(3))
      endselect
      fcnt(f) = links_face_capacity(pcs(ic(1), ic(2), ic(3)), pcs(c(1), c(2), c(3)), fr, nreg)
   enddo
   call scan_dev(nfc, fcnt, off, ns)
   !$acc serial default(present) present(off)
   off(nfc + 1) = ns
   !$acc end serial
   ! 3. the slots
   nsd = max(1_I4P, ns) ; umt = 0_I4P
   allocate(spa(nsd), spb(nsd), sar(nsd))
   !$acc data create(spa, spb, sar)
   !$acc parallel loop gang vector default(present) private(c, ic) reduction(+:umt) &
   !$acc& present(n, base, x, y, z, pcs, fpc, pfc, fxa, fya, fza, ivs, ivo, ive, ivl, ivh, xfp, xar, xis, xie, xil, xih, &
   !$acc&         yfp, yar, yis, yie, yil, yih, zfp, zar, zis, zie, zil, zih, off, spa, spb, sar)
   do f = 1, nfc
      if (off(f + 1) == off(f)) cycle
      call links_face_cell(f, n, base, a, c)
      ic(1) = c(1) ; ic(2) = c(2) ; ic(3) = c(3) ; ic(a) = c(a) - 1_I4P
      select case (a) ! the face area as the host: (e(ua, 2) - e(ua, 1)) * (e(va, 2) - e(va, 1))
      case (1)
         af = (y(ic(2) + 1) - y(ic(2))) * (z(ic(3) + 1) - z(ic(3))) ; fr = fxa(c(1), c(2), c(3))
      case (2)
         af = (z(ic(3) + 1) - z(ic(3))) * (x(ic(1) + 1) - x(ic(1))) ; fr = fya(c(1), c(2), c(3))
      case default
         af = (x(ic(1) + 1) - x(ic(1))) * (y(ic(2) + 1) - y(ic(2))) ; fr = fza(c(1), c(2), c(3))
      endselect
      npl = pcs(ic(1), ic(2), ic(3)) ; fpl = fpc(ic(1), ic(2), ic(3))
      nph = pcs(c(1), c(2), c(3)) ; fph = fpc(c(1), c(2), c(3))
      if (npl == 1_I4P .and. nph == 1_I4P) then
         spa(off(f) + 1) = fpl ; spb(off(f) + 1) = fph ; sar(off(f) + 1) = fr * af
         cycle
      endif
      nreg = off(f + 1) - off(f) ; uf = 0_I4P
      select case (a)
      case (1)
         m0 = xfp(c(2), c(3), c(1))
         call links_face_regions(a, ic, c, af, npl, fpl, nph, fph, np, pfc, nd, ivs, ivo, ive, ivl, ivh, ny, nz, nreg, &
                                 xar(m0), xis(m0), max(1_I4P, xnv), xie, xil, xih, spa(off(f) + 1), spb(off(f) + 1), &
                                 sar(off(f) + 1), uf)
      case (2)
         m0 = yfp(c(3), c(1), c(2))
         call links_face_regions(a, ic, c, af, npl, fpl, nph, fph, np, pfc, nd, ivs, ivo, ive, ivl, ivh, nz, nx, nreg, &
                                 yar(m0), yis(m0), max(1_I4P, ynv), yie, yil, yih, spa(off(f) + 1), spb(off(f) + 1), &
                                 sar(off(f) + 1), uf)
      case default
         m0 = zfp(c(1), c(2), c(3))
         call links_face_regions(a, ic, c, af, npl, fpl, nph, fph, np, pfc, nd, ivs, ivo, ive, ivl, ivh, nx, ny, nreg, &
                                 zar(m0), zis(m0), max(1_I4P, znv), zie, zil, zih, spa(off(f) + 1), spb(off(f) + 1), &
                                 sar(off(f) + 1), uf)
      endselect
      umt = umt + uf
   enddo
   ! 4. the CSR per piece: counts, prefix sum, fill
   !$acc parallel loop gang vector default(present) private(c) present(n, base, pcell, off, spa, spb, pcnt)
   do p = 1, np
      c(1) = pcell(1, p) ; c(2) = pcell(2, p) ; c(3) = pcell(3, p)
      pcnt(p) = links_piece_count_3d(p, c, n, base, nfc, off, nsd, spa, spb)
   enddo
   call scan_dev(np, pcnt, poff, nk)
   allocate(st(np + 1), pc(nk), fc(nk), ar(nk))
   !$acc enter data create(st, pc, fc, ar)
   !$acc parallel loop gang vector default(present) present(poff, st)
   do p = 1, np
      st(p) = poff(p) + 1_I4P
   enddo
   !$acc serial default(present) present(st)
   st(np + 1) = nk + 1_I4P
   !$acc end serial
   if (nk > 0_I4P) then
      !$acc parallel loop gang vector default(present) private(c) present(n, base, pcell, off, spa, spb, sar, st, pc, fc, ar)
      do p = 1, np
         c(1) = pcell(1, p) ; c(2) = pcell(2, p) ; c(3) = pcell(3, p)
         call links_piece_fill_3d(p, c, n, base, nfc, off, nsd, spa, spb, sar, st(p) - 1_I4P, nk, pc, fc, ar)
      enddo
   endif
   !$acc end data
   !$acc end data
   if (.not. res) then
      !$acc exit data copyout(st, pc, fc, ar)
   endif
   um = umt
   call move_alloc(st, lstart) ; call move_alloc(pc, lpiece) ; call move_alloc(fc, lface) ; call move_alloc(ar, larea)
   endsubroutine links_3d_dev

   pure subroutine links_face_cell(f, n, base, a, c)
   !< Axis a and cell c of face f in the numbering of `links_face_id` (its inverse; issue #100 step 5).
   !$acc routine seq
   integer(I4P), intent(in)  :: f, n(3), base(4) !< Face, cells, faces before each axis.
   integer(I4P), intent(out) :: a, c(3)          !< Axis, cell (the face lies at its low side).
   integer(I4P)              :: m1, m2, l        !< Face array extents, local index.

   if (f <= base(2)) then
      a = 1_I4P
   elseif (f <= base(3)) then
      a = 2_I4P
   else
      a = 3_I4P
   endif
   m1 = n(1) ; m2 = n(2)
   if (a == 1_I4P) m1 = m1 + 1_I4P
   if (a == 2_I4P) m2 = m2 + 1_I4P
   l = f - base(a) - 1_I4P
   c(1) = mod(l, m1) + 1_I4P ; c(2) = mod(l / m1, m2) + 1_I4P ; c(3) = l / (m1 * m2) + 1_I4P
   endsubroutine links_face_cell

   pure integer(I4P) function links_face_capacity(pl, ph, fr, nreg) result(cap)
   !< Kernel, count pass (issue #100 step 5): the link slots of an interior face between a cell with pl pieces (low)
   !< and one with ph (high), fluid fraction fr, nreg pieces in the section cell: none if a side has no trusted piece
   !< or no fluid crosses, 1 for two one-piece cells, else one per region.
   !$acc routine seq
   integer(I4P), intent(in) :: pl, ph, nreg !< Pieces of the low, high cell and of the section cell.
   real(R8P),    intent(in) :: fr           !< Face fluid fraction.

   cap = 0_I4P
   if (pl < 1_I4P .or. ph < 1_I4P) return
   if (fr <= 0._R8P) return
   if (pl == 1_I4P .and. ph == 1_I4P) then
      cap = 1_I4P
   elseif (nreg >= 1_I4P) then
      cap = nreg
   endif
   endfunction links_face_capacity

   subroutine links_face_regions_host(sc, a, ic, jc, af, cut, ivs, ivo, piv_edge, piv_lo, piv_hi, nreg, pa, pb, ar, um)
   !< The regions of a multi-piece face (`links_face_regions`) with the arrays of its section sc and of the cut.
   type(cut_cells_2d_t), intent(in)  :: sc                !< Plane section.
   integer(I4P),         intent(in)  :: a, ic(3), jc(3)   !< Axis, low and high cell.
   real(R8P),            intent(in)  :: af                !< Face area.
   type(cut_cells_3d_t), intent(in)  :: cut               !< Cut cells (pieces).
   integer(I4P),         intent(in)  :: ivs(:), ivo(:), piv_edge(:) !< Intervals by piece, their edges.
   real(R8P),            intent(in)  :: piv_lo(:), piv_hi(:)        !< Their ranges.
   integer(I4P),         intent(in)  :: nreg              !< Regions.
   integer(I4P),         intent(out) :: pa(nreg), pb(nreg) !< Pieces of the regions (0: no link).
   real(R8P),            intent(out) :: ar(nreg)          !< Areas.
   integer(I4P),         intent(out) :: um                !< Unmatched regions.
   integer(I4P)                      :: m0, i1, i2        !< First region, section cell.

   i1 = jc(mod(a, 3_I4P) + 1_I4P) ; i2 = jc(mod(a + 1_I4P, 3_I4P) + 1_I4P) ; m0 = sc%first_piece(i1, i2)
   call links_face_regions(a, ic, jc, af, cut%pieces(ic(1), ic(2), ic(3)), cut%first_piece(ic(1), ic(2), ic(3)), &
                           cut%pieces(jc(1), jc(2), jc(3)), cut%first_piece(jc(1), jc(2), jc(3)), cut%np, cut%piece_face, &
                           size(piv_edge, kind=I4P), ivs, ivo, piv_edge, piv_lo, piv_hi, sc%nx, sc%ny, nreg, &
                           sc%piece_area(m0:m0 + nreg - 1), sc%piece_iv_start(m0:m0 + nreg), &
                           size(sc%piece_iv_edge, kind=I4P), sc%piece_iv_edge, sc%piece_iv_lo, sc%piece_iv_hi, pa, pb, ar, um)
   endsubroutine links_face_regions_host

   pure subroutine links_face_regions(a, ic, jc, af, npl, fpl, nph, fph, np, piece_face, npiv, ivs, ivo, piv_edge, &
                                      piv_lo, piv_hi, nu, nv, nreg, rarea, rivs, nsiv, sive, sivl, sivh, pa, pb, ar, um)
   !< Kernel, fill pass (issue #100 step 5): the regions of a face between two cells that are not both one-piece, in
   !< region order: area, piece on each side (matched through the fluid edge intervals, then `links_resolve`); a region
   !< with no area or no piece on a side gets pa = pb = 0, and um counts the unmatched ones (area, no piece).
   !$acc routine seq
   integer(I4P), intent(in)  :: a, ic(3), jc(3)      !< Axis, low and high cell.
   real(R8P),    intent(in)  :: af                   !< Face area.
   integer(I4P), intent(in)  :: npl, fpl, nph, fph   !< Pieces and first piece of the low and the high cell.
   integer(I4P), intent(in)  :: np                   !< Pieces of the block.
   real(R8P),    intent(in)  :: piece_face(6, np)    !< Face fractions of the pieces.
   integer(I4P), intent(in)  :: npiv                 !< Fluid edge intervals of the pieces.
   integer(I4P), intent(in)  :: ivs(np + 1), ivo(npiv) !< Intervals of piece p: ivo(ivs(p) .. ivs(p + 1) - 1).
   integer(I4P), intent(in)  :: piv_edge(npiv)       !< Their cell edges (1-12).
   real(R8P),    intent(in)  :: piv_lo(npiv), piv_hi(npiv) !< Their ranges.
   integer(I4P), intent(in)  :: nu, nv               !< Cells of the section.
   integer(I4P), intent(in)  :: nreg                 !< Regions (pieces of the section cell).
   real(R8P),    intent(in)  :: rarea(nreg)          !< Their areas.
   integer(I4P), intent(in)  :: rivs(nreg + 1)       !< Their intervals: rivs(r) .. rivs(r + 1) - 1.
   integer(I4P), intent(in)  :: nsiv                 !< Intervals of the section.
   integer(I4P), intent(in)  :: sive(nsiv)           !< Their edges (numbering of `cut_cells_2d_t`).
   real(R8P),    intent(in)  :: sivl(nsiv), sivh(nsiv) !< Their ranges.
   integer(I4P), intent(out) :: pa(nreg), pb(nreg)   !< Pieces of the regions in the low, high cell (0: no link).
   real(R8P),    intent(out) :: ar(nreg)             !< Areas.
   integer(I4P), intent(out) :: um                   !< Unmatched regions.
   integer(I4P)              :: rr                   !< Region.

   do rr = 1, nreg
      ar(rr) = rarea(rr)
      pa(rr) = links_side_piece(a, ic, npl, fpl, 1_I4P, rivs(rr), rivs(rr + 1) - 1_I4P, nu, nv, nsiv, sive, sivl, sivh, &
                                np, npiv, ivs, ivo, piv_edge, piv_lo, piv_hi) ! the low cell: its +a face
      pb(rr) = links_side_piece(a, jc, nph, fph, 0_I4P, rivs(rr), rivs(rr + 1) - 1_I4P, nu, nv, nsiv, sive, sivl, sivh, &
                                np, npiv, ivs, ivo, piv_edge, piv_lo, piv_hi) ! the high cell: its -a face
   enddo
   call links_resolve(a, af, npl, fpl, 1_I4P, np, piece_face, nreg, ar, pa)
   call links_resolve(a, af, nph, fph, 2_I4P, np, piece_face, nreg, ar, pb)
   um = 0_I4P
   do rr = 1, nreg
      if (ar(rr) > 0._R8P .and. pa(rr) /= 0_I4P .and. pb(rr) /= 0_I4P) cycle
      if (ar(rr) > 0._R8P) um = um + 1_I4P
      pa(rr) = 0_I4P ; pb(rr) = 0_I4P
   enddo
   endsubroutine links_face_regions

   pure integer(I4P) function links_side_piece(a, cc, npc, fpc, sd, t0, t1, nu, nv, nsiv, sive, sivl, sivh, np, npiv, &
                                               ivs, ivo, piv_edge, piv_lo, piv_hi) result(pq)
   !< The piece of cell cc whose fluid edge intervals overlap those of a region (its section intervals t0..t1) (0:
   !< none). A one-piece cell gives its piece.
   !$acc routine seq
   integer(I4P), intent(in) :: a, cc(3)              !< Axis, cell.
   integer(I4P), intent(in) :: npc, fpc              !< Pieces and first piece of the cell.
   integer(I4P), intent(in) :: sd                    !< Side of the face (axis a) in cc: 0 low, 1 high.
   integer(I4P), intent(in) :: t0, t1                !< Section intervals of the region.
   integer(I4P), intent(in) :: nu, nv                !< Cells of the section.
   integer(I4P), intent(in) :: nsiv                  !< Intervals of the section.
   integer(I4P), intent(in) :: sive(nsiv)            !< Their edges.
   real(R8P),    intent(in) :: sivl(nsiv), sivh(nsiv) !< Their ranges.
   integer(I4P), intent(in) :: np, npiv              !< Pieces, fluid edge intervals of the pieces.
   integer(I4P), intent(in) :: ivs(np + 1), ivo(npiv) !< Intervals by piece.
   integer(I4P), intent(in) :: piv_edge(npiv)        !< Their cell edges (1-12).
   real(R8P),    intent(in) :: piv_lo(npiv), piv_hi(npiv) !< Their ranges.
   integer(I4P) :: t, ed, ll, kax, sides(3), le, w, pw, ua, va !< Work.
   real(R8P)    :: tol                               !< Overlap tolerance.

   pq = 0_I4P
   if (npc == 1_I4P) then
      pq = fpc ; return
   endif
   ua = mod(a, 3_I4P) + 1_I4P ; va = mod(a + 1_I4P, 3_I4P) + 1_I4P
   do t = t0, t1
      ed = sive(t) ; sides = 0_I4P ; sides(a) = sd
      if (ed <= (nu + 1_I4P) * nv) then ! along v, at u line ll
         ll = mod(ed - 1_I4P, nu + 1_I4P) + 1_I4P ; kax = va
         sides(ua) = merge(0_I4P, 1_I4P, ll == cc(ua))
      else ! along u, at v line ll
         ll = (ed - (nu + 1_I4P) * nv - 1_I4P) / nu + 1_I4P ; kax = ua
         sides(va) = merge(0_I4P, 1_I4P, ll == cc(va))
      endif
      le = edge_index(kax, sides)
      tol = 1.e-12_R8P * (sivh(t) - sivl(t) + abs(sivh(t)))
      do pw = fpc, fpc + npc - 1
         do w = ivs(pw), ivs(pw + 1) - 1
            if (piv_edge(ivo(w)) /= le) cycle
            if (min(piv_hi(ivo(w)), sivh(t)) - max(piv_lo(ivo(w)), sivl(t)) > tol) then
               pq = pw ; return
            endif
         enddo
      enddo
   enddo
   endfunction links_side_piece

   ! nvfortran 26.9 vectorizes the host copy of the region sum sm (#101 item 14: partial sums, so the host and the
   ! device differ in the last bits); novector keeps it in region order (the device code is unchanged).
!pgi$r novector
   pure subroutine links_resolve(a, af, npc, fpc, side, np, piece_face, nreg, ar, pr)
   !< Regions left without a piece on one side (side 1: the low cell, its +a face; 2: the high cell, its -a face): the
   !< only piece of that side whose face area is not explained by its matched regions takes them, one at a time, in
   !< region order (the explained area is summed in region order from 0, as SUM with a mask does).
   !$acc routine seq
   integer(I4P), intent(in)    :: a                  !< Axis.
   real(R8P),    intent(in)    :: af                 !< Face area.
   integer(I4P), intent(in)    :: npc, fpc           !< Pieces and first piece of the cell of that side.
   integer(I4P), intent(in)    :: side               !< Side.
   integer(I4P), intent(in)    :: np                 !< Pieces of the block.
   real(R8P),    intent(in)    :: piece_face(6, np)  !< Face fractions of the pieces.
   integer(I4P), intent(in)    :: nreg               !< Regions.
   real(R8P),    intent(in)    :: ar(nreg)           !< Region areas.
   integer(I4P), intent(inout) :: pr(nreg)           !< Pieces of the regions on that side.
   integer(I4P) :: rr, r2, pw, cand, ncand, fidx     !< Work.
   real(R8P)    :: res, sm                           !< Residual, explained area.

   fidx = merge(2_I4P * a, 2_I4P * a - 1_I4P, side == 1_I4P)
   do rr = 1, nreg
      if (pr(rr) /= 0_I4P .or. ar(rr) <= 0._R8P) cycle
      ncand = 0_I4P ; cand = 0_I4P
      do pw = fpc, fpc + npc - 1
         sm = 0._R8P
         do r2 = 1, nreg
            if (pr(r2) == pw) sm = sm + ar(r2)
         enddo
         res = piece_face(fidx, pw) * af - sm
         if (res > 1.e-12_R8P * af) then
            ncand = ncand + 1_I4P ; cand = pw
         endif
      enddo
      if (ncand == 1_I4P) pr(rr) = cand
   enddo
   endsubroutine links_resolve

   function section_moments(c2, iu, iv, nm2) result(m)
   !< Fluid moments of the cell (iu, iv) of a plane section: the sum over its pieces (issue #70).
   type(cut_cells_2d_t), intent(in) :: c2      !< Section.
   integer(I4P),         intent(in) :: iu, iv  !< Cell.
   integer(I4P),         intent(in) :: nm2     !< Moments.
   real(R8P)                        :: m(nm2)  !< Moments.
   integer(I4P)                     :: p       !< Work.

   m = 0._R8P
   if (c2%pieces(iu, iv) < 1_I4P) return
   do p = c2%first_piece(iu, iv), c2%first_piece(iu, iv) + c2%pieces(iu, iv) - 1_I4P
      m = m + c2%piece_moments(:, p)
   enddo
   endfunction section_moments

   subroutine edge_fractions(surface, x, y, z, cut, all_edges)
   !< Inside flags of the grid nodes and fluid fractions of the cell edges along z (issue #70), from the exact crossings
   !< of the z lines (`line_fractions`); with all_edges, the x and y lines too, for edge_x and edge_y.
   type(surface_stl_object), intent(in)    :: surface          !< Surface.
   real(R8P),                intent(in)    :: x(:), y(:), z(:) !< Cell edges.
   type(cut_cells_3d_t),     intent(inout) :: cut              !< Cut cells.
   logical,                  intent(in)    :: all_edges        !< Edges along x and y too.
   integer(I4P)              :: nx, ny, nz, i, j, k            !< Work.
   real(R8P),    allocatable :: fr(:)                          !< Fractions of one line.
   logical,      allocatable :: nd(:)                          !< Node flags of one line.

   nx = cut%nx ; ny = cut%ny ; nz = cut%nz
   allocate(cut%node_in(nx + 1, ny + 1, nz + 1), cut%edge_z(nx + 1, ny + 1, nz))
   do j = 1, ny + 1 ! z lines at (x, y): every node, and the edges along z
      do i = 1, nx + 1
         call line_fractions(surface, 3_I4P, x(i), y(j), z, fr, nd)
         cut%edge_z(i, j, :) = fr ; cut%node_in(i, j, :) = nd
      enddo
   enddo
   if (.not. all_edges) then
      deallocate(cut%edge_z) ; return
   endif
   allocate(cut%edge_x(nx, ny + 1, nz + 1), cut%edge_y(nx + 1, ny, nz + 1))
   do k = 1, nz + 1 ! x lines at (y, z)
      do j = 1, ny + 1
         call line_fractions(surface, 1_I4P, y(j), z(k), x, fr, nd)
         cut%edge_x(:, j, k) = fr
      enddo
   enddo
   do k = 1, nz + 1 ! y lines at (z, x)
      do i = 1, nx + 1
         call line_fractions(surface, 2_I4P, z(k), x(i), y, fr, nd)
         cut%edge_y(i, :, k) = fr
      enddo
   enddo
   endsubroutine edge_fractions

   subroutine line_fractions(surface, axis, a, b, e, frac, inside)
   !< Fluid fraction of the segments [e(s), e(s+1)] of the grid line along `axis` at (a, b) and the inside flags of
   !< its nodes e(s) (issue #70). The nodes are the perturbed grid points of #69: a crossing lies in segment s when it
   !< is after the perturbed e(s) and before the perturbed e(s+1) (`line_crossing_before`, exact); the first node's
   !< flag is the parity of the crossings before it, the next ones flip at each crossing. Lengths use the rounded
   !< crossing positions, clamped to the segment.
   type(surface_stl_object), intent(in)  :: surface   !< Surface.
   integer(I4P),             intent(in)  :: axis      !< Line axis.
   real(R8P),                intent(in)  :: a, b      !< Line position (cyclic order, see `fossil_line_query`).
   real(R8P),                intent(in)  :: e(:)      !< Nodes along the line (strictly increasing).
   real(R8P), allocatable,   intent(out) :: frac(:)   !< Fluid fractions [size(e) - 1].
   logical,   allocatable,   intent(out) :: inside(:) !< Node inside flags [size(e)].
   real(R8P),    allocatable :: t(:)                  !< Crossings.
   integer(I4P), allocatable :: fc(:), seg(:)         !< Facets, segment of each crossing (0: before e(1), ns+1: after).
   logical,      allocatable :: en(:)                 !< Entering flags.
   integer(I4P)              :: n, ns, c, sg, m       !< Work.
   real(R8P)                 :: tri(3, 3), pos, tc, fl !< Work.
   logical                   :: st                    !< Inside state.

   ns = size(e, kind=I4P) - 1_I4P
   allocate(frac(ns), inside(ns + 1))
   call surface%line_crossings(axis, a, b, -huge(1._R8P), huge(1._R8P), t, fc, en, n)
   allocate(seg(n))
   m = 0_I4P
   do c = 1, n
      tri = reshape(surface%tri_vertices(:, fc(c)), [3, 3])
      sg = max(0_I4P, min(ns + 1_I4P, col_index(t(c), e))) ! from the rounded position, then exactly
      do while (sg >= 1_I4P)
         if (.not. line_crossing_before(tri, axis, a, b, e(sg), en(c))) exit
         sg = sg - 1_I4P
      enddo
      do while (sg <= ns)
         if (line_crossing_before(tri, axis, a, b, e(sg + 1), en(c))) exit
         sg = sg + 1_I4P
      enddo
      seg(c) = sg
      if (sg == 0_I4P) m = m + 1_I4P
   enddo
   st = mod(m, 2_I4P) == 1_I4P
   inside(1) = st
   c = 1_I4P
   do sg = 1, ns
      pos = e(sg) ; fl = 0._R8P
      do c = 1, n
         if (seg(c) /= sg) cycle
         tc = min(max(t(c), e(sg)), e(sg + 1))
         if (.not. st) fl = fl + (tc - pos)
         pos = tc ; st = .not. st
      enddo
      if (.not. st) fl = fl + (e(sg + 1) - pos)
      frac(sg) = fl / (e(sg + 1) - e(sg))
      inside(sg + 1) = st
   enddo
   endsubroutine line_fractions

   subroutine cut_cells_3d_device(surface, x, y, z, cut, status, edges, resident, alpha_only, links, walls)
   !< `cut_cells_3d` on the device (OpenACC, issue #100 step 3c), without moments or quadrature: the same outputs
   !< bit for bit (cell fractions, centroids, wetted areas, centroids and normals; face fractions, centroids, pieces and
   !< closed flags; pieces and their measures; node_in; with `edges` the cell-edge fractions).
   !<
   !< `links` (issue #100 step 5): also the links between the pieces, those of `cut_cells_3d(..., links=)` bit for bit
   !< (`cut_links_t`: np, start, piece, face, area, unmatched; the cut is the same with or without links, on the host as
   !< here). The link inputs come with the cut (`cut_cells_3d_link_inputs_device`, kept on the device), the links from
   !< them (`cut_links_3d_device`), the inputs are then released. With `resident` the links stay mapped like the cut;
   !< with `alpha_only` no links are computed (`links` is reset).
   !<
   !< `walls` (#109 WP2 step 05): also the labelled wall terms, those of `cut_cells_3d(..., walls=)` bit for bit
   !< (`cut_walls_3d_t`: n, cell_start, piece, facet, area, wet_area, centroid), after the pieces (stage 7): one thread per
   !< cell counts its terms (`wall_terms_sets` on the workspace slice the fill pass of a multi-piece cell left, else the
   !< clip of the totals, `wall_terms_clip`: the host's kernels), a prefix sum (`scan_dev`; the total comes back), one
   !< thread per cell writes its terms at its offset. With `resident` they stay mapped like the cut (see `cut_walls_3d_t`),
   !< else they are copied back; with `alpha_only` none are computed (`walls` is reset).
   !<
   !< The host does the grid check, the candidate facets of the cells (`cell_candidates_3d`: binning and the box test),
   !< the cells a mesh boundary edge overlaps (`open_cells_3d`) and the slicing of the grid planes. The device runs:
   !< 1. the plane sections (`sections_axis_device`, batched per axis; their faces stay mapped for the cell stages and
   !<    come back with the other outputs, issue #100 step 4);
   !< 2. the node states and edge fractions (`edge_fractions_dev`, one thread per grid line);
   !< 3. the cell totals (`cell_totals_3d`, one thread per cell);
   !< 4. the classification of the cells, the piercing count and the workspace size of every cut cell (one thread per
   !<    cell), and their prefix sums (`scan3_dev`; the three totals come back);
   !< 5. the piercings (`cell_piercings`) and the count pass of `cell_pieces_3d` (one thread per cut cell, on its slice
   !<    of one workspace sized by `cell_pieces_sizes`), the prefix sums of the pieces (the total comes back);
   !< 6. the pieces: the cell totals for a single piece (`single_piece_3d`), the fill pass of `cell_pieces_3d` for
   !<    several (the same kernel on the same inputs, the same bits).
   !< Only scalars come back before the outputs. With `resident` the outputs stay mapped (see `cut_cells_3d_t`), else
   !< they are copied back. The outputs are built in local arrays mapped by unstructured data, then moved into `cut`
   !< (`move_alloc` keeps the host addresses the present table is keyed on). A resident `cut` is released first.
   !< The surface needs facets and a SAH BVH; it may be mapped by `surface%enter_device` or not. The same kernels, the
   !< same operations in the same order, `-gpu=nofma` (#20): the same bits. Built without OpenACC the directives are
   !< comments and the loops run on the host in order (the CI twin test). `status = STATUS_INVALID_INPUT` on bad edges or
   !< a surface without a SAH BVH (`cut` is then reset).
   !<
   !< `alpha_only = .true.` (issue #100 step 4, the end poses of the swept geometry) computes alpha alone, bit for bit
   !< the alpha of `cut_cells_3d`: `cut` holds nx, ny, nz and alpha (np = 0, every other output unallocated; with
   !< `resident` alpha alone stays mapped). alpha is written once, by `cell_totals_3d`, from the cell's candidates, its
   !< edges, the fractions of its +x, +y, +z faces and the closed flags of its six faces; the pieces stage only reads it.
   !< So the mode runs the sections (fractions and closed flags only: `scatter_fractions`), the candidates and that
   !< kernel (its other outputs in private scratch), on the same inputs: the same bits. It skips the open cells, the face
   !< centroids and pieces, the node states and edge fractions (`edges` is ignored), the classification, the piercings,
   !< the pieces and their measures, and the copy of the BVH (the surface still needs one: the same checks).
   type(surface_stl_object), intent(in), target    :: surface    !< Surface.
   real(R8P),                intent(in)            :: x(:), y(:), z(:) !< Cell edges (strictly increasing).
   type(cut_cells_3d_t),     intent(inout)         :: cut        !< Cut cells (released from the device and reset first).
   integer(I4P),             intent(out), optional :: status     !< STATUS_OK or STATUS_INVALID_INPUT.
   logical,                  intent(in),  optional :: edges      !< Also the fluid fractions of the cell edges.
   logical,                  intent(in),  optional :: resident   !< Leave the outputs on the device (default .false.).
   logical,                  intent(in),  optional :: alpha_only !< alpha alone (default .false.).
   type(cut_links_t),        intent(inout), optional :: links    !< Links between the pieces (released and reset first).
   type(cut_walls_3d_t),     intent(inout), optional :: walls    !< Labelled wall terms (released and reset first).
   type(cut_link_inputs_3d_t) :: li  !< Link inputs (resident for the link stage).
   integer(I4P)               :: st  !< Status.
   logical                    :: res, ao !< Options.

   if (.not. present(links)) then
      call cut3_device_core(surface, x, y, z, cut, status, edges, resident, alpha_only, walls=walls)
      return
   endif
   call cut_links_reset(links)
   ao = .false. ; if (present(alpha_only)) ao = alpha_only
   if (ao) then
      call cut3_device_core(surface, x, y, z, cut, status, edges, resident, alpha_only, walls=walls)
      return
   endif
   res = .false. ; if (present(resident)) res = resident
   call cut3_device_core(surface, x, y, z, cut, st, edges, .true., .false., li, walls)
   if (present(status)) status = st
   if (st /= STATUS_OK) return
   call cut_links_3d_device(cut, li, x, y, z, links, resident=res)
   call link_inputs_reset(li)
   if (.not. res) then ! the cut (and the wall terms) come back as without links (the same arrays, copied, then released)
      call cut%update_host ; call cut%exit_device
      if (present(walls)) then
         call walls%update_host ; call walls%exit_device
      endif
   endif
   endsubroutine cut_cells_3d_device

   subroutine cut3_device_core(surface, x, y, z, cut, status, edges, resident, alpha_only, li, walls)
   !< The work of `cut_cells_3d_device` (see there). With li (issue #100 step 5; not with alpha_only) also the inputs of
   !< the piece links (`cut_link_inputs_3d_t`), on the device:
   !< - the sections are the blocks of `cut_cells_device_many` with pieces and intervals (`sections_axis_device` with
   !<   `sec`), kept resident in li%sec_x/_y/_z instead of being released after the scatter (the face arrays come from
   !<   their cell arrays, which do not depend on the pieces: the same faces);
   !< - the count pass of the pieces records the intervals (want_iv: nivc per multi-piece cell, as `cut_pieces_3d`), the
   !<   prefix sums of the pieces scan them too (`pieces_scan_dev`), and the fill pass writes them at the cell offsets:
   !<   `cut_pieces_3d`'s piv_* (the same kernel, the same calls); cell_iv_start from the offsets.
   !< With `resident` li stays mapped, else it is copied back. Without li nothing changes but the extra (zero) column
   !< of the pieces scan. With walls (#109 WP2 step 05; not with alpha_only, where they are reset) also the labelled wall
   !< terms (stage 7 of `cut_cells_3d_device`), mapped like the cut.
   type(surface_stl_object),   intent(in), target    :: surface    !< Surface.
   real(R8P),                  intent(in)            :: x(:), y(:), z(:) !< Cell edges (strictly increasing).
   type(cut_cells_3d_t),       intent(inout)         :: cut        !< Cut cells (released from the device and reset first).
   integer(I4P),               intent(out), optional :: status     !< STATUS_OK or STATUS_INVALID_INPUT.
   logical,                    intent(in),  optional :: edges      !< Also the fluid fractions of the cell edges.
   logical,                    intent(in),  optional :: resident   !< Leave the outputs on the device (default .false.).
   logical,                    intent(in),  optional :: alpha_only !< alpha alone (default .false.).
   type(cut_link_inputs_3d_t), intent(inout), optional :: li     !< Inputs of the links (released and reset first).
   type(cut_walls_3d_t),       intent(inout), optional :: walls  !< Labelled wall terms (released and reset first).
   type(aabb_node_object),       pointer :: node_p(:)    !< Alias of surface%aabb%node.
   type(facet_distance_payload), pointer :: payload_p(:) !< Alias of surface%aabb%payload.
   real(R8P),                    pointer :: tv_p(:,:)    !< Alias of surface%tri_vertices.
   real(R8P),    allocatable :: tri(:,:,:), nrm(:,:)     !< Triangles [3, 3, nf], normals [3, nf].
   integer(I4P), allocatable :: cnt(:), kstart(:), klst(:) !< Candidates of the cells.
   logical,      allocatable :: open_cell(:,:,:)         !< Cells a mesh boundary edge overlaps.
   real(R8P),    allocatable :: fx(:,:,:), fy(:,:,:), fz(:,:,:) !< Face fractions.
   real(R8P),    allocatable :: fxc(:,:,:,:), fyc(:,:,:,:), fzc(:,:,:,:) !< Face centroids.
   integer(I4P), allocatable :: fxp(:,:,:), fyp(:,:,:), fzp(:,:,:) !< Face pieces.
   logical,      allocatable :: fxl(:,:,:), fyl(:,:,:), fzl(:,:,:) !< Face closed flags.
   logical,      allocatable :: nd(:,:,:)                !< Node flags.
   real(R8P),    allocatable :: ex(:,:,:), ey(:,:,:), ez(:,:,:) !< Edge fractions.
   real(R8P),    allocatable :: alpha(:,:,:), cen(:,:,:,:), wa(:,:,:), wc(:,:,:,:), wn(:,:,:,:) !< Cell outputs.
   logical,      allocatable :: cls(:,:,:)               !< Cell outputs: closed.
   integer(I4P), allocatable :: pcs(:,:,:), fpc(:,:,:)   !< Cell outputs: pieces, first piece.
   integer(I4P), allocatable :: pcell(:,:)               !< Piece cells.
   real(R8P),    allocatable :: pvol(:), pcen(:,:), pwa(:), pwc(:,:), pwn(:,:), pfc(:,:) !< Piece measures.
   integer(I4P), allocatable :: kd(:), cct(:,:), off(:,:) !< Cell kinds; piercings, reals, integers per cell, offsets.
   integer(I4P), allocatable :: pce(:), pcq(:), pcn(:)   !< Piercings: edge, candidate, entering.
   real(R8P),    allocatable :: pct(:)                   !< Piercings: positions.
   real(R8P),    allocatable :: rw(:)                    !< Real workspace pool.
   integer(I4P), allocatable :: iw(:)                    !< Integer workspace pool.
   integer(I4P), allocatable :: civ(:), ivo(:)           !< Link intervals per cell, before each cell (issue #100 step 5).
   integer(I4P), allocatable :: ivp(:), ive(:), cis(:)   !< Link intervals: piece, cell edge; first of each cell.
   real(R8P),    allocatable :: ivl(:), ivh(:)           !< Link intervals: range.
   real(R8P)    :: zr1(1), zr3(3, 1), zr6(6, 1), zsec(1, 6) !< Placeholders (count pass, no moments, intervals, rules).
   integer(I4P) :: zi1(1), ze2(2, 1), ze3(3, 1)          !< Placeholders.
   real(R8P)    :: c0(3), c1(3), faces(6), hx, hy, hz     !< Per-cell work.
   real(R8P)    :: tc(3), tw, twc(3), twn(3)              !< Per-cell scratch of the alpha-only totals.
   logical      :: tcl                                    !< Per-cell scratch of the alpha-only totals.
   integer(I4P) :: cs(8), tot(3)                          !< Per-cell work, totals.
   type(facet_object), pointer :: fp                      !< Facet.
   integer(I4P) :: nx, ny, nz, ncell, nf, i, j, k, c, f, m, q, nt, npc, nrw, niw, np, npt, nivc, nqc, nwc, qwn1, p0, st
   integer(I4P) :: nivt                                   !< Link intervals of the block.
   logical      :: all_edges, res, same, ao, wiv          !< Options, work.
   logical      :: wl                                     !< Wall terms asked (#109 WP2 step 05).
   integer(I4P) :: nwt, nwk, ro(14), io(20)               !< Wall terms of the block, of a cell; a cell's workspace layout.
   integer(I4P), allocatable :: wcn(:), wof(:)            !< Wall terms per cell, before each cell.
   integer(I4P), allocatable :: wcs(:), wpc(:), wfc(:)    !< Wall terms: cell starts, pieces, facets.
   real(R8P),    allocatable :: wav(:,:), wwa(:), wcen(:,:) !< Wall terms: vector areas, areas, centroids.

   wiv = present(li)
   if (wiv) call link_inputs_reset(li)
   wl = present(walls)
   if (wl) call cut_walls_reset(walls)
   call cut%exit_device
   call device_grid_check(surface, x, y, z, nx, ny, nz, st)
   if (present(status)) status = st
   call cut_cells_3d_reset(cut)
   if (st /= STATUS_OK) return
   all_edges = .false. ; if (present(edges)) all_edges = edges
   res = .false. ; if (present(resident)) res = resident
   ao = .false. ; if (present(alpha_only)) ao = alpha_only
   if (ao) all_edges = .false.
   if (ao) wiv = .false.
   if (ao) wl = .false.
   ncell = nx * ny * nz
   ! host: triangles, candidates, open cells (as `cut_cells_3d`)
   nf = surface%get_facets_number()
   allocate(tri(3, 3, nf), nrm(3, nf))
   do f = 1, nf
      fp => surface%facet_at(f)
      do m = 1, 3
         tri(:, m, f) = [fp%vertex(m)%x, fp%vertex(m)%y, fp%vertex(m)%z]
      enddo
      nrm(:, f) = cross3(tri(:, 2, f) - tri(:, 1, f), tri(:, 3, f) - tri(:, 1, f))
   enddo
   call cell_candidates_3d(x, y, z, nf, tri, nrm, cnt, kstart, klst)
   if (ao) then
      allocate(open_cell(1, 1, 1)) ; open_cell = .false. ! not used
   else
      call open_cells_3d(x, y, z, nf, tri, open_cell)
   endif
   ! 1. the plane sections (host slicing, device cut; the faces stay mapped, alpha-only: fractions and flags only)
   if (wiv) then ! (issue #100 step 5) the sections with their pieces and intervals, kept for the links
      call sections_axis_device(surface, 1_I4P, x, y, z, nx + 1_I4P, ny, nz, fx, fxc, fxp, fxl, .true., .true., sec=li%sec_x)
      call sections_axis_device(surface, 2_I4P, y, z, x, nx, ny + 1_I4P, nz, fy, fyc, fyp, fyl, .true., .true., sec=li%sec_y)
      call sections_axis_device(surface, 3_I4P, z, x, y, nx, ny, nz + 1_I4P, fz, fzc, fzp, fzl, .true., .true., sec=li%sec_z)
   else
      call sections_axis_device(surface, 1_I4P, x, y, z, nx + 1_I4P, ny, nz, fx, fxc, fxp, fxl, .true., .not. ao)
      call sections_axis_device(surface, 2_I4P, y, z, x, nx, ny + 1_I4P, nz, fy, fyc, fyp, fyl, .true., .not. ao)
      call sections_axis_device(surface, 3_I4P, z, x, y, nx, ny, nz + 1_I4P, fz, fzc, fzp, fzl, .true., .not. ao)
   endif
   node_p => surface%aabb%node ; payload_p => surface%aabb%payload ; tv_p => surface%tri_vertices
   zr1 = 0._R8P ; zr3 = 0._R8P ; zr6 = 0._R8P ; zsec = 0._R8P ; zi1 = 0_I4P ; ze2 = 0_I4P ; ze3 = 0_I4P
   !$acc data copyin(x, y, z, tri, kstart, klst)
   if (ao) then ! the cell totals for alpha alone, the other outputs in private scratch
      allocate(alpha(nx, ny, nz))
      !$acc enter data create(alpha)
      !$acc parallel loop gang vector collapse(3) default(present) private(tc, tw, twc, twn, tcl) &
      !$acc& present(x, y, z, tri, kstart, klst, fx, fy, fz, fxl, fyl, fzl, alpha)
      do k = 1, nz
         do j = 1, ny
            do i = 1, nx
               c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
               call cell_totals_3d(nf, tri, kstart(c + 1) - kstart(c), klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), &
                                   z(k), z(k + 1), fx(i + 1, j, k), fy(i, j + 1, k), fz(i, j, k + 1), fxl(i, j, k), &
                                   fxl(i + 1, j, k), fyl(i, j, k), fyl(i, j + 1, k), fzl(i, j, k), fzl(i, j, k + 1), &
                                   alpha(i, j, k), tc, tw, twc, twn, tcl)
            enddo
         enddo
      enddo
   endif
   !$acc data copyin(node_p, payload_p, tv_p, nrm, cnt, open_cell, zr1, zr3, zr6, zsec, zi1, ze2, ze3) if(.not. ao)
   if (.not. ao) then
   ! 2. node states and edge fractions
   allocate(nd(nx + 1, ny + 1, nz + 1))
   if (all_edges) then
      allocate(ex(nx, ny + 1, nz + 1), ey(nx + 1, ny, nz + 1), ez(nx + 1, ny + 1, nz))
   else
      allocate(ex(1, 1, 1), ey(1, 1, 1), ez(1, 1, 1))
   endif
   !$acc enter data create(nd, ex, ey, ez)
   call edge_fractions_dev(node_p, payload_p, tv_p, x, y, z, nx, ny, nz, all_edges, nd, ex, ey, ez)
   ! 3. cell totals
   allocate(alpha(nx, ny, nz), cen(3, nx, ny, nz), wa(nx, ny, nz), wc(3, nx, ny, nz), wn(3, nx, ny, nz), cls(nx, ny, nz))
   allocate(pcs(nx, ny, nz), fpc(nx, ny, nz))
   !$acc enter data create(alpha, cen, wa, wc, wn, cls, pcs, fpc)
   !$acc parallel loop gang vector collapse(3) default(present) &
   !$acc& present(x, y, z, tri, kstart, klst, fx, fy, fz, fxl, fyl, fzl, alpha, cen, wa, wc, wn, cls)
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
            call cell_totals_3d(nf, tri, kstart(c + 1) - kstart(c), klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), &
                                z(k), z(k + 1), fx(i + 1, j, k), fy(i, j + 1, k), fz(i, j, k + 1), fxl(i, j, k), &
                                fxl(i + 1, j, k), fyl(i, j, k), fyl(i, j + 1, k), fzl(i, j, k), fzl(i, j, k + 1), &
                                alpha(i, j, k), cen(1, i, j, k), wa(i, j, k), wc(1, i, j, k), wn(1, i, j, k), cls(i, j, k))
         enddo
      enddo
   enddo
   ! 4. classification, piercing counts, workspace sizes (cut_pieces_3d's first pass), prefix sums
   allocate(kd(ncell), cct(3, ncell), off(3, ncell), civ(ncell), ivo(ncell))
   !$acc data create(kd, cct, off, civ, ivo)
   !$acc parallel loop gang vector collapse(3) default(present) private(cs, c0, c1) &
   !$acc& present(x, y, z, tri, cnt, kstart, klst, open_cell, nd, alpha, cls, pcs, kd, cct, civ, zi1, zr1)
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
            kd(c) = CK_NONE ; cct(1, c) = 0_I4P ; cct(2, c) = 0_I4P ; cct(3, c) = 0_I4P ; civ(c) = 0_I4P
            if (.not. cls(i, j, k) .or. open_cell(i, j, k) .or. alpha(i, j, k) < -1.e-12_R8P .or. &
                alpha(i, j, k) > 1._R8P + 1.e-12_R8P) then
               pcs(i, j, k) = -1_I4P
            elseif (cnt(c) == 0_I4P .and. abs(alpha(i, j, k) - anint(alpha(i, j, k))) > 1.e-12_R8P) then
               pcs(i, j, k) = -1_I4P
            elseif (cnt(c) == 0_I4P) then
               pcs(i, j, k) = merge(1_I4P, 0_I4P, alpha(i, j, k) > 0.5_R8P) ; kd(c) = CK_EMPTY
            else
               do q = 1, 8
                  cs(q) = merge(0_I4P, 1_I4P, nd(i + mod(q - 1, 2), j + mod((q - 1) / 2, 2), k + (q - 1) / 4))
               enddo
               nt = kstart(c + 1) - kstart(c)
               same = .true.
               do q = 2, 8
                  if (cs(q) /= cs(1)) same = .false.
               enddo
               if (nt == 0_I4P .and. same) then ! what the kernel gives on an empty list
                  pcs(i, j, k) = cs(1) ; kd(c) = CK_QUIET
               else
                  kd(c) = CK_CUT
                  c0(1) = x(i) ; c0(2) = y(j) ; c0(3) = z(k) ; c1(1) = x(i + 1) ; c1(2) = y(j + 1) ; c1(3) = z(k + 1)
                  call cell_piercings(.false., nf, tri, nt, klst(kstart(c)), c0, c1, 1_I4P, npc, zi1, zi1, zr1, zi1)
                  call cell_pieces_sizes(nt, npc, 0_I4P, 0_I4P, .false., nrw, niw)
                  cct(1, c) = npc ; cct(2, c) = nrw ; cct(3, c) = niw
               endif
            endif
         enddo
      enddo
   enddo
   call scan3_dev(ncell, cct, off, tot)
   allocate(pce(tot(1) + 1), pcq(tot(1) + 1), pcn(tot(1) + 1), pct(tot(1) + 1), rw(tot(2) + 1), iw(tot(3) + 1))
   !$acc data create(pce, pcq, pcn, pct, rw, iw)
   ! 5. piercings, then the count pass of the pieces
   !$acc parallel loop gang vector collapse(3) default(present) private(cs, c0, c1, faces) &
   !$acc& present(x, y, z, tri, nrm, kstart, klst, nd, alpha, fx, fy, fz, pcs, kd, cct, off, civ, pce, pcq, pcn, pct, rw, &
   !$acc&         iw, zr1, zr3, zr6, zsec, zi1, ze2, ze3)
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
            if (kd(c) /= CK_CUT) cycle
            nt = kstart(c + 1) - kstart(c)
            c0(1) = x(i) ; c0(2) = y(j) ; c0(3) = z(k) ; c1(1) = x(i + 1) ; c1(2) = y(j + 1) ; c1(3) = z(k + 1)
            call cell_piercings(.true., nf, tri, nt, klst(kstart(c)), c0, c1, max(1_I4P, cct(1, c)), npc, &
                                pce(off(1, c) + 1), pcq(off(1, c) + 1), pct(off(1, c) + 1), pcn(off(1, c) + 1))
            do q = 1, 8
               cs(q) = merge(0_I4P, 1_I4P, nd(i + mod(q - 1, 2), j + mod((q - 1) / 2, 2), k + (q - 1) / 4))
            enddo
            faces(1) = fx(i, j, k) ; faces(2) = fx(i + 1, j, k) ; faces(3) = fy(i, j, k) ; faces(4) = fy(i, j + 1, k)
            faces(5) = fz(i, j, k) ; faces(6) = fz(i, j, k + 1)
            call cell_pieces_3d(.false., nf, tri, nrm, nt, klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), z(k), z(k + 1), &
                                cs, alpha(i, j, k), faces, cct(1, c), pce(off(1, c) + 1), pcq(off(1, c) + 1), &
                                pct(off(1, c) + 1), pcn(off(1, c) + 1), 0_I4P, 0_I4P, ze2, ze3, .false., wiv, zsec, &
                                cct(2, c), rw(off(2, c) + 1), cct(3, c), iw(off(3, c) + 1), np, nivc, nqc, nwc, qwn1, &
                                0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P, zr1, zr3, zr1, zr3, zr3, zr6, &
                                zr1, zr1, zr1, zi1, zi1, zr1, zr1, zr3, zr1, zr3, zr1, zi1, zi1)
            pcs(i, j, k) = np
            if (np > 1_I4P) civ(c) = nivc ! the link intervals (with wiv; else 0): `cut_pieces_3d`'s civ
         enddo
      enddo
   enddo
   call pieces_scan_dev(nx, ny, nz, pcs, civ, fpc, ivo, npt, nivt)
   allocate(pcell(3, npt), pvol(npt), pcen(3, npt), pwa(npt), pwc(3, npt), pwn(3, npt), pfc(6, npt))
   allocate(ivp(max(1_I4P, nivt)), ive(max(1_I4P, nivt)), ivl(max(1_I4P, nivt)), ivh(max(1_I4P, nivt)))
   !$acc enter data create(pcell, pvol, pcen, pwa, pwc, pwn, pfc, ivp, ive, ivl, ivh)
   ! 6. the pieces: the cell totals for one, the fill pass of the kernel for several
   !$acc parallel loop gang vector collapse(3) default(present) private(cs, faces) &
   !$acc& present(x, y, z, tri, nrm, kstart, klst, nd, alpha, cen, wa, wc, wn, fx, fy, fz, pcs, fpc, kd, cct, off, ivo, &
   !$acc&         pce, pcq, pcn, pct, rw, iw, pcell, pvol, pcen, pwa, pwc, pwn, pfc, ivp, ive, ivl, ivh, zr1, zr3, zsec, zi1, &
   !$acc&         ze2, ze3)
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
            np = pcs(i, j, k)
            if (np < 1_I4P) cycle
            p0 = fpc(i, j, k) - 1_I4P
            do m = 1, np
               pcell(1, p0 + m) = i ; pcell(2, p0 + m) = j ; pcell(3, p0 + m) = k
            enddo
            hx = x(i + 1) - x(i) ; hy = y(j + 1) - y(j) ; hz = z(k + 1) - z(k)
            if (np == 1_I4P) then
               call single_piece_3d(hx, hy, hz, alpha(i, j, k), cen(1, i, j, k), wa(i, j, k), wc(1, i, j, k), &
                                    wn(1, i, j, k), fx(i, j, k), fx(i + 1, j, k), fy(i, j, k), fy(i, j + 1, k), fz(i, j, k), &
                                    fz(i, j, k + 1), pvol(p0 + 1), pcen(1, p0 + 1), pwa(p0 + 1), pwc(1, p0 + 1), &
                                    pwn(1, p0 + 1), pfc(1, p0 + 1))
            elseif (kd(c) == CK_CUT) then
               nt = kstart(c + 1) - kstart(c)
               do q = 1, 8
                  cs(q) = merge(0_I4P, 1_I4P, nd(i + mod(q - 1, 2), j + mod((q - 1) / 2, 2), k + (q - 1) / 4))
               enddo
               faces(1) = fx(i, j, k) ; faces(2) = fx(i + 1, j, k) ; faces(3) = fy(i, j, k) ; faces(4) = fy(i, j + 1, k)
               faces(5) = fz(i, j, k) ; faces(6) = fz(i, j, k + 1)
               call cell_pieces_3d(.true., nf, tri, nrm, nt, klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), z(k), &
                                   z(k + 1), cs, alpha(i, j, k), faces, cct(1, c), pce(off(1, c) + 1), pcq(off(1, c) + 1), &
                                   pct(off(1, c) + 1), pcn(off(1, c) + 1), 0_I4P, 0_I4P, ze2, ze3, .false., wiv, zsec, &
                                   cct(2, c), rw(off(2, c) + 1), cct(3, c), iw(off(3, c) + 1), np, nivc, nqc, nwc, qwn1, &
                                   p0, ivo(c), 0_I4P, 0_I4P, npt, nivt, 0_I4P, 0_I4P, 0_I4P, pvol, pcen, pwa, pwc, pwn, pfc, &
                                   zr1, zr1, zr1, ivp, ive, ivl, ivh, zr3, zr1, zr3, zr1, zi1, zi1)
            endif
         enddo
      enddo
   enddo
   if (wiv) then ! the first link interval of every cell (issue #100 step 5)
      allocate(cis(ncell + 1))
      !$acc enter data create(cis)
      !$acc parallel loop gang vector default(present) present(ivo, cis)
      do c = 1, ncell
         cis(c) = ivo(c) + 1_I4P
      enddo
      !$acc serial default(present) present(cis)
      cis(ncell + 1) = nivt + 1_I4P
      !$acc end serial
   endif
   if (wl) then ! 7. the labelled wall terms (#109 WP2 step 05): count, prefix sums, fill (the host's kernels)
      allocate(wcn(ncell), wof(ncell))
      !$acc data create(wcn, wof)
      !$acc parallel loop gang vector collapse(3) default(present) private(c0, ro, io) &
      !$acc& present(x, y, z, tri, kstart, klst, pcs, kd, cct, off, rw, iw, wcn, zr1, zr3, zi1)
      do k = 1, nz
         do j = 1, ny
            do i = 1, nx
               c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
               nt = kstart(c + 1) - kstart(c) ; nwk = 0_I4P
               if (kd(c) == CK_CUT .and. pcs(i, j, k) > 1_I4P) then ! the polygons the fill pass left in the workspace
                  c0(1) = x(i) ; c0(2) = y(j) ; c0(3) = z(k)
                  call cell_pieces_layout(nt, cct(1, c), 0_I4P, 0_I4P, .false., ro, io)
                  call wall_terms_sets(.false., nt, klst(kstart(c)), c0, rw(off(2, c) + ro(1)), iw(off(3, c) + io(2)), &
                                       nt + 20_I4P + cct(1, c), iw(off(3, c) + io(6)), iw(off(3, c) + io(10)), &
                                       iw(off(3, c) + io(11)), 0_I4P, 1_I4P, nwk, zi1, zi1, zr3, zr1, zr3)
               elseif (nt > 0_I4P) then ! the clip of the totals
                  call wall_terms_clip(.false., nf, tri, nt, klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), z(k), &
                                       z(k + 1), 0_I4P, 1_I4P, nwk, zi1, zi1, zr3, zr1, zr3)
               endif
               wcn(c) = nwk
            enddo
         enddo
      enddo
      call scan_dev(ncell, wcn, wof, nwt)
      allocate(wcs(ncell + 1), wpc(max(1_I4P, nwt)), wfc(max(1_I4P, nwt)), wav(3, max(1_I4P, nwt)), wwa(max(1_I4P, nwt)), &
               wcen(3, max(1_I4P, nwt)))
      !$acc enter data create(wcs, wpc, wfc, wav, wwa, wcen)
      !$acc parallel loop gang vector collapse(3) default(present) private(c0, ro, io) &
      !$acc& present(x, y, z, tri, kstart, klst, pcs, fpc, kd, cct, off, rw, iw, wcn, wof, wcs, wpc, wfc, wav, wwa, wcen)
      do k = 1, nz
         do j = 1, ny
            do i = 1, nx
               c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
               wcs(c) = wof(c) + 1_I4P
               if (wcn(c) == 0_I4P) cycle
               nt = kstart(c + 1) - kstart(c) ; np = pcs(i, j, k)
               if (kd(c) == CK_CUT .and. np > 1_I4P) then
                  c0(1) = x(i) ; c0(2) = y(j) ; c0(3) = z(k)
                  call cell_pieces_layout(nt, cct(1, c), 0_I4P, 0_I4P, .false., ro, io)
                  call wall_terms_sets(.true., nt, klst(kstart(c)), c0, rw(off(2, c) + ro(1)), iw(off(3, c) + io(2)), &
                                       nt + 20_I4P + cct(1, c), iw(off(3, c) + io(6)), iw(off(3, c) + io(10)), &
                                       iw(off(3, c) + io(11)), fpc(i, j, k) - 1_I4P, wcn(c), nwk, wpc(wof(c) + 1), &
                                       wfc(wof(c) + 1), wav(1, wof(c) + 1), wwa(wof(c) + 1), wcen(1, wof(c) + 1))
               else
                  p0 = 0_I4P ; if (np == 1_I4P) p0 = fpc(i, j, k)
                  call wall_terms_clip(.true., nf, tri, nt, klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), z(k), &
                                       z(k + 1), p0, wcn(c), nwk, wpc(wof(c) + 1), wfc(wof(c) + 1), wav(1, wof(c) + 1), &
                                       wwa(wof(c) + 1), wcen(1, wof(c) + 1))
               endif
            enddo
         enddo
      enddo
      !$acc serial default(present) present(wcs)
      wcs(ncell + 1) = nwt + 1_I4P
      !$acc end serial
      !$acc end data
   endif
   !$acc end data
   !$acc end data
   endif ! .not. ao
   !$acc end data
   !$acc end data
   if (ao) then ! alpha alone: release the faces, copy alpha back unless resident
      !$acc exit data delete(fx, fy, fz, fxl, fyl, fzl)
      if (.not. res) then
         !$acc exit data copyout(alpha)
      endif
      cut%nx = nx ; cut%ny = ny ; cut%nz = nz ; cut%np = 0_I4P ; cut%moments_order = 0_I4P
      call move_alloc(alpha, cut%alpha)
      if (res) call mark_resident(cut)
      return
   endif
   if (.not. res) then ! copy back the outputs (the faces with them)
      !$acc exit data copyout(fx, fy, fz, fxc, fyc, fzc, fxp, fyp, fzp, fxl, fyl, fzl)
      !$acc exit data copyout(nd, alpha, cen, wa, wc, wn, cls, pcs, fpc, pcell, pvol, pcen, pwa, pwc, pwn, pfc)
      if (all_edges) then
         !$acc exit data copyout(ex, ey, ez)
      else
         !$acc exit data delete(ex, ey, ez)
      endif
   elseif (.not. all_edges) then
      !$acc exit data delete(ex, ey, ez)
   endif
   cut%nx = nx ; cut%ny = ny ; cut%nz = nz ; cut%np = npt ; cut%moments_order = 0_I4P
   call move_alloc(fx, cut%face_x) ; call move_alloc(fy, cut%face_y) ; call move_alloc(fz, cut%face_z)
   call move_alloc(fxc, cut%face_x_centroid) ; call move_alloc(fyc, cut%face_y_centroid)
   call move_alloc(fzc, cut%face_z_centroid)
   call move_alloc(fxp, cut%face_x_pieces) ; call move_alloc(fyp, cut%face_y_pieces) ; call move_alloc(fzp, cut%face_z_pieces)
   call move_alloc(fxl, cut%face_x_closed) ; call move_alloc(fyl, cut%face_y_closed) ; call move_alloc(fzl, cut%face_z_closed)
   allocate(cut%face_x_moments(0, nx + 1, ny, nz), cut%face_y_moments(0, nx, ny + 1, nz), cut%face_z_moments(0, nx, ny, nz + 1))
   call move_alloc(nd, cut%node_in)
   if (all_edges) then
      call move_alloc(ex, cut%edge_x) ; call move_alloc(ey, cut%edge_y) ; call move_alloc(ez, cut%edge_z)
   endif
   call move_alloc(alpha, cut%alpha) ; call move_alloc(cen, cut%centroid) ; call move_alloc(wa, cut%wet_area)
   call move_alloc(wc, cut%wet_centroid) ; call move_alloc(wn, cut%wet_normal) ; call move_alloc(cls, cut%closed)
   call move_alloc(pcs, cut%pieces) ; call move_alloc(fpc, cut%first_piece)
   call move_alloc(pcell, cut%piece_cell) ; call move_alloc(pvol, cut%piece_volume) ; call move_alloc(pcen, cut%piece_centroid)
   call move_alloc(pwa, cut%piece_wet_area) ; call move_alloc(pwc, cut%piece_wet_centroid)
   call move_alloc(pwn, cut%piece_wet_normal) ; call move_alloc(pfc, cut%piece_face)
   if (res) call mark_resident(cut)
   if (wl) then ! the wall terms (#109 WP2 step 05): copied back unless resident; none: empty arrays (the host's shapes)
      if (nwt == 0_I4P) then
         !$acc exit data delete(wpc, wfc, wav, wwa, wcen)
         deallocate(wpc, wfc, wav, wwa, wcen)
         allocate(wpc(0), wfc(0), wav(3, 0), wwa(0), wcen(3, 0))
         if (res) then
            !$acc enter data create(wpc, wfc, wav, wwa, wcen)
         else
            !$acc exit data copyout(wcs)
         endif
      elseif (.not. res) then
         !$acc exit data copyout(wcs, wpc, wfc, wav, wwa, wcen)
      endif
      call walls_take(walls, nwt, wcs, wpc, wfc, wav, wwa, wcen, res)
   endif
   ! the link inputs (issue #100 step 5): the intervals (exact size), the sections copied back unless resident
   if (.not. wiv) then
      !$acc exit data delete(ivp, ive, ivl, ivh)
      return
   endif
   if (.not. res) then
      !$acc exit data copyout(ivp, ive, ivl, ivh, cis)
      call li%sec_x%update_host ; call li%sec_x%exit_device ; call li%sec_y%update_host ; call li%sec_y%exit_device
      call li%sec_z%update_host ; call li%sec_z%exit_device
   endif
   li%niv = nivt
   if (nivt > 0_I4P) then
      call move_alloc(ivp, li%piv_piece) ; call move_alloc(ive, li%piv_edge) ; call move_alloc(ivl, li%piv_lo)
      call move_alloc(ivh, li%piv_hi)
   else ! the one-element placeholders go; the empty outputs are mapped too when resident
      if (res) then
         !$acc exit data delete(ivp, ive, ivl, ivh)
      endif
      allocate(li%piv_piece(0), li%piv_edge(0), li%piv_lo(0), li%piv_hi(0))
      if (res) then
         !$acc enter data create(li%piv_piece, li%piv_edge, li%piv_lo, li%piv_hi)
      endif
   endif
   call move_alloc(cis, li%cell_iv_start)
   li%on_device = res
   endsubroutine cut3_device_core

   subroutine scan3_dev(n, cnt, off, total)
   !< Exclusive prefix sums of the three counts cnt(1:3, l) over l = 1..n on the device (issue #100 step 3c), totals on
   !< the host: as `scan_dev`, three components at once. cnt and off must be present.
   integer(I4P), intent(in)    :: n           !< Entries.
   integer(I4P), intent(in)    :: cnt(3, n)   !< Counts.
   integer(I4P), intent(inout) :: off(3, n)   !< Offsets (written on the device).
   integer(I4P), intent(out)   :: total(3)    !< Sums.
   integer(I4P), allocatable   :: tot(:,:)    !< Chunk totals, then offsets [3, nch].
   integer(I4P)                :: nch, ch, l, a1, a2, a3 !< Work.

   nch = max(1_I4P, (n + SCAN_CHUNK - 1_I4P) / SCAN_CHUNK)
   allocate(tot(3, nch))
   !$acc data create(tot)
   !$acc parallel loop gang vector default(present) present(cnt, tot)
   do ch = 1_I4P, nch
      a1 = 0_I4P ; a2 = 0_I4P ; a3 = 0_I4P
      !$acc loop seq
      do l = (ch - 1_I4P) * SCAN_CHUNK + 1_I4P, min(ch * SCAN_CHUNK, n)
         a1 = a1 + cnt(1, l) ; a2 = a2 + cnt(2, l) ; a3 = a3 + cnt(3, l)
      enddo
      tot(1, ch) = a1 ; tot(2, ch) = a2 ; tot(3, ch) = a3
   enddo
   call chunk_offsets_dev(nch, [0_I4P, 0_I4P, 0_I4P], tot, total)
   !$acc parallel loop gang vector default(present) present(cnt, off, tot)
   do ch = 1_I4P, nch
      a1 = tot(1, ch) ; a2 = tot(2, ch) ; a3 = tot(3, ch)
      !$acc loop seq
      do l = (ch - 1_I4P) * SCAN_CHUNK + 1_I4P, min(ch * SCAN_CHUNK, n)
         off(1, l) = a1 ; off(2, l) = a2 ; off(3, l) = a3
         a1 = a1 + cnt(1, l) ; a2 = a2 + cnt(2, l) ; a3 = a3 + cnt(3, l)
      enddo
   enddo
   !$acc end data
   endsubroutine scan3_dev

   subroutine pieces_scan_dev(nx, ny, nz, pcs, civ, fpc, ivo, npt, nivt)
   !< first_piece of every cell and the pieces of the block on the device (issue #100 step 3c): fpc(c) = 1 + the pieces
   !< (max(0, pcs)) of the cells before c in order, the prefix sums of `cut_pieces_3d`, integer for integer; with them
   !< (issue #100 step 5) ivo(c) = the link intervals civ of the cells before c (`cut_pieces_3d`'s ivo). pcs, civ, fpc
   !< and ivo must be present; npt and nivt come back.
   integer(I4P), intent(in)    :: nx, ny, nz            !< Cells.
   integer(I4P), intent(in)    :: pcs(nx * ny * nz)     !< Pieces per cell (-1: none).
   integer(I4P), intent(in)    :: civ(nx * ny * nz)     !< Link intervals per cell.
   integer(I4P), intent(inout) :: fpc(nx * ny * nz)     !< First pieces (written on the device).
   integer(I4P), intent(inout) :: ivo(nx * ny * nz)     !< Link intervals before each cell (written on the device).
   integer(I4P), intent(out)   :: npt, nivt             !< Pieces, link intervals of the block.
   integer(I4P), allocatable   :: cc(:,:), oo(:,:)      !< Counts, offsets [3, ncell].
   integer(I4P)                :: c, n, tot(3)          !< Work.

   n = nx * ny * nz
   allocate(cc(3, n), oo(3, n))
   !$acc data create(cc, oo)
   !$acc parallel loop gang vector default(present) present(pcs, civ, cc)
   do c = 1, n
      cc(1, c) = max(0_I4P, pcs(c)) ; cc(2, c) = civ(c) ; cc(3, c) = 0_I4P
   enddo
   call scan3_dev(n, cc, oo, tot)
   !$acc parallel loop gang vector default(present) present(fpc, ivo, oo)
   do c = 1, n
      fpc(c) = oo(1, c) + 1_I4P ; ivo(c) = oo(2, c)
   enddo
   !$acc end data
   npt = tot(1) ; nivt = tot(2)
   endsubroutine pieces_scan_dev

   subroutine open_cells_3d(x, y, z, nf, tri, open_cell)
   !< The cells a mesh boundary edge (an edge of one facet) overlaps (issue #40; `cut_pieces_3d` gives them no count):
   !< the edges by their end points in lexicographic order, sorted (`sort_keys`), runs of one, their bounding box over
   !< the cells. Host (issue #100 step 3c: the device path's input, the code of `cut_pieces_3d`).
   real(R8P),            intent(in)  :: x(:), y(:), z(:) !< Cell edges.
   integer(I4P),         intent(in)  :: nf               !< Facets.
   real(R8P),            intent(in)  :: tri(3, 3, nf)    !< Triangles.
   logical, allocatable, intent(out) :: open_cell(:,:,:) !< Open cells [nx, ny, nz].
   real(R8P),    allocatable :: ek(:,:)   !< Edge keys [6, 3 nf].
   integer(I4P), allocatable :: idx(:)    !< Sorted edges.
   real(R8P)                 :: pa(3), pb(3) !< Edge ends.
   integer(I4P)              :: nx, ny, nz, f_, m, il, ih, jl, jh, kl, kh !< Work.

   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   allocate(open_cell(nx, ny, nz), ek(6, 3 * nf), idx(3 * nf)) ; open_cell = .false.
   do f_ = 1, nf
      do m = 1, 3
         pa = tri(:, m, f_) ; pb = tri(:, mod(m, 3) + 1, f_)
         if (lexless(pb, pa)) then
            ek(:, 3 * (f_ - 1) + m) = [pb, pa]
         else
            ek(:, 3 * (f_ - 1) + m) = [pa, pb]
         endif
      enddo
   enddo
   call sort_keys(6_I4P, 3_I4P * nf, ek, idx)
   m = 1
   do while (m <= 3 * nf)
      f_ = m
      do while (f_ < 3 * nf)
         if (any(ek(:, idx(f_ + 1)) /= ek(:, idx(m)))) exit
         f_ = f_ + 1
      enddo
      if (f_ == m) then ! an edge of one facet
         pa = ek(1:3, idx(m)) ; pb = ek(4:6, idx(m))
         il = max(1_I4P, col_of(min(pa(1), pb(1)), x)) ; ih = min(nx, col_of(max(pa(1), pb(1)), x))
         jl = max(1_I4P, col_of(min(pa(2), pb(2)), y)) ; jh = min(ny, col_of(max(pa(2), pb(2)), y))
         kl = max(1_I4P, col_of(min(pa(3), pb(3)), z)) ; kh = min(nz, col_of(max(pa(3), pb(3)), z))
         if (il <= ih .and. jl <= jh .and. kl <= kh) open_cell(il:ih, jl:jh, kl:kh) = .true.
      endif
      m = f_ + 1
   enddo
   endsubroutine open_cells_3d

   subroutine cut_cells_3d_reset(cut)
   !< Release a resident cut from the device (`exit_device`), then reset it to the default (issue #100 step 3c): what
   !< `intent(out)` did, without freeing arrays that are still mapped.
   type(cut_cells_3d_t), intent(inout) :: cut   !< Cut cells.
   type(cut_cells_3d_t)                :: fresh !< Default.

   call cut%exit_device
   cut = fresh
   endsubroutine cut_cells_3d_reset

   subroutine cut_ranges(self, ranges)
   !< The arrays `enter_device` maps (every array of the data directives that is allocated; issue #130).
   type(cut_cells_3d_t), intent(in), target :: self   !< Object.
   type(device_ranges_t), intent(inout) :: ranges !< Arrays.

   if (allocated(self%alpha)) call ranges%add(c_loc(self%alpha), size(self%alpha), storage_size(self%alpha))
   if (allocated(self%face_x)) call ranges%add(c_loc(self%face_x), size(self%face_x), storage_size(self%face_x))
   if (allocated(self%face_y)) call ranges%add(c_loc(self%face_y), size(self%face_y), storage_size(self%face_y))
   if (allocated(self%face_z)) call ranges%add(c_loc(self%face_z), size(self%face_z), storage_size(self%face_z))
   if (allocated(self%face_x_centroid)) call ranges%add(c_loc(self%face_x_centroid), size(self%face_x_centroid), &
      storage_size(self%face_x_centroid))
   if (allocated(self%face_y_centroid)) call ranges%add(c_loc(self%face_y_centroid), size(self%face_y_centroid), &
      storage_size(self%face_y_centroid))
   if (allocated(self%face_z_centroid)) call ranges%add(c_loc(self%face_z_centroid), size(self%face_z_centroid), &
      storage_size(self%face_z_centroid))
   if (allocated(self%face_x_pieces)) call ranges%add(c_loc(self%face_x_pieces), size(self%face_x_pieces), &
      storage_size(self%face_x_pieces))
   if (allocated(self%face_y_pieces)) call ranges%add(c_loc(self%face_y_pieces), size(self%face_y_pieces), &
      storage_size(self%face_y_pieces))
   if (allocated(self%face_z_pieces)) call ranges%add(c_loc(self%face_z_pieces), size(self%face_z_pieces), &
      storage_size(self%face_z_pieces))
   if (allocated(self%face_x_closed)) call ranges%add(c_loc(self%face_x_closed), size(self%face_x_closed), &
      storage_size(self%face_x_closed))
   if (allocated(self%face_y_closed)) call ranges%add(c_loc(self%face_y_closed), size(self%face_y_closed), &
      storage_size(self%face_y_closed))
   if (allocated(self%face_z_closed)) call ranges%add(c_loc(self%face_z_closed), size(self%face_z_closed), &
      storage_size(self%face_z_closed))
   if (allocated(self%centroid)) call ranges%add(c_loc(self%centroid), size(self%centroid), storage_size(self%centroid))
   if (allocated(self%wet_area)) call ranges%add(c_loc(self%wet_area), size(self%wet_area), storage_size(self%wet_area))
   if (allocated(self%wet_centroid)) call ranges%add(c_loc(self%wet_centroid), size(self%wet_centroid), &
      storage_size(self%wet_centroid))
   if (allocated(self%wet_normal)) call ranges%add(c_loc(self%wet_normal), size(self%wet_normal), storage_size(self%wet_normal))
   if (allocated(self%closed)) call ranges%add(c_loc(self%closed), size(self%closed), storage_size(self%closed))
   if (allocated(self%pieces)) call ranges%add(c_loc(self%pieces), size(self%pieces), storage_size(self%pieces))
   if (allocated(self%first_piece)) call ranges%add(c_loc(self%first_piece), size(self%first_piece), &
      storage_size(self%first_piece))
   if (allocated(self%piece_cell)) call ranges%add(c_loc(self%piece_cell), size(self%piece_cell), storage_size(self%piece_cell))
   if (allocated(self%piece_volume)) call ranges%add(c_loc(self%piece_volume), size(self%piece_volume), &
      storage_size(self%piece_volume))
   if (allocated(self%piece_centroid)) call ranges%add(c_loc(self%piece_centroid), size(self%piece_centroid), &
      storage_size(self%piece_centroid))
   if (allocated(self%piece_wet_area)) call ranges%add(c_loc(self%piece_wet_area), size(self%piece_wet_area), &
      storage_size(self%piece_wet_area))
   if (allocated(self%piece_wet_centroid)) call ranges%add(c_loc(self%piece_wet_centroid), size(self%piece_wet_centroid), &
      storage_size(self%piece_wet_centroid))
   if (allocated(self%piece_wet_normal)) call ranges%add(c_loc(self%piece_wet_normal), size(self%piece_wet_normal), &
      storage_size(self%piece_wet_normal))
   if (allocated(self%piece_face)) call ranges%add(c_loc(self%piece_face), size(self%piece_face), storage_size(self%piece_face))
   if (allocated(self%node_in)) call ranges%add(c_loc(self%node_in), size(self%node_in), storage_size(self%node_in))
   if (allocated(self%edge_x)) call ranges%add(c_loc(self%edge_x), size(self%edge_x), storage_size(self%edge_x))
   if (allocated(self%edge_y)) call ranges%add(c_loc(self%edge_y), size(self%edge_y), storage_size(self%edge_y))
   if (allocated(self%edge_z)) call ranges%add(c_loc(self%edge_z), size(self%edge_z), storage_size(self%edge_z))
   endsubroutine cut_ranges

   subroutine mark_resident(self)
   !< Flag the arrays of `self` as mapped, and record them (`fossil_device_map`, issue #130).
   type(cut_cells_3d_t), intent(inout), target :: self   !< Object.
   type(device_ranges_t) :: ranges !< Its arrays.

   call cut_ranges(self, ranges)
   call device_map_record(ranges, c_loc(self%device_key), self%device_key)
   self%on_device = .true.
   endsubroutine mark_resident

   logical function is_alpha_only(self)
   !< An alpha-only cut (`cut_cells_3d_device(..., alpha_only=.true.)`, issue #100 step 4): alpha without faces.
   type(cut_cells_3d_t), intent(in) :: self !< Cut cells.

   is_alpha_only = allocated(self%alpha) .and. .not. allocated(self%face_x)
   endfunction is_alpha_only

   logical function is_mapped(self)
   !< The flag is set and the mapping is current: not a copy, not overwritten since (issue #130).
   type(cut_cells_3d_t), intent(in), target :: self !< Object.

   is_mapped = .false.
   if (self%on_device .and. allocated(self%alpha)) is_mapped = device_map_holds(c_loc(self%alpha), self%device_key)
   endfunction is_mapped

   subroutine cut3_enter_device(self)
   !< Map the outputs of decision 2 (see `cut_cells_3d_t`) of a host result to the device (copyin; issue #100 step 3c).
   !< Member arrays only, never `self` (#20); the edge fractions if allocated; alpha alone of an alpha-only cut. No-op if
   !< already mapped or without outputs (a status error, a default cut, the faces of `cut_cells_3d_sections` only). A copy
   !< of a resident cut is mapped as a new cut.
   class(cut_cells_3d_t), intent(inout), target :: self !< Cut cells.
   type(device_ranges_t) :: ranges !< The arrays to map.

   if (is_mapped(self)) return
   self%on_device = .false. ; self%device_key = 0
   call cut_ranges(self, ranges)
   call device_map_claim(ranges, c_loc(self%device_key)) ! old mappings of this memory (issue #130)
   if (is_alpha_only(self)) then
      !$acc enter data copyin(self%alpha)
      call mark_resident(self)
      return
   endif
   if (.not. (allocated(self%alpha) .and. allocated(self%piece_volume) .and. allocated(self%node_in))) return
   !$acc enter data copyin(self%face_x, self%face_y, self%face_z, self%face_x_centroid, self%face_y_centroid, &
   !$acc&                  self%face_z_centroid, self%face_x_pieces, self%face_y_pieces, self%face_z_pieces, &
   !$acc&                  self%face_x_closed, self%face_y_closed, self%face_z_closed, self%alpha, self%centroid, &
   !$acc&                  self%wet_area, self%wet_centroid, self%wet_normal, self%closed, self%pieces, self%first_piece, &
   !$acc&                  self%piece_cell, self%piece_volume, self%piece_centroid, self%piece_wet_area, &
   !$acc&                  self%piece_wet_centroid, self%piece_wet_normal, self%piece_face, self%node_in)
   if (allocated(self%edge_x)) then
      !$acc enter data copyin(self%edge_x, self%edge_y, self%edge_z)
   endif
   call mark_resident(self)
   endsubroutine cut3_enter_device

   subroutine cut3_update_host(self)
   !< Copy the mapped outputs back to the host (issue #100 step 3c); they stay mapped. No-op if not mapped; on a copy of
   !< a resident cut a warning on stderr (its arrays are not on the device: update the original before copying it).
   class(cut_cells_3d_t), intent(inout) :: self !< Cut cells.

   if (.not. self%on_device) return
   if (.not. is_mapped(self)) then
      write(stderr, '(A)') 'fossil cut_cells_3d_t%update_host: a copy of a resident cut is not on the device; '// &
                           'call update_host on the original before copying it'
      self%on_device = .false. ; self%device_key = 0
      return
   endif
   if (is_alpha_only(self)) then
      !$acc update host(self%alpha)
      return
   endif
   !$acc update host(self%face_x, self%face_y, self%face_z, self%face_x_centroid, self%face_y_centroid, &
   !$acc&            self%face_z_centroid, self%face_x_pieces, self%face_y_pieces, self%face_z_pieces, &
   !$acc&            self%face_x_closed, self%face_y_closed, self%face_z_closed, self%alpha, self%centroid, &
   !$acc&            self%wet_area, self%wet_centroid, self%wet_normal, self%closed, self%pieces, self%first_piece, &
   !$acc&            self%piece_cell, self%piece_volume, self%piece_centroid, self%piece_wet_area, &
   !$acc&            self%piece_wet_centroid, self%piece_wet_normal, self%piece_face, self%node_in)
   if (allocated(self%edge_x)) then
      !$acc update host(self%edge_x, self%edge_y, self%edge_z)
   endif
   endsubroutine cut3_update_host

   subroutine cut3_exit_device(self)
   !< Release the device copies of the outputs (issue #100 step 3c); the host arrays are kept as they are (call
   !< `update_host` first to keep the device values). No-op if not mapped; a copy of a resident cut only drops the flag.
   class(cut_cells_3d_t), intent(inout), target :: self !< Cut cells.

   if (is_mapped(self) .and. is_alpha_only(self)) then
      !$acc exit data delete(self%alpha)
   elseif (is_mapped(self)) then
      !$acc exit data delete(self%face_x, self%face_y, self%face_z, self%face_x_centroid, self%face_y_centroid, &
      !$acc&                 self%face_z_centroid, self%face_x_pieces, self%face_y_pieces, self%face_z_pieces, &
      !$acc&                 self%face_x_closed, self%face_y_closed, self%face_z_closed, self%alpha, self%centroid, &
      !$acc&                 self%wet_area, self%wet_centroid, self%wet_normal, self%closed, self%pieces, self%first_piece, &
      !$acc&                 self%piece_cell, self%piece_volume, self%piece_centroid, self%piece_wet_area, &
      !$acc&                 self%piece_wet_centroid, self%piece_wet_normal, self%piece_face, self%node_in)
      if (allocated(self%edge_x)) then
         !$acc exit data delete(self%edge_x, self%edge_y, self%edge_z)
      endif
   endif
   if (is_mapped(self)) call device_map_drop(self%device_key)
   call device_map_purge(c_loc(self%device_key)) ! what the object left when overwritten while mapped (issue #130)
   self%on_device = .false. ; self%device_key = 0
   endsubroutine cut3_exit_device

   subroutine walls_take(walls, nwt, wcs, wpc, wfc, wav, wwa, wcen, res)
   !< Move the arrays of the device wall stage into `walls` (#109 WP2 step 05; move_alloc keeps the host addresses the
   !< present table is keyed on) and flag them resident if `res`. The caller did the data clauses on its locals (no
   !< `enter data` on an allocatable dummy: it leaks a descriptor mapping).
   type(cut_walls_3d_t),      intent(inout) :: walls      !< Wall terms (reset).
   integer(I4P),              intent(in)    :: nwt        !< Terms.
   integer(I4P), allocatable, intent(inout) :: wcs(:), wpc(:), wfc(:) !< Cell starts, pieces, facets.
   real(R8P),    allocatable, intent(inout) :: wav(:,:), wwa(:), wcen(:,:) !< Vector areas, areas, centroids.
   logical,                   intent(in)    :: res        !< Mapped.

   walls%n = nwt
   call move_alloc(wcs, walls%cell_start) ; call move_alloc(wpc, walls%piece) ; call move_alloc(wfc, walls%facet)
   call move_alloc(wav, walls%area) ; call move_alloc(wwa, walls%wet_area) ; call move_alloc(wcen, walls%centroid)
   if (res) call walls_mark_resident(walls)
   endsubroutine walls_take

   subroutine cut_walls_reset(walls)
   !< Release resident wall terms from the device (`exit_device`), then reset them to the default (#109 WP2 step 05): what
   !< `intent(out)` did, without freeing arrays that are still mapped.
   type(cut_walls_3d_t), intent(inout) :: walls !< Wall terms.
   type(cut_walls_3d_t)                :: fresh !< Default.

   call walls%exit_device
   walls = fresh
   endsubroutine cut_walls_reset

   subroutine walls_ranges(self, ranges)
   !< The arrays `enter_device` maps (every array of the data directives that is allocated; issue #130).
   type(cut_walls_3d_t), intent(in), target :: self   !< Object.
   type(device_ranges_t), intent(inout) :: ranges !< Arrays.

   if (allocated(self%cell_start)) call ranges%add(c_loc(self%cell_start), size(self%cell_start), storage_size(self%cell_start))
   if (allocated(self%piece)) call ranges%add(c_loc(self%piece), size(self%piece), storage_size(self%piece))
   if (allocated(self%facet)) call ranges%add(c_loc(self%facet), size(self%facet), storage_size(self%facet))
   if (allocated(self%area)) call ranges%add(c_loc(self%area), size(self%area), storage_size(self%area))
   if (allocated(self%wet_area)) call ranges%add(c_loc(self%wet_area), size(self%wet_area), storage_size(self%wet_area))
   if (allocated(self%centroid)) call ranges%add(c_loc(self%centroid), size(self%centroid), storage_size(self%centroid))
   endsubroutine walls_ranges

   subroutine walls_mark_resident(self)
   !< Flag the arrays of `self` as mapped, and record them (`fossil_device_map`, issue #130).
   type(cut_walls_3d_t), intent(inout), target :: self   !< Object.
   type(device_ranges_t) :: ranges !< Its arrays.

   call walls_ranges(self, ranges)
   call device_map_record(ranges, c_loc(self%device_key), self%device_key)
   self%on_device = .true.
   endsubroutine walls_mark_resident

   logical function walls_is_mapped(self)
   !< The flag is set and the mapping is current: not a copy, not overwritten since (issue #130).
   type(cut_walls_3d_t), intent(in), target :: self !< Object.

   walls_is_mapped = .false.
   if (self%on_device .and. allocated(self%cell_start)) walls_is_mapped = device_map_holds(c_loc(self%cell_start), self%device_key)
   endfunction walls_is_mapped

   subroutine walls_enter_device(self)
   !< Map the arrays of host wall terms to the device (copyin; #109 WP2 step 05). Member arrays only, never `self` (#20).
   !< No-op if already mapped or without terms (cell_start unallocated). A copy of resident terms is mapped as new terms.
   class(cut_walls_3d_t), intent(inout), target :: self !< Wall terms.
   type(device_ranges_t) :: ranges !< The arrays to map.

   if (walls_is_mapped(self)) return
   self%on_device = .false. ; self%device_key = 0
   if (.not. (allocated(self%cell_start) .and. allocated(self%piece) .and. allocated(self%facet) .and. &
              allocated(self%area) .and. allocated(self%wet_area) .and. allocated(self%centroid))) return
   call walls_ranges(self, ranges)
   call device_map_claim(ranges, c_loc(self%device_key)) ! old mappings of this memory (issue #130)
   !$acc enter data copyin(self%cell_start, self%piece, self%facet, self%area, self%wet_area, self%centroid)
   call walls_mark_resident(self)
   endsubroutine walls_enter_device

   subroutine walls_update_host(self)
   !< Copy the mapped arrays back to the host (#109 WP2 step 05); they stay mapped. No-op if not mapped; on a copy of
   !< resident terms a warning on stderr (its arrays are not on the device: update the original before copying it).
   class(cut_walls_3d_t), intent(inout) :: self !< Wall terms.

   if (.not. self%on_device) return
   if (.not. walls_is_mapped(self)) then
      write(stderr, '(A)') 'fossil cut_walls_3d_t%update_host: a copy of resident wall terms is not on the device; '// &
                           'call update_host on the original before copying it'
      self%on_device = .false. ; self%device_key = 0
      return
   endif
   !$acc update host(self%cell_start, self%piece, self%facet, self%area, self%wet_area, self%centroid)
   endsubroutine walls_update_host

   subroutine walls_exit_device(self)
   !< Release the device copies (#109 WP2 step 05); the host arrays are kept as they are (call `update_host` first to keep
   !< the device values). No-op if not mapped; a copy of resident terms only drops the flag.
   class(cut_walls_3d_t), intent(inout), target :: self !< Wall terms.

   if (walls_is_mapped(self)) then
      !$acc exit data delete(self%cell_start, self%piece, self%facet, self%area, self%wet_area, self%centroid)
      call device_map_drop(self%device_key)
   endif
   call device_map_purge(c_loc(self%device_key)) ! what the object left when overwritten while mapped (issue #130)
   self%on_device = .false. ; self%device_key = 0
   endsubroutine walls_exit_device

   subroutine cut_cells_3d_link_inputs_device(surface, x, y, z, cut, inputs, status, edges, resident)
   !< `cut_cells_3d_device` with the inputs of the piece links (issue #100 step 5): `cut` bit for bit the cut of
   !< `cut_cells_3d_device` (and of `cut_cells_3d` without links), and `inputs` bit for bit what `cut_cells_3d(...,
   !< links=)` hands to its links (`cut_link_inputs_3d_t`; the host twin is `cut_cells_3d_link_inputs`): the fluid edge
   !< intervals of the pieces, from the fill pass of the pieces on the device, and the plane sections with their pieces
   !< and intervals, kept as the device made them. With `resident` both stay mapped (`cut_cells_3d_t`,
   !< `cut_link_inputs_3d_t`), else both are copied back. `status` as `cut_cells_3d_device` (inputs reset on error).
   type(surface_stl_object),   intent(in), target    :: surface  !< Surface.
   real(R8P),                  intent(in)            :: x(:), y(:), z(:) !< Cell edges (strictly increasing).
   type(cut_cells_3d_t),       intent(inout)         :: cut      !< Cut cells (released from the device and reset first).
   type(cut_link_inputs_3d_t), intent(inout)         :: inputs   !< Inputs of the links (released and reset first).
   integer(I4P),               intent(out), optional :: status   !< STATUS_OK or STATUS_INVALID_INPUT.
   logical,                    intent(in),  optional :: edges    !< Also the fluid fractions of the cell edges.
   logical,                    intent(in),  optional :: resident !< Leave the outputs on the device (default .false.).

   call cut3_device_core(surface, x, y, z, cut, status, edges, resident, li=inputs)
   endsubroutine cut_cells_3d_link_inputs_device

   subroutine cut_cells_3d_link_inputs(surface, x, y, z, cut, px, py, pz, piv_piece, piv_edge, piv_lo, piv_hi, status, &
                                       edges)
   !< The host twin of `cut_cells_3d_link_inputs_device` (issue #100 step 5, for the benches and the twin tests): the
   !< steps of `cut_cells_3d(..., links=)` up to its links, the same calls on the same inputs: `cut` (the cut of
   !< `cut_cells_3d`), the plane sections px(nx + 1), py(ny + 1), pz(nz + 1) (`curve%cut_cells(..., intervals=.true.)`
   !< of every grid plane) and the fluid edge intervals of the pieces piv_* (`cut_pieces_3d`). `status =
   !< STATUS_INVALID_INPUT` on bad edges (the arrays then unallocated).
   type(surface_stl_object),          intent(in)            :: surface   !< Surface.
   real(R8P),                         intent(in)            :: x(:), y(:), z(:) !< Cell edges (strictly increasing).
   type(cut_cells_3d_t),              intent(inout)         :: cut       !< Cut cells (released from the device, reset).
   type(cut_cells_2d_t), allocatable, intent(out)           :: px(:), py(:), pz(:) !< Plane sections.
   integer(I4P),         allocatable, intent(out)           :: piv_piece(:), piv_edge(:) !< Intervals: piece, cell edge.
   real(R8P),            allocatable, intent(out)           :: piv_lo(:), piv_hi(:) !< Intervals: range.
   integer(I4P),                      intent(out), optional :: status    !< STATUS_OK or STATUS_INVALID_INPUT.
   logical,                           intent(in),  optional :: edges     !< Also the fluid fractions of the cell edges.
   real(R8P),    allocatable :: tri(:,:,:), nrm(:,:)     !< Triangles [3, 3, nf], normals [3, nf].
   integer(I4P), allocatable :: cnt(:), kstart(:), klst(:) !< Candidates of the cells.
   type(facet_object), pointer :: fp                     !< Facet.
   integer(I4P) :: nx, ny, nz, i, j, k, f, m, c, nf      !< Work.
   logical      :: all_edges                             !< Edge fractions asked.

   call cut_cells_3d_reset(cut)
   if (present(status)) status = STATUS_OK
   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   if (nx < 1 .or. ny < 1 .or. nz < 1) then
      if (present(status)) status = STATUS_INVALID_INPUT
      return
   endif
   if (any(x(2:) <= x(:nx)) .or. any(y(2:) <= y(:ny)) .or. any(z(2:) <= z(:nz))) then
      if (present(status)) status = STATUS_INVALID_INPUT
      return
   endif
   ! as `cut_cells_3d` with links (no moments, no quadrature)
   cut%nx = nx ; cut%ny = ny ; cut%nz = nz
   allocate(cut%face_x(nx + 1, ny, nz), cut%face_y(nx, ny + 1, nz), cut%face_z(nx, ny, nz + 1))
   allocate(cut%face_x_centroid(3, nx + 1, ny, nz), cut%face_y_centroid(3, nx, ny + 1, nz), &
            cut%face_z_centroid(3, nx, ny, nz + 1))
   allocate(cut%face_x_pieces(nx + 1, ny, nz), cut%face_y_pieces(nx, ny + 1, nz), cut%face_z_pieces(nx, ny, nz + 1))
   allocate(cut%face_x_closed(nx + 1, ny, nz), cut%face_y_closed(nx, ny + 1, nz), cut%face_z_closed(nx, ny, nz + 1))
   allocate(px(nx + 1), py(ny + 1), pz(nz + 1))
   cut%moments_order = 0_I4P
   allocate(cut%face_x_moments(0, nx + 1, ny, nz), cut%face_y_moments(0, nx, ny + 1, nz), &
            cut%face_z_moments(0, nx, ny, nz + 1))
   call sections_host(surface, x, y, z, cut, .true., 0_I4P, .false., 0_I4P, px, py, pz)
   all_edges = .false. ; if (present(edges)) all_edges = edges
   call edge_fractions(surface, x, y, z, cut, all_edges)
   nf = surface%get_facets_number()
   allocate(tri(3, 3, nf), nrm(3, nf))
   do f = 1, nf
      fp => surface%facet_at(f)
      do m = 1, 3
         tri(:, m, f) = [fp%vertex(m)%x, fp%vertex(m)%y, fp%vertex(m)%z]
      enddo
      nrm(:, f) = cross3(tri(:, 2, f) - tri(:, 1, f), tri(:, 3, f) - tri(:, 1, f))
   enddo
   call cell_candidates_3d(x, y, z, nf, tri, nrm, cnt, kstart, klst)
   allocate(cut%alpha(nx, ny, nz), cut%centroid(3, nx, ny, nz), cut%wet_area(nx, ny, nz), cut%wet_centroid(3, nx, ny, nz), &
            cut%wet_normal(3, nx, ny, nz), cut%closed(nx, ny, nz))
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            c = i + nx * ((j - 1_I4P) + ny * (k - 1_I4P))
            call cell_totals_3d(nf, tri, kstart(c + 1) - kstart(c), klst(kstart(c)), x(i), x(i + 1), y(j), y(j + 1), &
                                z(k), z(k + 1), cut%face_x(i + 1, j, k), cut%face_y(i, j + 1, k), cut%face_z(i, j, k + 1), &
                                cut%face_x_closed(i, j, k), cut%face_x_closed(i + 1, j, k), cut%face_y_closed(i, j, k), &
                                cut%face_y_closed(i, j + 1, k), cut%face_z_closed(i, j, k), cut%face_z_closed(i, j, k + 1), &
                                cut%alpha(i, j, k), cut%centroid(1, i, j, k), cut%wet_area(i, j, k), &
                                cut%wet_centroid(1, i, j, k), cut%wet_normal(1, i, j, k), cut%closed(i, j, k))
         enddo
      enddo
   enddo
   call cut_pieces_3d(x, y, z, cut, nf, tri, nrm, cnt, kstart, klst, 0_I4P, .false., piv_piece, piv_edge, piv_lo, piv_hi, &
                      px, py, pz)
   endsubroutine cut_cells_3d_link_inputs

   subroutine link_inputs_reset(li)
   !< Release resident link inputs from the device (`exit_device`), then reset them to the default (issue #100 step 5).
   type(cut_link_inputs_3d_t), intent(inout) :: li    !< Link inputs.
   type(cut_link_inputs_3d_t)                :: fresh !< Default.

   call li%exit_device
   li = fresh
   endsubroutine link_inputs_reset

   subroutine link_inputs_update_host(self)
   !< Copy the mapped link inputs back to the host (issue #100 step 5); they stay mapped. No-op if not mapped.
   class(cut_link_inputs_3d_t), intent(inout) :: self !< Link inputs.

   if (.not. self%on_device) return
   !$acc update host(self%cell_iv_start, self%piv_piece, self%piv_edge, self%piv_lo, self%piv_hi)
   call self%sec_x%update_host ; call self%sec_y%update_host ; call self%sec_z%update_host
   endsubroutine link_inputs_update_host

   subroutine link_inputs_exit_device(self)
   !< Release the device copies of the link inputs (issue #100 step 5); the host arrays are kept as they are. The
   !< sections are released in any case (resident ones only).
   class(cut_link_inputs_3d_t), intent(inout) :: self !< Link inputs.

   if (self%on_device) then
      !$acc exit data delete(self%cell_iv_start, self%piv_piece, self%piv_edge, self%piv_lo, self%piv_hi)
   endif
   call self%sec_x%exit_device ; call self%sec_y%exit_device ; call self%sec_z%exit_device
   self%on_device = .false.
   endsubroutine link_inputs_exit_device

   subroutine cut_cells_3d_nodes(surface, x, y, z, node_in, status)
   !< The grid-node states of `cut_cells_3d` alone, on the host (#109 WP1 step 03, the ghost points): `node_in`
   !< [nx+1, ny+1, nz+1], the exact perturbed parities of the z lines (`edge_fractions` without the edges), bit for bit
   !< `cut_cells_3d`'s `cut%node_in` and `cut_cells_3d_nodes_device`'s. Any tree kind. `status = STATUS_INVALID_INPUT`
   !< on bad edges (fewer than two per axis, or not strictly increasing; node_in then unallocated).
   type(surface_stl_object), intent(in)            :: surface          !< Surface.
   real(R8P),                intent(in)            :: x(:), y(:), z(:) !< Grid nodes (strictly increasing).
   logical,      allocatable, intent(out)          :: node_in(:,:,:)   !< Node inside flags [nx+1, ny+1, nz+1].
   integer(I4P),             intent(out), optional :: status           !< STATUS_OK or STATUS_INVALID_INPUT.
   type(cut_cells_3d_t) :: cut        !< Work: the node states (edge_fractions fills cut%node_in).
   integer(I4P)         :: nx, ny, nz !< Cells.

   if (present(status)) status = STATUS_OK
   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   if (nx < 1 .or. ny < 1 .or. nz < 1) then
      if (present(status)) status = STATUS_INVALID_INPUT
      return
   endif
   if (any(x(2:) <= x(:nx)) .or. any(y(2:) <= y(:ny)) .or. any(z(2:) <= z(:nz))) then
      if (present(status)) status = STATUS_INVALID_INPUT
      return
   endif
   cut%nx = nx ; cut%ny = ny ; cut%nz = nz
   call edge_fractions(surface, x, y, z, cut, .false.)
   call move_alloc(cut%node_in, node_in)
   endsubroutine cut_cells_3d_nodes

   subroutine cut_cells_3d_nodes_device(surface, x, y, z, node_in, edge_x, edge_y, edge_z, edges, status)
   !< The grid-node states and, with `edges`, the cell-edge fluid fractions of `cut_cells_3d` on the device (issue #100
   !< step 3c, for the benches and the twin test): `node_in` [nx+1, ny+1, nz+1] and `edge_x/_y/_z`, bit for bit
   !< `cut_cells_3d(..., edges=)`'s. Copied back. The surface needs its SAH BVH (`edge_fractions_dev`); it may be mapped
   !< by `surface%enter_device` or not (then its tree and vertices are copied in for the call).
   !< `status = STATUS_INVALID_INPUT` on bad edges or a surface without a SAH BVH.
   type(surface_stl_object), intent(in), target       :: surface          !< Surface.
   real(R8P),                intent(in)               :: x(:), y(:), z(:) !< Cell edges (strictly increasing).
   logical,      allocatable, intent(out)             :: node_in(:,:,:)   !< Node inside flags [nx+1, ny+1, nz+1].
   real(R8P),    allocatable, intent(out)             :: edge_x(:,:,:)    !< Edge fluid fractions along x [nx, ny+1, nz+1].
   real(R8P),    allocatable, intent(out)             :: edge_y(:,:,:)    !< Along y [nx+1, ny, nz+1].
   real(R8P),    allocatable, intent(out)             :: edge_z(:,:,:)    !< Along z [nx+1, ny+1, nz].
   logical,                  intent(in),  optional    :: edges            !< The edge fractions too (default .false.).
   integer(I4P),             intent(out), optional    :: status           !< STATUS_OK or STATUS_INVALID_INPUT.
   type(aabb_node_object),       pointer :: node_p(:)    !< Alias of surface%aabb%node.
   type(facet_distance_payload), pointer :: payload_p(:) !< Alias of surface%aabb%payload.
   real(R8P),                    pointer :: tv_p(:,:)    !< Alias of surface%tri_vertices.
   logical, allocatable :: nd(:,:,:)                     !< Node flags (built here).
   real(R8P), allocatable :: ex(:,:,:), ey(:,:,:), ez(:,:,:) !< Edge fractions (built here).
   integer(I4P) :: nx, ny, nz, st                        !< Work.
   logical      :: all_edges                             !< Edges asked.

   call device_grid_check(surface, x, y, z, nx, ny, nz, st)
   if (present(status)) status = st
   if (st /= STATUS_OK) return
   all_edges = .false. ; if (present(edges)) all_edges = edges
   node_p => surface%aabb%node ; payload_p => surface%aabb%payload ; tv_p => surface%tri_vertices
   allocate(nd(nx + 1, ny + 1, nz + 1))
   if (all_edges) then
      allocate(ex(nx, ny + 1, nz + 1), ey(nx + 1, ny, nz + 1), ez(nx + 1, ny + 1, nz))
   else
      allocate(ex(1, 1, 1), ey(1, 1, 1), ez(1, 1, 1))
   endif
   !$acc data copyin(node_p, payload_p, tv_p, x, y, z) copyout(nd) create(ex, ey, ez)
   call edge_fractions_dev(node_p, payload_p, tv_p, x, y, z, nx, ny, nz, all_edges, nd, ex, ey, ez)
   if (all_edges) then
      !$acc update host(ex, ey, ez)
   endif
   !$acc end data
   call move_alloc(nd, node_in)
   if (all_edges) then
      call move_alloc(ex, edge_x) ; call move_alloc(ey, edge_y) ; call move_alloc(ez, edge_z)
   endif
   endsubroutine cut_cells_3d_nodes_device

   subroutine cut_cells_3d_nodes_present(surface, x, y, z, node_in)
   !< `cut_cells_3d_nodes_device` with the lines and the flags already present on the device and left there (#109 WP1
   !< step 04, the resident closure table): `node_in` [size(x), size(y), size(z)] written on the device only, bit for bit
   !< `cut_cells_3d`'s `cut%node_in`. The surface needs its SAH BVH with facets (the caller checks: `device_grid_check`
   !< conditions); its tree and vertices may be mapped by `surface%enter_device` or not (then copied in for the call).
   !< x, y, z (strictly increasing, at least two each) and node_in must be present.
   type(surface_stl_object), intent(in), target :: surface          !< Surface.
   real(R8P),                intent(in)         :: x(:), y(:), z(:) !< Lines (present).
   logical,                  intent(inout)      :: node_in(:,:,:)   !< Point inside flags (present).
   type(aabb_node_object),       pointer :: node_p(:)    !< Alias of surface%aabb%node.
   type(facet_distance_payload), pointer :: payload_p(:) !< Alias of surface%aabb%payload.
   real(R8P),                    pointer :: tv_p(:,:)    !< Alias of surface%tri_vertices.
   real(R8P), allocatable :: ex(:,:,:), ey(:,:,:), ez(:,:,:) !< Edge fractions (not asked).
   integer(I4P) :: nx, ny, nz                            !< Cells.

   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   node_p => surface%aabb%node ; payload_p => surface%aabb%payload ; tv_p => surface%tri_vertices
   allocate(ex(1, 1, 1), ey(1, 1, 1), ez(1, 1, 1))
   !$acc data copyin(node_p, payload_p, tv_p) create(ex, ey, ez)
   call edge_fractions_dev(node_p, payload_p, tv_p, x, y, z, nx, ny, nz, .false., node_in, ex, ey, ez)
   !$acc end data
   endsubroutine cut_cells_3d_nodes_present

   subroutine cut_cells_3d_nodes_tree_present(node, payload, tv, x, y, z, node_in)
   !< `cut_cells_3d_nodes_present` on a SAH BVH given as arrays (#109 WP1 step 06: the posed closure table passes the tree
   !< of the body-frame surface refitted to the moved vertices, which `move` would give): node, payload, tv, the lines
   !< and node_in present on the device; node_in written there only, the bits of `cut_cells_3d_nodes_tree`.
   type(aabb_node_object),       intent(in)    :: node(0:)         !< Tree nodes (present).
   type(facet_distance_payload), intent(in)    :: payload(:)       !< Payload (present).
   real(R8P),                    intent(in)    :: tv(:,:)          !< Exact vertices [9, facets] (present).
   real(R8P),                    intent(in)    :: x(:), y(:), z(:) !< Lines (present).
   logical,                      intent(inout) :: node_in(:,:,:)   !< Point inside flags (present).
   real(R8P), allocatable :: ex(:,:,:), ey(:,:,:), ez(:,:,:)       !< Edge fractions (not asked).
   integer(I4P) :: nx, ny, nz                                      !< Cells.

   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   allocate(ex(1, 1, 1), ey(1, 1, 1), ez(1, 1, 1))
   !$acc data create(ex, ey, ez)
   call edge_fractions_dev(node, payload, tv, x, y, z, nx, ny, nz, .false., node_in, ex, ey, ez)
   !$acc end data
   endsubroutine cut_cells_3d_nodes_tree_present

   subroutine cut_cells_3d_nodes_tree(node, payload, tv, x, y, z, node_in)
   !< The host twin of `cut_cells_3d_nodes_tree_present` (#109 WP1 step 06): per z line its crossings counted
   !< (`bvh_line_count_oac`) and placed (`line_fractions_oac`, the bits of `line_fractions`), node_in [size(x), size(y),
   !< size(z)] on the host. On the tree and vertices of a surface it is `cut_cells_3d_nodes` bit for bit.
   type(aabb_node_object),       intent(in)    :: node(0:)         !< Tree nodes.
   type(facet_distance_payload), intent(in)    :: payload(:)       !< Payload.
   real(R8P),                    intent(in)    :: tv(:,:)          !< Exact vertices [9, facets].
   real(R8P),                    intent(in)    :: x(:), y(:), z(:) !< Lines (strictly increasing).
   logical,                      intent(inout) :: node_in(:,:,:)   !< Point inside flags [size(x), size(y), size(z)].
   real(R8P),    allocatable :: ts(:), fr(:)                       !< Crossings, fractions of one line.
   integer(I4P), allocatable :: ids(:), seg(:)                     !< Facets, segments.
   logical,      allocatable :: es(:), nd(:)                       !< Entering flags, node flags of one line.
   integer(I4P) :: nz, i, j, nc                                    !< Work.

   nz = size(z, kind=I4P) - 1_I4P
   allocate(fr(nz), nd(nz + 1))
   do j = 1, size(y, kind=I4P)
      do i = 1, size(x, kind=I4P)
         nc = bvh_line_count_oac(node, payload, tv, 3_I4P, x(i), y(j), -huge(1._R8P), huge(1._R8P))
         allocate(ts(nc), ids(nc), es(nc), seg(nc))
         call line_fractions_oac(node, payload, tv, 3_I4P, x(i), y(j), nz, z, nc, ts, ids, es, seg, fr, nd)
         node_in(i, j, :) = nd
         deallocate(ts, ids, es, seg)
      enddo
   enddo
   endsubroutine cut_cells_3d_nodes_tree

   subroutine device_grid_check(surface, x, y, z, nx, ny, nz, status)
   !< The checks of the device paths (issue #100 step 3c): the edges (as `cut_cells_3d`) and a SAH BVH with facets
   !< (the device line crossings traverse it; stderr message if missing).
   type(surface_stl_object), intent(in)  :: surface          !< Surface.
   real(R8P),                intent(in)  :: x(:), y(:), z(:) !< Cell edges.
   integer(I4P),             intent(out) :: nx, ny, nz       !< Cells.
   integer(I4P),             intent(out) :: status           !< STATUS_OK or STATUS_INVALID_INPUT.

   status = STATUS_OK
   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   if (nx < 1 .or. ny < 1 .or. nz < 1) then
      status = STATUS_INVALID_INPUT ; return
   endif
   if (any(x(2:) <= x(:nx)) .or. any(y(2:) <= y(:ny)) .or. any(z(2:) <= z(:nz))) then
      status = STATUS_INVALID_INPUT ; return
   endif
   if (surface%get_facets_number() < 1_I4P .or. surface%aabb%get_tree_kind() /= AABB_TREE_SAH_BVH .or. &
       .not. allocated(surface%aabb%node) .or. .not. allocated(surface%aabb%payload) .or. &
       .not. allocated(surface%tri_vertices)) then
      write(stderr, '(A)') 'fossil cut_cells_3d device path: refused -- the surface needs facets and a SAH BVH'
      status = STATUS_INVALID_INPUT
   endif
   endsubroutine device_grid_check

   subroutine edge_fractions_dev(node, payload, tv, x, y, z, nx, ny, nz, all_edges, node_in, edge_x, edge_y, edge_z)
   !< `edge_fractions` on the device (issue #100 step 3c): the z lines give node_in (and edge_z), with all_edges the x
   !< and y lines give edge_x and edge_y (`lines_dev`, one thread per grid line). Every array must be present on the
   !< device; the outputs are written there only. The values are `line_fractions`', bit for bit.
   type(aabb_node_object),       intent(in)    :: node(0:)   !< Tree nodes.
   type(facet_distance_payload), intent(in)    :: payload(:) !< Payload.
   real(R8P),                    intent(in)    :: tv(:,:)    !< Exact vertices [9, facets].
   real(R8P),                    intent(in)    :: x(:), y(:), z(:) !< Cell edges.
   integer(I4P),                 intent(in)    :: nx, ny, nz !< Cells.
   logical,                      intent(in)    :: all_edges  !< The x and y lines too.
   logical,                      intent(inout) :: node_in(nx + 1, ny + 1, nz + 1) !< Node flags.
   real(R8P),                    intent(inout) :: edge_x(:,:,:), edge_y(:,:,:), edge_z(:,:,:) !< Edge fractions
                                                             !< (written with all_edges only).
   real(R8P),    allocatable :: lfr(:,:) !< Fractions per line [ns, lines].
   logical,      allocatable :: lin(:,:) !< Node flags per line [ns + 1, lines].
   integer(I4P)              :: i, j, k, s !< Counters.

   ! z lines at (x(i), y(j)), line l = i + (nx + 1) (j - 1)
   allocate(lfr(nz, (nx + 1) * (ny + 1)), lin(nz + 1, (nx + 1) * (ny + 1)))
   !$acc data create(lfr, lin)
   call lines_dev(node, payload, tv, 3_I4P, x, y, z, nx + 1_I4P, ny + 1_I4P, nz, lfr, lin)
   !$acc parallel loop gang vector collapse(3) default(present) present(lin, node_in)
   do s = 1, nz + 1
      do j = 1, ny + 1
         do i = 1, nx + 1
            node_in(i, j, s) = lin(s, i + (nx + 1_I4P) * (j - 1_I4P))
         enddo
      enddo
   enddo
   if (all_edges) then
      !$acc parallel loop gang vector collapse(3) default(present) present(lfr, edge_z)
      do s = 1, nz
         do j = 1, ny + 1
            do i = 1, nx + 1
               edge_z(i, j, s) = lfr(s, i + (nx + 1_I4P) * (j - 1_I4P))
            enddo
         enddo
      enddo
   endif
   !$acc end data
   deallocate(lfr, lin)
   if (.not. all_edges) return
   ! x lines at (y(j), z(k)), l = j + (ny + 1) (k - 1)
   allocate(lfr(nx, (ny + 1) * (nz + 1)), lin(nx + 1, (ny + 1) * (nz + 1)))
   !$acc data create(lfr, lin)
   call lines_dev(node, payload, tv, 1_I4P, y, z, x, ny + 1_I4P, nz + 1_I4P, nx, lfr, lin)
   !$acc parallel loop gang vector collapse(3) default(present) present(lfr, edge_x)
   do k = 1, nz + 1
      do j = 1, ny + 1
         do s = 1, nx
            edge_x(s, j, k) = lfr(s, j + (ny + 1_I4P) * (k - 1_I4P))
         enddo
      enddo
   enddo
   !$acc end data
   deallocate(lfr, lin)
   ! y lines at (z(k), x(i)), l = k + (nz + 1) (i - 1)
   allocate(lfr(ny, (nz + 1) * (nx + 1)), lin(ny + 1, (nz + 1) * (nx + 1)))
   !$acc data create(lfr, lin)
   call lines_dev(node, payload, tv, 2_I4P, z, x, y, nz + 1_I4P, nx + 1_I4P, ny, lfr, lin)
   !$acc parallel loop gang vector collapse(3) default(present) present(lfr, edge_y)
   do k = 1, nz + 1
      do s = 1, ny
         do i = 1, nx + 1
            edge_y(i, s, k) = lfr(s, k + (nz + 1_I4P) * (i - 1_I4P))
         enddo
      enddo
   enddo
   !$acc end data
   endsubroutine edge_fractions_dev

   subroutine lines_dev(node, payload, tv, axis, ga, gb, e, na, nb, ns, lfr, lin)
   !< The grid lines along `axis` at (ga(ia), gb(ib)), line l = ia + na (ib - 1), with nodes e(1:ns+1), on the device
   !< (issue #100 step 3c): their crossing counts (`bvh_line_count_oac`), the buffer offsets (exclusive prefix sums,
   !< `scan_dev`), then one thread per line `line_fractions_oac` on its slice of the buffers. Every array must be
   !< present; lfr, lin are written on the device.
   type(aabb_node_object),       intent(in)    :: node(0:)   !< Tree nodes.
   type(facet_distance_payload), intent(in)    :: payload(:) !< Payload.
   real(R8P),                    intent(in)    :: tv(:,:)    !< Exact vertices [9, facets].
   integer(I4P),                 intent(in)    :: axis       !< Line axis.
   real(R8P),                    intent(in)    :: ga(:), gb(:), e(:) !< Line positions, nodes along the lines.
   integer(I4P),                 intent(in)    :: na, nb, ns !< Positions per coordinate, segments per line.
   real(R8P),                    intent(inout) :: lfr(ns, na * nb)     !< Fluid fractions per line.
   logical,                      intent(inout) :: lin(ns + 1, na * nb) !< Node flags per line.
   integer(I4P), allocatable :: cnt(:), off(:), ids(:), seg(:) !< Crossings per line, offsets; buffers.
   real(R8P),    allocatable :: ts(:)                          !< Buffer: parameters.
   logical,      allocatable :: es(:)                          !< Buffer: entering flags.
   integer(I4P)              :: l, ia, ib, nl, ntot            !< Work.

   nl = na * nb
   allocate(cnt(nl), off(nl))
   !$acc data create(cnt, off)
   !$acc parallel loop gang vector default(present) present(node, payload, tv, ga, gb, cnt)
   do l = 1, nl
      ia = mod(l - 1_I4P, na) + 1_I4P ; ib = (l - 1_I4P) / na + 1_I4P
      cnt(l) = bvh_line_count_oac(node, payload, tv, axis, ga(ia), gb(ib), -huge(1._R8P), huge(1._R8P))
   enddo
   call scan_dev(nl, cnt, off, ntot)
   allocate(ts(ntot + 1), ids(ntot + 1), seg(ntot + 1), es(ntot + 1))
   !$acc data create(ts, ids, seg, es)
   !$acc parallel loop gang vector default(present) present(node, payload, tv, ga, gb, e, cnt, off, ts, ids, seg, es, lfr, lin)
   do l = 1, nl
      ia = mod(l - 1_I4P, na) + 1_I4P ; ib = (l - 1_I4P) / na + 1_I4P
      call line_fractions_oac(node, payload, tv, axis, ga(ia), gb(ib), ns, e, cnt(l), ts(off(l) + 1), ids(off(l) + 1), &
                              es(off(l) + 1), seg(off(l) + 1), lfr(1, l), lin(1, l))
   enddo
   !$acc end data
   !$acc end data
   endsubroutine lines_dev

   subroutine scan_dev(n, cnt, off, total)
   !< Exclusive prefix sums off(l) = cnt(1) + ... + cnt(l - 1) on the device (issue #100 step 3c), total = their sum on
   !< the host: chunks of SCAN_CHUNK entries (one thread each), the chunk offsets by `chunk_offsets_dev`, then one thread
   !< per chunk writes its entries. Integer sums: the integers of a sequential scan. cnt and off must be present.
   integer(I4P), intent(in)    :: n        !< Entries.
   integer(I4P), intent(in)    :: cnt(n)   !< Counts.
   integer(I4P), intent(inout) :: off(n)   !< Offsets (written on the device).
   integer(I4P), intent(out)   :: total    !< Sum.
   integer(I4P), allocatable   :: tot(:,:) !< Chunk totals, then offsets [3, nch].
   integer(I4P)                :: nch, ch, l, a1, sums(3) !< Work.

   nch = max(1_I4P, (n + SCAN_CHUNK - 1_I4P) / SCAN_CHUNK)
   allocate(tot(3, nch))
   !$acc data create(tot)
   !$acc parallel loop gang vector default(present) present(cnt, tot)
   do ch = 1_I4P, nch
      a1 = 0_I4P
      !$acc loop seq
      do l = (ch - 1_I4P) * SCAN_CHUNK + 1_I4P, min(ch * SCAN_CHUNK, n)
         a1 = a1 + cnt(l)
      enddo
      tot(1, ch) = a1 ; tot(2, ch) = 0_I4P ; tot(3, ch) = 0_I4P
   enddo
   call chunk_offsets_dev(nch, [0_I4P, 0_I4P, 0_I4P], tot, sums)
   total = sums(1)
   !$acc parallel loop gang vector default(present) present(cnt, off, tot)
   do ch = 1_I4P, nch
      a1 = tot(1, ch)
      !$acc loop seq
      do l = (ch - 1_I4P) * SCAN_CHUNK + 1_I4P, min(ch * SCAN_CHUNK, n)
         off(l) = a1 ; a1 = a1 + cnt(l)
      enddo
   enddo
   !$acc end data
   endsubroutine scan_dev

   subroutine line_fractions_oac(node, payload, tv, axis, a, b, ns, e, nc, ts, ids, es, seg, frac, inside)
   !< Kernel (issue #100 step 3c): `line_fractions` of one grid line on its buffers of nc entries (nc = the line's
   !< crossings, `bvh_line_count_oac`): the sorted crossings (`bvh_line_crossings_oac`, the traversal and the sort of
   !< `surface%line_crossings`: the same crossings in the same order), each placed between the perturbed nodes by the
   !< exact `line_crossing_before`, then the parity of the first node, the flips and the clamped lengths, the same
   !< operations in the same order: the bits of `line_fractions`.
   !$acc routine seq
   type(aabb_node_object),       intent(in)    :: node(0:)   !< Tree nodes.
   type(facet_distance_payload), intent(in)    :: payload(:) !< Payload.
   real(R8P),                    intent(in)    :: tv(:,:)    !< Exact vertices [9, facets].
   integer(I4P),                 intent(in)    :: axis       !< Line axis.
   real(R8P),                    intent(in)    :: a, b       !< Line position.
   integer(I4P),                 intent(in)    :: ns         !< Segments.
   real(R8P),                    intent(in)    :: e(ns + 1)  !< Nodes along the line.
   integer(I4P),                 intent(in)    :: nc         !< Crossings of the line (buffer size).
   real(R8P),                    intent(inout) :: ts(nc)     !< Buffer: parameters.
   integer(I4P),                 intent(inout) :: ids(nc)    !< Buffer: facets.
   logical,                      intent(inout) :: es(nc)     !< Buffer: entering flags.
   integer(I4P),                 intent(inout) :: seg(nc)    !< Buffer: segment of each crossing.
   real(R8P),                    intent(out)   :: frac(ns)   !< Fluid fractions.
   logical,                      intent(out)   :: inside(ns + 1) !< Node inside flags.
   real(R8P)    :: tri(3, 3), pos, tc, fl !< Work.
   integer(I4P) :: n, c, sg, m, v, w      !< Work.
   logical      :: st, ovf                !< Inside state, overflow (never: nc is the count).

   call bvh_line_crossings_oac(node, payload, tv, axis, a, b, -huge(1._R8P), huge(1._R8P), ts, ids, es, n, ovf)
   m = 0_I4P
   do c = 1, nc
      do v = 1, 3
         do w = 1, 3
            tri(w, v) = tv(3 * (v - 1) + w, ids(c))
         enddo
      enddo
      sg = max(0_I4P, min(ns + 1_I4P, col_index(ts(c), e)))
      do while (sg >= 1_I4P)
         if (.not. line_crossing_before(tri, axis, a, b, e(sg), es(c))) exit
         sg = sg - 1_I4P
      enddo
      do while (sg <= ns)
         if (line_crossing_before(tri, axis, a, b, e(sg + 1), es(c))) exit
         sg = sg + 1_I4P
      enddo
      seg(c) = sg
      if (sg == 0_I4P) m = m + 1_I4P
   enddo
   st = mod(m, 2_I4P) == 1_I4P
   inside(1) = st
   do sg = 1, ns
      pos = e(sg) ; fl = 0._R8P
      do c = 1, nc
         if (seg(c) /= sg) cycle
         tc = min(max(ts(c), e(sg)), e(sg + 1))
         if (.not. st) fl = fl + (tc - pos)
         pos = tc ; st = .not. st
      enddo
      if (.not. st) fl = fl + (e(sg + 1) - pos)
      frac(sg) = fl / (e(sg + 1) - e(sg))
      inside(sg + 1) = st
   enddo
   endsubroutine line_fractions_oac

   pure integer(I4P) function col_index(w, e) result(k)
   !< Segment of w: 0 if w <= e(1), s if e(s) < w <= e(s+1), size(e) beyond.
   !$acc routine seq
   real(R8P), intent(in) :: w    !< Coordinate.
   real(R8P), intent(in) :: e(:) !< Nodes.
   integer(I4P)          :: lo, hi, mid !< Bisection.

   if (w <= e(1)) then
      k = 0_I4P ; return
   endif
   if (w > e(size(e))) then
      k = size(e, kind=I4P) ; return
   endif
   lo = 1_I4P ; hi = size(e, kind=I4P)
   do while (hi - lo > 1_I4P)
      mid = (lo + hi) / 2_I4P
      if (w > e(mid)) then
         lo = mid
      else
         hi = mid
      endif
   enddo
   k = lo
   endfunction col_index

   pure integer(I4P) function edge_index(k, sides)
   !< Cell edge (1-12) along axis k at the sides (0 low, 1 high) of the two other axes.
   !$acc routine seq
   integer(I4P), intent(in) :: k        !< Edge axis.
   integer(I4P), intent(in) :: sides(3) !< Sides per axis (sides(k) ignored).

   edge_index = (k - 1_I4P) * 4_I4P + sides(mod(k, 3_I4P) + 1_I4P) + 2_I4P * sides(mod(k + 1_I4P, 3_I4P) + 1_I4P) + 1_I4P
   endfunction edge_index

   pure integer(I4P) function corner_of(e, side)
   !< Corner (1-8, sides x + 2 y + 4 z + 1) at the low (side 0) or high (1) end of edge e.
   !$acc routine seq
   integer(I4P), intent(in) :: e, side !< Edge, end.
   integer(I4P)             :: k, r, sides(3) !< Work.

   k = (e - 1_I4P) / 4_I4P + 1_I4P ; r = mod(e - 1_I4P, 4_I4P)
   sides(k) = side ; sides(mod(k, 3_I4P) + 1_I4P) = mod(r, 2_I4P) ; sides(mod(k + 1_I4P, 3_I4P) + 1_I4P) = r / 2_I4P
   corner_of = sides(1) + 2_I4P * sides(2) + 4_I4P * sides(3) + 1_I4P
   endfunction corner_of

   pure integer(I4P) function edge_of(fl)
   !< Cell edge of a vertex with on-plane flags fl (bit 2 (a - 1) + side): exactly two axes flagged,
   !< else 0.
   !$acc routine seq
   integer(I4P), intent(in) :: fl !< Flags.
   integer(I4P)             :: a, na, k, sides(3) !< Work.

   na = 0_I4P ; k = 0_I4P ; sides = 0_I4P
   do a = 1, 3
      if (btest(fl, 2 * (a - 1)) .or. btest(fl, 2 * (a - 1) + 1)) then
         na = na + 1_I4P
         if (btest(fl, 2 * (a - 1) + 1)) sides(a) = 1_I4P
      else
         k = a
      endif
   enddo
   edge_of = 0_I4P
   if (na == 2_I4P) edge_of = edge_index(k, sides)
   endfunction edge_of

   pure logical function lexless(a, b)
   !< Lexicographic order of two points.
   real(R8P), intent(in) :: a(3), b(3) !< Points.

   lexless = a(1) < b(1) .or. (a(1) == b(1) .and. (a(2) < b(2) .or. (a(2) == b(2) .and. a(3) < b(3))))
   endfunction lexless

   pure function cross3(a, b) result(c)
   !< Cross product.
   real(R8P), intent(in) :: a(3), b(3) !< Vectors.
   real(R8P)             :: c(3)       !< a x b.

   c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
   endfunction cross3

   pure subroutine cut_wall_polygon_3d(t, c0, c1, poly, np)
   !< The polygon of the wall term of facet t in the cell [c0, c1] (#109 WP2 step 05): the clip of the cut cells (`clip_cell`
   !< with the facet's `flat_axis`, the calls of `cell_totals_3d` and `wall_terms_clip`), so the polygon whose terms
   !< `cut_cells_3d(..., walls=)` returns, bit for bit; np < 3: no term. Host code, for `fossil_cut_loads`.
   real(R8P),    intent(in)  :: t(3, 3)      !< Facet vertices.
   real(R8P),    intent(in)  :: c0(3), c1(3) !< Cell corners.
   real(R8P),    intent(out) :: poly(3, 16)  !< Polygon.
   integer(I4P), intent(out) :: np           !< Its vertices.

   poly = 0._R8P ; poly(:, 1:3) = t ; np = 3_I4P
   call clip_cell(poly, np, c0, c1, flat_axis(t))
   endsubroutine cut_wall_polygon_3d

   pure integer(I4P) function flat_axis(t)
   !< The axis along which the facet t is nearly flat (issue #107): 3 if its z extent is not zero and max(|n_x|, |n_y|)
   !< <= FLAT_TAU |n_z| with |n_z| > 0 (n = (t2 - t1) x (t3 - t1), the facet's own vertices), else 2 by the same rule
   !< for y, else 0. Such a facet is clipped along that axis first (`clip_cell`): see there. Plain scalar arithmetic,
   !< the same bits on the host and the device (nofma).
   !$acc routine seq
   real(R8P), intent(in) :: t(3, 3)           !< Vertices.
   real(R8P)             :: e1(3), e2(3), n(3) !< Edges, normal.
   integer(I4P)          :: a, b, c            !< Axes.

   do a = 1, 3
      e1(a) = t(a, 2) - t(a, 1) ; e2(a) = t(a, 3) - t(a, 1)
   enddo
   n(1) = e1(2) * e2(3) - e1(3) * e2(2)
   n(2) = e1(3) * e2(1) - e1(1) * e2(3)
   n(3) = e1(1) * e2(2) - e1(2) * e2(1)
   flat_axis = 0_I4P
   do a = 3, 2, -1
      b = mod(a, 3_I4P) + 1_I4P ; c = mod(b, 3_I4P) + 1_I4P
      if (max(t(a, 1), t(a, 2), t(a, 3)) > min(t(a, 1), t(a, 2), t(a, 3)) .and. abs(n(a)) > 0._R8P .and. &
          abs(n(b)) <= FLAT_TAU * abs(n(a)) .and. abs(n(c)) <= FLAT_TAU * abs(n(a))) then
         flat_axis = a
         return
      endif
   enddo
   endfunction flat_axis

   pure subroutine clip_cell(p, n, c0, c1, first)
   !< Clip the polygon p(:, 1:n) to the cell [c0, c1] (`clip_poly`: the low-side rule, canonical crossings): the planes
   !< of axis `first` (`flat_axis` of the facet; 0: none) first, then the others in x, y, z order.
   !<
   !< Why (issue #107): a crossing made by one clip interpolates the other coordinates, and for a facet within a few ulps
   !< of a grid plane of axis a its a coordinate rounds onto the plane; a later clip along a then puts that part in the
   !< cell below, while the plane section (`facet_segment_dev`: the facet's own vertices) puts it above, and the region
   !< is counted in both cells (up to 1/3 of a cell). Clipped first along a, the facet is split on its own vertices, as
   !< the section splits it; the later clips cross it nearly perpendicularly (slope >= 1/FLAT_TAU), with O(ulp) errors.
   !< A facet that crosses no plane of axis a in the cell gives the same polygon in either order, bit for bit.
   !$acc routine seq
   real(R8P),    intent(inout) :: p(3, 16)       !< Polygon.
   integer(I4P), intent(inout) :: n              !< Vertices.
   real(R8P),    intent(in)    :: c0(3), c1(3)   !< Cell corners.
   integer(I4P), intent(in)    :: first          !< Axis clipped first (0: x, y, z).
   integer(I4P)                :: a              !< Axis.

   if (first > 0_I4P) then
      call clip_poly(p, n, first, c0(first), .true.) ; call clip_poly(p, n, first, c1(first), .false.)
   endif
   do a = 1, 3
      if (a == first) cycle
      call clip_poly(p, n, a, c0(a), .true.) ; call clip_poly(p, n, a, c1(a), .false.)
   enddo
   endsubroutine clip_cell

   pure subroutine clip_cell_flags(p, fl, n, c0, c1, first)
   !< `clip_cell` carrying the on-plane flags of `clip_flags`: each plane keeps its bit (2 (a - 1) low, 2 (a - 1) + 1
   !< high) whatever the order.
   !$acc routine seq
   real(R8P),    intent(inout) :: p(3, 16)       !< Polygon.
   integer(I4P), intent(inout) :: fl(16)         !< Vertex flags.
   integer(I4P), intent(inout) :: n              !< Vertices.
   real(R8P),    intent(in)    :: c0(3), c1(3)   !< Cell corners.
   integer(I4P), intent(in)    :: first          !< Axis clipped first (0: x, y, z).
   integer(I4P)                :: a              !< Axis.

   if (first > 0_I4P) then
      call clip_flags(p, fl, n, first, c0(first), .true., 2_I4P * (first - 1_I4P))
      call clip_flags(p, fl, n, first, c1(first), .false., 2_I4P * (first - 1_I4P) + 1_I4P)
   endif
   do a = 1, 3
      if (a == first) cycle
      call clip_flags(p, fl, n, a, c0(a), .true., 2_I4P * (a - 1_I4P))
      call clip_flags(p, fl, n, a, c1(a), .false., 2_I4P * (a - 1_I4P) + 1_I4P)
   enddo
   endsubroutine clip_cell_flags

   pure subroutine clip_flags(p, fl, n, ax, level, keep_above, bit)
   !< `clip_poly` (same kept points and crossings) carrying on-plane flags: a crossing gets the bit of
   !< the plane plus the flags its two end points share; kept points keep theirs.
   !$acc routine seq
   real(R8P),    intent(inout) :: p(3, 16)   !< Polygon.
   integer(I4P), intent(inout) :: fl(16)     !< Vertex flags.
   integer(I4P), intent(inout) :: n          !< Vertices.
   integer(I4P), intent(in)    :: ax         !< Axis.
   real(R8P),    intent(in)    :: level      !< Plane.
   logical,      intent(in)    :: keep_above !< Side kept.
   integer(I4P), intent(in)    :: bit        !< Flag bit of the plane.
   real(R8P)                   :: o(3, 16)   !< Output.
   integer(I4P)                :: of(16)     !< Output flags.
   integer(I4P)                :: k, kk, no  !< Work.
   logical                     :: ik, ikk    !< Inside flags.
   real(R8P)                   :: lo(3), hi(3) !< Ordered end points.

   if (n == 0) return
   no = 0
   do k = 1, n
      kk = mod(k, n) + 1
      if (keep_above) then ! kept side
         ik = p(ax, k) > level ; ikk = p(ax, kk) > level
      else
         ik = p(ax, k) <= level ; ikk = p(ax, kk) <= level
      endif
      if (ik) then
         no = no + 1 ; o(:, no) = p(:, k) ; of(no) = fl(k)
      endif
      if (ik .neqv. ikk) then
         if (p(1, k) < p(1, kk) .or. (p(1, k) == p(1, kk) .and. (p(2, k) < p(2, kk) .or. &
             (p(2, k) == p(2, kk) .and. p(3, k) <= p(3, kk))))) then
            lo = p(:, k) ; hi = p(:, kk)
         else
            lo = p(:, kk) ; hi = p(:, k)
         endif
         no = no + 1
         o(:, no) = lo + (level - lo(ax)) / (hi(ax) - lo(ax)) * (hi - lo)
         o(ax, no) = level
         of(no) = ibset(iand(fl(k), fl(kk)), bit)
      endif
   enddo
   n = no ; p(:, 1:n) = o(:, 1:n) ; fl(1:n) = of(1:n)
   endsubroutine clip_flags

   pure subroutine tri_terms(p1, p2, p3, a)
   !< Divergence-theorem terms of the triangle p1 p2 p3 (local coordinates, outward orientation):
   !< a(1) += 1/3 p1 . A (volume), a(2:4) += 1/2 A_k int x_k^2 dA / area (moments), a(5) += area,
   !< a(6:8) += area * centroid, a(9:11) += A (vector area).
   !$acc routine seq
   real(R8P), intent(in)    :: p1(3), p2(3), p3(3) !< Vertices.
   real(R8P), intent(inout) :: a(11)               !< Accumulators.
   real(R8P)                :: va(3), ar, q(3)     !< Vector area, area, quadratic sums.

   va = 0.5_R8P * [(p2(2) - p1(2)) * (p3(3) - p1(3)) - (p2(3) - p1(3)) * (p3(2) - p1(2)), &
                   (p2(3) - p1(3)) * (p3(1) - p1(1)) - (p2(1) - p1(1)) * (p3(3) - p1(3)), &
                   (p2(1) - p1(1)) * (p3(2) - p1(2)) - (p2(2) - p1(2)) * (p3(1) - p1(1))]
   ar = norm2_3(va) ! gfortran's norm2, bit for bit (issue #100)
   q = (p1 * p1 + p2 * p2 + p3 * p3 + p1 * p2 + p2 * p3 + p3 * p1) / 6._R8P ! int x_k^2 dA / area
   a(1) = a(1) + dot_product(p1, va) / 3._R8P
   a(2:4) = a(2:4) + 0.5_R8P * va * q
   a(5) = a(5) + ar
   a(6:8) = a(6:8) + ar * (p1 + p2 + p3) / 3._R8P
   a(9:11) = a(9:11) + va
   endsubroutine tri_terms

   pure subroutine clip_poly(p, n, ax, level, keep_above)
   !< Clip the polygon p(:, 1:n) by the plane x(ax) = level: keep x > level (keep_above) or x <= level.
   !< Crossing points are canonical (from the edge end points in lexicographic order, the axis
   !< coordinate set to level), so neighbouring cells get the same points.
   !$acc routine seq
   real(R8P),    intent(inout) :: p(3, 16)   !< Polygon.
   integer(I4P), intent(inout) :: n          !< Vertices.
   integer(I4P), intent(in)    :: ax         !< Axis.
   real(R8P),    intent(in)    :: level      !< Plane.
   logical,      intent(in)    :: keep_above !< Side kept.
   real(R8P)                   :: o(3, 16)   !< Output.
   integer(I4P)                :: k, kk, no  !< Work.
   logical                     :: ik, ikk    !< Inside flags.
   real(R8P)                   :: lo(3), hi(3) !< Ordered end points.

   if (n == 0) return
   no = 0
   do k = 1, n
      kk = mod(k, n) + 1
      if (keep_above) then ! kept side
         ik = p(ax, k) > level ; ikk = p(ax, kk) > level
      else
         ik = p(ax, k) <= level ; ikk = p(ax, kk) <= level
      endif
      if (ik) then
         no = no + 1 ; o(:, no) = p(:, k)
      endif
      if (ik .neqv. ikk) then ! canonical crossing of the segment with the plane
         if (p(1, k) < p(1, kk) .or. (p(1, k) == p(1, kk) .and. (p(2, k) < p(2, kk) .or. &
             (p(2, k) == p(2, kk) .and. p(3, k) <= p(3, kk))))) then
            lo = p(:, k) ; hi = p(:, kk)
         else
            lo = p(:, kk) ; hi = p(:, k)
         endif
         no = no + 1
         o(:, no) = lo + (level - lo(ax)) / (hi(ax) - lo(ax)) * (hi - lo)
         o(ax, no) = level
      endif
   enddo
   n = no ; p(:, 1:n) = o(:, 1:n)
   endsubroutine clip_poly

   pure integer(I4P) function col_of(w, e)
   !< Cell column of w: 0 if w <= e(1), k if e(k) < w <= e(k+1), n+1 beyond.
   real(R8P), intent(in) :: w    !< Coordinate.
   real(R8P), intent(in) :: e(:) !< Edges.
   integer(I4P)          :: lo, hi, mid !< Bisection.

   if (w <= e(1)) then
      col_of = 0 ; return
   endif
   if (w > e(size(e))) then
      col_of = size(e, kind=I4P) ; return
   endif
   lo = 1 ; hi = size(e, kind=I4P)
   do while (hi - lo > 1)
      mid = (lo + hi) / 2
      if (w > e(mid)) then
         lo = mid
      else
         hi = mid
      endif
   enddo
   col_of = lo
   endfunction col_of

   subroutine sections_host(surface, x, y, z, cut, wlinks, mo, qd, nm2, px, py, pz)
   !< The plane sections of `cut_cells_3d` on the host: every grid plane sliced (`slice_surface` with `on_plane_low`,
   !< through one plane sweep index per axis, `slice_surface_plane`: the same curves bit for bit, issue #100 step 3c)
   !< and cut by `curve%cut_cells`, its cells copied into the face arrays of `cut` (allocated by the caller); with
   !< links or quadrature the sections are kept in px, py, pz (allocated by the caller).
   type(surface_stl_object),          intent(in)    :: surface    !< Surface.
   real(R8P),                         intent(in)    :: x(:), y(:), z(:) !< Cell edges.
   type(cut_cells_3d_t),              intent(inout) :: cut        !< Cut cells (face arrays allocated).
   logical,                           intent(in)    :: wlinks     !< Links asked: fluid edge intervals, sections kept.
   integer(I4P),                      intent(in)    :: mo, nm2    !< Moment order, 2-D moments per face.
   logical,                           intent(in)    :: qd         !< Quadrature asked: boundaries, sections kept.
   type(cut_cells_2d_t), allocatable, intent(inout) :: px(:), py(:), pz(:) !< Plane sections kept.
   type(curve_object)   :: sec    !< Section.
   type(cut_cells_2d_t) :: c2     !< Its cut cells.
   type(slice_planes_t) :: sw     !< Plane sweep index of the axis.
   integer(I4P)         :: nx, ny, nz, i, j, k, st !< Work.

   nx = cut%nx ; ny = cut%ny ; nz = cut%nz
   ! planes x = x_i: (u, v) = (y, z)
   call slice_planes_prepare(surface=surface, normal_axis=1_I4P, levels=x, planes=sw, on_plane_low=.true.)
   do i = 1, nx + 1
      call slice_surface_plane(surface=surface, planes=sw, b=i, curve=sec)
      call sec%cut_cells(x=y, y=z, cut=c2, status=st, intervals=wlinks, moments_order=mo, boundaries=qd)
      if (wlinks .or. qd) px(i) = c2
      do k = 1, nz
         do j = 1, ny
            cut%face_x(i, j, k) = c2%alpha(j, k) ; cut%face_x_pieces(i, j, k) = c2%pieces(j, k)
            cut%face_x_closed(i, j, k) = c2%closed(j, k)
            cut%face_x_centroid(:, i, j, k) = [x(i), c2%centroid(1, j, k), c2%centroid(2, j, k)]
            if (nm2 > 0_I4P) cut%face_x_moments(:, i, j, k) = section_moments(c2, j, k, nm2)
         enddo
      enddo
   enddo
   ! planes y = y_j: (u, v) = (z, x)
   call slice_planes_prepare(surface=surface, normal_axis=2_I4P, levels=y, planes=sw, on_plane_low=.true.)
   do j = 1, ny + 1
      call slice_surface_plane(surface=surface, planes=sw, b=j, curve=sec)
      call sec%cut_cells(x=z, y=x, cut=c2, status=st, intervals=wlinks, moments_order=mo, boundaries=qd)
      if (wlinks .or. qd) py(j) = c2
      do k = 1, nz
         do i = 1, nx
            cut%face_y(i, j, k) = c2%alpha(k, i) ; cut%face_y_pieces(i, j, k) = c2%pieces(k, i)
            cut%face_y_closed(i, j, k) = c2%closed(k, i)
            cut%face_y_centroid(:, i, j, k) = [c2%centroid(2, k, i), y(j), c2%centroid(1, k, i)]
            if (nm2 > 0_I4P) cut%face_y_moments(:, i, j, k) = section_moments(c2, k, i, nm2)
         enddo
      enddo
   enddo
   ! planes z = z_k: (u, v) = (x, y)
   call slice_planes_prepare(surface=surface, normal_axis=3_I4P, levels=z, planes=sw, on_plane_low=.true.)
   do k = 1, nz + 1
      call slice_surface_plane(surface=surface, planes=sw, b=k, curve=sec)
      call sec%cut_cells(x=x, y=y, cut=c2, status=st, intervals=wlinks, moments_order=mo, boundaries=qd)
      if (wlinks .or. qd) pz(k) = c2
      do j = 1, ny
         do i = 1, nx
            cut%face_z(i, j, k) = c2%alpha(i, j) ; cut%face_z_pieces(i, j, k) = c2%pieces(i, j)
            cut%face_z_closed(i, j, k) = c2%closed(i, j)
            cut%face_z_centroid(:, i, j, k) = [c2%centroid(1, i, j), c2%centroid(2, i, j), z(k)]
            if (nm2 > 0_I4P) cut%face_z_moments(:, i, j, k) = section_moments(c2, i, j, nm2)
         enddo
      enddo
   enddo
   endsubroutine sections_host

   subroutine cut_cells_3d_sections(surface, x, y, z, cut, device, status, pose)
   !< The faces of `cut_cells_3d` only (issue #100 step 3b, for the benches): nx, ny, nz and the face fractions,
   !< centroids, pieces and closed flags of every grid face, moments order 0, by the host sections (`sections_host`,
   !< the path of `cut_cells_3d`) or with `device = .true.` by the batched device sections (`sections_device`): the
   !< same bits. `status = STATUS_INVALID_INPUT` on bad edges.
   !<
   !< `pose` (issue #100 step 4, the Gauss nodes of the swept geometry): the faces of the surface moved by `pose`, bit
   !< for bit those of a moved copy (`s = surface ; call s%move(pose)`), without the copy. On the device path every
   !< plane is sliced at the pose (`slice_surface_plane(pose=)`, the operation `slice_surface(pose=)` does, which `move`
   !< matches vertex for vertex), through a sweep index built on the posed facet spans (`posed_spans`: the very
   !< coordinates the slice compares, so the lists are supersets in increasing order); the host path cuts a moved copy.
   type(surface_stl_object), intent(in)            :: surface    !< Surface.
   real(R8P),                intent(in)            :: x(:), y(:), z(:) !< Cell edges (strictly increasing).
   type(cut_cells_3d_t),     intent(inout)         :: cut        !< Faces (the other outputs unallocated; released
                                                                 !< from the device and reset first).
   logical,                  intent(in),  optional :: device     !< The sections on the device (default .false.).
   integer(I4P),             intent(out), optional :: status     !< STATUS_OK or STATUS_INVALID_INPUT.
   type(rigid_pose_t),       intent(in),  optional :: pose       !< Pose the surface is cut at (default: as is).
   type(cut_cells_2d_t), allocatable :: px(:), py(:), pz(:) !< Not kept.
   type(surface_stl_object)          :: sm                    !< Moved copy (host path with a pose).
   integer(I4P)                      :: nx, ny, nz            !< Cells.
   logical                           :: dev                   !< On the device.

   call cut_cells_3d_reset(cut)
   if (present(status)) status = STATUS_OK
   nx = size(x, kind=I4P) - 1_I4P ; ny = size(y, kind=I4P) - 1_I4P ; nz = size(z, kind=I4P) - 1_I4P
   if (nx < 1 .or. ny < 1 .or. nz < 1) then
      if (present(status)) status = STATUS_INVALID_INPUT
      return
   endif
   if (any(x(2:) <= x(:nx)) .or. any(y(2:) <= y(:ny)) .or. any(z(2:) <= z(:nz))) then
      if (present(status)) status = STATUS_INVALID_INPUT
      return
   endif
   dev = .false. ; if (present(device)) dev = device
   cut%nx = nx ; cut%ny = ny ; cut%nz = nz
   if (dev) then
      call sections_device(surface, x, y, z, cut, pose)
   else
      allocate(cut%face_x(nx + 1, ny, nz), cut%face_y(nx, ny + 1, nz), cut%face_z(nx, ny, nz + 1))
      allocate(cut%face_x_centroid(3, nx + 1, ny, nz), cut%face_y_centroid(3, nx, ny + 1, nz), &
               cut%face_z_centroid(3, nx, ny, nz + 1))
      allocate(cut%face_x_pieces(nx + 1, ny, nz), cut%face_y_pieces(nx, ny + 1, nz), cut%face_z_pieces(nx, ny, nz + 1))
      allocate(cut%face_x_closed(nx + 1, ny, nz), cut%face_y_closed(nx, ny + 1, nz), cut%face_z_closed(nx, ny, nz + 1))
      if (present(pose)) then
         sm = surface ; call sm%move(pose)
         call sections_host(sm, x, y, z, cut, .false., 0_I4P, .false., 0_I4P, px, py, pz)
      else
         call sections_host(surface, x, y, z, cut, .false., 0_I4P, .false., 0_I4P, px, py, pz)
      endif
   endif
   endsubroutine cut_cells_3d_sections

   subroutine sections_device(surface, x, y, z, cut, pose)
   !< The plane sections of `cut_cells_3d` on the device (issue #100 step 3b), moments order 0, no intervals, no
   !< boundaries: per axis, the N + 1 planes are sliced on the host (`slice_surface` with `on_plane_low`, as
   !< `sections_host`) and cut as the blocks of one batched launch set (`cut_cells_device_many`, resident, cell arrays
   !< only); a device kernel (`scatter_sections`) writes their cells into the face arrays, which alone come back. The
   !< face arrays of `cut` are replaced (built in locals, moved in). Every value is a copy of the 2-D cut cell's, which
   !< equals `curve%cut_cells` bit for bit: the faces of `sections_host`. With `pose` the planes are sliced at the pose
   !< (see `cut_cells_3d_sections`).
   type(surface_stl_object), intent(in)    :: surface    !< Surface.
   real(R8P),                intent(in)    :: x(:), y(:), z(:) !< Cell edges.
   type(cut_cells_3d_t),     intent(inout) :: cut        !< Cut cells (nx, ny, nz set).
   type(rigid_pose_t),       intent(in), optional :: pose !< Pose the surface is sliced at.

   call sections_axis_device(surface, 1_I4P, x, y, z, cut%nx + 1_I4P, cut%ny, cut%nz, cut%face_x, cut%face_x_centroid, &
                             cut%face_x_pieces, cut%face_x_closed, .false., .true., pose)
   call sections_axis_device(surface, 2_I4P, y, z, x, cut%nx, cut%ny + 1_I4P, cut%nz, cut%face_y, cut%face_y_centroid, &
                             cut%face_y_pieces, cut%face_y_closed, .false., .true., pose)
   call sections_axis_device(surface, 3_I4P, z, x, y, cut%nx, cut%ny, cut%nz + 1_I4P, cut%face_z, cut%face_z_centroid, &
                             cut%face_z_pieces, cut%face_z_closed, .false., .true., pose)
   endsubroutine sections_device

   subroutine sections_axis_device(surface, axis, lv, ga, gb, n1, n2, n3, face, fcen, fpcs, fcls, keep, full, pose, sec)
   !< The faces of the planes x(axis) = lv(b) (in-plane grid ga, gb in the cyclic order of `slice_surface`) on the
   !< device: the sections as the blocks of `cut_cells_device_many` (resident), scattered by `scatter_sections` into
   !< the face arrays [n1, n2, n3] (the 3-D shape of the axis). With `keep` (issue #100 step 4) the face arrays stay
   !< mapped (unstructured data on the locals, then `move_alloc`: the host addresses the present table is keyed on) and
   !< their host copies are not written: the caller copies them out or deletes them; else they are copied back. Without
   !< `full` only the fractions and closed flags are made (`scatter_fractions`; fcen and fpcs come back unallocated).
   !< With `pose` the planes are sliced at the pose through the posed sweep (`posed_spans`, `slice_surface_plane`).
   !< With `sec` (issue #100 step 5, the link inputs) the sections are cut with their pieces and fluid edge intervals
   !< into sec, left resident for the caller (the face arrays from its cell arrays, which the pieces do not change: the
   !< same faces); else they are cut without pieces and released.
   type(surface_stl_object),  intent(in)  :: surface      !< Surface.
   integer(I4P),              intent(in)  :: axis         !< Plane normal axis.
   real(R8P),                 intent(in)  :: lv(:)        !< Plane levels.
   real(R8P),                 intent(in)  :: ga(:), gb(:) !< In-plane cell edges (u, v).
   integer(I4P),              intent(in)  :: n1, n2, n3   !< Face array shape.
   real(R8P),    allocatable, intent(out) :: face(:,:,:)  !< Fluid fractions.
   real(R8P),    allocatable, intent(out) :: fcen(:,:,:,:) !< Fluid centroids [3, n1, n2, n3] (with `full`).
   integer(I4P), allocatable, intent(out) :: fpcs(:,:,:)  !< Fluid pieces (with `full`).
   logical,      allocatable, intent(out) :: fcls(:,:,:)  !< Closed flags.
   logical,                   intent(in)  :: keep         !< Leave the face arrays mapped (host copies not written).
   logical,                   intent(in)  :: full         !< Also the centroids and pieces.
   type(rigid_pose_t), optional, intent(in) :: pose       !< Pose the surface is sliced at.
   type(cut_cells_2d_blocks_t), optional, intent(inout) :: sec !< Sections kept, with pieces and intervals (resident).
   type(curve_object),   allocatable :: secs(:)           !< Sections.
   type(slice_planes_t)              :: idx               !< Posed sweep index.
   real(R8P),    allocatable :: sp(:,:)                   !< Posed facet spans.
   type(cut_cells_2d_blocks_t)       :: cb                !< Their cut cells.
   real(R8P),    allocatable :: fa(:,:,:), fc(:,:,:,:)    !< Face arrays (built here).
   integer(I4P), allocatable :: fp(:,:,:)                 !< Face pieces (built here).
   logical,      allocatable :: fl(:,:,:)                 !< Face closed flags (built here).
   integer(I4P)              :: nb, st, b                 !< Work.

   nb = size(lv, kind=I4P)
   if (present(pose)) then ! issue #100 step 4: the sections of the moved surface, without moving it
      call posed_spans(surface, axis, pose, sp)
      call slice_planes_prepare(surface, axis, lv, idx, on_plane_low=.true., spans=sp)
      allocate(secs(nb))
      do b = 1_I4P, nb
         call slice_surface_plane(surface, idx, b, secs(b), pose=pose)
      enddo
   else
      call slice_surface_planes(surface=surface, normal_axis=axis, levels=lv, curves=secs, on_plane_low=.true.) ! one sweep
   endif
   if (present(sec)) then
      call cut_cells_device_many(secs, ga, gb, sec, st, intervals=.true., pieces=.true., resident=.true.)
      deallocate(secs)
      call faces_of_blocks(sec, axis, lv, nb, n1, n2, n3, keep, full, fa, fc, fp, fl)
   else
      call cut_cells_device_many(secs, ga, gb, cb, st, intervals=.false., pieces=.false., resident=.true.)
      deallocate(secs)
      call faces_of_blocks(cb, axis, lv, nb, n1, n2, n3, keep, full, fa, fc, fp, fl)
      call cb%exit_device
   endif
   call move_alloc(fa, face) ; call move_alloc(fl, fcls)
   if (full) then
      call move_alloc(fc, fcen) ; call move_alloc(fp, fpcs)
   endif
   endsubroutine sections_axis_device

   subroutine faces_of_blocks(cb, axis, lv, nb, n1, n2, n3, keep, full, fa, fc, fp, fl)
   !< The face arrays of the axis from the resident sections cb (the cell arrays of `cut_cells_device_many`; see
   !< `sections_axis_device`): built here, mapped (unstructured data); copied back unless `keep`. Without `full` only
   !< the fractions and closed flags (fc, fp unallocated).
   type(cut_cells_2d_blocks_t), intent(in)  :: cb         !< Sections (resident).
   integer(I4P),                intent(in)  :: axis, nb   !< Plane normal axis, planes.
   real(R8P),                   intent(in)  :: lv(:)      !< Plane levels.
   integer(I4P),                intent(in)  :: n1, n2, n3 !< Face array shape.
   logical,                     intent(in)  :: keep, full !< Leave the arrays mapped, also the centroids and pieces.
   real(R8P),    allocatable,   intent(out) :: fa(:,:,:), fc(:,:,:,:) !< Fractions, centroids.
   integer(I4P), allocatable,   intent(out) :: fp(:,:,:)  !< Pieces.
   logical,      allocatable,   intent(out) :: fl(:,:,:)  !< Closed flags.
   real(R8P),    allocatable :: ta(:,:,:), tc(:,:,:,:)    !< Built here, moved out (#101 item 8).
   integer(I4P), allocatable :: tp(:,:,:)                 !< Built here.
   logical,      allocatable :: tl(:,:,:)                 !< Built here.

   allocate(ta(n1, n2, n3), tl(n1, n2, n3))
   !$acc enter data create(ta, tl)
   if (full) then
      allocate(tc(3, n1, n2, n3), tp(n1, n2, n3))
      !$acc enter data create(tc, tp)
      !$acc data copyin(lv)
      call scatter_sections(axis, cb%nx, cb%ny, nb, lv, cb%alpha, cb%centroid, cb%pieces, cb%closed, n1, n2, n3, ta, tc, &
                            tp, tl)
      !$acc end data
      if (.not. keep) then
         !$acc exit data copyout(tc, tp)
      endif
   else
      call scatter_fractions(axis, cb%nx, cb%ny, nb, cb%alpha, cb%closed, n1, n2, n3, ta, tl)
   endif
   if (.not. keep) then
      !$acc exit data copyout(ta, tl)
   endif
   call move_alloc(ta, fa) ; call move_alloc(tl, fl)
   if (full) then
      call move_alloc(tc, fc) ; call move_alloc(tp, fp)
   endif
   endsubroutine faces_of_blocks

   subroutine posed_spans(surface, axis, pose, sp)
   !< The span along `axis` of every facet of `surface` at `pose` [2, nf] (issue #100 step 4): min and max of the vertex
   !< coordinates placed by `to_world(pose, vertex)`, the very values `slice_surface(pose=)` compares (a NaN, or a
   !< non-finite bound: -huge, huge, listed everywhere).
   type(surface_stl_object), intent(in)  :: surface !< Surface.
   integer(I4P),             intent(in)  :: axis    !< Axis.
   type(rigid_pose_t),       intent(in)  :: pose    !< Pose.
   real(R8P), allocatable,   intent(out) :: sp(:,:) !< Spans.
   type(facet_object), pointer :: f                 !< Facet.
   real(R8P)                   :: c(3), xw(3)       !< Posed coordinates, vertex.
   integer(I4P)                :: i, m              !< Counters.

   allocate(sp(2, surface%get_facets_number()))
   do i = 1_I4P, surface%get_facets_number()
      f => surface%facet_at(i)
      do m = 1_I4P, 3_I4P
         xw = to_world(pose, [f%vertex(m)%x, f%vertex(m)%y, f%vertex(m)%z]) ; c(m) = xw(axis)
      enddo
      sp(1, i) = minval(c) ; sp(2, i) = maxval(c)
      if (any(c /= c) .or. .not. (abs(sp(1, i)) <= huge(1._R8P) .and. abs(sp(2, i)) <= huge(1._R8P))) then
         sp(1, i) = -huge(1._R8P) ; sp(2, i) = huge(1._R8P)
      endif
   enddo
   endsubroutine posed_spans

   subroutine scatter_sections(axis, nu, nv, nb, lv, alpha, cen, pcs, cls, n1, n2, n3, fa, fc, fp, fl)
   !< Device kernel (issue #100 step 3b): cell (iu, iv) of the section of plane b into the face arrays of the axis, the
   !< copy of `sections_host` (x planes: face (b, iu, iv), centroid (lv, c1, c2); y planes: (iv, b, iu), (c2, lv, c1);
   !< z planes: (iu, iv, b), (c1, c2, lv)). Every array must be present on the device.
   integer(I4P), intent(in)  :: axis, nu, nv, nb       !< Axis, section cells, planes.
   real(R8P),    intent(in)  :: lv(nb)                 !< Plane levels.
   real(R8P),    intent(in)  :: alpha(nu, nv, nb)      !< Section fluid fractions.
   real(R8P),    intent(in)  :: cen(2, nu, nv, nb)     !< Section fluid centroids.
   integer(I4P), intent(in)  :: pcs(nu, nv, nb)        !< Section pieces.
   logical,      intent(in)  :: cls(nu, nv, nb)        !< Section closed flags.
   integer(I4P), intent(in)  :: n1, n2, n3             !< Face array shape.
   real(R8P),    intent(out) :: fa(n1, n2, n3)         !< Face fractions.
   real(R8P),    intent(out) :: fc(3, n1, n2, n3)      !< Face centroids.
   integer(I4P), intent(out) :: fp(n1, n2, n3)         !< Face pieces.
   logical,      intent(out) :: fl(n1, n2, n3)         !< Face closed flags.
   integer(I4P)              :: b, iu, iv              !< Counters.

   select case (axis)
   case (1)
      !$acc parallel loop gang vector collapse(3) default(present) present(lv, alpha, cen, pcs, cls, fa, fc, fp, fl)
      do iv = 1_I4P, nv
         do iu = 1_I4P, nu
            do b = 1_I4P, nb
               fa(b, iu, iv) = alpha(iu, iv, b) ; fp(b, iu, iv) = pcs(iu, iv, b) ; fl(b, iu, iv) = cls(iu, iv, b)
               fc(1, b, iu, iv) = lv(b) ; fc(2, b, iu, iv) = cen(1, iu, iv, b) ; fc(3, b, iu, iv) = cen(2, iu, iv, b)
            enddo
         enddo
      enddo
   case (2)
      !$acc parallel loop gang vector collapse(3) default(present) present(lv, alpha, cen, pcs, cls, fa, fc, fp, fl)
      do iu = 1_I4P, nu
         do b = 1_I4P, nb
            do iv = 1_I4P, nv
               fa(iv, b, iu) = alpha(iu, iv, b) ; fp(iv, b, iu) = pcs(iu, iv, b) ; fl(iv, b, iu) = cls(iu, iv, b)
               fc(1, iv, b, iu) = cen(2, iu, iv, b) ; fc(2, iv, b, iu) = lv(b) ; fc(3, iv, b, iu) = cen(1, iu, iv, b)
            enddo
         enddo
      enddo
   case default
      !$acc parallel loop gang vector collapse(3) default(present) present(lv, alpha, cen, pcs, cls, fa, fc, fp, fl)
      do b = 1_I4P, nb
         do iv = 1_I4P, nv
            do iu = 1_I4P, nu
               fa(iu, iv, b) = alpha(iu, iv, b) ; fp(iu, iv, b) = pcs(iu, iv, b) ; fl(iu, iv, b) = cls(iu, iv, b)
               fc(1, iu, iv, b) = cen(1, iu, iv, b) ; fc(2, iu, iv, b) = cen(2, iu, iv, b) ; fc(3, iu, iv, b) = lv(b)
            enddo
         enddo
      enddo
   endselect
   endsubroutine scatter_sections

   subroutine scatter_fractions(axis, nu, nv, nb, alpha, cls, n1, n2, n3, fa, fl)
   !< Device kernel (issue #100 step 4): the fractions and closed flags of `scatter_sections` alone (the alpha-only mode of
   !< `cut_cells_3d_device`), the same copies. Every array must be present on the device.
   integer(I4P), intent(in)  :: axis, nu, nv, nb       !< Axis, section cells, planes.
   real(R8P),    intent(in)  :: alpha(nu, nv, nb)      !< Section fluid fractions.
   logical,      intent(in)  :: cls(nu, nv, nb)        !< Section closed flags.
   integer(I4P), intent(in)  :: n1, n2, n3             !< Face array shape.
   real(R8P),    intent(out) :: fa(n1, n2, n3)         !< Face fractions.
   logical,      intent(out) :: fl(n1, n2, n3)         !< Face closed flags.
   integer(I4P)              :: b, iu, iv              !< Counters.

   select case (axis)
   case (1)
      !$acc parallel loop gang vector collapse(3) default(present) present(alpha, cls, fa, fl)
      do iv = 1_I4P, nv
         do iu = 1_I4P, nu
            do b = 1_I4P, nb
               fa(b, iu, iv) = alpha(iu, iv, b) ; fl(b, iu, iv) = cls(iu, iv, b)
            enddo
         enddo
      enddo
   case (2)
      !$acc parallel loop gang vector collapse(3) default(present) present(alpha, cls, fa, fl)
      do iu = 1_I4P, nu
         do b = 1_I4P, nb
            do iv = 1_I4P, nv
               fa(iv, b, iu) = alpha(iu, iv, b) ; fl(iv, b, iu) = cls(iu, iv, b)
            enddo
         enddo
      enddo
   case default
      !$acc parallel loop gang vector collapse(3) default(present) present(alpha, cls, fa, fl)
      do b = 1_I4P, nb
         do iv = 1_I4P, nv
            do iu = 1_I4P, nu
               fa(iu, iv, b) = alpha(iu, iv, b) ; fl(iu, iv, b) = cls(iu, iv, b)
            enddo
         enddo
      enddo
   endselect
   endsubroutine scatter_fractions
endmodule fossil_cut_cells_3d
