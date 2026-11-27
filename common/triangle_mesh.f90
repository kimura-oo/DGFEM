module triangle_mesh
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: read_triangles, find_neighbors, triangle_geometry

contains

  subroutine find_section(unit, name)
    integer, intent(in) :: unit
    character(*), intent(in) :: name
    integer :: status
    character(1024) :: line
    do
      read(unit, '(a)', iostat=status) line
      if (status /= 0) then
        print *, 'Missing mesh section ', name
        error stop 1
      end if
      if (trim(line) == name) return
    end do
  end subroutine

  ! Read the Gmsh 2 ASCII triangles and boundary segments. Preserve every
  ! boundary tag so that only the equation-specific caller chooses its meaning.
  subroutine read_triangles(filename, xy, cell, boundary, tags)
    character(*), intent(in) :: filename
    double precision, allocatable, intent(out) :: xy(:,:)
    integer, allocatable, intent(out) :: cell(:,:), boundary(:,:), tags(:,:)
    integer :: unit, n, id, i, j, kind, ntags, ncell, nboundary, total, max_tags
    integer, allocatable :: node_labels(:), node_indices(:), record_tags(:)
    integer :: slot, vertices(3), nvertices
    character(4096) :: line

    open(newunit=unit, file=filename, status='old', action='read')
    call find_section(unit, '$Nodes')
    read(unit, *) n
    if (n < 3) error stop 'A triangle mesh needs at least three nodes'
    allocate(xy(2,n), node_labels(2*n+1), node_indices(2*n+1))
    node_labels = 0
    do i = 1, n
      read(unit, *) id, xy(:,i)
      if (id <= 0) error stop 'Invalid Gmsh node tag'
      if (.not. all(ieee_is_finite(xy(:,i)))) error stop 'Non-finite mesh coordinates'
      slot = node_slot(id, node_labels)
      if (node_labels(slot) /= 0) error stop 'Duplicate Gmsh node tag'
      node_labels(slot) = id
      node_indices(slot) = i
    end do
    call find_section(unit, '$Elements')
    read(unit, *) total
    ncell = 0
    nboundary = 0
    max_tags = 0
    do i = 1, total
      read(unit, '(a)') line
      read(line, *) id, kind, ntags
      if (ntags < 0) error stop 'Negative Gmsh tag count'
      if (kind == 1) nboundary = nboundary + 1
      if (kind == 2) ncell = ncell + 1
      if (kind == 1 .or. kind == 2) max_tags = max(max_tags, ntags)
    end do
    if (ncell == 0) error stop 'No linear triangles in mesh'
    allocate(cell(3,ncell), boundary(2,nboundary), tags(max_tags,nboundary), record_tags(max_tags))
    tags = 0
    rewind(unit)
    call find_section(unit, '$Elements')
    read(unit, *) total
    ncell = 0
    nboundary = 0
    do i = 1, total
      read(unit, '(a)') line
      read(line, *) id, kind, ntags
      if (kind /= 1 .and. kind /= 2) cycle
      nvertices = kind + 1
      read(line, *) id, kind, ntags, record_tags(:ntags), vertices(:nvertices)
      do j = 1, nvertices
        if (vertices(j) <= 0) error stop 'Invalid node in element'
        slot = node_slot(vertices(j), node_labels)
        if (node_labels(slot) == 0) error stop 'Undefined node in element'
        vertices(j) = node_indices(slot)
      end do
      if (kind == 2) then
        ncell = ncell + 1
        cell(:,ncell) = vertices
      else
        nboundary = nboundary + 1
        boundary(:,nboundary) = vertices(:2)
        tags(:ntags,nboundary) = record_tags(:ntags)
      end if
    end do
    close(unit)
  end subroutine

  integer function node_slot(label, labels) result(slot)
    integer, intent(in) :: label, labels(:)
    slot = mod(label,size(labels)) + 1
    do while (labels(slot) /= 0 .and. labels(slot) /= label)
      slot = mod(slot,size(labels)) + 1
    end do
  end function

  ! Local edges are (1,2), (2,3), (3,1). Store their first incident
  ! triangle in buckets keyed by the smaller endpoint.
  subroutine find_neighbors(nnode, cell, other_cell, other_face)
    integer, intent(in) :: nnode, cell(:,:)
    integer, intent(out) :: other_cell(:,:), other_face(:,:)
    integer, allocatable :: head(:), next(:), upper_node(:)
    integer :: m, face, a, b, lo, hi, entry, old_cell, old_face
    allocate(head(nnode), next(size(cell)), upper_node(size(cell)))
    head = 0
    other_cell = 0
    other_face = 0
    do m = 1, size(cell,2)
      do face = 1, 3
        a = cell(face,m)
        b = cell(mod(face,3)+1,m)
        if (a == b) error stop 'Repeated node in triangle'
        lo = min(a,b)
        hi = max(a,b)
        entry = head(lo)
        do while (entry /= 0)
          if (upper_node(entry) == hi) exit
          entry = next(entry)
        end do
        if (entry == 0) then
          entry = (m-1)*3 + face
          upper_node(entry) = hi
          next(entry) = head(lo)
          head(lo) = entry
        else
          old_cell = (entry-1)/3 + 1
          old_face = mod(entry-1,3) + 1
          if (other_cell(old_face,old_cell) /= 0) error stop 'More than two triangles share an edge'
          other_cell(face,m) = old_cell
          other_face(face,m) = old_face
          other_cell(old_face,old_cell) = m
          other_face(old_face,old_cell) = face
        end if
      end do
    end do
  end subroutine

  subroutine triangle_geometry(xy, cell, mapping, determinant, inverse, nx, ny, edge_scale)
    double precision, intent(in) :: xy(:,:)
    integer, intent(in) :: cell(:,:)
    double precision, intent(out) :: mapping(:,:,:), determinant(:), inverse(:,:,:), nx(:,:), ny(:,:), edge_scale(:,:)
    double precision :: vec(2), length
    integer :: m, face
    do m = 1, size(cell,2)
      mapping(:,1,m) = xy(:,cell(2,m)) - xy(:,cell(1,m))
      mapping(:,2,m) = xy(:,cell(3,m)) - xy(:,cell(1,m))
      determinant(m) = mapping(1,1,m)*mapping(2,2,m) - mapping(1,2,m)*mapping(2,1,m)
      if (determinant(m) <= 0d0) then
        print *, 'Degenerate or clockwise triangle ', m
        error stop 1
      end if
      inverse(1,1,m) =  mapping(2,2,m)/determinant(m)
      inverse(1,2,m) = -mapping(1,2,m)/determinant(m)
      inverse(2,1,m) = -mapping(2,1,m)/determinant(m)
      inverse(2,2,m) =  mapping(1,1,m)/determinant(m)
      do face = 1, 3
        vec = xy(:,cell(mod(face,3)+1,m)) - xy(:,cell(face,m))
        length = norm2(vec)
        nx(face,m) = vec(2)/length
        ny(face,m) = -vec(1)/length
        edge_scale(face,m) = length/2d0
      end do
    end do
  end subroutine
end module
