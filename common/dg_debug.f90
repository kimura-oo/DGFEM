module dg_debug
  implicit none
  private
  public :: write_mesh_debug, write_initial_debug, write_rhs_debug
contains

  subroutine write_mesh_debug(neighbors, mass)
    integer, intent(in) :: neighbors(:,:)
    double precision, intent(in) :: mass(:,:,:)
    integer :: unit, m, i
    open(newunit=unit, file='../debug/neighbor_info.dat', status='replace')
    do m = 1, size(neighbors,2)
      write(unit,'(4i8)') m, neighbors(:,m)
    end do
    close(unit)
    open(newunit=unit, file='../debug/massmatrix.dat', status='replace')
    do m = 1, size(mass,3)
      write(unit,'(a,i8)') 'Element: ', m
      do i = 1, size(mass,1)
        write(unit,'(100e15.7)') mass(i,:,m)
      end do
      write(unit,*)
    end do
    close(unit)
  end subroutine

  subroutine write_initial_debug(state)
    double precision, intent(in) :: state(:,:)
    integer :: unit, m
    open(newunit=unit, file='../debug/initial_condition.dat', status='replace')
    do m = 1, size(state,2)
      write(unit,'(i8,100e15.7)') m, state(:,m)
    end do
    close(unit)
  end subroutine

  subroutine write_rhs_debug(dof, volume, edge, rhs)
    integer, intent(in) :: dof(:)
    double precision, intent(in) :: volume(:,:), edge(:,:), rhs(:,:)
    integer :: unit, m, i
    open(newunit=unit, file='../debug/rhs.dat', status='replace')
    do m = 1, size(dof)
      do i = 1, dof(m)
        write(unit,*) m, volume(i,m), edge(i,m), rhs(i,m)
      end do
      write(unit,*)
    end do
    close(unit)
  end subroutine
end module
