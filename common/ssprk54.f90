module ssprk54
  implicit none
  private
  public :: rk54_workspace, step_rk54

  type rk54_workspace
    double precision, allocatable :: stage(:,:,:), rhs(:,:), saved_rhs(:,:)
  end type

contains
  ! Five-stage fourth-order SSP method for the autonomous 1D Burgers operators.
  subroutine step_rk54(u, dt, work, spatial_rhs)
    double precision, intent(inout) :: u(:,:)
    double precision, intent(in) :: dt
    type(rk54_workspace), intent(inout) :: work
    interface
      subroutine spatial_rhs(state, result)
        double precision, intent(in) :: state(:,:)
        double precision, intent(out) :: result(:,:)
      end subroutine
    end interface
    integer :: n, m
    n = size(u,1)
    m = size(u,2)
    if (allocated(work%rhs)) then
      if (any(shape(work%rhs) /= shape(u))) deallocate(work%stage, work%rhs, work%saved_rhs)
    end if
    if (.not. allocated(work%rhs)) allocate(work%stage(n,m,4), work%rhs(n,m), work%saved_rhs(n,m))
    associate(s1 => work%stage(:,:,1), s2 => work%stage(:,:,2), s3 => work%stage(:,:,3), s4 => work%stage(:,:,4), &
              rhs => work%rhs, saved => work%saved_rhs)
      call spatial_rhs(u, rhs)
      s1 = u + 0.39175222700392d0 * dt * rhs
      call spatial_rhs(s1, rhs)
      s2 = 0.44437049406734d0 * u + 0.55562950593266d0 * s1 + 0.36841059262959d0 * dt * rhs
      call spatial_rhs(s2, rhs)
      s3 = 0.62010185138540d0 * u + 0.37989814861460d0 * s2 + 0.25189177424738d0 * dt * rhs
      call spatial_rhs(s3, saved)
      s4 = 0.17807995410773d0 * u + 0.82192004589227d0 * s3 + 0.54497475021237d0 * dt * saved
      call spatial_rhs(s4, rhs)
      u = 0.00683325884039d0 * u + 0.51723167208978d0 * s2 + 0.12759831133288d0 * s3 + 0.34833675773694d0 * s4 &
          + dt * (0.08460416338212d0 * saved + 0.22600748319395d0 * rhs)
    end associate
  end subroutine
end module
