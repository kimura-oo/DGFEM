module ssprk3
  implicit none
  private
  public :: step_rk3
contains
  ! Shu-Osher SSP-RK3 with nonautonomous stage times (0, 1, 1/2).
  subroutine step_rk3(u, t, dt, stage, rhs, spatial_rhs)
    double precision, intent(inout) :: u(:,:)
    double precision, intent(in) :: t, dt
    double precision, intent(out) :: stage(:,:), rhs(:,:)
    interface
      subroutine spatial_rhs(state, stage_time, result)
        double precision, intent(in) :: state(:,:), stage_time
        double precision, intent(out) :: result(:,:)
      end subroutine
    end interface
    call spatial_rhs(u, t, rhs)
    stage = u + dt*rhs
    call spatial_rhs(stage, t+dt, rhs)
    stage = 0.75d0*u + 0.25d0*stage + 0.25d0*dt*rhs
    call spatial_rhs(stage, t+0.5d0*dt, rhs)
    u = u/3d0 + (2d0/3d0)*stage + (2d0/3d0)*dt*rhs
  end subroutine
end module
