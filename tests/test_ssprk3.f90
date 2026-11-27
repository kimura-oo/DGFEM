include '../common/ssprk3.f90'
program test_ssprk3
  use ssprk3, only: step_rk3
  implicit none
  double precision :: u(1,1), stage(1,1), rhs(1,1), times(3)
  double precision, parameter :: t = 0.5d0, dt = 0.25d0
  integer :: evaluations
  u = 1d0
  evaluations = 0
  call step_rk3(u, t, dt, stage, rhs, quadratic_rhs)
  if (evaluations /= 3) error stop 'Unexpected number of stages'
  if (any(times /= [t,t+dt,t+dt/2d0])) error stop 'Incorrect RK3 abscissae'
  if (abs(u(1,1) - (1d0 + ((t+dt)**3-t**3)/3d0)) > 1d-14) error stop 'Incorrect RK3 step'

contains
  subroutine quadratic_rhs(state, stage_time, result)
    double precision, intent(in) :: state(:,:), stage_time
    double precision, intent(out) :: result(:,:)
    evaluations = evaluations + 1
    times(evaluations) = stage_time
    result = stage_time**2
  end subroutine
end program
