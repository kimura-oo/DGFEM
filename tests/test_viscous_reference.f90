include '../test_1d/1D_viscous_burgers_DG/pgm/sine_reference.inc'
program test_viscous_reference
  use viscous_sine_reference
  implicit none
  type(sine_reference) :: ref
  integer :: i
  double precision :: x

  call prepare_reference(ref,0d0,1d0,1d0/500d0,0d0)
  do i = 0, 100
    x = i/100d0
    if (abs(reference_value(ref,x) - sin(acos(-1d0)*x)) > 2d-15) error stop 'Incorrect initial reference'
  end do
  ! Independent Fourier-Bessel sum evaluated at 125 decimal digits.
  call check(500, 0.5d0, 0.00004d0, 0.99999920253630740690d0)
  call check(500, 0.9d0, 0.00004d0, 0.30905368611538074716d0)
  call check(500, 0.5d0, 0.05d0,    0.98705281813480229786d0)
  call check(500, 0.9d0, 0.3d0,     0.91448476658769920712d0)
  call check(500, 0.95d0, 1d0,      0.70085699705164031095d0)
  call check(20,  0.5d0, 0.05d0,    0.96496009157597799780d0)

  call check(20,  0.5d0, 4.9999999d0, 0.043837258676111823680d0)
  call check(20,  0.5d0, 5d0,         0.043837256512397439845d0)
  call check(500, 0.5d0, 125d0,       0.002118160580011858592d0)

contains
  subroutine check(reynolds, x, time, expected)
    integer, intent(in) :: reynolds
    double precision, intent(in) :: x, time, expected
    double precision :: result
    call prepare_reference(ref,0d0,1d0,1d0/reynolds,time)
    result = reference_value(ref,x)
    if (.not. (abs(result-expected) <= 5d-13)) then
      print *, reynolds, x, time, result, expected
      error stop 'Incorrect reference'
    end if
    if (reference_value(ref,0d0) /= 0d0 .or. reference_value(ref,1d0) /= 0d0) error stop 'Incorrect boundary'
    call prepare_reference(ref,2d0,5d0,3d0/reynolds,3d0*time)
    if (abs(reference_value(ref,2d0+3d0*x)-expected) > 5d-13) error stop 'Incorrect domain scaling'
  end subroutine
end program
