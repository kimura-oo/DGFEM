module viscous_sine_reference
  implicit none
  private
  public :: sine_reference, prepare_reference, reference_value, sine_initial

  double precision, parameter :: pi = acos(-1d0)
  integer, parameter :: modes = 5
  type sine_reference
    private
    double precision :: left, length, time, diffusion_time, amplitude
    double precision, allocatable :: log_gaussian(:), sin_offset(:), cos_minus_one(:)
    double precision :: odd_moment(modes), even_moment(modes)
  end type

contains

  pure elemental double precision function sine_initial(x, left, right) result(value)
    double precision, intent(in) :: x, left, right
    if (x == left .or. x == right) then
      value = 0d0
    else
      value = sin(pi*((x-left)/(right-left)))
    end if
  end function

  ! Transform the zero-Dirichlet half wave to a unit interval, and extend it
  ! oddly with period 2. Cole-Hopf then gives u as the mean of sin(pi*y)
  ! weighted by the heat kernel and exp(cos(pi*y)/(2*pi*viscosity)).
  subroutine prepare_reference(ref, left, right, viscosity, time)
    type(sine_reference), intent(inout) :: ref
    double precision, intent(in) :: left, right, viscosity, time
    double precision :: tau, nu, width, slope, cutoff, spacing, z, angle
    integer :: half_count, i
    ref%left = left
    ref%length = right-left
    ref%time = time
    tau = time/ref%length
    nu = viscosity/ref%length
    ref%diffusion_time = nu*tau
    ref%amplitude = 1d0/(2d0*pi*nu)
    if (time == 0d0) return
    if (ref%diffusion_time >= 0.25d0) then
      call prepare_broad_kernel(ref)
      return
    end if

    ! Write y = x + width*z. Relative to the integrand at z=0 the
    ! exponent is bounded by -z**2 + min(2*amplitude, slope*abs(z)).
    width = 2d0*sqrt(ref%diffusion_time)
    slope = sqrt(tau/nu)
    cutoff = min(sqrt(2d0*ref%amplitude+48d0), 0.5d0*slope+hypot(0.5d0*slope,sqrt(48d0)))
    spacing = min(0.32d0/sqrt(1d0+pi*tau), 0.125d0/sqrt(ref%diffusion_time))
    half_count = ceiling(cutoff/spacing)
    if (allocated(ref%log_gaussian)) then
      if (ubound(ref%log_gaussian,1) /= half_count) deallocate(ref%log_gaussian, ref%sin_offset, ref%cos_minus_one)
    end if
    if (.not. allocated(ref%log_gaussian)) then
      allocate(ref%log_gaussian(-half_count:half_count), ref%sin_offset(-half_count:half_count), &
               ref%cos_minus_one(-half_count:half_count))
    end if
    do i = -half_count, half_count
      z = i*(cutoff/half_count)
      angle = pi*width*z
      ref%log_gaussian(i) = -z*z
      ref%sin_offset(i) = sin(angle)
      ref%cos_minus_one(i) = -2d0*sin(0.5d0*angle)**2
    end do
  end subroutine

  ! For wide heat kernels sum periodic images in Fourier space. Here the first
  ! Gaussian multiplier is <= exp(-pi**2/4); the denominator stays above 0.82.
  ! The sine/cosine moments of the initial transform use positive weights.
  subroutine prepare_broad_kernel(ref)
    type(sine_reference), intent(inout) :: ref
    integer, parameter :: intervals = 128
    double precision :: angle_max, angle, weight, total, damping
    integer :: j, k
    angle_max = 2d0*asin(min(1d0, sqrt(24d0/ref%amplitude)))
    ref%even_moment = 0d0
    ref%odd_moment = 0d0
    total = 0d0
    do j = 0, intervals
      angle = angle_max*(dble(j)/intervals)
      weight = exp(-2d0*ref%amplitude*sin(0.5d0*angle)**2)
      if (j == 0 .or. j == intervals) weight = 0.5d0*weight
      total = total + weight
      do k = 1, modes
        ref%even_moment(k) = ref%even_moment(k) + weight*cos(k*angle)
        ref%odd_moment(k) = ref%odd_moment(k) + weight*sin(angle)*sin(k*angle)
      end do
    end do
    do k = 1, modes
      damping = 2d0*exp(-(pi*k)**2 * ref%diffusion_time)/total
      ref%even_moment(k) = ref%even_moment(k)*damping
      ref%odd_moment(k) = ref%odd_moment(k)*damping
    end do
  end subroutine

  double precision function reference_value(ref, x) result(value)
    type(sine_reference), intent(in) :: ref
    double precision, intent(in) :: x
    double precision :: y, angle, sx, cx, numerator, denominator
    integer :: k
    y = (x-ref%left)/ref%length
    if (y == 0d0 .or. y == 1d0) then
      value = 0d0
    else if (ref%time == 0d0) then
      value = sin(pi*y)
    else if (ref%diffusion_time >= 0.25d0) then
      numerator = 0d0
      denominator = 1d0
      do k = 1, modes
        angle = (pi*k)*y
        numerator = numerator + ref%odd_moment(k)*sin(angle)
        denominator = denominator + ref%even_moment(k)*cos(angle)
      end do
      value = numerator/denominator
    else
      sx = sin(pi*y)
      cx = cos(pi*y)
      block
        double precision :: w(size(ref%log_gaussian))
        w = ref%log_gaussian + ref%amplitude*(cx*ref%cos_minus_one - sx*ref%sin_offset)
        w = exp(w-maxval(w))
        value = sx + (sx*dot_product(w,ref%cos_minus_one) + cx*dot_product(w,ref%sin_offset))/sum(w)
      end block
    end if
  end function
end module
