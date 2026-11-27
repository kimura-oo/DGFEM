module dg_settings
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: iostat_end
  implicit none
  private
  public :: read_time_settings, read_element_count, validate_step_settings

contains

  ! Older input files end after d_param and may contain comment-only lines.
  subroutine read_optional_integer(unit, default, value, present_value)
    integer, intent(in) :: unit, default
    integer, intent(out) :: value
    logical, optional, intent(out) :: present_value
    integer :: status, comment
    character(256) :: line
    if (present(present_value)) present_value = .false.
    value = default
    do
      read(unit, '(a)', iostat=status) line
      if (status == iostat_end) return
      if (status /= 0) error stop 'Cannot read optional setting'
      comment = index(line,'!')
      if (comment > 0) line(comment:) = ' '
      if (len_trim(line) == 0) cycle
      read(line, *, iostat=status) value
      if (status /= 0) error stop 'Expected an integer setting'
      if (present(present_value)) present_value = .true.
      return
    end do
  end subroutine

  subroutine validate_step_settings(first, last, dt, initial_order, max_order, limit, adapt_factor)
    integer, intent(in) :: first, last, initial_order, max_order, limit
    double precision, intent(in) :: dt, adapt_factor
    if (first < 1 .or. last < first) error stop 'Invalid step range'
    if (.not. ieee_is_finite(dt) .or. dt <= 0d0) error stop 'dt must be positive and finite'
    if (initial_order < 0 .or. initial_order > max_order .or. max_order > limit) error stop 'Unsupported polynomial order'
    if (.not. ieee_is_finite(adapt_factor) .or. adapt_factor <= 0d0) error stop 'Invalid adaptivity factor'
  end subroutine

  subroutine read_time_settings(filename, first, last, dt, initial_order, max_order, adapt_factor, stride, debug_output, diffusivity)
    character(*), intent(in) :: filename
    integer, intent(out) :: first, last, initial_order, max_order, stride
    double precision, intent(out) :: dt, adapt_factor
    double precision, optional, intent(out) :: diffusivity
    logical, intent(out) :: debug_output
    integer :: unit, debug_flag
    logical :: has_stride
    open(newunit=unit, file=filename, status='old', action='read')
    read(unit,*) first
    read(unit,*) last
    read(unit,*) dt
    if (present(diffusivity)) then
      read(unit,*) diffusivity
      if (.not. ieee_is_finite(diffusivity) .or. diffusivity < 0d0) error stop 'Invalid diffusivity'
    end if
    read(unit,*) initial_order
    read(unit,*) max_order
    read(unit,*) adapt_factor
    call read_optional_integer(unit, 10, stride, has_stride)
    debug_flag = 1
    if (has_stride) call read_optional_integer(unit, 1, debug_flag)
    if (debug_flag /= 0 .and. debug_flag /= 1) error stop 'debug_output must be 0 or 1'
    debug_output = debug_flag == 1
    close(unit)
    call validate_step_settings(first, last, dt, initial_order, max_order, 3, adapt_factor)
    if (stride < 1) error stop 'output_stride must be positive'
  end subroutine

  subroutine read_element_count(unit, legacy_default, count)
    integer, intent(in) :: unit, legacy_default
    integer, intent(out) :: count
    character(128) :: arg
    integer :: status
    call read_optional_integer(unit, legacy_default, count)
    if (command_argument_count() > 0) then
      if (command_argument_count() /= 2) error stop 'Usage: solver [--nelm N]'
      call get_command_argument(1, arg)
      if (arg /= '--nelm') error stop 'Usage: solver [--nelm N]'
      call get_command_argument(2, arg)
      read(arg, *, iostat=status) count
      if (status /= 0) error stop 'Invalid --nelm value'
    end if
    if (count < 1) error stop 'nelm must be positive'
  end subroutine
end module
