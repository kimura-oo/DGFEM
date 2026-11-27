module dg_quadrature
  implicit none
  private
  public :: triangle_rule, line_rule
contains
  subroutine triangle_rule(degree, xi, eta, weights)
    integer, intent(in) :: degree
    double precision, allocatable, intent(out) :: xi(:), eta(:), weights(:)
    double precision, allocatable :: points(:,:)
    integer :: rule, exact_degree, n
    do rule = 1, 20
      call dunavant_degree(rule, exact_degree)
      if (exact_degree >= degree) exit
    end do
    if (rule > 20) error stop 'Unsupported triangle quadrature degree'
    call dunavant_order_num(rule, n)
    allocate(points(2,n), xi(n), eta(n), weights(n))
    call dunavant_rule(rule, n, points, weights)
    xi = points(1,:)
    eta = points(2,:)
    weights = 0.5d0 * weights
  end subroutine

  subroutine line_rule(n, points, weights)
    integer, intent(in) :: n
    double precision, allocatable, intent(out) :: points(:), weights(:)
    allocate(points(n), weights(n))
    call get_gauss_legendre(n, points, weights)
  end subroutine
end module
