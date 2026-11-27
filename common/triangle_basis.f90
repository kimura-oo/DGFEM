module triangle_basis
  implicit none
  private
  public :: tabulate_basis, basis_values, vertex_xi, vertex_eta
  double precision, parameter :: vertex_xi(3) = [0d0,1d0,0d0], vertex_eta(3) = [0d0,0d0,1d0]

contains

  ! Gram coefficients use total degree, then descending exponent of xi.
  pure subroutine monomials(order, xi, eta, values, derivatives)
    integer, intent(in) :: order
    double precision, intent(in) :: xi, eta
    double precision, intent(out) :: values(:)
    double precision, optional, intent(out) :: derivatives(:,:)
    integer :: degree, a, b, i
    i = 0
    if (present(derivatives)) derivatives = 0d0
    do degree = 0, order
      do b = 0, degree
        a = degree - b
        i = i + 1
        values(i) = xi**a * eta**b
        if (present(derivatives)) then
          if (a > 0) derivatives(i,1) = a * xi**(a-1) * eta**b
          if (b > 0) derivatives(i,2) = b * xi**a * eta**(b-1)
        end if
      end do
    end do
  end subroutine

  pure subroutine basis_values(order, coefficients, xi, eta, values)
    integer, intent(in) :: order
    double precision, intent(in) :: coefficients(:,:), xi(:), eta(:)
    double precision, intent(out) :: values(:,:)
    double precision :: raw(size(coefficients,1))
    integer :: g
    do g = 1, size(xi)
      call monomials(order, xi(g), eta(g), raw)
      values(:,g) = matmul(coefficients,raw)
    end do
  end subroutine

  pure subroutine tabulate_basis(order, coefficients, xi, eta, s, values, gradients, edge_values)
    integer, intent(in) :: order
    double precision, intent(in) :: coefficients(:,:), xi(:), eta(:), s(:)
    double precision, intent(out) :: values(:,:), gradients(:,:,:), edge_values(:,:,:)
    double precision :: raw(size(coefficients,1)), deriv(size(coefficients,1),2), t, edge_xi(3), edge_eta(3)
    integer :: g, edge
    do g = 1, size(xi)
      call monomials(order, xi(g), eta(g), raw, deriv)
      values(:,g) = matmul(coefficients,raw)
      gradients(:,:,g) = matmul(coefficients,deriv)
    end do
    do g = 1, size(s)
      t = (1d0 + s(g))/2d0
      edge_xi = [t, 1d0-t, 0d0]
      edge_eta = [0d0, t, 1d0-t]
      do edge = 1, 3
        call monomials(order, edge_xi(edge), edge_eta(edge), raw)
        edge_values(:,g,edge) = matmul(coefficients,raw)
      end do
    end do
  end subroutine
end module
