! gauss_legendre.f90
subroutine get_gauss_legendre(n, x, w)
      implicit none
      integer, intent(in) :: n
      double precision, intent(out) :: x(n), w(n)
      
      integer :: i, j, m, iter
      double precision :: z1, z, pp, p1, p2, p3
      double precision, parameter :: pi = 3.14159265358979323846d0
      double precision, parameter :: eps = 1.0d-12
      
      m = (n + 1) / 2
      do i = 1, m
            iter = 0
            z = cos(pi * (dble(i) - 0.25d0) / (dble(n) + 0.5d0))
            do
                  iter = iter + 1
                  p1 = 1.0d0
                  p2 = 0.0d0
                  do j = 1, n
                        p3 = p2
                        p2 = p1
                        p1 = ((2.0d0 * dble(j) - 1.0d0) * z * p2 - (dble(j) - 1.0d0) * p3) / dble(j)
                  end do
                  pp = dble(n) * (z * p1 - p2) / (z * z - 1.0d0)
                  z1 = z
                  z = z1 - p1 / pp
                  if (abs(z - z1) <= eps) exit
                  if (iter >= 100) error stop 'Gauss-Legendre root did not converge'
            end do
            x(i) = -z
            x(n + 1 - i) = z
            w(i) = 2.0d0 / ((1.0d0 - z * z) * pp * pp)
            w(n + 1 - i) = w(i)
      end do
end subroutine get_gauss_legendre