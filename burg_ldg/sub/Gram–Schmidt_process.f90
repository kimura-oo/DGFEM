program Gram_Schmidt_process
    implicit none
    integer, parameter :: max_n = 15
    integer :: n_shape, max_p
    integer :: i, j, k
    integer :: a(max_n), b(max_n)
    double precision :: G(max_n, max_n), L(max_n, max_n), P(max_n, max_n)
    double precision :: sum_val
    
    ! dg_solver.f90 の make_basisfunc における単項式の指数定義 (phi(1)～phi(10))
    ! 1: 1,  2: xi,  3: eta,  4: xi^2,  5: xi*eta,  6: eta^2, ...
    a = (/0, 1, 0, 2, 1, 0, 3, 2, 1, 0, 4, 3, 2, 1, 0/)
    b = (/0, 0, 1, 0, 1, 2, 0, 1, 2, 3, 0, 1, 2, 3, 4/)
    
    ! 投影する多項式次数 (max_p=2なら6個、max_p=3なら10個の関数)
    max_p = 4
    n_shape = (max_p + 1) * (max_p + 2) / 2

    ! 1. グラム行列 G_ij = integral(xi^(ai+aj) * eta^(bi+bj)) の計算
    ! 基準三角形上での積分値: a! * b! / (a + b + 2)!
    do i = 1, n_shape
        do j = 1, n_shape
            G(i,j) = integral_tri(a(i)+a(j), b(i)+b(j))
        end do
    end do
    
    ! 2. Cholesky分解 G = L * L^T (Lは下三角行列)
    ! これにより、単項式ベクトル p と直交基底ベクトル e の間に p = L*e の関係ができる
    L = 0.0d0
    do j = 1, n_shape
        sum_val = 0.0d0
        do k = 1, j-1
            sum_val = sum_val + L(j,k)**2
        end do
        L(j,j) = sqrt(G(j,j) - sum_val)
        
        do i = j+1, n_shape
            sum_val = 0.0d0
            do k = 1, j-1
                sum_val = sum_val + L(i,k) * L(j,k)
            end do
            L(i,j) = (G(i,j) - sum_val) / L(j,j)
        end do
    end do
    
    ! 3. 正規直交化係数 P = L^-1 の計算 (e = P * p)
    ! L * P = I を前進代入で解く
    P = 0.0d0
    do j = 1, n_shape
        P(j,j) = 1.0d0 / L(j,j)
        do i = j+1, n_shape
            sum_val = 0.0d0
            do k = j, i-1
                sum_val = sum_val + L(i,k) * P(k,j)
            end do
            P(i,j) = -sum_val / L(i,i)
        end do
    end do
    
    ! 4. gram_coef.dat への書き出し
    ! dg_solver.f90 の datain サブルーチンでの読み込み形式に合わせる
    open(11, file='gram_coef.dat', status='replace')
    do i = 1, n_shape
        write(11, '(10E25.15)') (P(i,j), j=1, i)
    end do
    close(11)
    
    write(*,*) 'Gram-Schmidt normalization completed.'
    write(*,*) 'Coefficients for max_p =', max_p, ' saved to gram_coef.dat'

contains

    ! 基準三角形 (0,0)-(1,0)-(0,1) 上での xi^pa * eta^pb の厳密積分
    function integral_tri(pa, pb) result(res)
        integer, intent(in) :: pa, pb
        double precision :: res
        res = factorial(pa) * factorial(pb) / factorial(pa + pb + 2)
    end function

    function factorial(n) result(res)
        integer, intent(in) :: n
        double precision :: res
        integer :: i
        res = 1.0d0
        do i = 2, n
            res = res * dble(i)
        end do
    end function

end program Gram_Schmidt_process
