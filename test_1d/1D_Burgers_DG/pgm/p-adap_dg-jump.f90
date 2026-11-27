include '../../../common/dg_settings.f90'
include '../../../common/ssprk54.f90'
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!     1D DG Solver for Burger's Equation                 !!!!!!!
!!!!!!!     Ibuki Kimura 2025                                  !!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
module dimdata
      implicit none
      integer :: ista, iend, istep
      double precision :: aa, dt, ttime
      double precision :: dlength, ddl
      double precision, allocatable :: up_in(:,:), up_out(:,:), u_p(:,:), ue(:,:) 
      integer :: max_p_allowed
      ! u_p == DG parameter, ue == solution (nodal value)
! --- Mesh
      integer :: nnode, nelm
      integer, allocatable :: nc(:,:)
      double precision, allocatable :: xx(:)
      double precision :: x_L, x_R 
! -- Boundary Condition
      integer :: ifbc
      integer, allocatable :: nfbc(:)
      double precision, allocatable :: ffbc(:)
! -- Initial Condition
      double precision :: u0, load_vector_f, x1_ic, x2_ic
      integer :: initial_p_order
! -- Basis function
      double precision, allocatable :: phi(:,:,:), dphi(:,:,:), ddphi(:,:,:), phi_vec(:,:,:)
      integer, allocatable :: p_order(:), dof(:)
      integer :: max_p, max_dof
! -- Integration points
      double precision, allocatable :: xi_hat(:), weight(:)
      integer :: mgp
      double precision, allocatable :: jac(:)
! -- Mass Matrix
      double precision, allocatable :: Mass(:,:,:), inv_Mass_diag(:,:)
! -- Convection Matrix
      double precision, allocatable :: convec_matrix(:,:,:), convec_term(:,:)
! -- Flux Term
      double precision, allocatable :: flux_term(:,:)
! -- RHS
      double precision :: mu_gauss_1, mu_gauss_2, sigma_gauss_1, sigma_gauss_2
! -- other
      double precision, allocatable :: err_vals(:)
      double precision :: p_ave_threshold
      double precision :: current_l2_error
      character(len=64) :: fname_l2
      integer :: dummy_nelm
      double precision :: d_param
      double precision :: averaged_dof, current_dof, dof_accumulated
      double precision :: current_linf_error
      double precision, parameter :: pi = acos(-1d0)
end module dimdata
!
program DG_solver
      use dimdata
      use ssprk54, only: rk54_workspace, step_rk54
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      double precision :: begin_time, end_time
      integer, allocatable :: mark_flag(:)
      type(rk54_workspace) :: rk

      call cpu_time(begin_time)
      call datain
      allocate(mark_flag(nelm), err_vals(nelm))
      err_vals = 0d0
      call set_int_points
      call set_basis
      call mak_invMass
      call mak_convection_matrix
      allocate(convec_term(max_dof,nelm), flux_term(max_dof,nelm))
      call set_initial_condition
      call update_solution(u_p, ue)
      istep = ista-1
      ttime = 0d0
      call output

      fname_l2 = '../res/Error/L2_error_history.dat'
      open(50, file=fname_l2, status='replace')
      write(50,'(a)') '# Time L2_Error_Norm Linf_Error_Norm'
      dof_accumulated = 0d0
      do istep = ista, iend
            current_dof = dble(sum(dof))
            dof_accumulated = dof_accumulated + current_dof
            call step_rk54(u_p, dt, rk, solRHS)
            ttime = dt * dble(istep-ista+1)
            if (.not. all(ieee_is_finite(u_p)) ) then
                  print *, 'Diverged at step ', istep, ' time ', ttime
                  error stop 1
            end if
            call update_solution(u_p, ue)
            call sensor_calc_hybrid(mark_flag)
            call adapt_mesh(mark_flag)
            call update_solution(u_p, ue)
            call calc_l2_norm(ttime, current_l2_error)
            call calc_linf_norm(ttime, current_linf_error)
            write(50,'(3(es22.14,1x))') ttime, current_l2_error, current_linf_error
            call output
      end do
      close(50)
      averaged_dof = dof_accumulated / dble(iend-ista+1)
      call cpu_time(end_time)
      open(99, file='../res/convergence_summary.dat', status='replace')
      write(99,'(a)') '# hsize L2_Error Linf_Error CPU_Time(s) Averaged_DOF'
      write(99,'(3(es22.14,1x),f15.6,1x,es22.14)') &
            dlength/nelm, current_l2_error, current_linf_error, end_time-begin_time, averaged_dof
      close(99)
      print *, 'Time of operation (s): ', end_time-begin_time
contains
!
subroutine datain
      use dg_settings, only: read_element_count, validate_step_settings
      use dimdata
      implicit none
      integer :: i, m
! Read Input Data
      open(10, file='input.dat', status='old')
      read(10,*) x_L
      read(10,*) x_R
      read(10,*) ista
      read(10,*) iend
      read(10,*) dt
      read(10,*) initial_p_order
      read(10,*) max_p_allowed
      read(10,*) d_param
      call read_element_count(10, 10, nelm)
      close(10)
      call validate_step_settings(ista, iend, dt, initial_p_order, max_p_allowed, 5, d_param)
      if (.not. ieee_is_finite(x_L) .or. .not. ieee_is_finite(x_R) .or. x_R <= x_L) error stop 'Invalid mesh interval'
! Generate the Mesh
      dlength = x_R - x_L
      ddl = dble(dlength/nelm)
      nnode = nelm ! staring from 0 to nelm
! Coordinate info
      allocate ( xx(0:nnode) )
      xx(0) = x_L
      do i = 1, nnode
            xx(i) = xx(i-1) + ddl
      end do
!
! Node info
      allocate ( nc(2,nelm) )
      do m = 1, nelm
            nc(1,m) = m-1 ! plus (Left)
            nc(2,m) = m ! minus (Right)
      end do
!
! Polynomial order
      allocate ( p_order(nelm) )
! Set initial p-order
      do m = 1, nelm
            p_order(m) = initial_p_order
      end do
!
! dof
      allocate ( dof(nelm) )
      do m = 1, nelm
            dof(m) = p_order(m) + 1
      end do
!
      max_p = max_p_allowed   
      max_dof = max_p_allowed + 1
!
! ************ DEBUG Print ************
      ! write(*,*) 'Maximum Polynomial order: ', max_p
      ! write(*,*) 'Maximum Degree of Freedom: ', max_dof
!
! Boundary condition Setup
      ifbc = 2
      allocate ( nfbc(ifbc), ffbc(ifbc) )
!
      allocate ( u_p(max_dof,nelm) )
      allocate ( ue(2,nelm) )
!
! Initialize state variables to zero
      u_p(:,:) = 0.0d0
      ue(:,:) = 0.0d0
!
end subroutine datain
!
subroutine set_int_points
      use dimdata
      implicit none
      integer :: m
! Determine number of Gauss points and weight
      if (max_p == 0) then
            mgp = 1
      else if (max_p == 1) then
            mgp = 2
      else if (max_p == 2) then
            mgp = 3
      else if (max_p == 3) then
            mgp = 4
      else if (max_p == 4) then
            mgp = 5
      else if (max_p == 5) then  
            mgp = 6
      end if
!
      allocate ( xi_hat(mgp), weight(mgp), jac(nelm) )
!
! Set Quadpoint and Weight
      if (mgp == 1) then
            xi_hat(1) = 0.0d0
            weight(1) = 2.0d0
      elseif (mgp == 2) then
            xi_hat(1) = -1.0d0/sqrt(3.0d0)
            weight(1) = 1.0d0
            xi_hat(2) = 1.0d0/sqrt(3.0d0)
            weight(2) = 1.0d0
      else if (mgp == 3) then
            xi_hat(1) = -sqrt(3.0d0/5.0d0)
            weight(1) = 5.0d0/9.0d0
            xi_hat(2) = 0.0d0
            weight(2) = 8.0d0/9.0d0
            xi_hat(3) = +sqrt(3.0d0/5.0d0)
            weight(3) = 5.0d0/9.0d0
      else if (mgp == 4) then
            xi_hat(1) = -0.8611363115940526d0
            weight(1) = 0.3478548451374538d0
            xi_hat(2) = -0.3399810435848563d0
            weight(2) = 0.6521451548625461d0
            xi_hat(3) = 0.3399810435848563d0
            weight(3) = 0.6521451548625461d0
            xi_hat(4) = 0.8611363115940526d0
            weight(4) = 0.3478548451374538d0
      else if (mgp == 5) then
            xi_hat(1) = -0.9061798459386640d0
            weight(1) = 0.2369268850561891d0
            xi_hat(2) = -0.5384693101056831d0
            weight(2) = 0.4786286704993665d0
            xi_hat(3) = 0.0d0
            weight(3) = 0.5688888888888889d0
            xi_hat(4) = 0.5384693101056831d0
            weight(4) = 0.4786286704993665d0
            xi_hat(5) = 0.9061798459386640d0
            weight(5) = 0.2369268850561891d0
      else if (mgp == 6) then    
            xi_hat(1) = -0.932469514203152d0
            weight(1) = 0.171324492379170d0
            xi_hat(2) = -0.661209386466265d0
            weight(2) = 0.360761573048139d0
            xi_hat(3) = -0.238619186083197d0
            weight(3) = 0.467913934572691d0
            xi_hat(4) = 0.238619186083197d0
            weight(4) = 0.467913934572691d0
            xi_hat(5) = 0.661209386466265d0
            weight(5) = 0.360761573048139d0
            xi_hat(6) = 0.932469514203152d0
            weight(6) = 0.171324492379170d0
      end if
!
! Jacobian calculation for each element
      do m = 1, nelm
            ! Jacobian
            jac(m) = (xx(nc(2,m)) - xx(nc(1,m))) / 2.0d0
      end do
!
end subroutine set_int_points
!
subroutine set_basis
! 
      use dimdata
      implicit none
      integer :: i, m, igp
      double precision :: xi_c
!
      allocate(phi(0:max_p,mgp,nelm), dphi(0:max_p,mgp,nelm), ddphi(0:max_p,mgp,nelm), phi_vec(2,max_dof,nelm) )
      do m = 1, nelm

            do igp = 1, mgp
! Legendre Basis function (p=0,1,2,3) *NOTE: index starts from 0
                                  phi(0,igp,m) = 1.0d0
                  if (max_p >= 1) phi(1,igp,m) = xi_hat(igp)
                  if (max_p >= 2) phi(2,igp,m) = 0.5d0*(3.0d0*xi_hat(igp)**2-1.0d0)
                  if (max_p >= 3) phi(3,igp,m) = 0.5d0*(5.0d0*xi_hat(igp)**3-3.0d0*xi_hat(igp))
                  if (max_p >= 4) phi(4,igp,m) = (1.0d0/8.0d0)*(35.0d0*xi_hat(igp)**4-30.0d0*xi_hat(igp)**2+3.0d0)
                  if (max_p >= 5) phi(5,igp,m) = (1.0d0/8.0d0)*(63.0d0*xi_hat(igp)**5-70.0d0*xi_hat(igp)**3+15.0d0*xi_hat(igp))
! Derivative of Legendre Basis function
                                  dphi(0,igp,m) = 0.0d0
                  if (max_p >= 1) dphi(1,igp,m) = 1.0d0
                  if (max_p >= 2) dphi(2,igp,m) = 3.0d0*xi_hat(igp)
                  if (max_p >= 3) dphi(3,igp,m) = 0.5d0*(15.0d0*xi_hat(igp)**2-3.0d0)
                  if (max_p >= 4) dphi(4,igp,m) = (1.0d0/8.0d0)*(140.0d0*xi_hat(igp)**3-60.0d0*xi_hat(igp))
                  if (max_p >= 5) dphi(5,igp,m) = (1.0d0/8.0d0)*(315.0d0*xi_hat(igp)**4-210.0d0*xi_hat(igp)**2+15.0d0)
! 2nd Derivative of Legendre Basis function
                                  ddphi(0,igp,m) = 0.0d0
                  if (max_p >= 1) ddphi(1,igp,m) = 0.0d0
                  if (max_p >= 2) ddphi(2,igp,m) = 3.0d0
                  if (max_p >= 3) ddphi(3,igp,m) = 15.0d0*xi_hat(igp)
                  if (max_p >= 4) ddphi(4,igp,m) = (1.0d0/8.0d0)*(420.0d0*xi_hat(igp)**2-60.0d0)
                  if (max_p >= 5) ddphi(5,igp,m) = (1.0d0/8.0d0)*(1260.0d0*xi_hat(igp)**3-420.0d0*xi_hat(igp))
            end do
!
! plus-minus vector of basis function
            do i = 1, max_dof
                  phi_vec(1,i,m) = (-1.0d0)**(i-1) ! plus (Left)
                  phi_vec(2,i,m) = 1.0d0 ! minus (Right)            
            end do

      end do
!
end subroutine set_basis
!
subroutine mak_invMass
!
      use dimdata
      implicit none
      integer :: i, j, m, igp
!
! Mass Matrix
      allocate ( Mass(max_dof,max_dof,nelm) )
      Mass = 0.0d0
!
      do m = 1, nelm
            do igp = 1, mgp
                  do j = 1, max_dof
                        do i = 1, max_dof
                              Mass(i,j,m) = Mass(i,j,m) + phi(i-1,igp,m) * phi(j-1,igp,m) * jac(m) * weight(igp)
                        end do
                  end do
            end do
      end do
!
! ! ************ DEBUG Print ************
!       write(6,*) 'max_dof: ', max_dof
!       write(6,*) 'Content Mass(:,:,1):'
!       do i = 1, max_dof
!             write(6,'(10(F8.4,A))') (Mass(i,j,1), ' ', j=1, max_dof)
!       end do
!             write(6,*) '----------------------------------'
!
! Inverse Mass Matrix
      allocate ( inv_Mass_diag(max_dof,nelm) )
      inv_Mass_diag = 0.0d0

      do m = 1, nelm
            do i = 1, max_dof
                  inv_Mass_diag(i,m) = 1.0d0 / Mass(i,i,m)
            end do
      end do
!
! ! ************ DEBUG Print ************
!       write(6,*) 'inv_Mass_diag(:,1):'
!       do i = 1, max_dof
!             write(6,*) (inv_Mass_diag(i,1))
!       end do
!       write(6,*) '----------------------------------'
!
end subroutine mak_invMass
!
subroutine set_initial_condition
      use dimdata
      implicit none
      integer :: i, m, igp
      double precision :: x_phys, u_val_at_qp

      write(6,*) '--- Initial Condition Setup ---'
      write(6,*) 'Type: Sine Wave for Burgers Equation'
      write(6,*) 'u(x,0) = 0.25 + 0.5*sin(pi*x)'
      write(6,*) '-------------------------------'

      do m = 1, nelm
            do i = 1, max_dof
                  load_vector_f = 0.0d0
                  do igp = 1, mgp
                        x_phys = (xx(nc(1,m)) + xx(nc(2,m)))/2.0d0 + jac(m) * xi_hat(igp)
                        
                        u_val_at_qp = get_initial_condition(x_phys)

                        load_vector_f = load_vector_f + u_val_at_qp * phi(i-1,igp,m) * weight(igp) * jac(m)
                  end do
                 
                  u_p(i,m) = load_vector_f * inv_Mass_diag(i,m)
            end do
            
            if (initial_p_order /= max_p) then
                  do i = initial_p_order + 2, max_dof
                        u_p(i,m) = 0.0d0
                  end do
            end if
      end do

end subroutine set_initial_condition
!
subroutine mak_convection_matrix
!
      use dimdata
      implicit none
      integer :: i, j, m, igp
!
! Convection Matrix
      allocate ( convec_matrix(max_dof,max_dof,nelm) )
      convec_matrix = 0.0d0
!
      do m = 1, nelm
            do igp = 1, mgp
                  do j = 1, max_dof
                        do i = 1, max_dof
                              convec_matrix(i,j,m) = convec_matrix(i,j,m) + dphi(i-1,igp,m) * phi(j-1,igp,m) * weight(igp)
                        end do
                  end do
            end do
      end do
!
      ! ! ************ DEBUG Print ************
      ! write(6,*) 'Content convec_matrix(:,:,1):'
      ! do i = 1, max_dof
      !       write(6,'(10(F8.4,A))') (convec_matrix(i,j,1), ' ', j=1, max_dof)
      ! end do
      ! write(6,*) '---------------------------------'
!
end subroutine mak_convection_matrix
!
subroutine update_solution(u_p_in, ue_out)
      use dimdata
      implicit none
      double precision, intent(in) :: u_p_in(:,:)
      double precision, intent(out) :: ue_out(:,:)
      integer :: i, m
      do m = 1, nelm
            ! ue(1,m) = Left val, ue(2,m) = Right val
            ue_out(1,m) = 0.0d0
            ue_out(2,m) = 0.0d0
            do i = 1, dof(m)
                  ue_out(1,m) = ue_out(1,m) + u_p_in(i,m) * phi_vec(1,i,m)
                  ue_out(2,m) = ue_out(2,m) + u_p_in(i,m) * phi_vec(2,i,m)
            end do                        
      end do
end subroutine update_solution
!
subroutine solRHS(u_p_arg, rhs_arg)
      use dimdata
      implicit none
      double precision, intent(in) :: u_p_arg(:,:)
      double precision, intent(out) :: rhs_arg(:,:)
      
      integer :: i, j, m, igp
      double precision :: u_left, u_right
      double precision :: f_L, f_R, alpha, f_hat_L, f_hat_R
      double precision :: u_val_qp, f_val_qp
      
      convec_term = 0.0d0
      
      do m = 1, nelm
            do igp = 1, mgp
                  u_val_qp = 0.0d0
                  do j = 1, dof(m)
                        u_val_qp = u_val_qp + u_p_arg(j,m) * phi(j-1,igp,m)
                  end do
                  
                  f_val_qp = 0.5d0 * u_val_qp**2
                  
                  do i = 1, dof(m)
                        convec_term(i,m) = convec_term(i,m) + &
                                           f_val_qp * dphi(i-1,igp,m) * weight(igp)
                  end do
            end do
      end do

      flux_term = 0.0d0

      call update_solution(u_p_arg, ue)

      do m = 1, nelm
            ! === Left Interface (Faces m-1/2) ===
            if (m == 1) then
                  u_left  = ue(2, nelm) ! Periodic BC: Last Element Right
            else
                  u_left  = ue(2, m-1)  ! Left Neighbor Right
            end if
            u_right = ue(1, m)      ! Current Element Left

            ! LLF Calculation
            f_L = 0.5d0 * u_left**2
            f_R = 0.5d0 * u_right**2
            alpha = max(abs(u_left), abs(u_right)) ! Max wave speed
            
            f_hat_L = 0.5d0 * (f_L + f_R - alpha * (u_right - u_left))

            ! === Right Interface (Faces m+1/2) ===
            u_left = ue(2, m)       ! Current Element Right
            if (m == nelm) then
                  u_right = ue(1, 1)    ! Periodic BC: First Element Left
            else
                  u_right = ue(1, m+1)  ! Right Neighbor Left
            end if

            ! LLF Calculation
            f_L = 0.5d0 * u_left**2
            f_R = 0.5d0 * u_right**2
            alpha = max(abs(u_left), abs(u_right))
            
            f_hat_R = 0.5d0 * (f_L + f_R - alpha * (u_right - u_left))

            do i = 1, dof(m)
                  flux_term(i,m) = ( f_hat_L * phi_vec(1,i,m) ) - ( f_hat_R * phi_vec(2,i,m) )
            end do            
      end do

      rhs_arg = 0.0d0
      do m = 1, nelm
            do i = 1, dof(m)
                  rhs_arg(i,m) = inv_Mass_diag(i,m) * ( convec_term(i,m) + flux_term(i,m) )
            end do
      end do
!
end subroutine solRHS
!
subroutine output
      use dimdata
      implicit none
      integer :: i, m
      character(len=64) :: fbase, fname_p1, fname_p2, fname_p3, fname_p4, fname_p5, fname_out
      logical :: output_snapshot
      double precision :: u_val
      character(len=10) :: str_nelm

      write(str_nelm, '(I0)') nelm

      write(fname_out, '("../res/output_N", I0, ".dat")') nelm

      if (istep == (ista - 1)) then
            open(20, file=trim(fname_out), status='replace')
      else
            open(20, file=trim(fname_out), status='unknown', position='append')
      end if

      write(20,*) istep, ttime
      do m = 1, nelm
            do i = 1, 2
                  u_val = ue(i,m)
                  if (abs(u_val) < 1.0d-10) u_val = 0.0d0
                  
                  write(20,'(E16.8, 1X, E16.8, 1X, I4)') &
                  xx(nc(i,m)), u_val, p_order(m)
            end do
            write(20,*) 
      end do
      write(20,*)
      write(20,*)

      close(20)

      output_snapshot = .false.
      fbase = ''

      if (istep == (ista - 1)) then
            fbase = '../res/initial/output_initial_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == ( iend / 4)) then
            fbase = '../res/1quarter/output_1quarter_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == ( iend / 2)) then
            fbase = '../res/2quarter/output_2quarter_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == ( 3 * iend / 4)) then
            fbase = '../res/3quarter/output_3quarter_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == iend) then
            fbase = '../res/end/output_end_N' // trim(str_nelm)
            output_snapshot = .true.
      end if

      if (output_snapshot) then
            fname_p1 = trim(fbase) // '_p1.dat'
            fname_p2 = trim(fbase) // '_p2.dat'
            fname_p3 = trim(fbase) // '_p3.dat'
            fname_p4 = trim(fbase) // '_p4.dat'
            fname_p5 = trim(fbase) // '_p5.dat'

            open(31, file=fname_p1, status='replace')
            open(32, file=fname_p2, status='replace')
            open(33, file=fname_p3, status='replace')
            open(34, file=fname_p4, status='replace')
            open(35, file=fname_p5, status='replace')

            write(31, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime
            write(32, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime
            write(33, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime
            write(34, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime
            write(35, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime

            do m = 1, nelm
                  if (p_order(m) == 1) then
                        do i = 1, 2
                              write(31,*) xx(nc(i,m)), ue(i,m)
                        end do
                        write(31,*)
                  
                  else if (p_order(m) == 2) then
                        do i = 1, 2
                              write(32,*) xx(nc(i,m)), ue(i,m)
                        end do
                        write(32,*)
                  else if (p_order(m) == 3) then
                        do i = 1, 2
                              write(33,*) xx(nc(i,m)), ue(i,m)
                        end do
                        write(33,*)
                  else if (p_order(m) == 4) then
                        do i = 1, 2
                              write(34,*) xx(nc(i,m)), ue(i,m)
                        end do
                        write(34,*)
                  else if (p_order(m) == 5) then
                        do i = 1, 2
                              write(35,*) xx(nc(i,m)), ue(i,m)
                        end do
                        write(35,*)
                  end if
            end do

            close(31)
            close(32)
            close(33)
            close(34)
            close(35)
      endif

      ! if (istep == (ista - 1)) then
      !       open(40, file='../res/DG_parameter.dat', status='replace')
      ! else
      !       open(40, file='../res/DG_parameter.dat', status='unknown', position='append')
      ! end if
      ! write(40,*) istep, ttime
      ! do m = 1, nelm
      !       write(40, '(I5, *(1X, G22.14))') m, (u_p(i,m), i=1, dof(m))
      !       write(40,*) 
      ! end do
      ! close(40)
!
end subroutine output
!
subroutine sensor_calc_hybrid(mark_flag)
      use dimdata
      implicit none
      integer, intent(out) :: mark_flag(:)
      integer :: m, i, target_level
      double precision :: eps_max, threshold
!
      call calc_err_Solution_Jump(err_vals)
      eps_max = maxval(err_vals)
!
      if (eps_max < 1.0d-20) eps_max = 1.0d-20
!
      do m = 1, nelm
            target_level = 1    
            threshold = eps_max
            do i = 0, max_p_allowed - 1
                  if (err_vals(m) >= (eps_max / (d_param**(i+1))) ) then
                        target_level = max(1, max_p_allowed-i)
                        exit
                  end if
            end do
            mark_flag(m) = target_level
      end do
end subroutine sensor_calc_hybrid
!
subroutine calc_err_Solution_Jump(err_jump)
      use dimdata
      implicit none
      double precision, intent(out) :: err_jump(:)
      integer :: m
      double precision, allocatable :: face_jumps(:)
      double precision :: u_left_boundary_val, u_right_boundary_val
      
      allocate(face_jumps(0:nelm))
      face_jumps = 0.0d0

      do m = 1, nelm - 1
            face_jumps(m) = abs(ue(1, m+1) - ue(2, m))
      end do

      ! Periodic: Face 0 is the interface between Element N(Right) and Element 1(Left)
      face_jumps(0) = abs(ue(1, 1) - ue(2, nelm))
      ! Periodic: Face nelm is essentially the same interface
      face_jumps(nelm) = abs(ue(2, nelm) - ue(1, 1))

      do m = 1, nelm
            err_jump(m) = face_jumps(m-1) + face_jumps(m)
      end do

      deallocate(face_jumps)

end subroutine calc_err_Solution_Jump
!
subroutine adapt_mesh(mark_flag)
      use dimdata
      implicit none
      integer, intent(in) :: mark_flag(:)
      integer :: m, old_p, new_p, i
      
      do m = 1, nelm
            old_p = p_order(m)
            new_p = mark_flag(m)
            !
            if (new_p < 1) new_p = 1
            if (new_p > max_p_allowed) new_p = max_p_allowed
            !
            if (new_p /= old_p) then
                  if (new_p < old_p) then
                        do i = new_p + 2, old_p + 1
                              u_p(i, m) = 0.0d0
                        end do
                  elseif (new_p > old_p) then
                        do i = old_p + 2, new_p + 1
                              u_p(i, m) = 0.0d0
                        end do
                  end if
                  p_order(m) = new_p
                  dof(m) = new_p + 1

            end if
      end do
!
end subroutine adapt_mesh
!
subroutine calc_l2_norm(current_time, l2_error)
      use dimdata
      implicit none
      double precision, intent(in) :: current_time
      double precision, intent(out) :: l2_error
      
      integer :: m, igp, k
      double precision :: x_phys, u_num, u_exact
      double precision :: elem_error_sq, total_error_sq
      double precision :: val_phi

      total_error_sq = 0.0d0

      do m = 1, nelm
            elem_error_sq = 0.0d0
            
            do igp = 1, mgp
                  
                  x_phys = (xx(nc(1,m)) + xx(nc(2,m))) / 2.0d0 + jac(m) * xi_hat(igp)
                  
                  u_num = 0.0d0
                  do k = 1, dof(m)
                        u_num = u_num + u_p(k,m) * phi(k-1, igp, m)
                  end do

                  u_exact = get_exact_solution(x_phys, current_time)

                  elem_error_sq = elem_error_sq + &
                                  (u_num - u_exact)**2 * weight(igp) * jac(m)
            end do
            
            total_error_sq = total_error_sq + elem_error_sq
      end do

      l2_error = sqrt(total_error_sq)

end subroutine calc_l2_norm
!
subroutine calc_linf_norm(current_time, linf_error)
      use dimdata
      implicit none
      double precision, intent(in) :: current_time
      double precision, intent(out) :: linf_error
      
      integer :: m, igp, k
      double precision :: x_phys, u_num, u_exact
      double precision :: point_error
      
      linf_error = 0.0d0

      do m = 1, nelm
            do igp = 1, mgp
                  x_phys = (xx(nc(1,m)) + xx(nc(2,m))) / 2.0d0 + jac(m) * xi_hat(igp)
                  u_num = 0.0d0
                  do k = 1, dof(m)
                        u_num = u_num + u_p(k,m) * phi(k-1, igp, m)
                  end do
                  u_exact = get_exact_solution(x_phys, current_time)
                  point_error = abs(u_num - u_exact)
                  if (point_error > linf_error) then
                        linf_error = point_error
                  end if
            end do
      end do

end subroutine calc_linf_norm
!
function get_initial_condition(x) result(val)
      use dimdata
      implicit none
      double precision, intent(in) :: x
      double precision :: val

      val = 0.25d0 + 0.5d0 * sin(pi * x)
end function get_initial_condition
!
function get_initial_condition_deriv(x) result(val)
      use dimdata
      implicit none
      double precision, intent(in) :: x
      double precision :: val

      val = 0.5d0 * pi * cos(pi * x)

end function get_initial_condition_deriv
!
function get_exact_solution(x, t) result(val)
      use dimdata
      implicit none
      double precision, intent(in) :: x, t
      double precision :: val
      double precision :: u_guess, f_val, df_du, diff ,xi
      integer :: iter
      integer, parameter :: max_iter = 100
      double precision, parameter :: tol = 1.0d-12
      ! Initial guess
      u_guess = get_initial_condition(x) 

      if (t < 1.0d-14) then
            val = u_guess
            return
      end if
      
      do iter = 1, max_iter
            xi = x - u_guess * t
            f_val = u_guess - get_initial_condition(xi) 
            df_du = 1.0 + t * get_initial_condition_deriv(xi)
            
            diff = f_val / df_du
            u_guess = u_guess - diff
            
            if (abs(diff) < tol) exit
      end do

      val = u_guess

end function get_exact_solution
!
end program DG_solver