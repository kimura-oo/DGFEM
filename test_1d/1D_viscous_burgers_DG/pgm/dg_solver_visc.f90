!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!     1D DG Solver for Viscous Burger's Equation         !!!!!!!
!!!!!!!     (LDG Method Implementation)                        !!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
module dimdata
      implicit none
      integer :: ista, iend, istep
      double precision :: aa, dt, ttime
      double precision :: dlength, ddl
      double precision, allocatable :: up_in(:,:), up_out(:,:), u_p(:,:), ue(:,:) 
      ! u_p == DG parameter (modal coeff), ue == solution (nodal value for flux)

! --- Mesh
      integer :: nnode, nelm
      integer, allocatable :: nc(:,:)
      double precision, allocatable :: xx(:)
      double precision :: x_L, x_R 
! -- Boundary Condition
      integer :: ifbc
      integer, allocatable :: nfbc(:)
! -- Initial Condition
      double precision :: u0, load_vector_f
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
! -- Flux & Stiff Terms
      double precision, allocatable :: flux_term(:,:), stiff_term(:,:)
      double precision, allocatable :: viscous_integral(:,:), viscous_flux(:,:)
      double precision, allocatable :: stiff_matrix(:,:,:) ! Added matrix storage
! -- LDG Auxiliary Variables
      double precision, allocatable :: q_p(:,:), qe(:,:) ! Added
! -- RHS
      double precision, allocatable :: rhs(:,:), rhs_0(:,:), rhs_1(:,:), rhs_2(:,:)
      double precision, allocatable :: u_1(:,:), u_2(:,:)
      double precision, allocatable :: rhs_curr(:,:), rhs_save(:,:) ! For SSP-RK5
      double precision, allocatable :: u_s1(:,:), u_s2(:,:), u_s3(:,:), u_s4(:,:) ! For SSP-RK5
! -- other
      double precision, allocatable :: err_vals(:)
      double precision :: p_ave_threshold
      double precision :: current_l2_error
      character(len=64) :: fname_l2
      integer :: dummy_nelm
      double precision :: d_param, nu
      double precision :: averaged_dof, current_dof, dof_accumulated
      double precision :: current_linf_error
      double precision, parameter :: pi = 3.141592653589793d0
      double precision :: Reynolds_number
end module dimdata
!
program DG_solver
      use dimdata
      implicit none
      integer :: i, m
      double precision :: begin_time, end_time
      integer, allocatable :: mark_flag(:)
      double precision :: l2_error_break, linf_error_break

      ! === setting of parameters ===
      integer :: icase
      integer, parameter :: num_cases = 2                 ! Test Case Num
      integer :: nelm_list(2) = (/ 100, 500 /)
      character(len=64) :: summary_fname
      ! ====================================

      summary_fname = '../res/convergence_summary.dat'
      open(99, file=summary_fname, status='replace')
      write(99, '(A10, 1X, A20, 1X, A20, 1X, A15, 1X, A15)') '# hsize', 'L2_Error', 'Lin_Error', 'CPU_Time(s)', 'Averaged_DOF'

      do icase = 1, num_cases
            nelm = nelm_list(icase)
            call CPU_TIME(begin_time)
            call datain
            allocate ( mark_flag(nelm) )
            allocate ( err_vals(nelm) )
            err_vals = 0.0d0
            write(fname_l2, '("../res/Error/L2_error_history_N", I0, ".dat")') nelm
            open(50, file=trim(fname_l2), status='replace')
            write(50, '(A, 1X, A, 1X, A)') '# Time', 'L2_Error_Norm', 'Linf_Error_Norm'

            l2_error_break = 0.0d0
            linf_error_break = 0.0d0

            call set_int_points
            call set_basis
            call mak_Mass
            call mak_stiff_matrix      
            call set_initial_condition

            ! Recalculate initial solution (u0 >> ue)
            call update_solution(u_p, ue, .true.)

            ! Record initial condition (istep == 0)      
            istep = 0
            ttime = 0.0d0 
            call output

            ! allocate( u_1(max_dof, nelm), u_2(max_dof, nelm) )
            allocate( rhs_0(max_dof, nelm), rhs_1(max_dof, nelm), rhs_2(max_dof, nelm) )
            allocate( rhs_curr(max_dof, nelm), rhs_save(max_dof, nelm) )
            allocate( u_s1(max_dof, nelm), u_s2(max_dof, nelm), u_s3(max_dof, nelm), u_s4(max_dof, nelm) )
            allocate( stiff_term(max_dof,nelm), flux_term(max_dof,nelm) )
            allocate( viscous_integral(max_dof,nelm), viscous_flux(max_dof,nelm) )

            ! ! ============================== START TIME LOOP ===============================================
            dof_accumulated = 0.0d0
            
            do istep = ista, iend
                  ttime = dt * dble(istep)
                  ! if (mod(istep, 1000) == 0) then
                  !       write(6, '(a,I0,a,F12.6)') 'Time Step: ', istep, ' Time: ', ttime
                  ! end if
                  current_dof = dble(sum(dof)) 
                  dof_accumulated = dof_accumulated + current_dof
                  averaged_dof = dof_accumulated / dble(istep - ista + 1)

                  ! --- Step 0: Solve Auxiliary Equation for q ---
                  call solve_aux_q(u_p, q_p)

                  ! ! --- Strong Stability Preserving Runge-Kutta 3rd order (SSP-RK3) ------------------------------------
                  ! ! Stage 1
                  ! call solve_main(u_p, q_p, rhs_0)
                  ! u_1 = u_p + dt * rhs_0

                  ! ! Stage 2
                  ! call solve_aux_q(u_1, q_p)
                  ! call solve_main(u_1, q_p, rhs_1)
                  ! u_2 = (3.0d0/4.0d0) * u_p + (1.0d0/4.0d0) * u_1 + (1.0d0/4.0d0) * dt * rhs_1
            
                  ! ! Stage 3
                  ! call solve_aux_q(u_2, q_p)
                  ! call solve_main(u_2, q_p, rhs_2) 
                  ! u_p = (1.0d0/3.0d0) * u_p + (2.0d0/3.0d0) * u_2 + (2.0d0/3.0d0) * dt * rhs_2
                  ! -----------------------------------------------------------------------------------------

                  ! --- SSP Runge-Kutta (s=5, k=4) Scheme ------------------------------------

                  ! === Stage 1: Calculate u^(1) ===
                  call solve_main(u_p, q_p, rhs_curr) 
                  u_s1 = u_p + 0.39175222700392d0 * dt * rhs_curr

                  ! === Stage 2: Calculate u^(2) ===
                  call solve_aux_q(u_s1, q_p)
                  call solve_main(u_s1, q_p, rhs_curr)
                  u_s2 = 0.44437049406734d0 * u_p + &
                         0.55562950593266d0 * u_s1 + &
                         0.36841059262959d0 * dt * rhs_curr

                  ! === Stage 3: Calculate u^(3) ===
                  call solve_aux_q(u_s2, q_p)
                  call solve_main(u_s2, q_p, rhs_curr)
                  u_s3 = 0.62010185138540d0 * u_p + &
                         0.37989814861460d0 * u_s2 + &
                         0.25189177424738d0 * dt * rhs_curr

                  ! === Stage 4: Calculate u^(4) ===
                  call solve_aux_q(u_s3, q_p)
                  call solve_main(u_s3, q_p, rhs_save) ! <--- Save to rhs_save
                  u_s4 = 0.17807995410773d0 * u_p + &
                         0.82192004589227d0 * u_s3 + &
                         0.54497475021237d0 * dt * rhs_save

                  ! === Stage 5: Calculate u^(n+1) ===
                  call solve_aux_q(u_s4, q_p)
                  call solve_main(u_s4, q_p, rhs_curr)
                  u_p = 0.00683325884039d0 * u_p + &
                        0.51723167208978d0 * u_s2 + &
                        0.12759831133288d0 * u_s3 + &
                        0.34833675773694d0 * u_s4 + &
                        dt * ( 0.08460416338212d0 * rhs_save + &   ! L(u3) component
                               0.22600748319395d0 * rhs_curr )     ! L(u4) component
! ---------------------------------------------------------------------------------------

                  ! --- Update solution at nodes (u_p >> ue) ------------------------------------------------           
                  call update_solution(u_p, ue, .true.)

                  if (maxval(abs(ue)) > 1.0d20 .or. any(ue /= ue)) then
                        write(*,*) 
                        write(*,*) '!!! WARNING: Solution Diverged at Case:', icase
                        write(*,*) '!!! Simulation skipped remaining steps for this case.'
                        write(*,*) '!!! Step:', istep, ' Time:', ttime
                        
                        l2_error_break = -1.0d0   
                        linf_error_break = -1.0d0
                        
                        exit
                  end if

                  ! --- Adaptive process (Optional) ----------------------------------------------------------
                  call sensor_calc_hybrid(mark_flag)
                  call adapt_mesh(mark_flag)
                  ! -------------------------------------------------------------------------------------------
                  
                  call calc_l2_norm(ttime, current_l2_error)
                  call calc_linf_norm(ttime, current_linf_error)

                  write(50, '(E16.8, 1X, E16.8, 1X, E16.8)') ttime, current_l2_error, current_linf_error

                  call output
            end do
            ! ============================== END TIME LOOP ===============================================
           
            call calc_linf_norm(ttime, current_linf_error)

            close(50)
            ! deallocate( u_1, u_2, rhs_0, rhs_1, rhs_2 )
            deallocate( rhs_curr, rhs_save )
            deallocate( u_s1, u_s2, u_s3, u_s4 )
            deallocate( qe, q_p, u_p, ue, nc, xx, nfbc, p_order, dof )
            deallocate( xi_hat, weight, jac, Mass, inv_Mass_diag, phi, dphi, ddphi, phi_vec )
            deallocate( flux_term, stiff_term )
            deallocate( viscous_integral, viscous_flux )
            deallocate( stiff_matrix )
            deallocate( mark_flag, err_vals)
           
            call CPU_TIME(end_time)
           
            write(99, '(E20.12, 1X, E20.12, 1X, E20.12, 1X, F15.6, 1X, E20.12)') &
                  dlength/nelm, l2_error_break, linf_error_break, end_time - begin_time, averaged_dof
      
            write(*,'(a,f15.6,a)') 'Time of operation was ' , end_time - begin_time, ' seconds'
            write(*,*) 'main program end!'

      end do   
      close(99)
      write(*,*) 'All cases finished. See ../res/convergence_summary.dat'

contains

!
subroutine datain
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
      read(10,*) max_p
      read(10,*) Reynolds_number
      nu = 1.0d0 / dble(Reynolds_number)
      read(10,*) d_param
      close (10)

      ! Generate the Mesh
      dlength = x_R - x_L
      ddl = dble(dlength/nelm)
      nnode = nelm 
      
      allocate ( xx(0:nnode) )
      xx(0) = x_L
      do i = 1, nnode
            xx(i) = xx(i-1) + ddl
      end do

      allocate ( nc(2,nelm) )
      do m = 1, nelm
            nc(1,m) = m-1 ! Left
            nc(2,m) = m   ! Right
      end do

      allocate ( p_order(nelm) )
      do m = 1, nelm
            p_order(m) = initial_p_order
      end do

      allocate ( dof(nelm) )
      do m = 1, nelm
            dof(m) = p_order(m) + 1
      end do

      max_p = max_p   
      max_dof = max_p + 1

      ifbc = 2
      allocate ( nfbc(ifbc) )

      allocate ( u_p(max_dof,nelm) )
      allocate ( ue(2,nelm) )
      u_p(:,:) = 0.0d0
      ue(:,:) = 0.0d0

      allocate ( q_p(max_dof,nelm) )
      allocate ( qe(2,nelm) )
      q_p = 0.0d0
      qe = 0.0d0

end subroutine datain
!
subroutine set_int_points
      use dimdata
      implicit none
      integer :: m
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

      allocate ( xi_hat(mgp), weight(mgp), jac(nelm) )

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
      
      do m = 1, nelm
            jac(m) = (xx(nc(2,m)) - xx(nc(1,m))) / 2.0d0
      end do
end subroutine set_int_points
!
subroutine set_basis
      use dimdata
      implicit none
      integer :: i, m, igp
      
      allocate(phi(0:max_p,mgp,nelm), dphi(0:max_p,mgp,nelm), ddphi(0:max_p,mgp,nelm), phi_vec(2,max_dof,nelm) )
      do m = 1, nelm
            do igp = 1, mgp
                  ! Legendre Basis function
                  phi(0,igp,m) = 1.0d0
                  if (max_p >= 1) phi(1,igp,m) = xi_hat(igp)
                  if (max_p >= 2) phi(2,igp,m) = 0.5d0*(3.0d0*xi_hat(igp)**2-1.0d0)
                  if (max_p >= 3) phi(3,igp,m) = 0.5d0*(5.0d0*xi_hat(igp)**3-3.0d0*xi_hat(igp))
                  if (max_p >= 4) phi(4,igp,m) = (1.0d0/8.0d0)*(35.0d0*xi_hat(igp)**4-30.0d0*xi_hat(igp)**2+3.0d0)
                  if (max_p >= 5) phi(5,igp,m) = (1.0d0/8.0d0)*(63.0d0*xi_hat(igp)**5-70.0d0*xi_hat(igp)**3+15.0d0*xi_hat(igp))
                  ! Derivative
                  dphi(0,igp,m) = 0.0d0
                  if (max_p >= 1) dphi(1,igp,m) = 1.0d0
                  if (max_p >= 2) dphi(2,igp,m) = 3.0d0*xi_hat(igp)
                  if (max_p >= 3) dphi(3,igp,m) = 0.5d0*(15.0d0*xi_hat(igp)**2-3.0d0)
                  if (max_p >= 4) dphi(4,igp,m) = (1.0d0/8.0d0)*(140.0d0*xi_hat(igp)**3-60.0d0*xi_hat(igp))
                  if (max_p >= 5) dphi(5,igp,m) = (1.0d0/8.0d0)*(315.0d0*xi_hat(igp)**4-210.0d0*xi_hat(igp)**2+15.0d0)
                  ! 2nd Derivative
                  ddphi(0,igp,m) = 0.0d0
                  if (max_p >= 1) ddphi(1,igp,m) = 0.0d0
                  if (max_p >= 2) ddphi(2,igp,m) = 3.0d0
                  if (max_p >= 3) ddphi(3,igp,m) = 15.0d0*xi_hat(igp)
                  if (max_p >= 4) ddphi(4,igp,m) = (1.0d0/8.0d0)*(420.0d0*xi_hat(igp)**2-60.0d0)
                  if (max_p >= 5) ddphi(5,igp,m) = (1.0d0/8.0d0)*(1260.0d0*xi_hat(igp)**3-420.0d0*xi_hat(igp))
            end do
            ! plus-minus vector
            do i = 1, max_dof
                  phi_vec(1,i,m) = (-1.0d0)**(i-1) ! Left
                  phi_vec(2,i,m) = 1.0d0           ! Right           
            end do
      end do
end subroutine set_basis
!
subroutine mak_Mass
      use dimdata
      implicit none
      integer :: i, j, m, igp

      allocate ( Mass(max_dof,max_dof,nelm) )
      Mass = 0.0d0
      do m = 1, nelm
            do igp = 1, mgp
                  do j = 1, max_dof
                        do i = 1, max_dof
                              Mass(i,j,m) = Mass(i,j,m) + phi(i-1,igp,m) * phi(j-1,igp,m) * jac(m) * weight(igp)
                        end do
                  end do
            end do
      end do

      allocate ( inv_Mass_diag(max_dof,nelm) )
      inv_Mass_diag = 0.0d0
      do m = 1, nelm
            do i = 1, max_dof
                  inv_Mass_diag(i,m) = 1.0d0 / Mass(i,i,m)
            end do
      end do
end subroutine mak_Mass
!
subroutine mak_stiff_matrix
      use dimdata
      implicit none
      integer :: i, j, m, igp

      allocate ( stiff_matrix(max_dof,max_dof,nelm) )
      stiff_matrix = 0.0d0
      do m = 1, nelm
            do igp = 1, mgp
                  do j = 1, max_dof
                        do i = 1, max_dof
                              stiff_matrix(i,j,m) = stiff_matrix(i,j,m) + dphi(i-1,igp,m) * phi(j-1,igp,m) * weight(igp)
                        end do
                  end do
            end do
      end do
end subroutine mak_stiff_matrix
!
subroutine set_initial_condition
      use dimdata
      implicit none
      integer :: i, m, igp
      double precision :: x_phys, u_val_at_qp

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
subroutine solve_aux_q(u_in, q_out)
      use dimdata
      implicit none
      double precision, intent(in) :: u_in(:,:)
      double precision, intent(out) :: q_out(:,:)
      
      integer :: i, m
      double precision :: u_hat_R, u_hat_L
      double precision, allocatable :: rhs_vec(:), rhs_1st(:), rhs_2nd(:)

      allocate(rhs_vec(max_dof), rhs_1st(max_dof), rhs_2nd(max_dof))

      call update_solution(u_in, ue, .true.)

      rhs_vec = 0.0d0; rhs_1st = 0.0d0; rhs_2nd = 0.0d0
      do m = 1, nelm
            
            ! 1. Volume Term:
            rhs_1st = sqrt(nu) * matmul(stiff_matrix(:,:,m), u_in(:,m))

            ! ========= Alternating Fluxes for u ========================
            ! u_hat = Left value (Upwind-like choice for u)
            if (m == nelm) then
                  u_hat_R = 0.0d0       ! Dirichlet BC: u(x_R) = 0
            else
                  u_hat_R = ue(2, m)
            end if
            if (m == 1) then
                  u_hat_L = 0.0d0       ! [modified] Dirichlet BC: u(x_L) = 0
            else 
                  u_hat_L = ue(2, m-1)  
            end if
            ! ===========================================================

            ! ! ========= Central Fluxes for u ========================
            ! if (m == nelm) then
            !       u_hat_R = 0.0d0       ! Dirichlet BC: u(x_R) = 0
            ! else
            !       u_hat_R = 0.5d0 * ( ue(2, m) + ue(1,m+1) )
            ! end if
            ! if (m == 1) then
            !       u_hat_L = 0.0d0       ! [modified] Dirichlet BC: u(x_L) = 0
            ! else 
            !       u_hat_L = 0.5d0 * ( ue(2, m-1) + ue(1,m) ) 
            ! end if
            ! ! ===========================================================

            ! 2. Boundary Term: 
            do i = 1, dof(m)
                  rhs_2nd(i) = sqrt(nu) * ( u_hat_R * phi_vec(2,i,m) - u_hat_L * phi_vec(1,i,m) )
            end do

            ! Total RHS
            rhs_vec = rhs_2nd - rhs_1st

            do i = 1, dof(m)
                  q_out(i,m) = rhs_vec(i) * inv_Mass_diag(i,m)
            end do
      end do
 
      deallocate(rhs_vec, rhs_1st, rhs_2nd)
end subroutine solve_aux_q
!
subroutine solve_main(u_p_in, q_p_in, rhs_out) 
      use dimdata
      implicit none
      double precision, intent(in) :: u_p_in(:,:), q_p_in(:,:) 
      double precision, intent(out) :: rhs_out(:,:)
      
      integer :: i, j, m, igp
      double precision :: q_val, q_hat_R, q_hat_L, alpha
      double precision :: u_val_qp, f_val_qp
      double precision :: u_left, u_right
      double precision :: f_L, f_R, f_hat_L, f_hat_R

      stiff_term = 0.0d0
      do m = 1, nelm
            do igp = 1, mgp
                  u_val_qp = 0.0d0
                  do j = 1, dof(m)
                        u_val_qp = u_val_qp + u_p_in(j,m) * phi(j-1,igp,m)
                  end do
                  f_val_qp = 0.5d0 * u_val_qp**2
                  do i = 1, dof(m)
                        stiff_term(i,m) = stiff_term(i,m) + &
                                           f_val_qp * dphi(i-1,igp,m) * weight(igp)
                  end do
            end do
      end do

      call update_solution(q_p_in, qe, .false.)    ! q_p >> qe
      
      flux_term = 0.0d0; viscous_integral = 0.0d0; viscous_flux = 0.0d0
      do m = 1, nelm
      !================ Local Lax-Friedrichs ==========================================================
            if (m == 1) then
                  u_left = 0.0d0          ! [modified] Dirichlet BC u_left = 0
            else
                  u_left = ue(2, m-1)
            end if
            u_right = ue(1, m)            ! Right Neighbor Left
            
            f_L = 0.5d0 * u_left**2
            f_R = 0.5d0 * u_right**2
            alpha = max(abs(u_left), abs(u_right))

            f_hat_L = 0.5d0 * (f_L + f_R - alpha * (u_right - u_left))
      !================= Local Lax-Friedrichs ==========================================================
            u_left = ue(2, m)
            if (m == nelm) then
                  u_right = 0.0d0          ! [modified] Dirichlet BC u_right = 0
            else
                  u_right = ue(1, m+1)
            end if
            
            f_L = 0.5d0 * u_left**2
            f_R = 0.5d0 * u_right**2
            alpha = max(abs(u_left), abs(u_right))
            
            f_hat_R = 0.5d0 * (f_L + f_R - alpha * (u_right - u_left))
      !==================== Local Lax-Friedrichs ======================================================

            do i = 1, dof(m)
                  ! Term: [ f_hat * v ]
                  flux_term(i,m) = (f_hat_R * phi_vec(2,i,m)) - (f_hat_L * phi_vec(1,i,m))          
            
                  do igp = 1, mgp
                        q_val = 0.0d0
                        do j = 1, dof(m)
                              q_val = q_val + q_p_in(j,m) * phi(j-1,igp,m)
                        end do
                        ! Term: sqrt(nu) * integral( q * v_x )
                        viscous_integral(i,m) = viscous_integral(i,m) + sqrt(nu) * q_val * dphi(i-1,igp,m) * weight(igp)
                  end do
            end do

            ! ========= Alternating Fluxes for q ========================
            ! q_hat = Right value (Downwind-like choice for q, opposite to u)
            q_hat_L = qe(1, m)
            if (m == nelm) then
                  q_hat_R = qe(2, m)
            else
                  q_hat_R = qe(1, m+1)
            end if
            ! ===========================================================

            ! ========= Central Fluxes for q ========================
            ! if (m == nelm) then
            !       q_hat_R = qe(2, m)
            ! else
            !       q_hat_R = 0.5d0 * ( qe(2, m) + qe(1,m+1) ) - (1.0d0/ddl) * (ue(2,m)-ue(1,m+1))
            ! end if
            ! if (m == 1) then
            !       q_hat_L = qe(1, m)       
            ! else 
            !       q_hat_L = 0.5d0 * ( qe(2, m-1) + qe(1,m) ) - (1.0d0/ddl) * (ue(2,m-1)-ue(1,m))
            ! end if
            ! ===========================================================

            do i = 1, dof(m)
                  ! Term: sqrt(nu) * [ q_hat * v ]
                  viscous_flux(i,m) = sqrt(nu) * ( q_hat_R * phi_vec(2,i,m) - q_hat_L * phi_vec(1,i,m) )

                  ! Total RHS
                  rhs_out(i,m) = stiff_term(i,m) - flux_term(i,m) + viscous_flux(i,m) - viscous_integral(i,m) 
                  
                  ! Multiply by Inverse Mass Matrix
                  rhs_out(i,m) = rhs_out(i,m) * inv_Mass_diag(i,m)
            end do
      end do

end subroutine solve_main
!
subroutine update_solution(u_p_in, ue_out, enforce_bc)
      use dimdata
      implicit none
      double precision, intent(in) :: u_p_in(:,:)
      double precision, intent(out) :: ue_out(:,:)
      logical, intent(in) :: enforce_bc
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

      if (enforce_bc) then
            ue_out(1, 1) = 0.0d0    
            ue_out(2, nelm) = 0.0d0 
      end if
end subroutine update_solution
!
subroutine output
      use dimdata
      implicit none
      integer :: i, m
      character(len=64) :: fbase, fname_p1, fname_p2, fname_p3, fname_p4, fname_out
      logical :: output_snapshot
      double precision :: u_val, u_exact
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
                  u_exact = get_exact_solution( xx(nc(i,m)), ttime )
                  
                  write(20,'(E16.8, 1X, E16.8, 1X, E16.8, 1X, I4)') &
                  xx(nc(i,m)), u_val, u_exact, p_order(m)
            end do
            write(20,*) 
      end do
      write(20,*)
      write(20,*)
      close(20)

      output_snapshot = .false.
      fbase = ''

      if (istep == 0) then
            fbase = '../res/initial/output_initial_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == iend / 10) then
            fbase = '../res/10%/output_10%_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == 2 * iend / 10) then
            fbase = '../res/20%/output_20%_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == 4 * iend / 10) then
            fbase = '../res/40%/output_40%_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == 6 * iend / 10) then
            fbase = '../res/60%/output_60%_N' // trim(str_nelm)
            output_snapshot = .true.
      else if (istep == 8 * iend / 10) then
            fbase = '../res/80%/output_80%_N' // trim(str_nelm)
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

            open(31, file=fname_p1, status='replace')
            open(32, file=fname_p2, status='replace')
            open(33, file=fname_p3, status='replace')
            open(34, file=fname_p4, status='replace')

            write(31, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime
            write(32, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime
            write(33, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime
            write(34, '(A, I0, A, F12.6)') '# Step: ', istep, ' Time: ', ttime

            do m = 1, nelm
                  if (p_order(m) == 1) then
                        do i = 1, 2
                              u_exact = get_exact_solution(xx(nc(i,m)), ttime)
                              write(31,*) xx(nc(i,m)), ue(i,m), u_exact
                        end do
                        write(31,*)
                  else if (p_order(m) == 2) then
                        do i = 1, 2
                              u_exact = get_exact_solution(xx(nc(i,m)), ttime)
                              write(32,*) xx(nc(i,m)), ue(i,m), u_exact
                         end do
                        write(32,*)
                  else if (p_order(m) == 3) then
                        do i = 1, 2
                              u_exact = get_exact_solution(xx(nc(i,m)), ttime)
                              write(33,*) xx(nc(i,m)), ue(i,m), u_exact
                        end do
                        write(33,*)
                  else if (p_order(m) == 4) then
                        do i = 1, 2
                              u_exact = get_exact_solution(xx(nc(i,m)), ttime)
                              write(34,*) xx(nc(i,m)), ue(i,m), u_exact
                        end do
                        write(34,*)
                  end if
            end do

            close(31)
            close(32)
            close(33)
            close(34)
      endif
end subroutine output
!
subroutine sensor_calc_hybrid(mark_flag)
      use dimdata
      implicit none
      integer, intent(out) :: mark_flag(:)
      integer :: m, i, target_level
      double precision :: eps_max, threshold

      call calc_err_Solution_Jump(err_vals)
      eps_max = maxval(err_vals)

      if (eps_max < 1.0d-20) eps_max = 1.0d-20
      
      do m = 1, nelm
            target_level = 1    
            threshold = eps_max
            do i = 0, max_p - 1
                  if (err_vals(m) >= (eps_max / (d_param**(i+1))) ) then
                       target_level = max(1, max_p - i)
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
      
      allocate(face_jumps(0:nelm))
      face_jumps = 0.0d0, err_jump = 0.0d0

      do m = 1, nelm - 1
            face_jumps(m) = abs(ue(1, m+1) - ue(2, m))
      end do
      ! Periodic
      face_jumps(0) = abs(ue(1, 1) - ue(2, nelm))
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
            if (new_p < 1) new_p = 1
            if (new_p > max_p) new_p = max_p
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
      val = sin(pi * x)                       ! Example initial condition
end function get_initial_condition
!
function get_exact_solution(x, t) result(val)
      use dimdata
      implicit none
      double precision, intent(in) :: x, t
      double precision :: val
      
      integer :: n, k
      integer, parameter :: max_terms = 50      
      integer, parameter :: M_start = 500       
      double precision :: nu_param, z_arg
      double precision :: num, den, exp_term
      double precision :: term_n, term_d
      double precision :: r_ratio
      double precision :: In_over_I0(max_terms) ! I_n(z) / I_0(z) の値を格納
      
      nu_param = nu
      
      ! 論文 Eq.(31) に基づく Bessel関数の引数 z = 1 / (2 * pi * nu)
      z_arg = 1.0d0 / (2.0d0 * pi * nu_param)
      
      ! 変形Bessel関数の比 I_n(z)/I_0(z) を逆漸化式で計算
      ! 直接 I_n を計算するとオーバーフローするため、比率を用いて計算します
      ! 数学的には論文の式 (Eq.31) の分母・分子を I_0 で割ったものと等価です
      r_ratio = 0.0d0 
      
      do k = M_start, 1, -1
            r_ratio = 1.0d0 / ( (2.0d0 * dble(k) / z_arg) + r_ratio )
            if (k <= max_terms) then
                  In_over_I0(k) = r_ratio
            end if
      end do
      
      ! 比率の積を求めて In/I0 を計算
      do n = 2, max_terms
            In_over_I0(n) = In_over_I0(n) * In_over_I0(n-1)
      end do
            
      num = 0.0d0
      den = 1.0d0 
      
      do n = 1, max_terms
            ! 時間減衰項: exp( -n^2 * pi^2 * nu * t ) 
            exp_term = exp( -1.0d0 * dble(n)**2 * pi**2 * nu_param * t )
            
            ! 分子: sum( n * (In/I0) * sin(n*pi*x) * exp )
            term_n = dble(n) * In_over_I0(n) * sin(dble(n) * pi * x) * exp_term
            num = num + term_n
            
            ! 分母: 1 + 2 * sum( (In/I0) * cos(n*pi*x) * exp )
            ! (論文の D+E項を I0 で割った形に対応)
            term_d = 2.0d0 * In_over_I0(n) * cos(dble(n) * pi * x) * exp_term
            den = den + term_d
            
            ! 収束判定 (項が十分小さくなったら打ち切り)
            if (n > 50 .and. abs(term_n) < 1.0d-15 * abs(num)) exit
      end do
      
      ! 全体の係数: 4 * pi * nu 
      val = 4.0d0 * pi * nu_param * (num / den)

end function get_exact_solution
!
end program DG_solver