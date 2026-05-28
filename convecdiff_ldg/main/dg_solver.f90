module dimdata
	implicit none
! -- subroutine datain
      integer, allocatable :: nc(:,:)
	double precision, allocatable :: xx(:,:)
	integer :: nnode, nelm, nbdc
      integer :: p_max, p_ini, ie
      integer :: ista, iend, istep
      double precision, allocatable :: P_coef(:,:)
      double precision :: time, dt, d_param
      integer :: edge_count, n1, n2, n3, nA, nB, max_dof
      double precision, allocatable :: local_edge(:,:,:)
      integer, allocatable :: neighbor_element(:,:), neighbor_edge(:,:)
      double precision, allocatable :: jacmat(:,:,:), jac(:), inv_jac(:,:,:)
      double precision, allocatable :: nx(:,:), ny(:,:)
      double precision, allocatable :: bdc_val(:)
      integer, allocatable :: bdc_nodes(:,:), p_order(:), dof(:)

! -- subroutine set_vol_intpoints
      integer :: mgp
      double precision, allocatable :: xi_hat(:), eta_hat(:), weight(:)

! -- subroutine set_line_intpoints
      integer :: mgp_line
      double precision, allocatable :: s_hat(:), w_hat(:), jac_line(:,:)

! -- subroutine make_basisfunc
      double precision, allocatable :: phi(:,:), dphi(:,:,:), shp(:,:), dshp(:,:,:)
      double precision, allocatable :: shp_edge(:,:,:), phi_edge(:,:,:)
      integer :: igp_line, igp

! -- subroutine makeLHS
      double precision, allocatable :: masmat(:,:,:), inv_mass_diag(:,:)

! -- subroutine update_solution
	double precision, allocatable :: ue(:,:), up(:,:)

! -- subroutine solve_rhs
      double precision, allocatable :: vol_term(:,:), line_term(:,:), source_term(:,:)
      double precision :: alpha
      double precision, allocatable :: u_1(:,:), u_2(:,:), rhs_0(:,:), rhs_1(:,:), rhs_2(:,:)
      double precision, allocatable :: qp(:,:,:), qe(:,:,:)
      double precision :: kappa

! -- subroutine edge_value
      double precision, allocatable :: ue_edge(:,:,:), u_dg(:,:)
! -- subroutine sensor_calc_hybrid

! -- subroutine adapt_mesh
      integer, allocatable :: mark_flag(:)
      double precision, allocatable :: err_vals(:)

! -- 
      double precision :: phi_true, pi, omega
      

end module dimdata
!
!------------------------				 MAIN PROGRAM 			------------------------------
!
program main
	use dimdata
	implicit none
	double precision :: begin_time, end_time
      integer :: i, m
      integer :: required_degree, target_rule, achieved_degree
      integer :: required_line_points

	call CPU_TIME(begin_time)
      
      call datain
      
      allocate(u_1(max_dof, nelm), u_2(max_dof, nelm))
      allocate(rhs_0(max_dof, nelm), rhs_1(max_dof, nelm), rhs_2(max_dof, nelm))
      allocate(u_dg(3,nelm))

      required_degree = 3 * p_max + (p_max - 1)
      required_line_points = (3 * p_max + 1 + 1) / 2 

      target_rule = 1
      do
            call dunavant_degree(target_rule, achieved_degree)
            if (achieved_degree >= required_degree .or. target_rule == 20) exit
            target_rule = target_rule + 1
      end do
      print *, "2. Target rule determined: ", target_rule

      call set_vol_intpoints(target_rule)
      print *, "3. set_vol_intpoints finished. mgp = ", mgp

      call set_line_intpoints(required_line_points)
      print *, "4. set_line_intpoints finished. mgp_line = ", mgp_line

      allocate( phi(max_dof, mgp), dphi(max_dof, 2, mgp), shp(max_dof, mgp), dshp(max_dof, 2, mgp) )
      allocate( phi_edge(max_dof, mgp_line, 3), shp_edge(max_dof, mgp_line, 3) )
      allocate( ue(mgp, nelm), ue_edge(mgp_line, 3, nelm), qe(2, mgp, nelm) )
      
	call make_basisfunc 
      call makeLHS

      open(40, file='../txt_out/L2_error.dat', status='replace')
      write(40, '(A)') 'Step, Time, L2_Error'
      close(40)

      call set_initial_condition
      istep = 0; time = 0.0d0
      call output(istep, time)
      istep = ista

      do istep = ista, iend
            time = dt * dble(istep)
            if (MOD(istep, 10) == 0) then
                  write(6, '(a,I0,a,F12.6)') 'Time Step: ', istep, ' Time: ', time
                  call output(istep, time)
            end if

            ! if (istep == 1) then
            !       stop 
            !       ! write(6,*), "Stop program to check INITIAL Cond"
            ! endif

	      ! --- Strong Stability Preserving Runge-Kutta 3rd order (SSP-RK3) ------------------------------------
            ! Stage 1
            call solve_aux_q(up, qp)
            call solve_rhs(qp, up, rhs_0)
            u_1 = up + dt * rhs_0
            ! open(66, file='debug_stage1.dat', status='unknown')
            ! write(66,*) 'Stage 1: up and rhs_0'
            ! do i = 1, max_dof
            !       write(66,*) i, up(i,:), rhs_0(i,:)
            ! end do
            ! close(66)

            ! Stage 2
            call solve_aux_q(u_1, qp)
            call solve_rhs(qp, u_1, rhs_1)
            u_2 = (3.0d0/4.0d0) * up + (1.0d0/4.0d0) * u_1 + (1.0d0/4.0d0) * dt * rhs_1

            ! Stage 3
            call solve_aux_q(u_2, qp)
            call solve_rhs(qp, u_2, rhs_2) 
            up = (1.0d0/3.0d0) * up + (2.0d0/3.0d0) * u_2 + (2.0d0/3.0d0) * dt * rhs_2
            ! -----------------------------------------------------------------------------------------

            call update_solution(up, ue)
            call node_value(up, u_dg)

! --- Adaptive process (Optional) ----------------------------------------------------------
            call sensor_calc_hybrid()
            call adapt_mesh()
! -------------------------------------------------------------------------------------------

            if (ANY(ABS(u_dg) > 10.0d0**2)) then
                  write(*,*) '!!! Step:', istep, ' Time:', time
                  write(*,*) '!!! Unphysical solution detected. Terminating simulation.'                      
                  stop
            end if

      end do
      
	call CPU_TIME(end_time)

	write(*,'(a,f15.6,a)') 'Time of operation was ' , end_time - begin_time, ' seconds'
	write(*,*) 'main program end!'
!-------------------------------------------------------------------------------
contains
subroutine datain
      use dimdata
      implicit none
      integer :: i, j, k, ios, m
      integer :: total_parts
      character(len=256) :: buffer, mesfile, bdcfile, outfile, outfile_vtk, basisfile, inpfile
      double precision :: dx, dy, len_edge, x1, y1, x2, y2, x3, y3
      integer :: elm_id, elm_type, ntags, dummy

      open(9, file = '../data/file.dat', status = 'old' )
      read(9,'(a)') mesfile
      read(9,'(a)') basisfile
      read(9,'(a)') inpfile
      close(9)

      open(10, file = mesfile, status = 'old', action='read')

      do
            read(10, '(a)') buffer
            if (trim(buffer) == '$Nodes') exit
      end do

      read(10,*) nnode       ! Total Number of Nodes
      allocate( xx(2,nnode) )

      do i = 1, nnode
            read(10,*) dummy, xx(1,i), xx(2,i)
      end do

      read(10,*)             ! $EndNodes

      do
            read(10, '(a)', iostat=ios) buffer
            if (trim(buffer) == '$Elements') exit
            if (ios /= 0) stop 'Error: $Elements section not found.'
      end do

      read(10, *) total_parts
      print *, "Total entries in mesh file:", total_parts

      nelm = 0; nbdc = 0
      do k = 1, total_parts
            read(10, '(a)') buffer
            read(buffer, *) elm_id, elm_type, ntags
        
            select case (elm_type)
            case (1) 
                  nbdc = nbdc + 1
            case (2)
                  nelm = nelm + 1
            end select
      end do

      print *, "  - Domain Elements (Triangles):", nelm
      print *, "  - Boundary Elements (Edges):  ", nbdc

      open(12, file = inpfile, status = 'old', action='read')
      read(12,*) ista
      read(12,*) iend
      read(12,*) dt
      read(12,*) kappa
      read(12,*) p_ini
      read(12,*) p_max
      read(12,*) d_param
      close(12)
!
      max_dof = (p_max + 1) * (p_max + 2) / 2
!
      allocate( nc(3, nelm), jac(nelm), P_coef(max_dof, max_dof) )
      allocate( inv_jac(2,2,nelm), jacmat(2,2,nelm), local_edge(3,2,nelm), neighbor_element(3,nelm), neighbor_edge(3,nelm) )
      allocate( nx(3,nelm), ny(3,nelm), jac_line(3,nelm) )
      allocate( bdc_val(nbdc), bdc_nodes(2, nbdc) )
      allocate( up(max_dof, nelm) )
      allocate( vol_term(max_dof, nelm), line_term(max_dof, nelm) , source_term(max_dof, nelm))
      allocate( masmat(max_dof, max_dof, nelm), inv_mass_diag(max_dof, nelm) )
      allocate( dof(nelm) )
      allocate( p_order(nelm), mark_flag(nelm), err_vals(nelm) )
      allocate( qp(2,max_dof,nelm) )
      
      p_order(:) = p_ini; dof(:) = (p_ini + 1) * (p_ini + 2) / 2
      bdc_val(:) = 0.0d0 

      rewind(10)    
      do
            read(10, '(a)') buffer
            if (trim(buffer) == '$Elements') exit
      end do
      read(10, *) total_parts

      nelm = 0; nbdc = 0

      do k = 1, total_parts
            read(10, '(a)') buffer
            read(buffer, *) elm_id, elm_type, ntags

            select case (elm_type)
            case (1) 
                  nbdc = nbdc + 1
                  read(buffer, *) dummy, dummy, dummy, &
                              (dummy, i=1, ntags), &        ! ntag == 2
                              n1, n2
                  bdc_nodes(1,nbdc) = n1; bdc_nodes(2,nbdc) = n2

            case (2)
                  nelm = nelm + 1
                  read(buffer, *) dummy, dummy, dummy, &
                              (dummy, i=1, ntags), & 
                              n1, n2, n3

                  nc(1,nelm) = n1; nc(2,nelm) = n2; nc(3,nelm) = n3
            end select
      end do

      close(10)

      open(11, file = basisfile, status = 'old', action='read')
      P_coef = 0.0d0
      do i = 1, max_dof
            read(11, *) (P_coef(i, j), j = 1, i)
      end do      
      close(11)

      do m = 1, nelm
            edge_count = 0
            n1 = nc(1,m); n2 = nc(2,m); n3 = nc(3,m)
            
            edge_count = edge_count + 1
            local_edge(edge_count,1,m) = min(n1,n2); local_edge(edge_count,2,m) = max(n1,n2) ! 1

            edge_count = edge_count + 1
            local_edge(edge_count,1,m) = min(n2,n3); local_edge(edge_count,2,m) = max(n2,n3) ! 2

            edge_count = edge_count + 1
            local_edge(edge_count,1,m) = min(n3,n1); local_edge(edge_count,2,m) = max(n3,n1) ! 3
      end do
      
      neighbor_element(:,:) = 0; neighbor_edge(:,:) = 0
      do m = 1, nelm
            do i = 1, nelm
                  if (m == i) cycle
                  do j = 1, 3
                        do k = 1, 3
                              if (local_edge(j,1,m) == local_edge(k,1,i) .and. local_edge(j,2,m) == local_edge(k,2,i)) then
                                    neighbor_element(j,m) = i; neighbor_edge(j,m) = k
                              end if
                        end do
                  end do
            end do
      end do

      open(88, file='../debug/neighbor_info.dat', status='unknown')
      do m = 1, nelm
            write(88, '(i8, 3(i8, i8))') m, (neighbor_element(j,m), j=1,3)
      end do
      close(88)

      do m = 1, nelm
            x1 = xx(1,nc(1,m)); y1 = xx(2,nc(1,m))
            x2 = xx(1,nc(2,m)); y2 = xx(2,nc(2,m))
            x3 = xx(1,nc(3,m)); y3 = xx(2,nc(3,m))

            jacmat(1,1,m) = x2 - x1; jacmat(1,2,m) = x3 - x1
            jacmat(2,1,m) = y2 - y1; jacmat(2,2,m) = y3 - y1
            
            jac(m) = jacmat(1,1,m) * jacmat(2,2,m) - jacmat(1,2,m) * jacmat(2,1,m)
            
            if (jac(m) < 0.0d0) then
                  write(*,*) '!!! Warning: Negative Jacobian detected in element ', m
                  write(*,*) '!!! Check node ordering and mesh quality.'
            end if
            
            inv_jac(1,1,m) = jacmat(2,2,m) / jac(m); inv_jac(1,2,m) = -jacmat(1,2,m) / jac(m)
            inv_jac(2,1,m) = -jacmat(2,1,m) / jac(m); inv_jac(2,2,m) = jacmat(1,1,m) / jac(m)

            do ie = 1, 3
                  if (ie == 3) then
                        nA = nc(ie-2,m); nB = nc(ie,m)
                  else
                        nA = nc(ie+1,m); nB = nc(ie,m)
                  end if

                  dx = xx(1,nA) - xx(1,nB);  dy = xx(2,nA) - xx(2,nB)
                  len_edge = sqrt(dx**2 + dy**2)
                  nx(ie,m) = dy / len_edge;  ny(ie,m) = -dx / len_edge
                  jac_line(ie,m) = len_edge / 2.0d0
            enddo
      enddo

end subroutine datain
! -------------------------------------------------------------------------------
subroutine get_exact_and_source(x, y, t, kappa_val, u_ex, s_val)
      use dimdata
      implicit none
      double precision, intent(in) :: x, y, t, kappa_val
      double precision, intent(out) :: u_ex, s_val
      double precision :: dphi_dt, dphi_dx, dphi_dy, laplacian
      double precision :: ax, ay
      
      ax = 1.0d0
      ay = 1.0d0
      
      ! u_ex = sin(2.0d0 * pi * x) * sin(2.0d0 * pi * y) * cos(omega * t)
      ! dphi_dt = -omega * sin(2.0d0 * pi * x) * sin(2.0d0 * pi * y) * sin(omega * t)
      ! dphi_dx = 2.0d0 * pi * cos(2.0d0 * pi * x) * sin(2.0d0 * pi * y) * cos(omega * t)
      ! dphi_dy = 2.0d0 * pi * sin(2.0d0 * pi * x) * cos(2.0d0 * pi * y) * cos(omega * t)
      ! laplacian = -8.0d0 * pi**2 * u_ex

      u_ex = sin(4.0d0 * pi * x) * sin(4.0d0 * pi * y) * cos(omega * t)
      dphi_dt = -omega * sin(4.0d0 * pi * x) * sin(4.0d0 * pi * y) * sin(omega * t)
      dphi_dx = 4.0d0 * pi * cos(4.0d0 * pi * x) * sin(4.0d0 * pi * y) * cos(omega * t)
      dphi_dy = 4.0d0 * pi * sin(4.0d0 * pi * x) * cos(4.0d0 * pi * y) * cos(omega * t)
      laplacian = -32.0d0 * pi**2 * u_ex
      
      s_val = dphi_dt + (ax * dphi_dx + ay * dphi_dy) - kappa_val * laplacian
end subroutine get_exact_and_source
!
subroutine output(step, current_time)
      use dimdata
      implicit none
      integer, intent(in) :: step
      double precision, intent(in) :: current_time
      
      character(len=256) :: file_cont, file_disc, file_txt, file_vtk
      integer :: i, m, node_id
      double precision :: rel_err, l2_error, x_g, y_g, u_h, s_dummy
      
      write(file_disc, '(a,i5.5,a)') '../vtk_disc/result_disc_', step, '.vtk'
      write(file_txt,  '(a,i5.5,a)') '../txt_out/result_', step, '.txt'

      open(22, file=trim(file_disc), status='unknown')
      write(22, '(a)') '# vtk DataFile Version 3.0'
      write(22, '(a,f12.6)') 'Discontinuous DG Output at time = ', current_time
      write(22, '(a)') 'ASCII'
      write(22, '(a)') 'DATASET UNSTRUCTURED_GRID'
      
      write(22, '(a,i8,a)') 'POINTS ', nelm * 3, ' float'
      do m = 1, nelm
            do i = 1, 3
                  node_id = nc(i,m)
                  write(22, '(3e15.6)') xx(1,node_id), xx(2,node_id), 0.0d0
            end do
      end do
      
      write(22, '(a,i8,i8)') 'CELLS ', nelm, nelm * 4
      do m = 1, nelm
            write(22, '(4i8)') 3, (m-1)*3, (m-1)*3+1, (m-1)*3+2
      end do
      
      write(22, '(a,i8)') 'CELL_TYPES ', nelm
      do m = 1, nelm
            write(22, '(i8)') 5
      end do
      
      write(22, '(a,i8)') 'POINT_DATA ', nelm * 3
      write(22, '(a)') 'SCALARS u float 1'
      write(22, '(a)') 'LOOKUP_TABLE default'
      do m = 1, nelm
            do i = 1, 3
                  write(22, '(e15.6)') u_dg(i,m)
            end do
      end do

      write(22, '(a)') 'SCALARS u_exact float 1'
      write(22, '(a)') 'LOOKUP_TABLE default'
      do m = 1, nelm
            do i = 1, 3
                  node_id = nc(i,m)
                  call get_exact_and_source(xx(1,node_id), xx(2,node_id), current_time, kappa, phi_true, s_dummy)                  
                  write(22, '(e15.6)') phi_true
            end do
      end do

      write(22, '(a)') 'SCALARS relative_error float 1'
      write(22, '(a)') 'LOOKUP_TABLE default'
      do m = 1, nelm
            do i = 1, 3
                  node_id = nc(i,m)
                  call get_exact_and_source(xx(1,node_id), xx(2,node_id), current_time, kappa, phi_true, s_dummy)                  
                  rel_err = abs(u_dg(i,m) - phi_true) / max(abs(phi_true), 1.0d-12)
                  write(22, '(e15.6)') rel_err
            end do
      end do
      close(22)

      open(23, file=trim(file_txt), status='unknown')
      write(23, '(a)') 'Element, LocalNode, GlobalNode, x, y, u_disc, p_degree'
      do m = 1, nelm
            do i = 1, 3
                  node_id = nc(i,m)
                  write(23, '(3i8, 3e15.6, i8)') m, i, node_id, xx(1,node_id), xx(2,node_id), u_dg(i,m), p_order(m)
            end do
      end do
      close(23)
      
      write(file_vtk, '(a,i5.5,a)') '../vtk_pmap/result_pmap_', step, '.vtk'
      
      open(30, file=trim(file_vtk), status='unknown')
      write(30, '(a)') '# vtk DataFile Version 3.0'
      write(30, '(a)') 'DG Simulation Output'
      write(30, '(a)') 'ASCII'
      write(30, '(a)') 'DATASET UNSTRUCTURED_GRID'

      write(30, '(a, i8, a)') 'POINTS ', nnode, ' float'
      do i = 1, nnode
            write(30, '(3e15.6)') xx(1,i), xx(2,i), 0.0d0
      end do

      write(30, '(a, i8, i8)') 'CELLS ', nelm, nelm * 4
      do m = 1, nelm
            write(30, '(4i8)') 3, nc(1,m)-1, nc(2,m)-1, nc(3,m)-1
      end do

      write(30, '(a, i8)') 'CELL_TYPES ', nelm
      do m = 1, nelm
            write(30, '(i8)') 5
      end do

      write(30, '(a, i8)') 'CELL_DATA ', nelm
      write(30, '(a)') 'SCALARS p_degree int 1'
      write(30, '(a)') 'LOOKUP_TABLE default'
      do m = 1, nelm
            write(30, '(i8)') p_order(m)
      end do
      close(30)

      l2_error = 0.0d0
      do m = 1, nelm
            do igp = 1, mgp
                  x_g = jacmat(1,1,m) * xi_hat(igp) + jacmat(1,2,m) * eta_hat(igp) + xx(1,nc(1,m))
                  y_g = jacmat(2,1,m) * xi_hat(igp) + jacmat(2,2,m) * eta_hat(igp) + xx(2,nc(1,m))

                  call get_exact_and_source(x_g, y_g, current_time, kappa, phi_true, s_dummy)
                  u_h = 0.0d0                  
                  do i = 1, dof(m)
                        u_h = u_h + up(i,m) * shp(i,igp)
                  end do
                  
                  l2_error = l2_error + (u_h - phi_true)**2 * jac(m) * weight(igp)
            end do
      end do
      l2_error = sqrt(l2_error)

      open(40, file='../txt_out/L2_error.dat', position='append', status='unknown')
      write(40, '(I8, 2E15.6)') step, current_time, l2_error
      close(40)

end subroutine output
!
subroutine set_vol_intpoints(rule)
      use dimdata
      implicit none
      integer, intent(in) :: rule
      integer :: order_num, i
      double precision, allocatable :: xy(:,:), w(:)

      call dunavant_order_num(rule, order_num)
      mgp = order_num

      if (allocated(xi_hat)) deallocate(xi_hat)
      if (allocated(eta_hat)) deallocate(eta_hat)
      if (allocated(weight)) deallocate(weight)
      allocate( xi_hat(mgp), eta_hat(mgp), weight(mgp) )
      
      allocate( xy(2, mgp), w(mgp) )

      call dunavant_rule(rule, order_num, xy, w)

      do i = 1, mgp
            xi_hat(i)  = xy(1, i)
            eta_hat(i) = xy(2, i)
            weight(i)  = 0.5d0 * w(i) 
      end do

      deallocate(xy, w)
end subroutine set_vol_intpoints
!
subroutine set_line_intpoints(n_points)
      use dimdata
      implicit none
      integer, intent(in) :: n_points
      double precision, allocatable :: x_temp(:), w_temp(:)

      mgp_line = n_points

      if (allocated(s_hat)) deallocate(s_hat)
      if (allocated(w_hat)) deallocate(w_hat)
      allocate(s_hat(mgp_line), w_hat(mgp_line))
      
      allocate(x_temp(mgp_line), w_temp(mgp_line))

      call get_gauss_legendre(mgp_line, x_temp, w_temp)

      s_hat(:) = x_temp(:)
      w_hat(:) = w_temp(:)

      deallocate(x_temp, w_temp)
      
end subroutine set_line_intpoints
! -------------------------------------------------------------------------------
!
subroutine make_basisfunc
	use dimdata
	implicit none
      integer :: m, i, j
      double precision :: xi_e, eta_e
      
      phi(:,:) = 0.0d0; dphi(:,:,:) = 0.0d0; shp(:,:) = 0.0d0; dshp(:,:,:) = 0.0d0
      shp_edge(:,:,:) = 0.0d0; phi_edge(:,:,:) = 0.0d0	
! ---------------------------- basis functions on area -------------------------------------------------------------
	do igp = 1, mgp
            phi(1,igp) = 1.0d0
            dphi(1,1,igp) = 0.0d0; dphi(1,2,igp) = 0.0d0
            if (p_max >= 1) then
                  phi(2,igp) = xi_hat(igp)
                  phi(3,igp) = eta_hat(igp)
                  dphi(2,1,igp) = 1.0d0; dphi(2,2,igp) = 0.0d0
                  dphi(3,1,igp) = 0.0d0; dphi(3,2,igp) = 1.0d0
            endif
            
            if (p_max >= 2) then
                  phi(4,igp) = xi_hat(igp)**2
                  phi(5,igp) = xi_hat(igp)*eta_hat(igp)
                  phi(6,igp) = eta_hat(igp)**2
                  dphi(4,1,igp) = 2.0d0 * xi_hat(igp); dphi(4,2,igp) = 0.0d0
                  dphi(5,1,igp) = eta_hat(igp); dphi(5,2,igp) = xi_hat(igp)
                  dphi(6,1,igp) = 0.0d0; dphi(6,2,igp) = 2.0d0 * eta_hat(igp)
            endif
            
            if (p_max >= 3) then
                  phi(7,igp) = xi_hat(igp)**3
                  phi(8,igp) = xi_hat(igp)**2 * eta_hat(igp)
                  phi(9,igp) = xi_hat(igp) * eta_hat(igp)**2
                  phi(10,igp) = eta_hat(igp)**3
                  dphi(7,1,igp) = 3.0d0 * xi_hat(igp)**2; dphi(7,2,igp) = 0.0d0
                  dphi(8,1,igp) = 2.0d0 * xi_hat(igp) * eta_hat(igp); dphi(8,2,igp) = xi_hat(igp)**2
                  dphi(9,1,igp) = eta_hat(igp)**2; dphi(9,2,igp) = 2.0d0 * xi_hat(igp) * eta_hat(igp)
                  dphi(10,1,igp) = 0.0d0; dphi(10,2,igp) = 3.0d0 * eta_hat(igp)**2
            end if
            do i = 1, max_dof
                  do j = 1, i  
                        shp(i,igp) = shp(i,igp) + P_coef(i,j) * phi(j,igp)
                        
                        dshp(i,1,igp) = dshp(i,1,igp) + P_coef(i,j) * dphi(j,1,igp)
                        dshp(i,2,igp) = dshp(i,2,igp) + P_coef(i,j) * dphi(j,2,igp)
                  end do
            end do
      
      end do
! ---------------------------- basis functions on edges ------------------------------------------------------------- 
      do ie = 1, 3
            do igp_line = 1, mgp_line
                  select case (ie)
                  case (1)
                        xi_e = 0.5d0 * (1.0d0 + s_hat(igp_line))
                        eta_e = 0.0d0
                  case (2)
                        xi_e = 0.5d0 * (1.0d0 - s_hat(igp_line))
                        eta_e = 0.5d0 * (1.0d0 + s_hat(igp_line))
                  case (3)
                        xi_e = 0.0d0
                        eta_e = 0.5d0 * (1.0d0 - s_hat(igp_line))
                  end select
                  if (p_max >= 0) then
                        phi_edge(1, igp_line, ie) = 1.0d0
                  endif
                  
                  if (p_max >= 1) then
                        phi_edge(2, igp_line, ie) = xi_e
                        phi_edge(3, igp_line, ie) = eta_e
                  endif
                  
                  if (p_max >= 2) then
                        phi_edge(4, igp_line, ie) = xi_e**2
                        phi_edge(5, igp_line, ie) = xi_e * eta_e
                        phi_edge(6, igp_line, ie) = eta_e**2
                  endif
                  if (p_max >= 3) then
                        phi_edge(7, igp_line, ie) = xi_e**3
                        phi_edge(8, igp_line, ie) = xi_e**2 * eta_e
                        phi_edge(9, igp_line, ie) = xi_e * eta_e**2
                        phi_edge(10, igp_line, ie) = eta_e**3
                  end if
            
                  do i = 1, max_dof
                        do j = 1, i
                              shp_edge(i, igp_line, ie) = shp_edge(i, igp_line, ie) &
                                                  + P_coef(i, j) * phi_edge(j, igp_line, ie)
                        end do
                  end do
            end do
      end do            
! ----------------------------------------------------------------------------------------------------------------------
!
end subroutine make_basisfunc
!
subroutine set_initial_condition
      use dimdata
      implicit none
      integer :: m, i, k, node_id
      double precision :: u_exact, x_g, y_g, b_vec(max_dof)
      logical :: all_in
      double precision :: xc, yc, sigma, r2

      pi = acos(-1.0d0)
      omega = 2.0d0 * pi

      up(:,:) = 0.0d0
      do m = 1, nelm
            b_vec = 0.0d0
            do igp = 1, mgp
                  x_g = jacmat(1,1,m) * xi_hat(igp) + jacmat(1,2,m) * eta_hat(igp) + xx(1,nc(1,m))
                  y_g = jacmat(2,1,m) * xi_hat(igp) + jacmat(2,2,m) * eta_hat(igp) + xx(2,nc(1,m))

                  u_exact = sin(4.0d0 * pi * x_g) * sin(4.0d0 * pi * y_g)
                  ! u_exact = sin(2.0d0 * pi * x_g) * sin(2.0d0 * pi * y_g)

                  do i = 1, dof(m)
                        b_vec(i) = b_vec(i) + u_exact * shp(i,igp) * jac(m) * weight(igp)
                  end do
            end do
            do i = 1, dof(m)
                  up(i,m) = b_vec(i) * inv_mass_diag(i,m)
            end do
      enddo


      ! do m = 1, nelm
      !       x_g = 0.0d0; y_g = 0.0d0; b_vec = 0.0d0
      !       do igp = 1, mgp
      !             x_g = jacmat(1,1,m) * xi_hat(igp) + jacmat(1,2,m) * eta_hat(igp) + xx(1,nc(1,m))
      !             y_g = jacmat(2,1,m) * xi_hat(igp) + jacmat(2,2,m) * eta_hat(igp) + xx(2,nc(1,m))

      !             ! if ((x_g-0.5d0)**2 + (y_g-0.75d0)**2 <= 0.2d0**2) then
      !             !       u_exact = 1.0d0
      !             ! else
      !             !       u_exact = 0.0d0
      !             ! end if

      !             xc = 0.5d0; yc = 0.5d0
      !             sigma = 0.15d0

      !             r2 = (x_g - xc)**2 + (y_g - yc)**2
      !             u_exact = exp( -r2 / (2.0d0 * sigma**2) )

      !             do i = 1, max_dof
      !                   b_vec(i) = b_vec(i) + u_exact * shp(i,igp) * jac(m) * weight(igp)
      !             end do
      !       enddo

      !       up(:,m) = b_vec(:) * inv_mass_diag(:,m)
      ! end do

      ! u_exact = 1.0d0; up(:,:) = 0.0d0

      ! do m = 1, nelm
      !       all_in = .true.
      !       do k = 1, 3
      !             node_id = nc(k, m)
      !             if (.not. (xx(1, node_id) >= 0.35d0 .and. xx(1, node_id) <= 0.65d0 .and. &
      !                        xx(2, node_id) >= 0.35d0 .and. xx(2, node_id) <= 0.65d0)) then
      !                   all_in = .false.
      !                   exit
      !             end if
      !       end do

      !       if (all_in) then
      !             up(1, m) = u_exact / P_coef(1,1)
      !             if (max_dof > 1) then
      !                   do i = 2, max_dof
      !                         up(i, m) = 0.0d0
      !                   end do
      !             end if
      !       else
      !             up(:, m) = 0.0d0
      !       end if
      ! end do

            open(77, file='../debug/initial_condition.dat', status='unknown')
      do m = 1, nelm
            write(77, '(I8, 100E15.7)') m, up(:,m)
      end do
      close(77)
!
      call update_solution(up, ue)
      call edge_value(up, ue_edge)
      call node_value(up, u_dg)
!
end subroutine set_initial_condition
! -------------------------------------------------------------------------------
subroutine makeLHS
      use dimdata
      implicit none
      integer :: m, i, j

      masmat = 0.0d0
      do m = 1, nelm
            do igp = 1, mgp
                  do j = 1, max_dof
                        do i = 1, max_dof
                              masmat(i,j,m) = masmat(i,j,m) + shp(i,igp) * shp(j,igp) * jac(m) * weight(igp)
                        end do
                  end do
            end do
      end do

      inv_mass_diag = 0.0d0
      do m = 1, nelm
            do i = 1, max_dof
                  inv_mass_diag(i,m) = 1.0d0 / masmat(i,i,m)
            end do
      end do
      
      open(99, file='../debug/massmatrix.dat', status='unknown')
      do m = 1, nelm
            write(99, '(A, I8)') 'Element: ', m
            do i = 1, max_dof
                  write(99, '(100E15.7)') (masmat(i,j,m), j=1, max_dof)
            end do
            write(99, *) 
      end do
      close(99)
      
end subroutine makeLHS
! ------------------------------------------------------------------------------
subroutine edge_value(up_in, ue_edge_out)
!
      use dimdata
      implicit none
      integer :: m, i
      double precision, intent(in) :: up_in(:,:)
      double precision, intent(out) :: ue_edge_out(:,:,:)

      ue_edge_out(:,:,:) = 0.0d0
      do m = 1, nelm
            do ie = 1, 3
                  do igp_line = 1, mgp_line
                        do i = 1, dof(m)
                              ue_edge_out(igp_line, ie, m) = ue_edge_out(igp_line, ie, m) + &
                                                            shp_edge(i, igp_line, ie) * up_in(i,m)
                        end do
                  end do
            end do
      end do
!
end subroutine edge_value
!
subroutine solve_aux_q(u_p, q_p)
      use dimdata
      implicit none
      double precision, intent(in) :: u_p(max_dof, nelm)
      double precision, intent(out) :: q_p(2, max_dof, nelm)
      integer :: m, i, j, iface, igp_vol, igp_edge, m_out, iface_out, igp_edge_out
      double precision :: u_val, u_minus, u_plus, u_hat
      double precision :: nx_e, ny_e
      double precision :: vol_term_x(max_dof), vol_term_y(max_dof)
      double precision :: line_term_x(max_dof), line_term_y(max_dof)
!
      call edge_value(u_p, ue_edge)

      q_p(:,:,:) = 0.0d0
      do m = 1, nelm
            vol_term_x = 0.0d0; vol_term_y = 0.0d0
            do igp_vol = 1, mgp
                  u_val = 0.0d0
                  do j = 1, dof(m)
                        u_val = u_val + u_p(j,m) * shp(j,igp_vol)
                  end do
                  
                  do i = 1, dof(m)

                        vol_term_x(i) = vol_term_x(i) + & 
                              u_val * (dshp(i,1,igp_vol)*inv_jac(1,1,m) + dshp(i,2,igp_vol)*inv_jac(2,1,m)) &
                                    * jac(m) * weight(igp_vol)
                        
                        vol_term_y(i) = vol_term_y(i) + &
                              u_val * (dshp(i,1,igp_vol)*inv_jac(1,2,m) + dshp(i,2,igp_vol)*inv_jac(2,2,m)) &
                                    * jac(m) * weight(igp_vol)
                  
                  end do
            end do
            
            line_term_x = 0.0d0; line_term_y = 0.0d0
            do iface = 1, 3
                  m_out = neighbor_element(iface, m)
                  iface_out = neighbor_edge(iface, m)
                  nx_e = nx(iface, m); ny_e = ny(iface, m)
                  
                  do igp_edge = 1, mgp_line
                        igp_edge_out = mgp_line - igp_edge + 1
                        u_minus = ue_edge(igp_edge, iface, m)

                        if (m_out == 0) then
                              u_plus = 0.0d0
                        else
                              u_plus = 0.0d0
                              do j = 1, dof(m_out)
                                    u_plus = u_plus + u_p(j, m_out) * shp_edge(j, igp_edge_out, iface_out)
                              end do
                        end if
                        
                        if (m_out == 0) then
                              u_hat = 0.0d0
                        else if (m < m_out) then
                              u_hat = u_minus
                        else
                              u_hat = u_plus
                        endif
                        
                        do i = 1, dof(m)
                              line_term_x(i) = line_term_x(i) &
                                                + u_hat * shp_edge(i, igp_edge, iface) * nx_e * jac_line(iface, m) * w_hat(igp_edge)
                              line_term_y(i) = line_term_y(i) &
                                                + u_hat * shp_edge(i, igp_edge, iface) * ny_e * jac_line(iface, m) * w_hat(igp_edge)
                        end do
                  end do
            end do
            
            do i = 1, dof(m)
                  q_p(1,i,m) = kappa * inv_mass_diag(i,m) * (line_term_x(i) - vol_term_x(i))
                  q_p(2,i,m) = kappa * inv_mass_diag(i,m) * (line_term_y(i) - vol_term_y(i))
            end do
      end do
end subroutine solve_aux_q
!
subroutine solve_rhs(qp_in, up_in, rhs_out)
!
      use dimdata
      implicit none
      integer :: i, m, j, ie_out, m_out, igp_line_out, igp_vol, iface
      double precision :: a_n, ax, ay, numflux, x_g, y_g, u_minus, u_plus, vx, vy, qn, qx, qy
      double precision :: qx_minus, qy_minus, qx_plus, qy_plus, qx_hat, qy_hat
      double precision :: dphi_dt, dphi_dx, dphi_dy, laplacian, s_val, tau
      double precision :: u_vel, v_vel
      double precision :: u_true
      double precision, intent(in) :: up_in(:,:), qp_in(:,:,:)
      double precision, intent(out) :: rhs_out(:,:)

      pi = acos(-1.0d0)
      omega = 2.0d0 * pi
      u_vel = 1.0d0  
      v_vel = 1.0d0

      call update_solution(up_in, ue)
      call update_gradient(qp_in, qe)
      call edge_value(up_in, ue_edge)

      vol_term(:,:) = 0.0d0; line_term(:,:) = 0.0d0; source_term(:,:) = 0.0d0; rhs_out(:,:) = 0.0d0
      s_val = 0.0d0

      do m = 1, nelm
            do igp = 1, mgp
                  x_g = jacmat(1,1,m) * xi_hat(igp) + jacmat(1,2,m) * eta_hat(igp) + xx(1,nc(1,m))
                  y_g = jacmat(2,1,m) * xi_hat(igp) + jacmat(2,2,m) * eta_hat(igp) + xx(2,nc(1,m))

                  call get_exact_and_source(x_g, y_g, time, kappa, phi_true, s_val)

                  do i = 1, dof(m)
                        vx = inv_jac(1,1,m)*dshp(i,1,igp) + inv_jac(2,1,m)*dshp(i,2,igp)
                        vy = inv_jac(1,2,m)*dshp(i,1,igp) + inv_jac(2,2,m)*dshp(i,2,igp)
                        qx = qe(1,igp,m); qy = qe(2,igp,m)
                        vol_term(i,m) = vol_term(i,m) + ((vx*ax + vy*ay) * ue(igp,m) - vx*qx - vy*qy) * jac(m) * weight(igp)

                        source_term(i,m) = source_term(i,m) + s_val * shp(i,igp) * jac(m) * weight(igp)
                  end do
            end do            
            do ie = 1, 3
                  if (ie == 3) then
                        nA = nc(1,m); nB = nc(3,m)
                  else
                        nA = nc(ie+1,m); nB = nc(ie,m)
                  end if

                  m_out = neighbor_element(ie, m); ie_out = neighbor_edge(ie, m)

                  do igp_line = 1, mgp_line
                        x_g = 0.5d0 * (1.0d0 - s_hat(igp_line)) * xx(1, nB) &
                              + 0.5d0 * (1.0d0 + s_hat(igp_line)) * xx(1, nA)
                        
                        y_g = 0.5d0 * (1.0d0 - s_hat(igp_line)) * xx(2, nB) &
                              + 0.5d0 * (1.0d0 + s_hat(igp_line)) * xx(2, nA)

                        ! ax = y_g - 0.5d0; ay = -(x_g - 0.5d0)
                        
                        ax = u_vel; ay = v_vel
                        a_n = ax * nx(ie,m) + ay * ny(ie,m)
                        igp_line_out = mgp_line - igp_line + 1
                        
                        ! if (m_out > 0) then
                        !       u_minus = ue_edge(igp_line, ie, m)
                        !       u_plus = ue_edge(igp_line_out, ie_out, m_out)
                        ! else
                        !       u_minus = ue_edge(igp_line, ie, m)
                        !       u_plus = 0.0d0
                        ! end if

                        if (m_out == 0) then
                              u_minus = ue_edge(igp_line, ie, m)
                              u_plus = 0.0d0
                        else
                              u_minus = ue_edge(igp_line, ie, m)
                              u_plus = ue_edge(igp_line_out, ie_out, m_out)
                        end if

                        alpha = abs(a_n)
                        numflux = 0.5d0 * a_n * (u_minus + u_plus) - 0.5d0 * alpha * (u_plus - u_minus)

                        qx_minus = 0.0d0; qy_minus = 0.0d0
                        do j = 1, dof(m)
                              qx_minus = qx_minus + qp_in(1,j,m) * shp_edge(j,igp_line,ie)
                              qy_minus = qy_minus + qp_in(2,j,m) * shp_edge(j,igp_line,ie)
                        end do

                        if (m_out == 0) then
                              qx_plus = qx_minus  
                              qy_plus = qy_minus
                        else
                              qx_plus = 0.0d0; qy_plus = 0.0d0
                              do j = 1, dof(m_out)
                                    qx_plus = qx_plus + qp_in(1,j,m_out) * shp_edge(j,igp_line_out,ie_out)
                                    qy_plus = qy_plus + qp_in(2,j,m_out) * shp_edge(j,igp_line_out,ie_out)
                              end do
                        end if
                        ! Alternating flux
                        if (m_out == 0) then
                              qx_hat = qx_minus; qy_hat = qy_minus
                        else 
                              if (m < m_out) then
                                    qx_hat = qx_plus; qy_hat = qy_plus
                              else
                                    qx_hat = qx_minus; qy_hat = qy_minus
                              end if
                        end if

                        tau = kappa / (2.0d0 * jac_line(ie,m)) 
                        qn = qx_hat * nx(ie,m) + qy_hat * ny(ie,m) + tau * (u_minus - u_plus)
                        ! qn = qx_hat * nx(ie,m) + qy_hat * ny(ie,m)

                        do i = 1, dof(m)
                              line_term(i,m) = line_term(i,m) &
                                    + shp_edge(i,igp_line,ie) * (numflux - qn) * jac_line(ie,m) * w_hat(igp_line)
                        end do
                  end do
	      end do
            
            rhs_out(:,m) = inv_mass_diag(:,m) * (vol_term(:,m) - line_term(:,m) + source_term(:,m))
      
      end do

      open(55, file='../debug/rhs.dat', status='unknown')
      do m = 1, nelm
            do i = 1, dof(m)
                  write(55,*) m, vol_term(i,m), line_term(i,m), rhs_out(i,m)
            end do
            write(55,*)
      end do
      close(55) 
!
end subroutine solve_rhs
!
subroutine update_solution(up_in, ue_out)
      use dimdata
      implicit none
      integer :: i, m
      double precision, intent(in) :: up_in(:,:)
      double precision, intent(out) :: ue_out(:,:)

      ue_out(:,:) = 0.0d0
      do m = 1, nelm
            do i = 1, dof(m)
                  do igp = 1, mgp
                        ue_out(igp,m) = ue_out(igp,m) + shp(i,igp) * up_in(i,m)                  
                  end do
            end do
      end do
end subroutine update_solution
!
subroutine update_gradient(qp_in, qe_out)
      use dimdata
      implicit none
      integer :: i, m
      double precision, intent(in) :: qp_in(:,:,:)
      double precision, intent(out) :: qe_out(:,:,:)

      qe_out = 0.0d0
      do m = 1, nelm
            do i = 1, dof(m)
                  do igp = 1, mgp
                        qe_out(1,igp,m) = qe_out(1,igp,m) + shp(i,igp) * qp_in(1,i,m)
                        qe_out(2,igp,m) = qe_out(2,igp,m) + shp(i,igp) * qp_in(2,i,m)                  
                  end do
            end do
      end do

end subroutine update_gradient
!
subroutine node_value(up_in, u_dg_out)
      use dimdata
      implicit none
      double precision, intent(in) :: up_in(:,:)
      double precision, intent(out) :: u_dg_out(:,:)
      
      integer :: m, k, i, j, node_id
      double precision :: xi, eta, val
      double precision :: phi_node(max_dof), shp_node(max_dof)
            
      u_dg_out(:,:) = 0.0d0

      do m = 1, nelm
            do k = 1, 3
                  if (k == 1) then
                        xi = 0.0d0; eta = 0.0d0
                  else if (k == 2) then
                        xi = 1.0d0; eta = 0.0d0
                  else
                        xi = 0.0d0; eta = 1.0d0
                  end if
                  
                  if (max_dof >= 1) then
                        phi_node(1) = 1.0d0
                  end if
                  if (max_dof >= 3) then
                        phi_node(2) = xi; phi_node(3) = eta
                  end if
                  if (max_dof >= 6) then
                        phi_node(4) = xi**2; phi_node(5) = xi * eta; phi_node(6) = eta**2
                  end if
                  
                  do i = 1, dof(m)
                        shp_node(i) = 0.0d0
                        do j = 1, i
                              shp_node(i) = shp_node(i) + P_coef(i,j) * phi_node(j)
                        end do
                  end do
                  
                  val = 0.0d0
                  do i = 1, dof(m)
                        val = val + shp_node(i) * up_in(i,m)
                  end do
                  
                  node_id = nc(k, m)
                  if (ANY(bdc_nodes == node_id)) then
                        u_dg_out(k, m) = 0.0d0
                  else
                        u_dg_out(k, m) = val
                  end if
            end do
      end do
      
end subroutine node_value
!
subroutine sensor_calc_hybrid()
      use dimdata
      implicit none
      integer :: m, i, target_level
      double precision :: eps_max, threshold

      call calc_err_Solution_Jump(err_vals, ue_edge)

      eps_max = 0.0d0
      eps_max = maxval(err_vals)

      if (eps_max < 1.0d-20) eps_max = 1.0d-20
      
      do m = 1, nelm
            target_level = 1    
            threshold = eps_max
            do i = 0, p_max - 1
                  if (err_vals(m) >= (eps_max / (d_param**(i+1))) ) then
                        target_level = max(1, p_max - i)
                        exit
                  end if
            end do
            mark_flag(m) = target_level
      end do
end subroutine sensor_calc_hybrid
!
subroutine calc_err_Solution_Jump(err_jump, ue_edge_in)
      use dimdata
      implicit none
      double precision, intent(out) :: err_jump(:)
      double precision, intent(in) :: ue_edge_in(:,:,:)
      integer :: m, ie_out, m_out, igp_line_out
      double precision :: u_minus, u_plus
!
      call edge_value(up, ue_edge)
!
      err_jump(:) = 0.0d0
      do m = 1, nelm
            do ie = 1, 3
                  m_out = neighbor_element(ie, m)
                  ie_out = neighbor_edge(ie, m)
                  do igp_line = 1, mgp_line
                        igp_line_out = mgp_line - igp_line + 1
                        if (m_out == 0) then
                              u_minus = ue_edge(igp_line, ie, m)
                              u_plus = 0.0d0
                        else
                              u_minus = ue_edge(igp_line, ie, m)
                              u_plus = ue_edge(igp_line_out, ie_out, m_out)
                        end if
                        err_jump(m) = err_jump(m) + ABS( (u_minus - u_plus) * jac_line(ie,m) ) * w_hat(igp_line)
                  enddo
            enddo
      enddo
!
end subroutine calc_err_Solution_Jump
!
subroutine adapt_mesh()
      use dimdata
      implicit none
      integer :: m, old_p, new_p, i, old_dof, new_dof
      
      do m = 1, nelm
            old_p = p_order(m)
            old_dof = dof(m)
            
            new_p = mark_flag(m)
            new_dof = (new_p + 1) * (new_p + 2) / 2

            if (new_p < 1) new_p = 1
            if (new_p > p_max) new_p = p_max
            if (new_p /= old_p) then
                  if (new_p < old_p) then
                        do i = new_dof + 1, old_dof
                              up(i, m) = 0.0d0
                        end do
                  elseif (new_p > old_p) then
                        do i = old_dof + 1, new_dof
                              up(i, m) = 0.0d0
                        end do
                  end if
                  p_order(m) = new_p
                  dof(m) = (p_order(m) + 1) * (p_order(m) + 2) / 2
            end if
      end do
end subroutine adapt_mesh
!
end program main