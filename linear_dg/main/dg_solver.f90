include '../../common/ssprk3.f90'
include '../../common/dg_debug.f90'
include '../../common/dg_settings.f90'
include '../../common/triangle_mesh.f90'
include '../../common/triangle_basis.f90'
include '../../common/dg_quadrature.f90'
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
      integer :: nA, nB, max_dof, output_stride
      logical :: debug_output

      integer, allocatable :: neighbor_element(:,:), neighbor_edge(:,:)
      double precision, allocatable :: jacmat(:,:,:), jac(:), inv_jac(:,:,:)
      double precision, allocatable :: nx(:,:), ny(:,:)

      integer, allocatable :: bdc_nodes(:,:), p_order(:), dof(:)

! -- subroutine set_vol_intpoints
      integer :: mgp
      double precision, allocatable :: xi_hat(:), eta_hat(:), weight(:)

! -- subroutine set_line_intpoints
      integer :: mgp_line
      double precision, allocatable :: s_hat(:), w_hat(:), jac_line(:,:)

! -- subroutine make_basisfunc
      double precision, allocatable :: shp(:,:), dshp(:,:,:), vertex_basis(:,:)
      double precision, allocatable :: shp_edge(:,:,:)
      integer :: igp_line, igp

! -- subroutine makeLHS
      double precision, allocatable :: masmat(:,:,:), inv_mass_diag(:,:)

! -- subroutine update_solution
	double precision, allocatable :: ue(:,:), up(:,:)

! -- subroutine solve_rhs
      double precision, allocatable :: vol_term(:,:), line_term(:,:)
      double precision :: alpha

! -- subroutine edge_value
      double precision, allocatable :: ue_edge(:,:,:), u_dg(:,:)
! -- subroutine sensor_calc_hybrid

! -- subroutine adapt_mesh
      integer, allocatable :: mark_flag(:)
      double precision, allocatable :: err_vals(:)
      

end module dimdata
!
!------------------------				 MAIN PROGRAM 			------------------------------
!
program main
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use triangle_basis, only: tabulate_basis, basis_values, vertex_xi, vertex_eta
      use ssprk3, only: step_rk3
      use dg_debug, only: write_mesh_debug, write_initial_debug, write_rhs_debug
      use dg_quadrature, only: triangle_rule, line_rule
	use dimdata
	implicit none
	double precision :: begin_time, end_time
      double precision, allocatable :: stage(:,:), rhs(:,:)
	call CPU_TIME(begin_time)
      
      call datain
      allocate(stage(max_dof,nelm), rhs(max_dof,nelm))
      allocate(u_dg(3,nelm))
      
      call triangle_rule(max(5, 2*p_max), xi_hat, eta_hat, weight)
      call line_rule(4, s_hat, w_hat)
      mgp = size(weight)
      mgp_line = size(w_hat)
      allocate(shp(max_dof,mgp), dshp(max_dof,2,mgp), shp_edge(max_dof,mgp_line,3))
      allocate(vertex_basis(max_dof,3), ue(mgp,nelm), ue_edge(mgp_line,3,nelm))
      call tabulate_basis(p_max, P_coef, xi_hat, eta_hat, s_hat, shp, dshp, shp_edge)
      call basis_values(p_max, P_coef, vertex_xi, vertex_eta, vertex_basis)
      call makeLHS
      call set_initial_condition
      if (debug_output) then
            call write_mesh_debug(neighbor_element, masmat)
            call write_initial_debug(up)
      end if

      istep = ista-1; time = 0.0d0
      call output(istep, time)
      do istep = ista, iend
            call step_rk3(up, time, dt, stage, rhs, spatial_rhs)
            time = dt * dble(istep - ista + 1)
            call edge_value(up, ue_edge)
            call sensor_calc_hybrid()
            call adapt_mesh()
            call update_solution(up, ue)
            call node_value(up, u_dg)
            if (.not. all(ieee_is_finite(up)) .or. any(abs(u_dg) > 2.0d0)) then
                  print *, 'Unphysical solution at step ', istep, ' time ', time
                  error stop 1
            end if
            if (mod(istep, output_stride) == 0 .or. istep == iend) then
                  write(*,'(a,I0,a,F12.6)') 'Time Step: ', istep, ' Time: ', time
                  call output(istep, time)
            end if
      end do
      
	call CPU_TIME(end_time)

	write(*,'(a,f15.6,a)') 'Time of operation was ' , end_time - begin_time, ' seconds'
	write(*,*) 'main program end!'
!-------------------------------------------------------------------------------
contains
subroutine spatial_rhs(state, stage_time, result)
      double precision, intent(in) :: state(:,:), stage_time
      double precision, intent(out) :: result(:,:)
      call solve_rhs(state, result)
      if (debug_output) call write_rhs_debug(dof, vol_term, line_term, result)
end subroutine

subroutine datain
      use dg_settings, only: read_time_settings
      use triangle_mesh, only: read_triangles, find_neighbors, triangle_geometry
      use dimdata
      implicit none
      integer :: unit, i, j, m
      integer, allocatable :: tags(:,:)
      character(512) :: mesfile, basisfile, inpfile

      open(newunit=unit, file='../data/file.dat', status='old', action='read')
      read(unit,'(a)') mesfile
      read(unit,'(a)') basisfile
      read(unit,'(a)') inpfile
      close(unit)
      call read_time_settings(inpfile, ista, iend, dt, p_ini, p_max, d_param, output_stride, debug_output)
      call read_triangles(mesfile, xx, nc, bdc_nodes, tags)
      nnode = size(xx,2)
      nelm = size(nc,2)
      nbdc = size(bdc_nodes,2)
      max_dof = (p_max+1)*(p_max+2)/2

      allocate(P_coef(max_dof,max_dof))
      open(newunit=unit, file=basisfile, status='old', action='read')
      P_coef = 0d0
      do i = 1, max_dof
            read(unit,*) P_coef(i,:i)
      end do
      close(unit)

      allocate(neighbor_element(3,nelm), neighbor_edge(3,nelm))
      call find_neighbors(nnode, nc, neighbor_element, neighbor_edge)

      allocate(jacmat(2,2,nelm), jac(nelm), inv_jac(2,2,nelm))
      allocate(nx(3,nelm), ny(3,nelm), jac_line(3,nelm))
      call triangle_geometry(xx, nc, jacmat, jac, inv_jac, nx, ny, jac_line)

      allocate(p_order(nelm), dof(nelm), mark_flag(nelm), err_vals(nelm))
      allocate(up(max_dof,nelm), vol_term(max_dof,nelm), line_term(max_dof,nelm))
      allocate(masmat(max_dof,max_dof,nelm), inv_mass_diag(max_dof,nelm))
      p_order = p_ini
      dof = (p_ini + 1)*(p_ini + 2)/2
end subroutine datain
! -------------------------------------------------------------------------------
!
subroutine output(step, current_time)
      use dimdata
      implicit none
      integer, intent(in) :: step
      double precision, intent(in) :: current_time
      
      character(len=256) :: file_cont, file_disc, file_txt, file_vtk
      integer :: i, m, node_id
      
      write(file_disc, '(a,i0.5,a)') '../vtk_disc/result_disc_', step, '.vtk'
      write(file_txt,  '(a,i0.5,a)') '../txt_out/result_', step, '.txt'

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
      close(22)

      open(23, file=trim(file_txt), status='unknown')
      write(23, '(a)') 'Element, LocalNode, GlobalNode, x, y, u_disc, p_order'
      do m = 1, nelm
            do i = 1, 3
                  node_id = nc(i,m)
                  write(23, '(3i8, 3e15.6, i8)') m, i, node_id, xx(1,node_id), xx(2,node_id), u_dg(i,m), p_order(m)
            end do
      end do
      close(23)
      
      write(file_vtk, '(a,i0.5,a)') '../vtk_pmap/result_pmap_', step, '.vtk'
      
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
      write(30, '(a)') 'SCALARS p_order int 1'
      write(30, '(a)') 'LOOKUP_TABLE default'
      do m = 1, nelm
            write(30, '(i8)') p_order(m)
      end do

      close(30)

end subroutine output
!
!
subroutine set_initial_condition
      use dimdata
      implicit none
      integer :: m, i, k, node_id
      double precision :: u_exact, x_g, y_g, b_vec(max_dof)
      logical :: all_in
      double precision :: xc, yc, sigma, r2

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

      u_exact = 1.0d0; up(:,:) = 0.0d0

      do m = 1, nelm
            all_in = .true.
            do k = 1, 3
                  node_id = nc(k, m)
                  if (.not. (xx(1, node_id) >= 0.35d0 .and. xx(1, node_id) <= 0.65d0 .and. &
                             xx(2, node_id) >= 0.65d0 .and. xx(2, node_id) <= 0.95d0)) then
                        all_in = .false.
                        exit
                  end if
            end do

            if (all_in) then
                  up(1, m) = u_exact / P_coef(1,1)
                  if (max_dof > 1) then
                        do i = 2, max_dof
                              up(i, m) = 0.0d0
                        end do
                  end if
            else
                  up(:, m) = 0.0d0
            end if
      end do


      call update_solution(up, ue)
      call edge_value(up, ue_edge)
      call node_value(up, u_dg)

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
      
      
end subroutine makeLHS
! ------------------------------------------------------------------------------
subroutine edge_value(up_in, ue_edge_out)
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

end subroutine edge_value
!
subroutine solve_rhs(up_in, rhs_out)
!
      use dimdata
      implicit none
      integer :: i, m, ie_out, m_out, igp_line_out
      double precision :: a_n, ax, ay, numflux, x_g, y_g, u_minus, u_plus, vx, vy
      double precision, intent(in) :: up_in(:,:)
      double precision, intent(out) :: rhs_out(:,:)

      call update_solution(up_in, ue)
      call edge_value(up_in, ue_edge)

      vol_term(:,:) = 0.0d0; line_term(:,:) = 0.0d0; rhs_out(:,:) = 0.0d0

      do m = 1, nelm
            do igp = 1, mgp
                  x_g = jacmat(1,1,m) * xi_hat(igp) + jacmat(1,2,m) * eta_hat(igp) + xx(1,nc(1,m))
                  y_g = jacmat(2,1,m) * xi_hat(igp) + jacmat(2,2,m) * eta_hat(igp) + xx(2,nc(1,m))
                  
                  ! ax = y_g - 0.5d0; ay = -(x_g - 0.5d0)
                  
                  ax = 0.0d0; ay = -0.5d0

                  do i = 1, dof(m)
                        vx = 0.0d0; vy = 0.0d0
                        
                        vx = inv_jac(1,1,m)*dshp(i,1,igp) + inv_jac(2,1,m)*dshp(i,2,igp)
                        vy = inv_jac(1,2,m)*dshp(i,1,igp) + inv_jac(2,2,m)*dshp(i,2,igp)
                        vol_term(i,m) = vol_term(i,m) + (vx*ax + vy*ay) * ue(igp,m) * jac(m) * weight(igp)
                        ! vol_term(i,m) = vol_term(i,m) + &
                        !       DOT_PRODUCT( MATMUL(TRANSPOSE(inv_jac(:,:,m)), dshp(i,:,igp,m)), (/ ax, ay /) ) &
                        !       * ue(igp,m) * jac(m) * weight(igp)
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

                        ! ax = y_g - 0.5d0
                        ! ay = -(x_g - 0.5d0)

                        ax = 0.0d0; ay = -0.5d0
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
            
                        do i = 1, dof(m)
                              line_term(i,m) = line_term(i,m) + shp_edge(i,igp_line,ie) * numflux * jac_line(ie,m) * w_hat(igp_line)
                        end do
                  end do
	      end do
            rhs_out(:,m) = inv_mass_diag(:,m) * (vol_term(:,m) - line_term(:,m))
      end do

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
subroutine node_value(up_in, u_dg_out)
      use dimdata
      implicit none
      double precision, intent(in) :: up_in(:,:)
      double precision, intent(out) :: u_dg_out(:,:)
      
      integer :: m, k, i, j
      double precision :: val
            
      u_dg_out(:,:) = 0.0d0

      do m = 1, nelm
            do k = 1, 3
                  val = dot_product(vertex_basis(:dof(m),k), up_in(:dof(m),m))
                  if (abs(val) < 1.0d-10) val = 0.0d0
                  u_dg_out(k, m) = val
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

      
      err_jump(:) = 0.0d0
      do m = 1, nelm
            do ie = 1, 3
                  m_out = neighbor_element(ie, m); ie_out = neighbor_edge(ie, m)
                  do igp_line = 1, mgp_line

                        igp_line_out = mgp_line - igp_line + 1
                        
                        if (m_out == 0) then
                              u_minus = ue_edge_in(igp_line, ie, m)
                              u_plus = 0.0d0
                        else
                              u_minus = ue_edge_in(igp_line, ie, m)
                              u_plus = ue_edge_in(igp_line_out, ie_out, m_out)
                        end if

                        err_jump(m) = err_jump(m) + ABS( (u_minus - u_plus) * jac_line(ie,m) ) * w_hat(igp_line)
                  enddo
            enddo
      enddo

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


            if (new_p < 1) new_p = 1
            if (new_p > p_max) new_p = p_max
            new_dof = (new_p + 1) * (new_p + 2) / 2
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
include '../../common/dunavant.f90'
include '../../common/gauss_legendre.f90'
