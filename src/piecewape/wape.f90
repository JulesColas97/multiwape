module wape
    implicit none
    public :: propa_1angle_1freq
contains

    subroutine propa_1angle_1freq(var0,tau,f,pe_model,source_height,imp,dom,pml,flow2D,mesh,sol,output)
        use types
        use, intrinsic :: ieee_arithmetic
        use utils
        use interpo
        use fast_interp
        use interp_2D_spline
        use read_write
        use hdf5
        use splines
        use simple_wape
        use impedance_model
        implicit none
        ! input parameters
        type(domain), intent(inout)                             :: dom
        type(real), intent(in)                                  :: f
        type(real), intent(in)                                  :: tau
        type(impedance), intent(inout)                          :: imp
        type(variables_0), intent(inout)                        :: var0
        type(perfectly_matched_layer),intent(inout)             :: pml
        real, intent(in)                                        :: source_height
        type(mesh_2D), intent(inout)                            :: mesh
        type(meanflow2D), intent(in)                            :: flow2D
        type(output_parameters),intent(in)                      :: output
        integer, intent(in)                                     :: pe_model
        integer                                                 :: nb_receiver
        ! output
        type(solution), intent(inout)                           :: sol
        type(complex), dimension(:,:), allocatable              :: phi0
        type(complex), dimension(:), allocatable                :: phi0_temp
        type(complex), dimension(:,:), allocatable              :: phi_temp
        type(real), dimension(:,:), allocatable                 :: p_over_p0
        type(real), dimension(:), allocatable                   :: x0, z0

        ! interpolated flow
        ! generel variables
        type(frequency)                                         :: freq
        REAL                                                    :: pi = 3.141592653589793, tau_rad
        real                                                    :: ztest,a, xc, zc, ac
        integer                                                 :: nx, nz
        complex                                                 :: eye = (0.0,1.0), phi_interp
        integer                                                 :: ii, kk, index, idom
        real, dimension(:,:), allocatable   :: x_coarse_grid_rot, z_coarse_grid_rot, x_rec_grid_rot, z_rec_grid_rot
        real                                                    :: abs_source_height


        ! matrix allocation 
        !----------------------------------------------------------------------
        ! set up the matrix for resolution of each sub domain
        allocate(sol%phi(mesh%nxmax, mesh%nzmax, mesh%ndomain))
        allocate(phi_temp(mesh%nxmax, mesh%nzmax))
        allocate(sol%p_over_p0(mesh%nxmax, mesh%nzmax, mesh%ndomain))
        allocate(x_coarse_grid_rot(dom%nx_coarse, dom%nz_coarse))
        allocate(z_coarse_grid_rot(dom%nx_coarse, dom%nz_coarse))
        allocate(x_rec_grid_rot(dom%nx_coarse, output%nb_receiver))
        allocate(z_rec_grid_rot(dom%nx_coarse, output%nb_receiver))
        
        ! set up the starter matric for each subdomain 
        ! (it will be fill with value from the previous sub domain according to the 
        ! connectivity matrix
        allocate(phi0(mesh%nzmax, mesh%ndomain))
        phi0 = 0.0
        allocate(phi0_temp(mesh%nzmax))
        allocate(x0(mesh%nzmax))
        allocate(z0(mesh%nzmax))



        print*, 'start vector PE propagation...'
        ! init frequency param
        !----------------------------------------------------------------------
        freq%omega = 2*pi*f
        freq%k0 = 2*pi*f/var0%c

        ! init impedance 

        call compute_beta(imp%mode, f, imp, var0)
        ! imp%Zs = sqrt(4*imp%sigmae/(-eye*freq%omega*var0%gamma*var0%rho)) + var0%c*imp%alphae/(-eye*freq%omega*4*var0%gamma)
        ! imp%beta = 1/imp%Zs
        ! !totally reflective ground hard code
        ! if (imp%rigid .eqv. .true.) imp%beta = 0

        ! source define from as height with respect to ground
        ! instead of absolute height
        abs_source_height = source_height + mesh%z_grid(1,1,1)

        ! solve the first domain with salomon starter
        !----------------------------------------------------------------------
        idom = 1 
        ! salomon start for a point source 
        ! phi0(:,1) = sqrt(eye*freq%k0)*(1.3717-0.3701*(freq%k0*(mesh%z_grid(1,:,1)-(source_height+mesh%z_grid(1,1,1))))**2)* &
        !     & (exp(-((freq%k0*(mesh%z_grid(1,:,1)-(source_height+mesh%z_grid(1,1,1))))**2)/3))
        phi0(:,1) = sqrt(eye*freq%k0)*(1.3717-0.3701*(freq%k0*(mesh%z_grid(1,:,1)-abs_source_height))**2)* &
            & (exp(-((freq%k0*(mesh%z_grid(1,:,1)-abs_source_height))**2)/3))

        ! loop over the domain 
        !----------------------------------------------------------------------
        do idom=1, mesh%ndomain
        nx = mesh%nxc(idom)
        nz = mesh%nzc(idom)
        xc = mesh%xc(idom)
        zc = mesh%zc(idom)
        ac = mesh%ac(idom)
        call propa_1angle_1freq_1domain(phi0(1:nz,idom), sol%phi(1:nx,1:nz,idom), sol%p_over_p0(1:nx,1:nz,idom), &
            f, freq%k0, imp%beta, var0%c,  &
            pe_model,  flow2D%h10(:,1:nz,idom), flow2D%h12(:,1:nz,idom), flow2D%h20(:,1:nz,idom), &
            flow2D%h22(:,1:nz,idom), flow2D%m(:,1:nz,idom), output%nbout, pml, dom%dx, dom%dz,  &
            mesh%x_grid(1:nx,1:nz,idom), mesh%z_grid(1:nx,1:nz,idom),abs_source_height)

        ! sol%phi(:,:,idom) = sol%phi(:,:,idom) * exp(eye * freq%k0 * ((mesh%x_grid(:,:,idom)-xc)*cos(ac) + &
        ! (mesh%z_grid(:,:,idom)-zc)*sin(ac)))
        ! fill the starter 
        do ii = idom+1,mesh%ndomain
        if (mesh%connectivity(idom,ii)) then
            phi0_temp = ieee_value(0.0, ieee_quiet_nan)
            ! convert absolute coordinate of domain ii 
            ! to local coordinate of domain ii-1 to perform interpolation 
            x0 = (mesh%x_grid(1,:,ii)-xc)*cos(ac) + (mesh%z_grid(1,:,ii)-zc)*sin(ac)
            z0 = -(mesh%x_grid(1,:,ii)-xc)*sin(ac) + (mesh%z_grid(1,:,ii)-zc)*cos(ac)


            ! phi_temp(:,:) = sol%phi(:,:,idom) * exp(eye * freq%k0 * ((mesh%x_grid(:,:,idom)-xc)*cos(ac) + &
            ! (mesh%z_grid(:,:,idom)-zc)*sin(ac)))
            ! do kk = 1,mesh%nzmax
            !     phi_temp(:,kk) = sol%phi(:,kk,idom) * exp(eye * freq%k0 * mesh%x)
            ! enddo 


            ! call bilinear_interp(phi_temp(:,:), &
            !     0.0, 0.0, dom%dx, dom%dz, x0, z0, phi0_temp)
            call bilinear_interp(sol%phi(:,:,idom), &
                0.0, 0.0, dom%dx, dom%dz, x0, z0, phi0_temp)


            ! call spline2D_interp(sol%phi(:,:,idom), mesh%x, mesh%z, x0, z0, phi0_temp) 
            ! call spline2D_interp(phi_temp(:,:), mesh%x, mesh%z, x0, z0, phi0_temp) 

            do kk=1,mesh%nzmax
            if (.not. ieee_is_nan(real(phi0_temp(kk)))) then
                phi0(kk,ii) =  phi0_temp(kk)  * exp(eye * freq%k0 * x0(kk))
                ! phi0(kk,ii) =  phi0_temp(kk) ! * exp(- eye * freq%k0 * x0(1))
            endif 
            end do 
        endif
        enddo

        allocate(p_over_p0(nx,nz))
        p_over_p0 = sol%p_over_p0(1:nx,1:nz,idom)
        ! interpolation on the receivers 
        ! ---------------------------------------------------------------------
        if (output%side) then
            x_coarse_grid_rot = (mesh%x_coarse_grid-xc)*cos(ac) + (mesh%z_coarse_grid-zc)*sin(ac)
            z_coarse_grid_rot = -(mesh%x_coarse_grid-xc)*sin(ac) +(mesh%z_coarse_grid-zc)*cos(ac)

            call bilinear_interp(p_over_p0, 0.0, 0.0, dom%dx, dom%dz, &
            x_coarse_grid_rot, z_coarse_grid_rot, sol%deltaL_side)
            ! call spline2D_interp(sol%p_over_p0(1:nx,1:nz,idom), mesh%x, mesh%z, &
            !     x_coarse_grid_rot, z_coarse_grid_rot, sol%deltaL_side)
        end if
            x_rec_grid_rot = (mesh%x_rec_grid-xc)*cos(ac) + (mesh%z_rec_grid-zc)*sin(ac)
            z_rec_grid_rot = -(mesh%x_rec_grid-xc)*sin(ac) +(mesh%z_rec_grid-zc)*cos(ac)
            call bilinear_interp(p_over_p0, 0.0, 0.0, dom%dx, dom%dz, &
                x_rec_grid_rot, z_rec_grid_rot, sol%deltaL_rec)
            ! call spline2D_interp(sol%p_over_p0(1:nx,1:nz,idom), mesh%x(1:nx), mesh%z(1:nz), &
            !     x_rec_grid_rot, z_rec_grid_rot, sol%deltaL_rec)
            deallocate(p_over_p0)
        enddo

        if (output%side) then
        sol%deltaL_side = 20*log10(max(sol%deltaL_side, 1e-10))
        endif 
        sol%deltaL_rec = 20*log10(max(sol%deltaL_rec, 1e-10))

        deallocate(phi0)
        ! deallocate(sol%phi)
        ! deallocate(sol%p_over_p0)
    end subroutine propa_1angle_1freq
end module wape
