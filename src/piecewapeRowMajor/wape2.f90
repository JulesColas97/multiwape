module wape
implicit none
! public :: propa_1angle_1freq
public :: propa_1angle_1freq
! public :: propa_1angle_1freq_arbitrary2
contains

subroutine propa_1angle_1freq(var0,theta,f,pe_model,src,imp,dom,pml,flow2D,mesh,sol,output)
    use types
    use utils
    use interpo
    use fast_interp
    use read_write
    use hdf5
    use splines
    use simple_wape
    implicit none
    ! input parameters
    type(domain), intent(inout)                             :: dom
    type(real), intent(in)                                  :: f
    type(real), intent(in)                                  :: theta
    type(impedance), intent(inout)                          :: imp
    type(variables_0), intent(inout)                        :: var0
    type(perfectly_matched_layer),intent(inout)             :: pml
    type(source), intent(inout)                             :: src
    type(mesh_2D), intent(inout)                            :: mesh
    type(meanflow2D), intent(in)                            :: flow2D
    type(output_parameters),intent(in)                      :: output
    integer, intent(in)                                     :: pe_model
    integer                                                 :: nbout, nb_receiver
    ! output
    type(solution), intent(inout)                           :: sol
    type(complex), dimension(:), allocatable              :: phi0
    type(real), dimension(:), allocatable                 :: x0, z0

    ! interpolated flow
    ! generel variables
    type(frequency)                                         :: freq
    REAL                                                    :: pi = 3.141592653589793, theta_rad
    real                                                    :: ztest,a, xc, zc, ac
    integer                                                 :: nx, nz
    complex                                                 :: eye = (0,1), phi_interp
    integer                                                 :: ii, kk, index, idom
    real, dimension(:), pointer                             :: x_coarse_grid_1D, z_coarse_grid_1D




    print*, 'start vector PE propagation...'
    nbout = output%nbout
    freq%omega = 2*pi*f
    freq%k0 = 2*pi*f/var0%c

    theta_rad = theta * pi/180
    if (theta_rad > pi) then 
        theta_rad = theta_rad - 2*pi
    end if 

    ! init frequency param
    imp%Zs = sqrt(4*imp%sigmae/(-eye*freq%omega*var0%gamma*var0%rho)) + var0%c*imp%alphae/(-eye*freq%omega*4*var0%gamma)
    imp%beta = 1/imp%Zs
    if (imp%rigid .eqv. .true.) imp%beta = 0

    !totally reflective ground hard code

    allocate(sol%phi(mesh%ndomain, mesh%nxmax, mesh%nzmax))
    allocate(sol%p_over_p0(mesh%ndomain, mesh%nxmax, mesh%nzmax))
    allocate(mesh%x_coarse_grid_rot(dom%nx_coarse, dom%nz_coarse))
    allocate(mesh%z_coarse_grid_rot(dom%nx_coarse, dom%nz_coarse))


    allocate(phi0(mesh%nzmax))
    allocate(x0(mesh%nzmax))
    allocate(z0(mesh%nzmax))
        
    idom = 1 
    nx = mesh%nxc(idom)
    nz = mesh%nzc(idom)
    xc = mesh%xc(idom)
    zc = mesh%zc(idom)
    ac = mesh%ac(idom)
    
    phi0(:) = sqrt(eye*freq%k0)*(1.3717-0.3701*(freq%k0*(mesh%z_grid(1,1,:)-src%pos_z))**2)* &
            & (exp(-((freq%k0*(mesh%z_grid(1,1,:)-src%pos_z))**2)/3))
    ! call propa_1angle_1freq_1domain(phi0(1,1:nz), sol%phi(idom,1:nx,1:nz), sol%p_over_p0(idom,1:nx,1:nz),  f, imp%beta, var0%c,  &
    !             pe_model,  flow2D%h10(idom,1:nx,1:nz), flow2D%h12(idom,1:nx,1:nz), flow2D%h20(idom,1:nx,1:nz), &
    !         flow2D%h22(idom,1:nx,1:nz), flow2D%m(idom,1:nx,1:nz), output%nbout, pml, dom%dx, dom%dz,  &
    !         mesh%x_grid(idom,1:nx,1:nz), mesh%z_grid(idom,1:nx,1:nz),src%pos_z)
    call propa_1angle_1freq_1domain(phi0(1:nz), sol%phi(idom,1:nx,1:nz), sol%p_over_p0(idom,1:nx,1:nz),  f, imp%beta, var0%c,  &
                pe_model,  flow2D%h10(idom,:,1:nz), flow2D%h12(idom,:,1:nz), flow2D%h20(idom,:,1:nz), &
            flow2D%h22(idom,:,1:nz), flow2D%m(idom,:,1:nz), output%nbout, pml, dom%dx, dom%dz,  &
            mesh%x_grid(idom,1:nx,1:nz), mesh%z_grid(idom,1:nx,1:nz),src%pos_z)
    
    mesh%x_coarse_grid_rot = (mesh%x_coarse_grid-xc)*cos(ac) + (mesh%z_coarse_grid-zc)*sin(ac)
    mesh%z_coarse_grid_rot = -(mesh%x_coarse_grid-xc)*sin(ac) +(mesh%z_coarse_grid-zc)*cos(ac)

    ! interpolate side
    if (output%side) then
        print*, 'interpolate side'
        ! call interpolate_2D_real(mesh%x, mesh%z, sol%p_over_p0(idom,:,:), mesh%x_coarse_grid_rot, mesh%z_coarse_grid_rot, sol%deltaL_side)
        call bilinear_interp(sol%p_over_p0(idom,:,:),0.0, 0.0, dom%dx, dom%dz, &
                mesh%x_coarse_grid_rot, mesh%z_coarse_grid_rot, sol%deltaL_side)
    end if

    ! loop over the domain 
    do idom=2, mesh%ndomain
    !-------------------------------------------------------------------------
        print*, "domain  n", idom

            
        ! convert absolute coordinate of domain ii 
        ! to local coordinate of domain ii-1 to perform interpolation 
        x0 = (mesh%x_grid(idom,1,:)-mesh%xc(idom-1))*cos(mesh%ac(idom-1))  &
                            + (mesh%z_grid(idom,1,:)-mesh%zc(idom-1))*sin(mesh%ac(idom-1))

        z0 = -(mesh%x_grid(idom,1,:)-mesh%xc(idom-1))*sin(mesh%ac(idom-1))  &
                            + (mesh%z_grid(idom,1,:)-mesh%zc(idom-1))*cos(mesh%ac(idom-1))

        ! call interpolate_2D_complex(mesh%x, mesh%z, sol%phi(idom-1,:,:), x0, z0, phi0)
        ! call bilinear_interp(sol%phi(idom-1,:,:),mesh%nxmax, mesh%nzmax, 0.0, 0.0, dom%dx, dom%dz, x0, z0, mesh%nzmax, phi0) 
        call bilinear_interp(sol%phi(idom-1,:,:),0.0, 0.0, dom%dx, dom%dz, x0, z0, phi0) 

        !
        ! call propa_1angle_1freq_1domain(phi0(1,1:nz), sol%phi(idom,1:nx,1:nz), sol%p_over_p0(idom,1:nx,1:nz),  f, imp%beta, var0%c,  &
        !             pe_model,  flow2D%h10(idom,1:nx,1:nz), flow2D%h12(idom,1:nx,1:nz), flow2D%h20(idom,1:nx,1:nz), &
        !         flow2D%h22(idom,1:nx,1:nz), flow2D%m(idom,1:nx,1:nz), output%nbout, pml, dom%dx, dom%dz,  &
        !         mesh%x_grid(idom,1:nx,1:nz), mesh%z_grid(idom,1:nx,1:nz),src%pos_z)
        nx = mesh%nxc(idom)
        nz = mesh%nzc(idom)
        xc = mesh%xc(idom)
        zc = mesh%zc(idom)
        ac = mesh%ac(idom)
        phi0 = phi0 * exp(eye * freq%k0 * x0)
        call propa_1angle_1freq_1domain(phi0(1:nz), sol%phi(idom,1:nx,1:nz), sol%p_over_p0(idom,1:nx,1:nz),  f, imp%beta, var0%c,  &
                pe_model,  flow2D%h10(idom,:,1:nz), flow2D%h12(idom,:,1:nz), flow2D%h20(idom,:,1:nz), &
                flow2D%h22(idom,:,1:nz), flow2D%m(idom,:,1:nz), output%nbout, pml, dom%dx, dom%dz,  &
                mesh%x_grid(idom,1:nx,1:nz), mesh%z_grid(idom,1:nx,1:nz),src%pos_z)


        mesh%x_coarse_grid_rot = (mesh%x_coarse_grid-xc)*cos(ac) + (mesh%z_coarse_grid-zc)*sin(ac)
        mesh%z_coarse_grid_rot = -(mesh%x_coarse_grid-xc)*sin(ac) +(mesh%z_coarse_grid-zc)*cos(ac)

        ! interpolate side
         if (output%side) then
             ! call interpolate_2D_real(mesh%x, mesh%z, sol%p_over_p0(idom,:,:), mesh%x_coarse_grid_rot, mesh%z_coarse_grid_rot, sol%deltaL_side)
            call bilinear_interp(sol%p_over_p0(idom,:,:), 0.0, 0.0, dom%dx, dom%dz, &
                mesh%x_coarse_grid_rot, mesh%z_coarse_grid_rot, sol%deltaL_side)
         end if
    enddo
    
    sol%deltaL_side = 20*log10(MAX(sol%deltaL_side, 1e-10))


    deallocate(sol%phi)
    ! deallocate(sol%p_over_p0)
end subroutine propa_1angle_1freq
end module wape
