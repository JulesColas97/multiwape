module init

implicit none

public :: init_domain
public :: init_mesh
public ::  init_meanflow
public ::  init_meanflow_freq
public ::  init_receiver
contains

!! @brief define the parameters and the mesh of the 2D simulation coreseponding to the kk angle
!!
!! @details the function first determine the dimension of the 2D mesh from the total dimension of the simulation
!! and from the angle, The it define the corresponding mesh
!!
!!
!! @param [in]      simu: parameters of the global simulation
!! @param [in]      theta: angle
!! @param [in]      dout: coarse deltax
!! @param[inout]    mesh: the 2D mesh coresponding to theta propagation
!! @param[inout]    dom: parameters of the 2D mesh coresponding to the kk angles
!! @return
subroutine init_domain(theta,simu,terrain2D,mesh,dom,dout)
    use types
    use utils 
    use interpo
    implicit none

    type(simulation), intent(in)                            :: simu
    type(terrain_elevation), intent(in)                     :: terrain2D
    real, intent(in)                                        :: theta
    type(mesh_2D), intent(inout)                            :: mesh
    type(domain), intent(inout)                             :: dom


    real, intent(in)                                        :: dout

    integer                                                 :: ii
    real                                                    :: pi = 3.141592653589793, theta_rad

    ! conversion in rad
    theta_rad = theta*pi/180
    if (theta_rad >= pi) then 
        theta_rad = theta_rad - 2*pi
    end if 

    ! define size 2D domain from 3D dimension and angle
    if (theta_rad == 0) then
        dom%Lx = simu%Lx1
    elseif (theta_rad == -pi) then
        dom%Lx = simu%Lx2
    elseif (theta_rad == pi/2) then
        dom%Lx = simu%Ly1     
    elseif (theta_rad == -pi/2) then
        dom%Lx = simu%Ly2
    elseif (-pi/2<theta_rad .and.  theta_rad<0) then
        dom%Lx = min(simu%Lx1/abs(cos(theta_rad)),simu%Ly2/abs(sin(theta_rad)))
    elseif (0<theta_rad .and.  theta_rad<pi/2) then
        dom%Lx = min(simu%Lx1/abs(cos(theta_rad)),simu%Ly1/abs(sin(theta_rad)))
    elseif (pi/2<theta_rad .and.  theta_rad<pi) then
        dom%Lx = min(simu%Lx2/abs(cos(theta_rad)),simu%Ly1/abs(sin(theta_rad)))
    elseif (-pi<theta_rad .and.  theta_rad<-pi/2) then
        dom%Lx = min(simu%Lx2/abs(cos(theta_rad)),simu%Ly2/abs(sin(theta_rad)))
    end if

    ! create X vector
    dom%Lx_coarse = dom%Lx+2*simu%domain_step
    dom%nx_coarse = floor(dom%Lx_coarse/dout)

    allocate(mesh%x_coarse(dom%nx_coarse))
    allocate(mesh%H_coarse(dom%nx_coarse))
    
    do ii = 1, dom%nx_coarse
        mesh%x_coarse(ii) = dout*(ii -1)
    enddo
    
    ! compute terrain height 
    if (terrain2D%ext .eqv. .true.) then 
        print*, "Interpolate terrain elevation from file"
        call interpolate_from_2D_to_1D(terrain2D%h, terrain2D%x, terrain2D%y,  &
                                    mesh%h_coarse, terrain2D%Xs, terrain2D%Ys, & 
                                    mesh%x_coarse, theta_rad)
        call create_1D_interpoland(mesh%h_coarse, mesh%x_coarse, mesh%hKnot, mesh%htx)
    else if (terrain2D%gaussian_hill .eqv. .true.) then 
        mesh%h_coarse = prof_h(mesh%x_coarse, simu%hh, simu%hl, theta_rad, simu%hpos)
    else
        mesh%H_coarse = 0.0
    endif 
    
    ! add heigh of the terrain (warning if terrain goes bellow zero this is not accounted for)
    if (simu%multi_domain) then 
        dom%Lz_coarse = simu%Lz + maxval(mesh%h_coarse)
    else
        dom%Lz_coarse = simu%Lz
    end if 


    ! create z vector 
    dom%nz_coarse =  floor(dom%Lz_coarse/dout)
    allocate(mesh%z_coarse(dom%nz_coarse))
    do ii = 1, dom%nz_coarse
        mesh%z_coarse(ii) = dout*(ii -1)
    enddo

    ! Curvilinear mesh for GTPE 
    allocate(mesh%x_coarse_grid(dom%nx_coarse, dom%nz_coarse))
    allocate(mesh%z_coarse_grid(dom%nx_coarse, dom%nz_coarse))

    do ii = 1, dom%nz_coarse 
        mesh%x_coarse_grid(:,ii) = mesh%x_coarse
    enddo

    do ii = 1, dom%nx_coarse
        if (simu%pe_model == 5) then 
            mesh%z_coarse_grid(ii,:) = mesh%h_coarse(ii) + mesh%z_coarse*(dom%Lz_coarse - mesh%h_coarse(ii))/dom%Lz_coarse
         else
            mesh%z_coarse_grid(ii,:) =  mesh%z_coarse
        end if 
    enddo 
end subroutine init_domain


!! @brief Create the computing mesh for a given frequency and angle
!!
!! @details define a dx given the frequency and 'cfl', create the coresponding mesh
!!
!!
!! @param [in]      freq: frequency of the calculation
!! @param [in]      c0 : sound sped
!! @param [in]      simu: parameters of the global simulation
!! @param[inout]    mesh: the 2D mesh coresponding to the computed angle
!! @param[inout]    dom: parameters of the 2D mesh coresponding to the angle computed
!! @return
subroutine init_mesh(theta,freq,c0,simu,terrain2D, mesh,dom,pml,dout)
    use types
    use utils
    use interpo
    implicit none

    type(simulation), intent(in)                            :: simu
    type(terrain_elevation), intent(in)                     :: terrain2D
    real, intent(in)                                        :: theta,freq,c0
    type(mesh_2D), intent(inout)                            :: mesh
    type(domain), intent(inout)                             :: dom
    type(perfectly_matched_layer), intent(in)               :: pml
    real, intent(in)                                        :: dout

    integer                                                 :: ii, jj, kk
    real                                                    :: pi = 3.141592653589793, theta_rad

    ! conversion in rad
    theta_rad = theta*pi/180
    if (theta_rad >= pi) then 
        theta_rad = theta_rad - 2*pi
    end if 

    ! define solving mesh quantities
    dom%dx = simu%cfl*c0/freq
    if (dom%dx> dout) then
      dom%dx = dout
    endif
    dom%dz = dom%dx

    ! add pml on top of the domain
    dom%Lz = simu%Lz + pml%size*dom%dz

    if (simu%multi_domain) then 
        print*, "Initialize with multi domain"
        ! compute number of domain 
        mesh%ndomain = floor(dom%Lx/simu%domain_step) + 1 

        ! compute characteristic of each domain 
        allocate(mesh%xc(mesh%ndomain+1)) ! to compute the last angle 
        allocate(mesh%zc(mesh%ndomain+1))
        allocate(mesh%Lxc(mesh%ndomain))
        allocate(mesh%Lzc(mesh%ndomain))
        allocate(mesh%nxc(mesh%ndomain))
        allocate(mesh%nzc(mesh%ndomain))
        allocate(mesh%ac(mesh%ndomain))
       
        ! set th initial  x coordinate of each sub domain 
        do ii = 1, mesh%ndomain+1 
            mesh%xc(ii) = simu%domain_step * (ii-1)
        enddo 

        ! set the initial  z coordinate  of each subdomain 
        if (terrain2D%ext .eqv. .true.) then 
            call interpolate_1D(mesh%hKnot, mesh%htx, mesh%xc, mesh%zc)
        else if (terrain2D%gaussian_hill .eqv. .true.) then 
            mesh%zc = prof_h(mesh%xc,terrain2D%hh,terrain2D%hl,theta_rad,terrain2D%hpos)
        else
            mesh%zc=0.0
        end if
        print*, mesh%zc

        ! compute angle and length of each domain 
        do ii = 1, mesh%ndomain
            mesh%ac(ii) = atan((mesh%zc(ii+1) - mesh%zc(ii))/simu%domain_step)
            mesh%Lxc(ii) = simu%domain_step/cos(mesh%ac(ii)) +  5
        enddo

        ! computation of domain height and 
        ! correction of domain length for overlapping
        ii=1
        mesh%Lzc(ii) = dom%Lz - mesh%zc(ii)
        if (mesh%ac(ii+1)<mesh%ac(ii)) then 
            mesh%Lxc(ii) = mesh%Lxc(ii) + tan(mesh%ac(ii) - mesh%ac(ii+1))*mesh%Lzc(ii)
        end if 
        mesh%nxc(ii) = floor(mesh%Lxc(ii)/dom%dx) + 2
        mesh%nzc(ii) = floor(mesh%Lzc(ii)/dom%dz) + 2

        do ii = 2,mesh%ndomain-1
            mesh%Lzc(ii) = mesh%Lzc(ii-1)/cos(mesh%ac(ii-1) - mesh%ac(ii))
            if (mesh%ac(ii+1)<mesh%ac(ii)) then 
                ! mesh%Lzc(ii) = mesh%Lzc(ii-1)/cos(mesh%ac(ii-1) - mesh%ac(ii))
                mesh%Lxc(ii) = mesh%Lxc(ii) + tan(mesh%ac(ii) - mesh%ac(ii+1))*mesh%Lzc(ii)
            end if 

            ! small deviation 
            if (tan(mesh%ac(ii) - mesh%ac(ii-1))>(mesh%Lxc(ii-1)/mesh%Lzc(ii-1))) then 
                mesh%Lzc(ii) = mesh%Lzc(ii-1)/cos(mesh%ac(ii-1) - mesh%ac(ii))
                ! large deviation 
                print*, "topography to extreme there will be some errors"
                ! stop
            end if
            mesh%nxc(ii) = floor(mesh%Lxc(ii)/dom%dx) + 2
            mesh%nzc(ii) = floor(mesh%Lzc(ii)/dom%dz) + 2
        enddo 

        ii = mesh%ndomain     
        mesh%Lzc(ii) = mesh%Lzc(ii-1)/cos(mesh%ac(ii-1) - mesh%ac(ii))
        mesh%Lxc(ii) = mesh%Lxc(ii)
        mesh%nxc(ii) = floor(mesh%Lxc(ii)/dom%dx) + 1
        mesh%nzc(ii) = floor(mesh%Lzc(ii)/dom%dz) + 1


        mesh%nxmax = maxval(mesh%nxc)
        mesh%nzmax = maxval(mesh%nzc)
        dom%nx = mesh%nxmax
        dom%nz = mesh%nzmax

        allocate(mesh%x_grid(mesh%ndomain, mesh%nxmax, mesh%nzmax))
        allocate(mesh%z_grid(mesh%ndomain, mesh%nxmax, mesh%nzmax))
        allocate(mesh%x(mesh%nxmax))
        allocate(mesh%z(mesh%nzmax))

        ! local coordinate
        do ii = 1, mesh%nxmax
            mesh%x(ii) = dom%dx*(ii -1)
        enddo

        do ii = 1, mesh%nzmax
            mesh%z(ii) = dom%dz*(ii -1)
        enddo

        ! global coordinate
        do ii =1,mesh%ndomain 
            do jj=1,mesh%nxmax
                do kk=1,mesh%nzmax
                mesh%x_grid(ii,jj,kk)=mesh%xc(ii) &
                    + (jj-1)*dom%dx*cos(mesh%ac(ii)) - (kk-1)*dom%dz*sin(mesh%ac(ii))

                mesh%z_grid(ii,jj,kk)=mesh%zc(ii) &
                    + (jj-1)*dom%dx*sin(mesh%ac(ii)) + (kk-1)*dom%dz*cos(mesh%ac(ii))
                enddo
            enddo 
        enddo 
    else
        print*, "Initialize with curvilinear mesh"
        dom%nx = floor(dom%Lx/dom%dx)+1
        dom%nz = floor(dom%Lz/dom%dz)+1

        ! init mesh
        allocate(mesh%x(dom%nx))
        allocate(mesh%z(dom%nz))
        do ii = 1, dom%nx
            mesh%x(ii) = dom%dx*(ii -1)
        enddo

        do ii = 1, dom%nz
            mesh%z(ii) = dom%dz*(ii -1)
        enddo
        
        ! Curvilinear mesh for GTPE 
        allocate(mesh%h(dom%nx))
        allocate(mesh%hp(dom%nx))
        allocate(mesh%hpp(dom%nx))

        if (terrain2D%ext .eqv. .true.) then 
            call interpolate_1D(mesh%hKnot, mesh%htx, mesh%x, mesh%h)
            do ii= 2, dom%nx-1
                mesh%hp(ii) = (mesh%h(ii+1) - mesh%h(ii))/dom%dx
                mesh%hpp(ii) = (mesh%h(ii+1) -2*mesh%h(ii) +mesh%h(ii-1))/(dom%dx**2)
            enddo 
            mesh%hp(1) = (mesh%h(2) - mesh%h(1))/dom%dx
            mesh%hp(dom%nx) = (mesh%h(dom%nx) - mesh%h(dom%nx-1))/dom%dx

            mesh%hpp(1) = (mesh%h(3) -2*mesh%h(2) +mesh%h(1))/(dom%dx**2)
            mesh%hpp(dom%nx) = (mesh%h(dom%nx) - 2*mesh%h(dom%nx-1) + mesh%h(dom%nx-2))/(dom%dx**2)

        else if (terrain2D%gaussian_hill .eqv. .true.) then 
            call prof(mesh%x,terrain2D%hh,terrain2D%hl,theta_rad,terrain2D%hpos, &
                        mesh%h,mesh%hp,mesh%hpp)
        else
            mesh%h = 0.0
            mesh%hp = 0.0
            mesh%hpp = 0.0
        endif

        allocate(mesh%x_grid(1, dom%nx, dom%nz))
        allocate(mesh%z_grid(1, dom%nx, dom%nz))
        do ii = 1, dom%nz 
            mesh%x_grid(1, :, ii) = mesh%x
        enddo
        do ii = 1, dom%nx
            mesh%z_grid(1, ii,:) = mesh%h(ii) + mesh%z*(dom%Lz - mesh%h(ii))/dom%Lz
        enddo 
    end if 
end subroutine init_mesh

!! @brief initilization of the 2D mean flow for the propagation
!!
!! @details The function either take the 3D mesh as input and interpolate in the 2D mesh for the propagation
!! or it read an already interpolated 2D mesh and check that the dimension c orrespond to the parameters of the simulation.
!! Note that mean flow is interpolated on a coarser grid coresponding to dout in the x direction

!! @param [in]      kk : number of the angle that is evalutated
!! @param [in]      simu: parameters of the global simulation
!! @param [in]      mesh: the 2D mesh coresponding to the kkth angles
!! @param [in]      nbout: the number of grid step bewteen each recording of the results
!! @param [in]      nx : number of point in the x direction
!! @param [in]      nz : number of point in the z direction
!! @param [in]      c0: the sound speed
!! @param[inout]    flow3D: the 3D flow before interpolation
!! @param[inout]    flow2D: the interpolated 2D flow inside the mesh
!! @param[inout]    dom: parameters of the 2D mesh coresponding to the kk angles
!! @return
subroutine init_meanflow(kk, simu, mesh, flow3D, flow2D,  nx, nz, c0)
    use types
    use interpo
    use read_write
    implicit none
    ! input variables
    integer, intent(in)                                 :: kk
    type(simulation), intent(in)                        :: simu
    type(mesh_2D), intent(inout)                        :: mesh
    type(meanflow3D), intent(inout)                     :: flow3D
    type(meanflow2D), intent(inout)                     :: flow2D
    integer, intent(inout)                              :: nx, nz
    real, intent(in)                                    :: c0

    !local variables
    integer                                             :: ii
    real                                                :: start, finish
    real                                                :: theta_rad
    real                                                :: pi =3.141592653589793
    ! junk
    real                                                :: dx, dz
    real, allocatable, dimension(:,:)                   :: u_temp, c_temp


    theta_rad = simu%theta(kk)*pi/180
    ! Case where the flow is read from external h5 file and interpolated
    print*, '** init 2D coarse mean flow '
    allocate(flow2D%u(1,nx,nz))
    allocate(flow2D%c(1,nx,nz))
    ! interpolation of 3D mean flow on 2D meshgrid
    ! definition of the 2D grid on which the flow woill be interpolated
    allocate(flow2D%x(nx,nz))
    allocate(flow2D%z(nx,nz))


    ! flow2D%x = mesh%x_grid
    ! flow2D%z = mesh%z_grid
    ! WARNING the flow is still interpolated on a cartesian grid !!
    ! the flow will be interpolated on the curvilinear grid for the init_meanflow_freq function
    do ii = 1,nz
        flow2D%x(:,ii) = mesh%x_coarse(1:nx)
    enddo
    do ii = 1,nx
        flow2D%z(ii,:) = mesh%z_coarse(1:nz)
    enddo


    if (simu%external_flow) then
        print*,'Interpolation of external flow field flow'
        ! interpolation of the
        CALL CPU_TIME(start)

        flow3D%u_projected = cos(theta_rad)*flow3D%u + sin(theta_rad)*flow3D%v

        ! if flow read is 1D
        if (flow3D%nx==1 .and. flow3D%ny==1) then
            print*, "interpolating 1D profile"
            print*, "not yet implemented"
            call  interpolate_from_1D_to_2D(flow3D%u_projected(1,1,:),flow3D%c(1,1,:),flow3D%z,u_temp,c_temp, &
              & flow2D%x,flow2D%z,theta_rad)

        ! if flow read is 2D 
        else if (flow3D%ny==1) then 
            print*,'Interpolation of 2D flow'
            call interpolate_from_2D_to_2D(flow3D%u_projected(:,1,:),flow3D%c(:,1,:),flow3D%x,flow3D%z,u_temp,c_temp, &
              & flow3D%Xs,flow2D%x,flow2D%z,theta_rad)

        ! if flow read is 3D 
        else
            print*,'Interpolation of 3D flow'
            call  interpolate_from_3D_to_2D(flow3D%u_projected,flow3D%c,flow3D%x,flow3D%y,flow3D%z,u_temp,c_temp, &
              & flow3D%Xs,flow3D%Ys, flow2D%x,flow2D%z,theta_rad)
        end if 
        ! call  interpolate2(flow3D%u,flow3D%v,flow3D%c,flow3D%x,flow3D%y,flow3D%z,flow2D%u,flow2D%c, &
        !     & flow3D%Xs,flow3D%Ys, flow3D%Zs,flow2D%x,flow2D%z,theta_rad)
        CALL CPU_TIME(finish)
        call create_2D_interpoland(u_temp,flow2D%x(:,1),flow2D%z(1,:),flow2D%uKnot,flow2D%utx,flow2D%uty)
        call create_2D_interpoland(c_temp,flow2D%x(:,1),flow2D%z(1,:),flow2D%cKnot,flow2D%ctx,flow2D%cty)

        flow2D%u(1,:,:) = u_temp
        flow2D%c(1,:,:) = c_temp
        ! flow2D%c = c0
        print*, 'interpolation time :', finish-start, 's'


    ! uniform mean flow u0
    else if (simu%uniform) then
        print*,'Uniform flow, u0 =', simu%u0
        flow2D%u = simu%u0 
        flow2D%c = c0
        !TODO give parameter from inpu file
    else if (simu%logarithmic) then
        print*,'Logarithmic flow profile, u0 =', simu%u0
        do ii = 1,nx
        flow2D%u(1,ii,:) = (simu%u0/0.4)*log((mesh%z_coarse+0.1)/0.1)
        enddo
        flow2D%c = c0
    else
        print*,'No flow'
        flow2D%u = 0. 
        flow2D%c = c0
    endif
end subroutine init_meanflow


subroutine init_meanflow_freq(kk, simu,mesh,flow2D, nbout, nx, nz, c0)
    use types
    use interpo
    use read_write
    implicit none
    ! input variables
    integer, intent(in)                                 :: kk
    type(simulation), intent(in)                        :: simu
    type(mesh_2D), intent(inout)                        :: mesh
    type(meanflow2D), intent(inout)                     :: flow2D
    integer, intent(inout)                              :: nbout, nx, nz
    real, intent(in)                                    :: c0

    !local variables
    integer                                             :: ii,jj, nxout
    real                                                :: start, finish
    real                                                :: theta_rad
    real                                                :: pi=3.141592653589793
    ! junk
    real                                                :: dx, dz
    real, allocatable, dimension(:,:)                   :: u_temp, c_temp

    theta_rad = simu%theta(kk)*pi/180


    nxout = ceiling((1.*nx)/nbout)
    ! Case where the flow is read from external h5 file and interpolated
    allocate(flow2D%u(mesh%ndomain, nxout,nz))
    allocate(flow2D%c(mesh%ndomain, nxout,nz))
    allocate(flow2D%x(nxout,nz))
    allocate(flow2D%z(nxout,nz))
    if (simu%external_flow) then
        print*,'Interpolation of 2D flow lES'
        ! interpolation of 3D mean flow on 2D meshgrid
        ! definition of the 2D grid on which the flow will be interpolated
        ! curvilinear mesh 
        ! old version in cartesian coordinate
        ! do ii = 1,nz
        ! flow2D%x(:,ii) = mesh%x(1:nx:nbout)
        ! enddo
        ! do ii = 1,ceiling((1.*nx)/nbout)
        ! flow2D%z(ii,:) = mesh%z(1:nz)
        ! enddo

        ! interpolation of the
        CALL CPU_TIME(start)
        do ii = 1, mesh%ndomain 
            flow2D%x = mesh%x_grid(ii, 1:nx:nbout, :)
            flow2D%z = mesh%z_grid(ii, 1:nx:nbout, :)
            call interpolate_2D(flow2D%uKnot,flow2D%utx,flow2D%uty,flow2D%x,flow2D%z,u_temp)
            call interpolate_2D(flow2D%cKnot,flow2D%ctx,flow2D%cty,flow2D%x,flow2D%z,c_temp)
            flow2D%u(ii,:,:) = u_temp
            flow2D%c(ii,:,:) = c_temp
            deallocate(u_temp)
            deallocate(c_temp)
        enddo 
        ! flow2D%c = c0
        CALL CPU_TIME(finish)
        print*, 'interpolation time :', finish -start, 's'

    else if (simu%uniform) then
        print*,'Uniform flow, u0 =', simu%u0
        ! do ii = 1,nx
        !     do jj = 1,nz
        !         flow2D%u(ii,jj) =simu%u0 
        !     enddo
        ! enddo
        flow2D%u = simu%u0
        flow2D%c = c0

    else if (simu%logarithmic) then
        print*,'Logarithmic flow profile, u0 =', simu%u0
        do ii = 1, mesh%ndomain 
        do jj = 1,ceiling((1.*nx)/nbout)
            flow2D%u(ii,jj,:) = (simu%u0/0.4)*log((mesh%z+0.1)/0.1)
        enddo
        enddo
        flow2D%c = c0

    else
        print*,'No flow'
        flow2D%u = 0. 
        flow2D%c = c0
    endif

        allocate(flow2D%epsilon(mesh%ndomain, nxout,nz))
        allocate(flow2D%epsilon_eff(mesh%ndomain, nxout,nz))
        allocate(flow2D%n(mesh%ndomain, nxout,nz))
        allocate(flow2D%n_eff(mesh%ndomain, nxout,nz))
        allocate(flow2D%m(mesh%ndomain, nxout,nz))
        allocate(flow2D%gamma(mesh%ndomain, nxout,nz))
        allocate(flow2D%tau(mesh%ndomain, nxout,nz))
        allocate(flow2D%h10(mesh%ndomain, nxout,nz))
        allocate(flow2D%h12(mesh%ndomain, nxout,nz))
        allocate(flow2D%h20(mesh%ndomain, nxout,nz))
        allocate(flow2D%h22(mesh%ndomain, nxout,nz))

        flow2D%n                    = c0/flow2D%c
        flow2D%n_eff                = c0/(flow2D%c+flow2D%u)
        flow2D%epsilon              = ((c0/flow2D%c)**2) - 1
        flow2D%epsilon_eff          = ((c0/(flow2D%c+flow2D%u))**2) - 1
        flow2D%m                    = flow2D%u/flow2D%c
        flow2D%gamma                = 1/sqrt(1- (flow2D%m**2))
        flow2D%tau                  = flow2D%m * (flow2D%gamma**2) * (flow2D%n - flow2D%m)

    if (simu%pe_model==0) then
        ! WAPE 
        flow2D%h10 =  1.
        flow2D%h12 = 1/(4*(flow2D%n*flow2D%gamma)**2)
        flow2D%h20 = flow2D%n_eff - 1
        flow2D%h22 = 1./(2.*flow2D%n) + (flow2D%n_eff - 1.)/((2*flow2D%n*flow2D%gamma)**2)
    else if (simu%pe_model==1) then 
        ! WAPE_m
        flow2D%h10 =  1. + 0.25*(flow2D%n**2 - 1)
        flow2D%h12 = 1/(4*(flow2D%gamma**2))
        flow2D%h20 = (0.5*(flow2D%gamma**2)*(flow2D%n**2-1)) - (1. + 0.25*(flow2D%n**2 -1))*flow2D%tau
        flow2D%h22 = 0.5 - flow2D%tau/(4*(flow2D%gamma**2))
    else if (simu%pe_model==2) then 
        ! WAPE_eff
        flow2D%h10 =  1. + 0.25*(flow2D%n_eff**2 - 1)
        flow2D%h12 = 0.25
        flow2D%h20 = 0.5*(flow2D%n_eff**2 - 1)
        flow2D%h22 = 0.5
    else if (simu%pe_model==3) then 
        ! NAPE
        flow2D%h10 = 1.
        flow2D%h12 = 0.
        flow2D%h20 = flow2D%n_eff - 1
        flow2D%h22 = 0.5/flow2D%n
    else if (simu%pe_model==4) then 
        ! NAPE_eff
        flow2D%h10 = 1.
        flow2D%h12 = 0.
        flow2D%h20 = 0.5*(flow2D%n_eff**2 - 1)
        flow2D%h22 = 0.5
    else if (simu%pe_model==5) then 
        
    else
        print *, "the PE model is not defined"
        stop
    end if
    
    if (simu%pe_model/=5) then 
        deallocate(flow2D%epsilon_eff)
    end if 
    
    deallocate(flow2D%epsilon)
    deallocate(flow2D%u)
    deallocate(flow2D%c)
    deallocate(flow2D%gamma)
    deallocate(flow2D%tau)
    deallocate(flow2D%n)
    deallocate(flow2D%n_eff)
    deallocate(flow2D%x)
    deallocate(flow2D%z)


end subroutine init_meanflow_freq


subroutine init_receiver(theta, output, sol, dom) 
    use types
    implicit none
    ! input variables
    real, intent(in)                                    :: theta
    type(output_parameters), intent(inout)                         :: output
    type(solution), intent(inout)                       :: sol 
    type(domain), intent(in)                            :: dom
    integer                                             :: jj


    ! Init vector for solution
    !-----------------------------------------------------------------------
    ! to save the full plane solution 
    ! check if plane coresponds to propagation angle
    do jj=1,size(output%xplane)
      if ((output%xplane(jj)==0) .and. ((theta==90) .or. (theta==-90) .or. (theta==270))) then 
        output%side = .true.
        print*, 'output%side set to true'
      endif 
    enddo
    
    do jj=1,size(output%yplane)
      if ((output%yplane(jj)==0) .and. ((theta==0) .or. (theta==180) .or. (theta==-180))) then 
        output%side = .true.
        print*, 'output%side set to true'
      endif 
    enddo 
    
    ! to save solution at a given position to reconstruct planes
    if (size(output%xplane)>0) then 
      allocate(sol%xplane(size(output%xplane),dom%nz_coarse))
      allocate(sol%xcount(size(output%xplane)))
      allocate(sol%ycoord(size(output%xplane)))
      sol%xcount = 0
    endif
    
    if (size(output%yplane)>0) then 
      allocate(sol%yplane(size(output%yplane),dom%nz_coarse))
      allocate(sol%ycount(size(output%yplane)))
      allocate(sol%xcoord(size(output%yplane)))
      sol%ycount=0
    endif 
    
    if (output%side) then
        ! allocate(sol%deltaL_vect(dom%nx,dom%nz_coarse))
        allocate(sol%deltaL_side(dom%nx_coarse,dom%nz_coarse))
        sol%deltaL_side = 0
        ! sol%deltaL_int = 0
    endif
    
    ! to save solution on a line of receiver a z=cst 
    allocate(sol%receiver(dom%nx,output%nb_receiver))
    allocate(sol%receiver_int(dom%nx_coarse,output%nb_receiver))
    sol%receiver  = 0
    sol%receiver_int = 0
    end subroutine init_receiver 

end module init
