module initialize_flow

    implicit none

    public ::  init_meanflow
    public ::  init_meanflow_freq
contains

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
        real                                                :: tau_rad
        real                                                :: pi =3.141592653589793
        ! junk
        real                                                :: dx, dz
        real, allocatable, dimension(:,:)                   :: u_temp, w_temp, c_temp


        tau_rad = simu%tau(kk)*pi/180
        ! Case where the flow is read from external h5 file and interpolated
        print*, '** init 2D coarse mean flow '
        allocate(flow2D%u(1,nx,nz))
        allocate(flow2D%w(1,nx,nz))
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

            flow3D%u_projected = cos(tau_rad)*flow3D%u + sin(tau_rad)*flow3D%v

            ! if flow read is 1D
            if (flow3D%nx==1 .and. flow3D%ny==1) then
                print*, "interpolating 1D profile"
                print*, "not yet implemented"
                call  interpolate_from_1D_to_2D(flow3D%u_projected(1,1,:),flow3D%z,u_temp, &
                    & flow2D%x,flow2D%z,tau_rad)
                call  interpolate_from_1D_to_2D(flow3D%w(1,1,:),flow3D%z,w_temp, &
                    & flow2D%x,flow2D%z,tau_rad)
                call  interpolate_from_1D_to_2D(flow3D%c(1,1,:),flow3D%z,c_temp, &
                    & flow2D%x,flow2D%z,tau_rad)

                ! if flow read is 2D 
            else if (flow3D%ny==1) then 
                print*,'Interpolation of 2D flow'
                call interpolate_from_2D_to_2D(flow3D%u_projected(:,1,:),flow3D%x,flow3D%z,u_temp, &
                    & flow3D%Xs,flow2D%x,flow2D%z,tau_rad)
                call interpolate_from_2D_to_2D(flow3D%w(:,1,:),flow3D%x,flow3D%z,w_temp, &
                    & flow3D%Xs,flow2D%x,flow2D%z,tau_rad)
                call interpolate_from_2D_to_2D(flow3D%c(:,1,:),flow3D%x,flow3D%z,c_temp, &
                    & flow3D%Xs,flow2D%x,flow2D%z,tau_rad)

                ! if flow read is 3D 
            else
                print*,'Interpolation of 3D flow'
                call  interpolate_from_3D_to_2D(flow3D%u_projected,flow3D%x,flow3D%y,flow3D%z,u_temp, &
                    & flow3D%Xs,flow3D%Ys, flow2D%x,flow2D%z,tau_rad)
                call  interpolate_from_3D_to_2D(flow3D%w,flow3D%x,flow3D%y,flow3D%z,w_temp, &
                    & flow3D%Xs,flow3D%Ys, flow2D%x,flow2D%z,tau_rad)
                call  interpolate_from_3D_to_2D(flow3D%c,flow3D%x,flow3D%y,flow3D%z,c_temp, &
                    & flow3D%Xs,flow3D%Ys, flow2D%x,flow2D%z,tau_rad)
            end if 
            ! call  interpolate2(flow3D%u,flow3D%v,flow3D%c,flow3D%x,flow3D%y,flow3D%z,flow2D%u,flow2D%c, &
            !     & flow3D%Xs,flow3D%Ys, flow3D%Zs,flow2D%x,flow2D%z,tau_rad)
            CALL CPU_TIME(finish)
            call create_2D_interpoland(u_temp,flow2D%x(:,1),flow2D%z(1,:),flow2D%uKnot,flow2D%utx,flow2D%uty)
            call create_2D_interpoland(w_temp,flow2D%x(:,1),flow2D%z(1,:),flow2D%wKnot,flow2D%wtx,flow2D%wty)
            call create_2D_interpoland(c_temp,flow2D%x(:,1),flow2D%z(1,:),flow2D%cKnot,flow2D%ctx,flow2D%cty)

            flow2D%u(1,:,:) = u_temp
            flow2D%w(1,:,:) = w_temp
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
        real                                                :: tau_rad
        real                                                :: pi=3.141592653589793
        ! junk
        real                                                :: dx, dz
        real, allocatable, dimension(:,:)                   :: u_temp, c_temp, w_temp

        tau_rad = simu%tau(kk)*pi/180


        nxout = ceiling((1.*nx)/nbout)
        ! Case where the flow is read from external h5 file and interpolated
        allocate(flow2D%u(nxout,nz, mesh%ndomain))
        allocate(flow2D%w(nxout,nz, mesh%ndomain))
        allocate(flow2D%c(nxout,nz,mesh%ndomain))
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
            flow2D%x = mesh%x_grid(1:nx:nbout, :, ii)
            flow2D%z = mesh%z_grid(1:nx:nbout, :, ii)
            call interpolate_2D(flow2D%uKnot,flow2D%utx,flow2D%uty,flow2D%x,flow2D%z,u_temp)
            call interpolate_2D(flow2D%wKnot,flow2D%wtx,flow2D%wty,flow2D%x,flow2D%z,w_temp)
            call interpolate_2D(flow2D%cKnot,flow2D%ctx,flow2D%cty,flow2D%x,flow2D%z,c_temp)
            flow2D%u(:,:, ii) = u_temp
            flow2D%w(:,:, ii) = w_temp
            flow2D%c(:,:, ii) = c_temp
            deallocate(u_temp)
            deallocate(w_temp)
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
            flow2D%z = mesh%z_grid(1:nx:nbout, :, ii)
            do jj = 1,ceiling((1.*nx)/nbout)
            flow2D%u(jj,:,ii) = (simu%u0/0.4)*log((flow2D%z(jj,:)+0.1)/0.1)
            enddo
            enddo
            flow2D%c = c0

        else
            print*,'No flow'
            flow2D%u = 0. 
            flow2D%c = c0
        endif

        if (simu%multi_domain) then
            do ii=1, mesh%ndomain
                flow2D%u(:,:,ii) = flow2D%u(:,:,ii) * cos(mesh%ac(ii)) ! & 
                  !  & + flow2D%w(:,:,ii) * sin(mesh%ac(ii))
            enddo 
        endif

        allocate(flow2D%epsilon(nxout,nz, mesh%ndomain))
        allocate(flow2D%epsilon_eff(nxout,nz, mesh%ndomain))
        allocate(flow2D%n(nxout,nz, mesh%ndomain))
        allocate(flow2D%n_eff(nxout,nz, mesh%ndomain))
        allocate(flow2D%m(nxout,nz, mesh%ndomain))
        allocate(flow2D%gamma(nxout,nz, mesh%ndomain))
        allocate(flow2D%tau(nxout,nz, mesh%ndomain))
        allocate(flow2D%h10(nxout,nz, mesh%ndomain))
        allocate(flow2D%h12(nxout,nz, mesh%ndomain))
        allocate(flow2D%h20(nxout,nz, mesh%ndomain))
        allocate(flow2D%h22(nxout,nz, mesh%ndomain))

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

end module
