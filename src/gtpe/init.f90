module init

implicit none

public :: init_domain
public :: init_mesh
public ::  init_meanflow


contains

!! @brief define the parameters and the mesh of the 2D simulation coreseponding to the kk angle
!!
!! @details the function first determine the dimension of the 2D mesh from the total dimension of the simulation
!! and from the angle, The it define the corresponding mesh
!!
!!
!! @param [in]      simu: parameters of the global simulation
!! @param [in]      kk: angle index
!! @param[inout]    mesh: the 2D mesh coresponding to the kkth angles
!! @param[inout]    dom: parameters of the 2D mesh coresponding to the kk angles
!! @return
subroutine init_domain(theta,simu,mesh,dom,dout)
    use types
    implicit none

    type(simulation), intent(in)                            :: simu
    real, intent(in)                                        :: theta
    type(mesh_2D), intent(inout)                            :: mesh
    type(domain), intent(inout)                             :: dom

    real, intent(in)                                        :: dout

    integer                                                 :: ii
    real                                                    :: pi = 3.141592653589793, theta_rad

    theta_rad = theta*pi/180
    ! define size 2D domain from 3D dimension and angle
    if (theta_rad == 0) then
        dom%Lx = simu%Lx1
    elseif (theta_rad == -pi) then
        dom%Lx = simu%Lx2
    elseif (theta_rad == pi/2 .or. theta_rad == -pi/2) then
        dom%Lx = simu%Ly
    elseif (-pi/2<theta_rad .and.  theta_rad<pi/2) then
        dom%Lx = min(simu%Lx1/abs(cos(theta_rad)),simu%Ly/abs(sin(theta_rad)))
    else
        dom%Lx = min(simu%Lx2/abs(cos(theta_rad)),simu%Ly/abs(sin(theta_rad)))
    end if

    ! set dimension of the recording grid
    dom%Lx_coarse = dom%Lx
    dom%Lz_coarse = simu%Lz
    dom%nx_coarse = floor(dom%Lx_coarse/dout)
    dom%nz_coarse =  floor(dom%Lz_coarse/dout)

    ! create recording grid
    allocate(mesh%xi_coarse(dom%nx_coarse))
    allocate(mesh%eta_coarse(dom%nz_coarse))
    ! init coarse mesh
    do ii = 1, dom%nx_coarse
        mesh%xi_coarse(ii) = dout*(ii -1)
    enddo

    do ii = 1, dom%nz_coarse
        mesh%eta_coarse(ii) = dout*(ii -1)
    enddo
end subroutine init_domain


!! @brief define the parameters and the mesh of the 2D simulation coreseponding to the kk angle
!!
!! @details the function first determine the dimension of the 2D mesh from the total dimension of the simulation
!! and from the angle, The it define the corresponding mesh
!!
!!
!! @param [in]      simu: parameters of the global simulation
!! @param [in]      kk: angle index
!! @param[inout]    mesh: the 2D mesh coresponding to the kkth angles
!! @param[inout]    dom: parameters of the 2D mesh coresponding to the kk angles
!! @return
subroutine init_mesh(freq,c0,simu,mesh,dom,pml,dout)
    use types
    implicit none

    type(simulation), intent(in)                            :: simu
    real, intent(in)                                        :: freq,c0
    type(mesh_2D), intent(inout)                            :: mesh
    type(domain), intent(inout)                             :: dom
    type(perfectly_matched_layer), intent(in)               :: pml
    real, intent(in)                                        :: dout

    integer                                                 :: ii


    ! define solving mesh quantities
    dom%dx = simu%cfl*c0/freq
    if (dom%dx> dout) then
      dom%dx = dout
    endif
    dom%dz = dom%dx

    ! add pml on top of the domain
    dom%Lz = simu%Lz + pml%size*dom%dz
    dom%nx = floor(dom%Lx/dom%dx)
    dom%nz = floor(dom%Lz/dom%dz)

    ! init mesh
    allocate(mesh%xi(dom%nx))
    allocate(mesh%eta(dom%nz))
    do ii = 1, dom%nx
        mesh%xi(ii) = dom%dx*(ii -1)
    enddo

    do ii = 1, dom%nz
        mesh%eta(ii) = dom%dz*(ii -1)
    enddo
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
subroutine init_meanflow(kk, simu,mesh,hill,flow3D,tinput, flow2D, nbout, nx, nz,Lz, c0)
        use types
        use interpo
        use read_write
        use utils
        implicit none
        ! input variables
        integer, intent(in)                                 :: kk
        type(simulation), intent(in)                        :: simu
        type(mesh_2D), intent(inout)                        :: mesh
        type(hill_param),intent(in)                         :: hill
        type(meanflow3D), intent(inout)                     :: flow3D
        type(twente_input),intent(in)                       :: tinput
        type(meanflow2D), intent(inout)                     :: flow2D
        integer, intent(inout)                              :: nbout, nx, nz
        real,intent(in)                                     :: Lz
        real, intent(in)                                    :: c0

        !local variables
        integer                                             :: ii
        real                                                :: start, finish
        real                                                :: theta_rad
        real                                                :: pi =3.141592653589793
        real,allocatable,dimension(:)                       :: H
        ! junk
        real                                                :: dx, dz

        theta_rad = simu%theta(kk)/180*pi
        if (simu%external_flow) then
            if (simu%interpolation) then
                ! interpolation of 3D mean flow on 2D meshgrid
                ! definition of the 2D grid on which the flow woill be interpolated
                allocate(flow2D%x(ceiling((1.*nx)/nbout),nz))
                allocate(flow2D%z(ceiling((1.*nx)/nbout),nz))
                do ii = 1,nz
                    flow2D%x(:,ii) = mesh%xi(1:nx:nbout)
                enddo

                allocate(H(ceiling((1.*nx)/nbout)))
                H = prof_H(mesh%xi(1:nx:nbout),hill%h,hill%l,theta_rad,hill%pos)
                do ii = 1,ceiling((1.*nx)/nbout)
                    flow2D%z(ii,:) = H(ii) + mesh%eta(1:nz)*(Lz-H(ii))/Lz
                enddo
                deallocate(H)

                ! interpolation of the
                CALL CPU_TIME(start)
                write(kk,*) theta_rad
                write(kk,*) flow2D%x(2,1)-flow2D%x(1,1)
                call  interpolate2(flow3D%u,flow3D%v,flow3D%w,flow3D%x,flow3D%y,flow3D%z,flow2D%u,flow2D%v, &
                                & flow3D%Xs,flow3D%Ys, flow3D%Zs,flow2D%x,flow2D%z,theta_rad)
                CALL CPU_TIME(finish)
            else
                ! read already interpolatred flow
                call read_2Dflow(simu%theta(kk),flow2D%u,flow2D%v, flow2D%epsilon, &
                                    & mesh%x, mesh%z, nbout,nx, nz, dx, dz)
                ! check flow and mesh are the same *
            endif
            allocate(flow2D%epsilon(ceiling((1.*nx)/nbout),nz))
            flow2D%epsilon                 = (c0/(c0 + flow2D%u))**2-1;


        ! uniform flow
        else if (simu%uniform) then
            allocate(flow2D%epsilon(ceiling((1.*nx)/nbout),nz))
            flow2D%epsilon                 = (c0/(c0 + simu%u0))**2-1

        ! log law
        else if (simu%logarithmic) then
            allocate(flow2D%u(ceiling((1.*nx)/nbout),nz))
            allocate(flow2D%epsilon(ceiling((1.*nx)/nbout),nz))

            do ii = 1,ceiling((1.*nx)/nbout)
             flow2D%u(ii,:) = (simu%u0/6.9088)*log((mesh%z+0.1)/0.1)
            enddo
            flow2D%epsilon                 = (c0/(c0 + flow2D%u))**2-1

        ! flow equal 0
        else
            allocate(flow2D%epsilon(ceiling((1.*nx)/nbout),nz))
            flow2D%epsilon = 0.
        endif
end subroutine init_meanflow
end module init

