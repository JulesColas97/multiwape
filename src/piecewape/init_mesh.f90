module inititalize_mesh

    implicit none

    public :: init_domain
    public :: init_mesh
    public :: init_receiver
contains

    !! @brief define the parameters and the mesh of the 2D simulation coreseponding to the kk angle
    !!
    !! @details the function first determine the dimension of the 2D mesh from the total dimension of the simulation
    !! and from the angle, The it define the corresponding mesh
    !!
    !!
    !! @param [in]      simu: parameters of the global simulation
    !! @param [in]      tau: angle
    !! @param [in]      dout: coarse deltax
    !! @param[inout]    mesh: the 2D mesh coresponding to tau propagation
    !! @param[inout]    dom: parameters of the 2D mesh coresponding to the kk angles
    !! @return
    subroutine init_domain(tau,simu,terrain2D,mesh,dom,output)
        use types
        use utils 
        use interpo
        implicit none

        type(simulation), intent(in)                            :: simu
        type(terrain_elevation), intent(in)                     :: terrain2D
        real, intent(in)                                        :: tau
        type(mesh_2D), intent(inout)                            :: mesh
        type(domain), intent(inout)                             :: dom
        type(output_parameters), intent(in) :: output


        integer                                                 :: ii
        real                                                    :: pi = 3.141592653589793, tau_rad
        real                                                    :: z_min, z_max

        ! conversion in rad
        tau_rad = tau*pi/180
        if (tau_rad >= pi) then 
            tau_rad = tau_rad - 2*pi
        end if 

        ! define size 2D domain from 3D dimension and angle
        ! ---------------------------------------------------------------------
        if (tau_rad == 0) then
            dom%Lx = simu%Lx1
        elseif (tau_rad == -pi) then
            dom%Lx = simu%Lx2
        elseif (tau_rad == pi/2) then
            dom%Lx = simu%Ly1     
        elseif (tau_rad == -pi/2) then
            dom%Lx = simu%Ly2
        elseif (-pi/2<tau_rad .and.  tau_rad<0) then
            dom%Lx = min(simu%Lx1/abs(cos(tau_rad)),simu%Ly2/abs(sin(tau_rad)))
        elseif (0<tau_rad .and.  tau_rad<pi/2) then
            dom%Lx = min(simu%Lx1/abs(cos(tau_rad)),simu%Ly1/abs(sin(tau_rad)))
        elseif (pi/2<tau_rad .and.  tau_rad<pi) then
            dom%Lx = min(simu%Lx2/abs(cos(tau_rad)),simu%Ly1/abs(sin(tau_rad)))
        elseif (-pi<tau_rad .and.  tau_rad<-pi/2) then
            dom%Lx = min(simu%Lx2/abs(cos(tau_rad)),simu%Ly2/abs(sin(tau_rad)))
        end if

        ! create X vector
        ! ---------------------------------------------------------------------
        dom%Lx_coarse = dom%Lx+2*simu%domain_step
        dom%nx_coarse = floor(dom%Lx_coarse/output%dout)
        
        allocate(mesh%x_coarse(dom%nx_coarse))
        do ii = 1, dom%nx_coarse
        mesh%x_coarse(ii) = output%dout*(ii -1)
        enddo

        ! create Terrain elevation 
        ! ---------------------------------------------------------------------
        allocate(mesh%H_coarse(dom%nx_coarse))
        ! compute terrain height 
        if (terrain2D%ext .eqv. .true.) then 
            print*, "Interpolate terrain elevation from file"
            call interpolate_from_2D_to_1D(terrain2D%h, terrain2D%x, terrain2D%y,  &
                mesh%h_coarse, terrain2D%Xs, terrain2D%Ys, & 
                mesh%x_coarse, tau_rad)
            call create_1D_interpoland(mesh%h_coarse, mesh%x_coarse, mesh%hKnot, mesh%htx)
        else if (terrain2D%gaussian_hill .eqv. .true.) then 
            mesh%h_coarse = prof_h(mesh%x_coarse, terrain2D%hh, terrain2d%hl, tau_rad, terrain2D%hpos)
        else
            mesh%h_coarse = 0.0
        endif 



        ! create Z vector 
        ! ---------------------------------------------------------------------
        ! add heigh of the terrain (warning if terrain goes bellow zero this is not accounted for)
        z_min = minval(mesh%h_coarse)
        z_max = maxval(mesh%h_coarse) +simu%Lz
        
        dom%Lz_coarse = z_max - z_min
        ! simu%Lz + maxval(mesh%h_coarse)
        ! if (simu%multi_domain) then 
        !     dom%Lz_coarse = simu%Lz + maxval(mesh%h_coarse)
        ! else
        !     dom%Lz_coarse = simu%Lz
        ! end if 

        dom%nz_coarse =  floor(dom%Lz_coarse/output%dout) + 1
        allocate(mesh%z_coarse(dom%nz_coarse))
        do ii = 1, dom%nz_coarse
            mesh%z_coarse(ii) = output%dout*(ii-1) + z_min
        enddo

        ! Create coarse mesh for Side interpolation
        ! ---------------------------------------------------------------------
        allocate(mesh%x_coarse_grid(dom%nx_coarse, dom%nz_coarse))
        allocate(mesh%z_coarse_grid(dom%nx_coarse, dom%nz_coarse))

        do ii = 1, dom%nz_coarse 
            mesh%x_coarse_grid(:,ii) = mesh%x_coarse
        enddo

        do ii = 1, dom%nx_coarse
        ! if (simu%pe_model == 5) then 
        !     mesh%z_coarse_grid(ii,:) = mesh%h_coarse(ii) + mesh%z_coarse*(dom%Lz_coarse - mesh%h_coarse(ii))/dom%Lz_coarse
        ! else
            mesh%z_coarse_grid(ii,:) =  mesh%z_coarse
        ! end if 
        enddo 
        
        ! Create grid for receiver interpolation
        ! ---------------------------------------------------------------------
        allocate(mesh%x_rec_grid(dom%nx_coarse, output%nb_receiver))
        allocate(mesh%z_rec_grid(dom%nx_coarse, output%nb_receiver))

        do ii = 1, output%nb_receiver 
            mesh%x_rec_grid(:,ii) = mesh%x_coarse
        enddo

        do ii = 1, dom%nx_coarse 
            mesh%z_rec_grid(ii,:) = output%heights + mesh%h_coarse(ii)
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
    subroutine init_mesh(tau,freq,c0,simu,terrain2D, mesh,dom,pml,dout)
        use types
        use utils
        use interpo
        use geometry_utils
        implicit none

        type(simulation), intent(in)                            :: simu
        type(terrain_elevation), intent(in)                     :: terrain2D
        real, intent(in)                                        :: tau,freq,c0
        type(mesh_2D), intent(inout)                            :: mesh
        type(domain), intent(inout)                             :: dom
        type(perfectly_matched_layer), intent(in)               :: pml
        real, intent(in)                                        :: dout

        integer                                                 :: ii, jj, kk
        real                                                    :: pi = 3.141592653589793, tau_rad, ax, az, bx, bz
        logical                                                 :: flag

        ! conversion in rad
        tau_rad = tau*pi/180
        if (tau_rad >= pi) then 
            tau_rad = tau_rad - 2*pi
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
                mesh%zc = prof_h(mesh%xc,terrain2D%hh,terrain2D%hl,tau_rad,terrain2D%hpos)
            else
                mesh%zc=0.0
            end if


            print*, mesh%xc
            print*, mesh%zc

            ! compute angle and length of each domain 
            do ii = 1, mesh%ndomain
            mesh%ac(ii) = atan((mesh%zc(ii+1) - mesh%zc(ii))/simu%domain_step)
            mesh%Lxc(ii) = simu%domain_step/cos(mesh%ac(ii))
            enddo
            

            ! computation of domain height and 
            ! correction of domain length for overlapping
            ! see thesis from arthur guibard 
            ii=1
            mesh%Lzc(ii) = dom%Lz ! - mesh%zc(ii)
            if (mesh%ac(ii+1)<mesh%ac(ii)) then 
                mesh%Lxc(ii) = mesh%Lxc(ii) + tan(mesh%ac(ii) - mesh%ac(ii+1))*mesh%Lzc(ii)
            end if 
            mesh%nxc(ii) = floor(mesh%Lxc(ii)/dom%dx) + 5
            mesh%nzc(ii) = floor(mesh%Lzc(ii)/dom%dz) + 5

            do ii = 2,mesh%ndomain-1


            ! methods arthur 
            ! if (mesh%ac(ii+1)<=mesh%ac(ii)) then 
            !     mesh%Lzc(ii) = mesh%Lzc(ii-1)/cos(mesh%ac(ii-1) - mesh%ac(ii))
            !     ! mesh%Lzc(ii) = mesh%Lzc(ii-1)/cos(mesh%ac(ii-1) - mesh%ac(ii))
            !     mesh%Lxc(ii) = mesh%Lxc(ii) + tan(mesh%ac(ii) - mesh%ac(ii+1))*mesh%Lzc(ii)
            ! else 
            !     if (tan(mesh%ac(ii) - mesh%ac(ii-1))<(mesh%Lxc(ii-1)/mesh%Lzc(ii-1))) then 
            !         mesh%Lzc(ii) = mesh%Lzc(ii-1)/cos(mesh%ac(ii-1) - mesh%ac(ii))
            !     else
            !         ! angle to large need to find domain height from intersetion with previous sub domain 
            !         flag = .false.
            !         jj = ii - 1
            !         do while ((.not. flag) .and. (jj>0))
            !             ! ax = mesh%xc(jj) - mesh%Lzc(jj) * sin(mesh%ac(jj))
            !             ! az = mesh%zc(jj) + mesh%Lzc(jj) * cos(mesh%ac(jj))
            !             ! bx = mesh%xc(jj) + mesh%Lxc(jj) * cos(mesh%ac(jj)) - mesh%Lzc(jj) * sin(mesh%ac(jj))
            !             ! bz = mesh%zc(jj) + mesh%Lxc(jj) * sin(mesh%ac(jj)) + mesh%Lzc(jj) * cos(mesh%ac(jj))
            !
            !             ax = mesh%xc(jj) - (mesh%Lzc(jj)-pml%size*dom%dz) * sin(mesh%ac(jj))
            !             az = mesh%zc(jj) + (mesh%Lzc(jj)-pml%size*dom%dz) * cos(mesh%ac(jj))
            !             bx = mesh%xc(jj) + mesh%Lxc(jj) * cos(mesh%ac(jj)) - (mesh%Lzc(jj)-pml%size*dom%dz) * sin(mesh%ac(jj))
            !             bz = mesh%zc(jj) + mesh%Lxc(jj) * sin(mesh%ac(jj)) + (mesh%Lzc(jj)-pml%size*dom%dz) * cos(mesh%ac(jj))
            !             call find_height_to_intersect(mesh%xc(ii), mesh%zc(ii), &
            !                 ax, az, bx, bz, mesh%ac(ii) + 0.5*pi, mesh%Lzc(ii), flag)
            !             jj = jj -1
            !         enddo
            !         mesh%Lzc(ii) = mesh%Lzc(ii) + pml%size * dom%dz
            !     endif 
            ! end if 
            
            ! new method 
             if (tan(mesh%ac(ii) - mesh%ac(ii-1))<(mesh%Lxc(ii-1)/mesh%Lzc(ii-1))) then 
                 mesh%Lzc(ii) = mesh%Lzc(ii-1)/cos(mesh%ac(ii-1) - mesh%ac(ii))
             else
                ! angle to large need to find domain height from intersetion with previous sub domain 
                flag = .false.
                jj = ii - 1
                do while ((.not. flag) .and. (jj>0))
                    ! ax = mesh%xc(jj) - mesh%Lzc(jj) * sin(mesh%ac(jj))
                    ! az = mesh%zc(jj) + mesh%Lzc(jj) * cos(mesh%ac(jj))
                    ! bx = mesh%xc(jj) + mesh%Lxc(jj) * cos(mesh%ac(jj)) - mesh%Lzc(jj) * sin(mesh%ac(jj))
                    ! bz = mesh%zc(jj) + mesh%Lxc(jj) * sin(mesh%ac(jj)) + mesh%Lzc(jj) * cos(mesh%ac(jj))
                    
                    ax = mesh%xc(jj) - (mesh%Lzc(jj)-pml%size*dom%dz) * sin(mesh%ac(jj))
                    az = mesh%zc(jj) + (mesh%Lzc(jj)-pml%size*dom%dz) * cos(mesh%ac(jj))
                    bx = mesh%xc(jj) + mesh%Lxc(jj) * cos(mesh%ac(jj)) - (mesh%Lzc(jj)-pml%size*dom%dz) * sin(mesh%ac(jj))
                    bz = mesh%zc(jj) + mesh%Lxc(jj) * sin(mesh%ac(jj)) + (mesh%Lzc(jj)-pml%size*dom%dz) * cos(mesh%ac(jj))
                    call find_height_to_intersect(mesh%xc(ii), mesh%zc(ii), &
                        ax, az, bx, bz, mesh%ac(ii) + 0.5*pi, mesh%Lzc(ii), flag)
                    jj = jj -1
                enddo
                mesh%Lzc(ii) = mesh%Lzc(ii) + pml%size * dom%dz
            endif
            
            if (mesh%ac(ii+1)<=mesh%ac(ii)) then 
                mesh%Lxc(ii) = mesh%Lxc(ii) + tan(mesh%ac(ii) - mesh%ac(ii+1))*mesh%Lzc(ii)
            endif 


            mesh%nxc(ii) = floor(mesh%Lxc(ii)/dom%dx) + 5
            mesh%nzc(ii) = floor(mesh%Lzc(ii)/dom%dz) + 5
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

            allocate(mesh%x_grid(mesh%nxmax, mesh%nzmax, mesh%ndomain))
            allocate(mesh%z_grid(mesh%nxmax, mesh%nzmax,mesh%ndomain))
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
            mesh%x_grid(jj,kk,ii)=mesh%xc(ii) &
                + (jj-1)*dom%dx*cos(mesh%ac(ii)) - (kk-1)*dom%dz*sin(mesh%ac(ii))

            mesh%z_grid(jj,kk,ii)=mesh%zc(ii) &
                + (jj-1)*dom%dx*sin(mesh%ac(ii)) + (kk-1)*dom%dz*cos(mesh%ac(ii))
            enddo
            enddo 
            enddo 

            ! set the connectivty matrix 
            allocate(mesh%connectivity(mesh%ndomain, mesh%ndomain))
            mesh%connectivity = .false.
            ! loop over the domains
            do ii=1,mesh%ndomain-1
            do jj=ii+1, mesh%ndomain
            ! check if start of domain jj interect domain ii
            if (mesh%x_grid(1,mesh%nzc(jj),jj) < max(mesh%x_grid(mesh%nxc(ii),1,ii), &
                mesh%x_grid(mesh%nxc(ii),mesh%nzc(ii),ii))) then
                mesh%connectivity(ii,jj) = .true. 
            end if 
            enddo
            ! print* , mesh%connectivity(ii,:)
            enddo

        elseif (simu%pe_model == 5) then 
            print*, "Initialize with curvilinear mesh"
            mesh%ndomain = 1 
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
                call prof(mesh%x,terrain2D%hh,terrain2D%hl,tau_rad,terrain2D%hpos, &
                    mesh%h,mesh%hp,mesh%hpp)
            else
                mesh%h = 0.0
                mesh%hp = 0.0
                mesh%hpp = 0.0
            endif

            allocate(mesh%x_grid(dom%nx, dom%nz,1))
            allocate(mesh%z_grid(dom%nx, dom%nz,1))
            do ii = 1, dom%nz 
            mesh%x_grid(:, ii,1) = mesh%x
            enddo
            do ii = 1, dom%nx
            mesh%z_grid(ii,:,1) = mesh%h(ii) + mesh%z*(dom%Lz - mesh%h(ii))/dom%Lz
            enddo 
        else 
            mesh%ndomain = 1 

            ! compute characteristic of each domain 
            allocate(mesh%xc(mesh%ndomain)) ! to compute the last angle 
            allocate(mesh%zc(mesh%ndomain))
            allocate(mesh%Lxc(mesh%ndomain))
            allocate(mesh%Lzc(mesh%ndomain))
            allocate(mesh%nxc(mesh%ndomain))
            allocate(mesh%nzc(mesh%ndomain))
            allocate(mesh%ac(mesh%ndomain))

            ! set th initial  x coordinate of each sub domain 
            mesh%xc = 0.0
            mesh%zc = 0.0
            mesh%ac = 0
            mesh%Lxc = dom%Lx
            mesh%Lzc = dom%Lz
            
            mesh%nxc(1) = floor(mesh%Lxc(1)/dom%dx) + 1 
            mesh%nzc(1) = floor(mesh%Lzc(1)/dom%dz) + 1


            mesh%nxmax = maxval(mesh%nxc)
            mesh%nzmax = maxval(mesh%nzc)
            dom%nx = mesh%nxmax
            dom%nz = mesh%nzmax

            allocate(mesh%x_grid(mesh%nxmax, mesh%nzmax, mesh%ndomain))
            allocate(mesh%z_grid(mesh%nxmax, mesh%nzmax, mesh%ndomain))
            allocate(mesh%x(mesh%nxmax))
            allocate(mesh%z(mesh%nzmax))

            ! local coordinate
            do ii = 1, mesh%nxmax
                mesh%x(ii) = dom%dx*(ii -1)
            enddo

            do ii = 1, mesh%nzmax
                mesh%z(ii) = dom%dz*(ii -1)
                mesh%x_grid(:,ii,1) = mesh%x
            enddo

            do ii = 1, mesh%nxmax
                mesh%z_grid(ii,:,1) = mesh%z
            enddo

            ! set the connectivty matrix 
            allocate(mesh%connectivity(mesh%ndomain, mesh%ndomain))
            mesh%connectivity = .false.
        end if 
    end subroutine init_mesh

    subroutine init_receiver(tau, output, sol, dom) 
        use types
        implicit none
        ! input variables
        real, intent(in)                                    :: tau
        type(output_parameters), intent(inout)                         :: output
        type(solution), intent(inout)                       :: sol 
        type(domain), intent(in)                            :: dom
        integer                                             :: jj


        ! Init vector for solution
        !-----------------------------------------------------------------------
        ! to save the full plane solution 
        ! check if plane coresponds to propagation angle
        do jj=1,size(output%xplane)
        if ((output%xplane(jj)==0) .and. ((tau==90) .or. (tau==-90) .or. (tau==270))) then 
            output%side = .true.
            print*, 'output%side set to true'
        endif 
        enddo

        do jj=1,size(output%yplane)
        if ((output%yplane(jj)==0) .and. ((tau==0) .or. (tau==180) .or. (tau==-180))) then 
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
            allocate(sol%deltaL_side_intermediate(dom%nx,dom%nz_coarse))
            allocate(sol%deltaL_side(dom%nx_coarse,dom%nz_coarse))
            sol%deltaL_side = 0
            sol%deltaL_side_intermediate = 0
            ! sol%deltaL_int = 0
        endif

        ! to save solution on a line of receiver a z=cst 
        allocate(sol%deltaL_rec_intermediate(dom%nx,output%nb_receiver))
        allocate(sol%deltaL_rec(dom%nx_coarse,output%nb_receiver))
        sol%deltaL_rec_intermediate = 0
        sol%deltaL_rec = 0
    end subroutine init_receiver 

end module
