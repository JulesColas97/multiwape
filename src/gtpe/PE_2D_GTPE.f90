program PE_2D_GTPE

use types
use utils
use interpo
use read_write
use hdf5
use gtpe
use init
!$ use OMP_LIB


implicit none
character(len=40)                               :: case_name
type(simulation)                                :: simu
type(output_parameters)                         :: output
type(domain)                                    :: dom
! type(frequency)                                 :: freq
type(impedance)                                 :: imp
type(variables_0)                               :: var0
type(perfectly_matched_layer)                   :: pml
type(source)                                    :: src
type(mesh_2D)                                   :: mesh
type(solution)                                  :: sol
type(meanflow3D)                                :: flow3D
type(twente_input)                              :: tinput
type(meanflow2D)                                :: flow2D
type(hill_param)                                :: hill

real, allocatable, dimension(:)                 :: H
integer                                         :: ii,kk, jj
real                                            :: pi = 3.141592653589793

!! read parameters from input config file
!--------------------------------------------------------------------------------
print*, 'read parameters'
!call read_param(case_name,var0,simu,src,imp,output,pml,flow3D,hill)
call read_param(case_name,var0,simu,src,imp,output,pml,flow3D,tinput,hill)

if (simu%external_flow) then
  if (simu%interpolation) then
      call read_h5flow3D(flow3D%fdir,flow3D%fname,flow3D, tinput)
  endif
endif

do kk = 1,size(simu%theta)
    open(kk, file = trim(adjustl(trim(str(int(simu%theta(kk)))))//'.out'),status='REPLACE')
    write(kk,*) 'init angle ', simu%theta(kk)
    write(kk,*) simu%theta
    !---------------------------------------------------------------------------
    ! initiliaze output file
    if (simu%continuation .eqv. .false.) then
      call init_file(case_name,  output%heights)
    endif 
    ! init domain and coarse mesh
    call init_domain(simu%theta(kk), simu, mesh, dom,output%dout)
    allocate(H(floor(dom%Lx/output%dout)))
    H = prof_H(mesh%xi_coarse,hill%h,hill%l,simu%theta(kk)*pi/180,hill%pos)

    ! Write coarse mesh
    call write_mesh(case_name,simu%theta(kk),mesh%xi_coarse,mesh%eta_coarse,H)
    deallocate(H)

    ! writting mean flow
    !-----------------------------------------------------------------------
    call init_mesh(1.0,var0%c,simu, mesh, dom,pml,output%dout)
    write(kk,*) 'dx =',dom%dx
    
    ! define step for meanflow
    output%nbout = ceiling(output%dout/dom%dx)

    ! init meanflow
    call init_meanflow(kk,simu,mesh,hill,flow3D,tinput,flow2D,output%nbout,dom%nx,dom%nz,dom%Lz,var0%c)
    if (simu%external_flow .eqv. .true.) then
      call write_2Dflow(flow2D%u,flow2D%v, flow2D%x, flow2D%z)
    endif
    ! deallocate mesh
    deallocate(mesh%xi)
    deallocate(mesh%eta)

    !deallocate flow
    if (simu%external_flow) then
      deallocate(flow2D%u)
      deallocate(flow2D%v)
        if (simu%interpolation) then
            deallocate(flow2D%x)
            deallocate(flow2D%z)
        endif
    endif
    deallocate(flow2D%epsilon)
    !-----------------------------------------------------------------------

    !---------------------------------------------------------------------------
    ! start loop over frequencies
    do ii = 1, simu%nb_freq
        write(kk,*) 'start propa for freq =',simu%frequencies(ii),'Hz'
        ! init mesh
        !-----------------------------------------------------------------------
        call init_mesh(simu%frequencies(ii),var0%c,simu, mesh, dom,pml,output%dout)
        write(kk,*) 'dx =',dom%dx
        ! create mean flow
        !-----------------------------------------------------------------------
        ! define step for meanflow
        output%nbout = ceiling(output%dout/dom%dx)

        ! init meanflow
        write(kk,*) 'nbout = ', output%nbout
        write(kk,*) 'init meanflow ...'
        call init_meanflow(kk,simu,mesh,hill,flow3D,tinput,flow2D,output%nbout,dom%nx,dom%nz,dom%Lz,var0%c)
        write(kk,*) 'done.'

        ! if (simu%external_flow .eqv. .true.) then
        !   call write_2Dflow(flow2D%u,flow2D%v, flow2D%x, flow2D%z)
        ! endif

        ! Init vector for solution
        !-----------------------------------------------------------------------
        if (output%side) then
            allocate(sol%deltaL_vect(dom%nx,dom%nz_coarse))
            allocate(sol%deltaL_int(dom%nx_coarse,dom%nz_coarse))
            sol%deltaL_vect = 0
            sol%deltaL_int = 0
        endif
        allocate(sol%receiver(dom%nx,output%nb_receiver))
        allocate(sol%receiver_int(dom%nx_coarse,output%nb_receiver))
        sol%receiver  = 0
        sol%receiver_int = 0

        ! GTPE resolution
        !-----------------------------------------------------------------------
        write(kk,*) 'start GTPE resolution...'
        call propa_1angle_1freq_sw(var0,hill,kk,simu%theta(kk),simu%frequencies(ii),src,imp,dom,pml,flow2D, mesh, sol, output)
        write(kk,*) 'done.'

        ! write solution
        !-----------------------------------------------------------------------
        write(kk,*), 'write solution ...'
        do jj = 1,dom%nz_coarse
          ! print*, 'Interpo carto on x'
          ! print*, mesh%xi(2)-mesh%xi(1), mesh%xi_coarse(2)-mesh%xi_coarse(1)
          call interplog(mesh%xi,sol%deltaL_vect(:,jj),mesh%xi_coarse,sol%deltaL_int(:,jj))
        enddo

        do jj = 1,output%nb_receiver
          ! print*, 'Interpo receiver on x'
          call interplog(mesh%xi,sol%receiver(:,jj),mesh%xi_coarse,sol%receiver_int(:,jj))
        enddo

        if (output%side) then
          call write_solution(case_name,simu%theta(kk),simu%frequencies(ii),sol%deltaL_int)
        endif
        call write_receiver(case_name,simu%theta(kk),simu%frequencies(ii),dom%nx_coarse,&
                            & output%heights, sol%receiver_int)

        write(kk,*), 'done.'

        ! Deallocate variables
        !-----------------------------------------------------------------------
        if (output%side) then
            deallocate(sol%deltaL_vect)
            deallocate(sol%deltaL_int)
        endif

        deallocate(sol%receiver)
        deallocate(sol%receiver_int)

        ! deallocate mesh
        deallocate(mesh%xi)
        deallocate(mesh%eta)

        !deallocate flow
        if (simu%external_flow) then
          deallocate(flow2D%u)
          deallocate(flow2D%v)
            if (simu%interpolation) then
                deallocate(flow2D%x)
                deallocate(flow2D%z)
            endif
        endif
        deallocate(flow2D%epsilon)

    write(kk,*) 'done theta = ', simu%theta(kk), 'freq=',simu%frequencies(ii)
    write(kk,*) '*************************************'
    enddo

    deallocate(mesh%xi_coarse)
    deallocate(mesh%eta_coarse)
    ! if delta L true then compute delta L over all frequencies
    close(kk)
enddo
end program PE_2D_GTPE

