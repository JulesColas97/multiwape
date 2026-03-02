program main

use types
use splines
use utils
use interpo
use read_write
use hdf5
use wape
use gtpe
use init


implicit none
! character(len=40)                               :: case_name
type(simulation)                                :: simu
type(output_parameters)                         :: output
type(domain)                                    :: dom
type(frequency)                                 :: freq
type(impedance)                                 :: imp
type(variables_0)                               :: var0
type(perfectly_matched_layer)                   :: pml
type(source)                                    :: src
type(mesh_2D)                                   :: mesh
type(solve)                                     :: M
type(solution)                                  :: sol
type(meanflow3D)                                :: flow3D
type(terrain_elevation)                         :: terrain2D
type(meanflow2D)                                :: flow2D

real, allocatable,dimension(:)                  :: frequencies
real, allocatable,dimension(:)                  :: angles
integer                                         :: ii,kk,jj

! read parameters from input config file
!-------------------------------------------------------------------------------
print*, 'read parameters'
call read_param(var0,simu,src,imp,output,pml,flow3D,terrain2D)

! read flow field from hdf5 file
!-------------------------------------------------------------------------------
if (simu%external_flow) then
    call read_generic_h5flow3D(flow3D, var0%c)
endif

if (terrain2D%ext) then
    call read_h5_terrain2D(terrain2D)
endif


! if continuation start loop on the first not computed angle
!TODO


! start loop on angles
!##########################################################################
do kk = 1,size(simu%theta)
print*, '==================='
print*, 'init propa angle : ', simu%theta(kk)
! init domain and coarse mesh for recording
call init_domain(simu%theta(kk), simu, terrain2D, mesh, dom,output%dout)
! initiliaze output file
if (simu%continuation .eqv. .false.) then
  call init_file(simu%case_name,simu%theta(kk),  output%heights)
endif 

! call init_file(case_name,simu%theta(kk), output%heights)
! write mesh in h5 file
call write_mesh(simu%case_name,simu%theta(kk),mesh)

! deallocate(mesh%H)
! deallocate(mesh%x_grid)
! deallocate(mesh%z_grid)


! Initialize 2D Flow 
!-------------------------------------------------------------------------
! interpolation of the meanflow over the coarse grid
call init_meanflow(kk,simu,mesh,flow3D,flow2D,dom%nx_coarse,dom%nz_coarse,var0%c)

! write 2D inetrpolated meanflow in h5 file
call  write_2Dflow(flow2D%u, flow2D%c, flow2D%x, flow2D%z, simu%theta(kk))
print*, 'mean flow written'

!deallocate flow
deallocate(flow2D%u)
deallocate(flow2D%c)
deallocate(flow2D%x)
deallocate(flow2D%z)

! loop over the frequencies
!##########################################################################
do ii = 1, simu%nb_freq
print*, '-------------------'
print*, 'start propa for frequency: ', simu%frequencies(ii)
! initialize mesh for propa at one frequency
call init_mesh(simu%theta(kk), simu%frequencies(ii),var0%c,simu, terrain2D, mesh, dom,pml,output%dout)
! nbout for the meanflow interpolation over a coarse grid
output%nbout = ceiling(output%dout/dom%dx)

! interpolation of the meanflow over the coarse grid
!-------------------------------------------------------------------------
print*,  'interp meanflow...'
call init_meanflow_freq(kk,simu,mesh,flow2D,output%nbout,dom%nx,dom%nz,var0%c)

! Init vector for solution
!-----------------------------------------------------------------------
! to save the full plane solution 
! check if plane coresponds to propagation angle
do jj=1,size(output%xplane)
  if ((output%xplane(jj)==0) .and. ((simu%theta(kk)==90) .or. (simu%theta(kk)==-90) .or. (simu%theta(kk)==270))) then 
    output%side = .true.
    print*, 'output%side set to true'
  endif 
enddo

do jj=1,size(output%yplane)
  if ((output%yplane(jj)==0) .and. ((simu%theta(kk)==0) .or. (simu%theta(kk)==180) .or. (simu%theta(kk)==-180))) then 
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
    allocate(sol%deltaL_vect(dom%nx,dom%nz_coarse))
    allocate(sol%deltaL_int(dom%nx_coarse,dom%nz_coarse))
    sol%deltaL_vect = 0
    sol%deltaL_int = 0
endif

! to save solution on a line of receiver a z=cst 
allocate(sol%receiver(dom%nx,output%nb_receiver))
allocate(sol%receiver_int(dom%nx_coarse,output%nb_receiver))
sol%receiver  = 0
sol%receiver_int = 0

! perform PE resolution
!-----------------------------------------------------------------------
if (simu%pe_model /= 5) then 
    call  propa_1angle_1freq(var0,simu%theta(kk),simu%frequencies(ii),simu%pe_model,simu%source_height,imp,dom,pml,flow2D, mesh, sol, output)
else if (simu%pe_model == 5) then 
   call propa_1angle_1freq_gtpe(var0, simu%theta(kk), simu%frequencies(ii), simu%source_height, imp, dom, pml, flow2D, simu, mesh, sol, output)
end if


! Interpolation over X dimension for carto
!-----------------------------------------------------------------------
if (output%side) then
  do jj = 1,dom%nz_coarse
    call interplog(mesh%x,sol%deltaL_vect(:,jj),mesh%x_coarse,sol%deltaL_int(:,jj))
  enddo
endif

! Interpolation over X dimension for receivers
do jj = 1,output%nb_receiver
  call interplog(mesh%x,sol%receiver(:,jj),mesh%x_coarse,sol%receiver_int(:,jj))
enddo

! writing solution
!-----------------------------------------------------------------------
print*, 'Writing solution'
if (output%side) then
  call write_side(simu%case_name,simu%theta(kk),simu%frequencies(ii),sol)
endif 

call write_receiver(simu%case_name,simu%theta(kk),simu%frequencies(ii),dom%nx_coarse,&
              & output%heights, sol%receiver_int)

call  write_planes(simu%case_name,simu%theta(kk),simu%frequencies(ii),sol,output)

!dealocate solution
!-----------------------------------------------------------------------
if (output%side) then
  deallocate(sol%deltaL_vect)
  deallocate(sol%deltaL_int)
endif

deallocate(sol%receiver)
deallocate(sol%receiver_int)

! deallocate mesh
deallocate(mesh%x)
deallocate(mesh%z)
deallocate(mesh%x_grid)
deallocate(mesh%z_grid)
deallocate(mesh%h)
deallocate(mesh%hp)
deallocate(mesh%hpp)

!deallocate flow
deallocate(flow2D%h10)
deallocate(flow2D%h12)
deallocate(flow2D%h20)
deallocate(flow2D%h22)
deallocate(flow2D%m)
if (simu%pe_model ==5 ) then 
    deallocate(flow2D%epsilon_eff)
end if 


if (size(output%xplane)>0) then 
  deallocate(sol%xplane)
  deallocate(sol%xcount)
  deallocate(sol%ycoord)
endif

if (size(output%yplane)>0) then 
  deallocate(sol%yplane)
  deallocate(sol%ycount)
  deallocate(sol%xcoord)
endif 

enddo
output%side = output%gen_side
! end loop over frequency
!##########################################################################
! deallocate mesh
deallocate(mesh%x_coarse)
deallocate(mesh%z_coarse)
deallocate(mesh%x_coarse_grid)
deallocate(mesh%z_coarse_grid)
deallocate(mesh%h_coarse)

if (terrain2D%ext) then 
    deallocate(mesh%hKnot)
    deallocate(mesh%htx)
end if 

if (simu%external_flow) then 
deallocate(flow2D%uKnot)
deallocate(flow2D%utx)
deallocate(flow2D%uty)
deallocate(flow2D%cKnot)
deallocate(flow2D%ctx)
deallocate(flow2D%cty)
endif 
! if delta L true then compute delta L over all frequencies
enddo
! end loop over angles 
!##########################################################################
end program main
