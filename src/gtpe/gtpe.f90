module gtpe

implicit none

public :: propa_1angle_1freq_dd
public :: propa_1angle_1freq_sw
contains

subroutine propa_1angle_1freq_dd(var0,hill,kthread,theta,f,src,imp,dom,pml,flow2D,mesh,sol,output)
    use types
    use utils
    use interpo
    use read_write
    use hdf5
    implicit none
    ! input parameters
    type(domain), intent(inout)                             :: dom
    type(hill_param), intent(in)                            :: hill
    real, intent(in)                                        :: theta
    integer, intent(in)                                     :: kthread
    type(real), intent(in)                                  :: f
    type(impedance), intent(inout)                          :: imp
    type(variables_0), intent(inout)                        :: var0
    type(perfectly_matched_layer),intent(inout)             :: pml
    type(source), intent(inout)                             :: src
    type(mesh_2D), intent(inout)                            :: mesh
    type(meanflow2D), intent(in)                            :: flow2D
    type(output_parameters),intent(in)                      :: output
    integer                                                 :: nbout, nb_receiver
    ! output
    type(solution), intent(inout)                           :: sol

    ! generel variables
    type(frequency)                                         :: freq
    real                                                    :: pi = 3.141592653589793, ztest
    complex                                                 :: eye = (0,1), phi_interp
    integer                                                 :: ii, kk
    real                                                    :: theta_rad
    integer, parameter                                      :: single = kind(1e0), double = kind(1d0)
    real, allocatable,dimension(:)                          :: H,Hp,Hpp
    ! local variable for the loop
    real                                                    :: temp_cl
    real                                                    :: H_a,Hp_a,Hpp_a
    real                                                    :: H_b, Hp_b, Hpp_b
    real, allocatable, dimension(:)                         :: z_a, z_b, zb_coarse
    complex,allocatable,dimension(:)                        :: Apml_a,Apml_b,Bpml_a,Bpml_b
    complex,allocatable,dimension(:)                        :: alpha_a, beta_a,chi_a, gamma_a
    complex,allocatable,dimension(:)                        :: alphap_a, betap_a, gammap_a
    complex,allocatable,dimension(:)                        :: alpha_b, beta_b,chi_b, gamma_b
    complex,allocatable,dimension(:)                        :: alphap_b, betap_b, gammap_b
    complex,allocatable,dimension(:)                        :: A_alpha, B_alpha
    complex,allocatable,dimension(:)                        :: A_chi, B_chi
    complex,allocatable,dimension(:)                        :: A_gamma, B_gamma
    complex,allocatable,dimension(:)                        :: B_l,B_u,B_d
    complex,allocatable,dimension(:)                        :: A_l,A_u,A_d
    complex                                                 :: A_a, B_a, C_a
    complex                                                 :: A_b,B_b, C_b
    complex                                                 :: L_CL,M_CL,P_CL,N_CL,K_CL,O_CL
    complex                                                 :: Q_CL,T_CL,R_CL,S_CL,U_CL
    complex                                                 :: phi_abarre

    real :: start0, start1, finish
    real :: Ttotal, Tquantity,Tcl, Tsolve, Twrite

    Ttotal=0
    Tquantity=0
    Tcl=0
    Tsolve=0
    Twrite=0

    theta_rad = theta*pi/180
    nbout = output%nbout
    ! init frequency param
    freq%freq = f
    freq%omega = 2*pi*freq%freq
    freq%lambda = var0%c/freq%freq
    freq%k0 = 2*pi/freq%lambda

    imp%Zs = sqrt(4*imp%sigmae/(-eye*freq%omega*var0%gamma*var0%rho)) + var0%c*imp%alphae/(-eye*freq%omega*4*var0%gamma)
    imp%beta = 1/imp%Zs
    if (imp%rigid) then
      !totally reflective
      imp%beta = 0
    endif

    phi_abarre = 0.

    ! ground height definition
    allocate(H(dom%nx))
    allocate(Hp(dom%nx))
    allocate(Hpp(dom%nx))
    call  prof(mesh%xi,hill%h,hill%l,theta_rad,hill%pos,H,Hp,Hpp)
    ! allocate vector for matrix resolution
    !-------------------------------------------------------------------------
    ! allocate mesh
    allocate(z_a(dom%nz), z_b(dom%nz))
    ! allocate pml
    allocate(pml%sigma_a(dom%nz))
    allocate(pml%sigmap_a(dom%nz))
    allocate(pml%sigma_b(dom%nz))
    allocate(pml%sigmap_b(dom%nz))
    allocate(Apml_a(dom%nz),Apml_b(dom%nz),Bpml_a(dom%nz),Bpml_b(dom%nz))

    ! allocate coef
    allocate(alpha_a(dom%nz), beta_a(dom%nz),chi_a(dom%nz), gamma_a(dom%nz))
    allocate(alphap_a(dom%nz), betap_a(dom%nz), gammap_a(dom%nz))
    allocate(alpha_b(dom%nz), beta_b(dom%nz),chi_b(dom%nz), gamma_b(dom%nz))
    allocate(alphap_b(dom%nz), betap_b(dom%nz), gammap_b(dom%nz))
    allocate( A_alpha(dom%nz), B_alpha(dom%nz), A_chi(dom%nz), B_chi(dom%nz),  A_gamma(dom%nz), B_gamma(dom%nz))
    allocate(B_l(dom%nz),B_u(dom%nz),B_d(dom%nz))
    allocate(A_l(dom%nz),A_u(dom%nz),A_d(dom%nz))

    ! init A
    !-----------------------------------------------------------------------
    write(kthread,*) 'Module BC-DD'
    !init Height
    H_a  = H(1)
    Hp_a = Hp(1)
    Hpp_a = Hpp(1)
    z_a = (mesh%eta*(dom%Lz - H_a)/dom%Lz) + H_a

    !init pml
    pml%iza = minloc(abs(z_a-dom%Lz+pml%size*dom%dz),1)
    if (z_a(pml%iza)<(dom%Lz-pml%size*dom%dz)) pml%iza=pml%iza+1
    pml%sigma_a = 0.
    pml%sigmap_a = 0.
    do ii = pml%iza, dom%nz
        pml%sigma_a(ii) = pml%param*((z_a(ii)-dom%Lz+pml%size*dom%dz)/(pml%size*dom%dz))**pml%n
        pml%sigmap_a(ii) = pml%param*pml%n*(z_a(ii)- dom%Lz + pml%size*dom%dz)**(pml%n-1)/(((pml%size*dom%dz)**pml%n))
    enddo
    Apml_a = 1./(1.+eye*pml%sigma_a/freq%omega)**2
    Bpml_a =-eye*pml%sigmap_a/freq%omega/(1+eye*pml%sigma_a/freq%omega)**3

    ! init alpha, beta, chi,gamma
    alpha_a = Apml_a*dom%Lz**2./(dom%Lz-H_a)**2 + Hp_a**2*(dom%Lz-mesh%eta)**2/(dom%Lz-H_a)**2
    beta_a = Bpml_a*dom%Lz/(dom%Lz-H_a) - Hpp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a) &
            - 2*Hp_a**2*(dom%Lz-mesh%eta)/(dom%Lz-H_a)**2 - 2*eye*freq%k0*Hp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a)
    chi_a =  Bpml_a*dom%Lz/(dom%Lz-H_a) + Hpp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a) - &
                      2*eye*freq%k0*Hp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a)
    gamma_a = freq%k0**2*flow2D%epsilon(1,:)

    ! init alphap, betap, gammap
    alphap_a = -alpha_a/(2*eye*freq%k0)
    betap_a = -beta_a/(2*eye*freq%k0) - 2*Hp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a)
    gammap_a = 2*eye*freq%k0 - gamma_a/(2*eye*freq%k0)

    ! Boundary condition on the ground v2
    !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    A_a = Hp_a*(Hp_a**2 + 1)*(dom%Lz**2)/(((dom%Lz-H_a)**2)*2*eye*freq%k0)
    B_a = Hp_a*(-Hpp_a*dom%Lz/(dom%Lz-H_a) - 2*(Hp_a**2)*dom%Lz/(dom%Lz-H_a**2))/(2*eye*freq%k0) + dom%Lz/(dom%Lz - H_a)
    C_a =  eye*freq%k0*sqrt(1+Hp_a**2)*imp%beta - eye*freq%k0*Hp_a
    !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    ! Init solution
    !-----------------------------------------------------------------------
    allocate(sol%phi(dom%nz))
    allocate(sol%phi_temp(dom%nz))
    allocate(sol%deltaL(dom%nz))

    ! Calcul du starter : starter de Salomons (Eqs. (G75) et (G76))
    ! sol%phi = sqrt(eye*freq%k0)*((1.3717-0.3701*(freq%k0*(z_a-src%pos_z))**2)* &
    !        & (exp(-((freq%k0*(z_a-src%pos_z))**2)/3)) + &
    !         & (1-imp%beta)/(1+imp%beta)*(1.3717-0.3701*(freq%k0*(z_a+src%pos_z))**2)* &
    !         & (exp(-((freq%k0*(z_a+src%pos_z))**2)/3)))

    sol%phi = sqrt(eye*freq%k0) * (1.3717 - 0.3701*(freq%k0*(z_a-src%pos_z))**2)*exp(-(1./3.)*(freq%k0*(z_a-src%pos_z))**2)
    sol%deltaL = 0 
    ! x advancement
    !-----------------------------------------------------------------------
    write(kthread,*) "begin x loop ..."
    CALL CPU_TIME(start0)
    do kk = 2,dom%nx-1

      ! init B
      !-----------------------------------------------------------------------
      !init Height
      H_b  = H(kk)
      Hp_b = Hp(kk)
      Hpp_b = Hpp(kk)
      z_b = (mesh%eta*(dom%Lz - H_b)/dom%Lz) + H_b
      !init pml
      pml%izb = minloc(abs(z_b-dom%Lz+pml%size*dom%dz),1)
      if (z_b(pml%izb)<(dom%Lz-pml%size*dom%dz)) then
        pml%izb=pml%izb+1
      endif

      pml%sigma_b = 0.
      pml%sigmap_b = 0.
      do ii = pml%izb, dom%nz
          pml%sigma_b(ii) = pml%param*(abs((z_b(ii)-dom%Lz+pml%size*dom%dz)/(pml%size*dom%dz)))**pml%n
          pml%sigmap_b(ii) = pml%param*pml%n*(abs(z_b(ii)- dom%Lz + pml%size*dom%dz))**(pml%n-1)/(((pml%size*dom%dz)**pml%n))
      enddo
      Apml_b = 1./(1+eye*pml%sigma_b/freq%omega)**2
      Bpml_b =-(eye*pml%sigmap_b/freq%omega)/((1+eye*pml%sigma_b/freq%omega)**3)

      CALL CPU_TIME(start1)
      ! init alpha, beta, chi,gamma
      alpha_b = Apml_b*dom%Lz**2./(dom%Lz-H_b)**2 + (Hp_b**2)*(dom%Lz-mesh%eta)**2/((dom%Lz-H_b)**2)
      beta_b = Bpml_b*dom%Lz/(dom%Lz-H_b) - Hpp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b) &
              - 2*Hp_b**2*(dom%Lz-mesh%eta)/(dom%Lz-H_b)**2 - 2*eye*freq%k0*Hp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b)
      chi_b =  Bpml_b*dom%Lz/(dom%Lz-H_b) + Hpp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b) - &
              2*eye*freq%k0*Hp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b)



      gamma_b = freq%k0**2*flow2D%epsilon(floor((kk)/nbout + 1.),:)

      ! init alphap, betap, gammap
      alphap_b = -alpha_b/(2*eye*freq%k0)
      betap_b = -beta_b/(2*eye*freq%k0) - 2*Hp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b)
      gammap_b = 2*eye*freq%k0 - gamma_b/(2*eye*freq%k0)

      ! calculate intermediate value
      A_alpha = dom%dx*(alpha_a/3 + alpha_b/6)
      B_alpha = dom%dx*(alpha_a/6 + alpha_b/3)

      A_chi = dom%dx*(chi_a/3 + chi_b/6)
      B_chi = dom%dx*(chi_a/6 + chi_b/3)

      A_gamma = dom%dx*(gamma_a/3 + gamma_b/6)
      B_gamma = dom%dx*(gamma_a/6 + gamma_b/3)

      ! calculate matrix coeficients
      B_l = (alphap_b + B_alpha)/(dom%dz**2) - (betap_b + B_chi)/(2*dom%dz)
      B_u = (alphap_b + B_alpha)/(dom%dz**2) + (betap_b + B_chi)/(2*dom%dz)
      B_d = -2*(alphap_b + B_alpha)/(dom%dz**2) + (gammap_b + B_gamma);

      A_l = (alphap_a - A_alpha)/(dom%dz**2) - (betap_a - A_chi)/(2*dom%dz)
      A_u = (alphap_a - A_alpha)/(dom%dz**2) + (betap_a - A_chi)/(2*dom%dz)
      A_d = -2*(alphap_a - A_alpha)/(dom%dz**2) + (gammap_a - A_gamma)


      CALL CPU_TIME(finish)
      Tquantity = Tquantity + (finish-start1)

      CALL CPU_TIME(start1)

      ! Boundary condition on the ground v2
      A_b = Hp_b*(Hp_b**2 + 1)*dom%Lz**2/((dom%Lz-H_b)**2*2*eye*freq%k0)
      B_b = -Hp_b*(Hpp_b*dom%Lz/(dom%Lz-H_b) + 2* Hp_b**2*dom%Lz/(dom%Lz-H_b)**2)/(2*eye*freq%k0) + dom%Lz/(dom%Lz - H_b)
      C_b =  eye*freq%k0*sqrt(1+Hp_b**2)*imp%beta - eye*freq%k0*Hp_b

      ! system resolution
      !>>>>>>>>>>>>>>>>>> parabolize centered version
      !update of the matrix coeficient for the bpoundary condition v2
      B_d(1) = B_d(1) + B_l(1)*(2*A_b/dom%dz**2 - C_b)/(A_b/dom%dz**2 - B_b/(2*dom%dz))
      B_u(1) = B_u(1) - B_l(1)*(A_b/dom%dz**2 +B_b/(2*dom%dz))/(A_b/dom%dz**2 -B_b/(2*dom%dz))

      A_d(1) = A_d(1) + A_l(1)*(2*A_a/dom%dz**2 -C_a)/(A_a/dom%dz**2 - B_a/(2*dom%dz))
      A_u(1) = A_u(1) -A_l(1)*(A_a/dom%dz**2 +B_a/(2*dom%dz))/(A_a/dom%dz**2 -B_a/(2*dom%dz))
      !<<<<<<<<<<<<<<<<<<<<<<<<<

      !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>> parabolized decentered version
      ! update of the matrix coeficient for the boundary condition version decentré
      ! B_d(2) = B_d(2) + B_l(2)*(2*A_b/dom%dz**2 - B_b/dom%dz)/(A_b/dom%dz**2 - B_b/(dom%dz) + C_b)
      ! B_u(2) = B_u(2) + B_l(2)*(-A_b/dom%dz**2)/(A_b/dom%dz**2 - B_b/(dom%dz) + C_b)
      ! B_l(2) = 0.
      !
      ! A_d(2) = A_d(2) + A_l(2)*(2*A_a/dom%dz**2 - B_a/dom%dz)/(A_a/dom%dz**2 - B_a/(dom%dz) + C_a)
      ! A_u(2) = A_u(2)  + A_l(2)*(-A_a/dom%dz**2)/(A_a/dom%dz**2 - B_a/(dom%dz) + C_a)
      ! A_l(2) = 0.
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

      CALL CPU_TIME(finish)
      Tcl = Tcl + (finish-start1)

      CALL CPU_TIME(start1)

      ! resolution
      !>>>>>>>>>>>>>>>>>>>>>>>>>>> v2 and v decentered
      sol%phi_temp(1) = A_d(1)*sol%phi(1) + A_u(1)*sol%phi(2)

      sol%phi_temp(2:dom%nz-1) = A_l(2:dom%nz-1)*sol%phi(1:dom%nz-2) + A_d(2:dom%nz-1)*sol%phi(2:dom%nz-1) &
          & + A_u(2:dom%nz-1)*sol%phi(3:dom%nz)
      sol%phi_temp(dom%nz) = A_l(dom%nz)*sol%phi(dom%nz-1) + A_d(dom%nz)*sol%phi(dom%nz)

      sol%phi = sol%phi_temp

      call res_trid(sol%phi, B_l(2:dom%nz), B_d, B_u(1:dom%nz-1),dom%nz)
      sol%phi(dom%nz) = 0
      ! sol%phi(1) = 0
      !<<<<<<<<<<<<<<<<<<<<<<<<

      CALL CPU_TIME(finish)
      Tsolve = Tsolve + (finish-start1)

      ! solution recording
      CALL CPU_TIME(start1)

      if (kk>=3) then

        ! Interpolation for carto
        do ii=1,dom%nz
        sol%deltaL(ii) =  20*log10(MAX(abs(sol%phi(ii)/sqrt(mesh%xi(kk))*exp(eye*freq%k0*mesh%xi(kk))),1e-10)*sqrt(mesh%xi(kk-1)**2 +(z_b(ii)-src%pos_z)**2))
        enddo
        zb_coarse = (mesh%eta_coarse*(dom%Lz-H_b)/dom%Lz)+H_b
        !call interpo_vector(z_b,sol%deltaL,dom%nz,zb_coarse,sol%deltaL_vect(kk,:),dom%nz_coarse,2)
        ! print*, 'Interpo carto on z'
        ! print*, z_b(2)-z_b(1), zb_coarse(2)-zb_coarse(1)
        call interplog(z_b,sol%deltaL,zb_coarse,sol%deltaL_vect(kk,:))

        ! Interpolatoion receiver
        ! do ii = 1,output%nb_receiver
        !     call interpo_receiver(z_b,sol%phi,size(sol%phi),output%heights(ii)+H_b,phi_interp)
        !     sol%receiver(kk,ii) = 20*log10(max(abs(phi_interp*exp(eye*freq%k0*mesh%xi(kk))/sqrt(mesh%xi(kk))),1e-10) &
        !           &*sqrt(mesh%xi(kk)**2 +(output%heights(ii)-src%pos_z)**2))
        ! enddo

        ! print*, 'Interpo receiver on z'
        call interplog(z_b,sol%deltaL,output%heights+H_b,sol%receiver(kk,:))
      endif


      CALL CPU_TIME(finish)
      Twrite = Twrite + (finish-start1)

      H_a  =H_b
      Hp_a = Hp_b
      Hpp_a = Hpp_b
      z_a = z_b
      !init pml
      pml%iza = pml%izb
      pml%sigma_a = pml%sigma_b
      pml%sigmap_a = pml%sigmap_b
      Apml_a = Apml_b
      Bpml_a =Bpml_b
      ! init alpha, beta, chi,gamma
      alpha_a = alpha_b
      beta_a = beta_b
      chi_a = chi_b
      gamma_a = gamma_b
      ! init alphap, betap, gammap
      alphap_a = alphap_b
      betap_a = betap_b
      gammap_a =gammap_b
      ! Boundary condition on the ground
      A_a = A_b
      B_a = B_b
      C_a = C_b

    enddo
    CALL CPU_TIME(finish)

    Ttotal = finish-start0
    write(kthread,*) 'done.'
    write(kthread,*)  'x loop time : ', Ttotal, 's'
    write(kthread,*) 'Quantity : ', Tquantity/Ttotal*100, '%'
    write(kthread,*) 'CL : ', Tcl/Ttotal*100,'%'
    write(kthread,*)  'Solve : ', Tsolve/Ttotal *100, '%'
    write(kthread,*)  'Interpo :', Twrite/Ttotal*100, '%'

    deallocate(pml%sigma_a)
    deallocate(pml%sigmap_a)
    deallocate(pml%sigma_b)
    deallocate(pml%sigmap_b)
    deallocate(Apml_a,Apml_b,Bpml_a,Bpml_b)

    ! deallocate coef
    deallocate(alpha_a, beta_a,chi_a, gamma_a)
    deallocate(alphap_a, betap_a, gammap_a)
    deallocate(alpha_b, beta_b,chi_b, gamma_b)
    deallocate(alphap_b, betap_b, gammap_b)
    deallocate(A_alpha, B_alpha, A_chi, B_chi,  A_gamma, B_gamma)
    deallocate(B_l,B_u,B_d)
    deallocate(A_l,A_u,A_d)
    deallocate(H)
    deallocate(Hp)
    deallocate(Hpp)
    deallocate(z_a)
    deallocate(z_b)

    !dealocate solution
    deallocate(sol%phi)
    deallocate(sol%phi_temp)
    deallocate(sol%deltaL)

end subroutine propa_1angle_1freq_dd


subroutine propa_1angle_1freq_sw(var0,hill,kthread,theta,f,src,imp,dom,pml,flow2D,mesh,sol,output)
    use types
    use utils
    use interpo
    use read_write
    use hdf5
    implicit none
    ! input parameters
    type(domain), intent(inout)                             :: dom
    type(hill_param), intent(in)                            :: hill
    real, intent(in)                                        :: theta
    integer, intent(in)                                     :: kthread
    type(real), intent(in)                                  :: f
    type(impedance), intent(inout)                          :: imp
    type(variables_0), intent(inout)                        :: var0
    type(perfectly_matched_layer),intent(inout)             :: pml
    type(source), intent(inout)                             :: src
    type(mesh_2D), intent(inout)                            :: mesh
    type(meanflow2D), intent(in)                            :: flow2D
    type(output_parameters),intent(in)                      :: output
    integer                                                 :: nbout, nb_receiver
    ! output
    type(solution), intent(inout)                           :: sol

    ! generel variables
    type(frequency)                                         :: freq
    real                                                    :: pi = 3.1415, ztest
    complex                                                 :: eye = (0,1), phi_interp
    integer                                                 :: ii, kk
    real                                                    :: theta_rad
    integer, parameter                                      :: single = kind(1e0), double = kind(1d0)
    real, allocatable,dimension(:)                          :: H,Hp,Hpp
    ! local variable for the loop
    real                                                    :: temp_cl
    real                                                    :: H_a,Hp_a,Hpp_a
    real                                                    :: H_b, Hp_b, Hpp_b
    real, allocatable, dimension(:)                         :: z_a, z_b, zb_coarse
    complex,allocatable,dimension(:)                        :: Apml_a,Apml_b,Bpml_a,Bpml_b
    complex,allocatable,dimension(:)                        :: alpha_a, beta_a,chi_a, gamma_a
    complex,allocatable,dimension(:)                        :: alphap_a, betap_a, gammap_a
    complex,allocatable,dimension(:)                        :: alpha_b, beta_b,chi_b, gamma_b
    complex,allocatable,dimension(:)                        :: alphap_b, betap_b, gammap_b
    complex,allocatable,dimension(:)                        :: A_alpha, B_alpha
    complex,allocatable,dimension(:)                        :: A_chi, B_chi
    complex,allocatable,dimension(:)                        :: A_gamma, B_gamma
    complex,allocatable,dimension(:)                        :: B_l,B_u,B_d
    complex,allocatable,dimension(:)                        :: A_l,A_u,A_d
    complex                                                 :: A_a, B_a, C_a
    complex                                                 :: A_b,B_b, C_b
    complex                                                 :: L_CL,M_CL,P_CL,N_CL,K_CL,O_CL
    complex                                                 :: Q_CL,T_CL,R_CL,S_CL,U_CL
    complex                                                 :: phi_abarre
    complex,allocatable,dimension(:)                        :: phi_a

    real, allocatable, dimension(:)                         :: intermediate1
    complex                                                 ::  one_2ik0, intermediate2, intermediate3
    real :: start0, start1, finish
    real :: Ttotal, Tquantity,Tcl, Tsolve, Twrite

    Ttotal=0
    Tquantity=0
    Tcl=0
    Tsolve=0
    Twrite=0

    theta_rad = theta*pi/180
    nbout = output%nbout
    ! init frequency param
    freq%freq = f
    freq%omega = 2*pi*freq%freq
    freq%lambda = var0%c/freq%freq
    freq%k0 = 2*pi/freq%lambda

    imp%Zs = sqrt(4*imp%sigmae/(-eye*freq%omega*var0%gamma*var0%rho)) + var0%c*imp%alphae/(-eye*freq%omega*4*var0%gamma)
    imp%beta = 1/imp%Zs
    if (imp%rigid) then
      !totally reflective
      imp%beta = 0
    endif
    ! ground height definition
    allocate(H(dom%nx))
    allocate(Hp(dom%nx))
    allocate(Hpp(dom%nx))
    call  prof(mesh%xi,hill%h,hill%l,theta_rad,hill%pos,H,Hp,Hpp)
    ! allocate vector for matrix resolution
    !-------------------------------------------------------------------------
    ! allocate mesh
    allocate(z_a(dom%nz), z_b(dom%nz))
    ! allocate pml
    allocate(pml%sigma_a(dom%nz))
    allocate(pml%sigmap_a(dom%nz))
    allocate(pml%sigma_b(dom%nz))
    allocate(pml%sigmap_b(dom%nz))
    allocate(Apml_a(dom%nz),Apml_b(dom%nz),Bpml_a(dom%nz),Bpml_b(dom%nz))

    ! allocate coef
    allocate(alpha_a(dom%nz), beta_a(dom%nz),chi_a(dom%nz), gamma_a(dom%nz),intermediate1(dom%nz))
    allocate(alphap_a(dom%nz), betap_a(dom%nz), gammap_a(dom%nz))
    allocate(alpha_b(dom%nz), beta_b(dom%nz),chi_b(dom%nz), gamma_b(dom%nz))
    allocate(alphap_b(dom%nz), betap_b(dom%nz), gammap_b(dom%nz))
    allocate( A_alpha(dom%nz), B_alpha(dom%nz), A_chi(dom%nz), B_chi(dom%nz),  A_gamma(dom%nz), B_gamma(dom%nz))
    allocate(B_l(dom%nz),B_u(dom%nz),B_d(dom%nz))
    allocate(A_l(dom%nz),A_u(dom%nz),A_d(dom%nz))

    write(kthread,*) 'Module BC-SW'

    !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    ! intermediate 
    one_2ik0 = 1/(2*eye*freq%k0)
    ! init A
    !-----------------------------------------------------------------------
    !init Height
    H_a  = H(1)
    Hp_a = Hp(1)
    Hpp_a = Hpp(1)
    z_a = (mesh%eta*(dom%Lz - H_a)/dom%Lz) + H_a

    !init pml
    pml%iza = minloc(abs(z_a-dom%Lz+pml%size*dom%dz),1)
    if (z_a(pml%iza)<(dom%Lz-pml%size*dom%dz)) pml%iza=pml%iza+1
    pml%sigma_a = 0.
    pml%sigmap_a = 0.
    do ii = pml%iza, dom%nz
        pml%sigma_a(ii) = pml%param*((z_a(ii)-dom%Lz+pml%size*dom%dz)/(pml%size*dom%dz))**pml%n
        pml%sigmap_a(ii) = pml%param*pml%n*(z_a(ii)- dom%Lz + pml%size*dom%dz)**(pml%n-1)/(((pml%size*dom%dz)**pml%n))
    enddo
    Apml_a = 1./(1.+eye*pml%sigma_a/freq%omega)**2
    Bpml_a =-eye*pml%sigmap_a/freq%omega/(1+eye*pml%sigma_a/freq%omega)**3

    ! init alpha, beta, chi,gamma
    alpha_a = Apml_a*dom%Lz**2./(dom%Lz-H_a)**2 + Hp_a**2*(dom%Lz-mesh%eta)**2/(dom%Lz-H_a)**2
    beta_a = Bpml_a*dom%Lz/(dom%Lz-H_a) - Hpp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a) &
            - 2*Hp_a**2*(dom%Lz-mesh%eta)/(dom%Lz-H_a)**2 - 2*eye*freq%k0*Hp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a)
    chi_a =  Bpml_a*dom%Lz/(dom%Lz-H_a) + Hpp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a) - &
                      2*eye*freq%k0*Hp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a)
    gamma_a = freq%k0**2*flow2D%epsilon(1,:)

    ! init alphap, betap, gammap
    alphap_a = -alpha_a/(2*eye*freq%k0)
    betap_a = -beta_a/(2*eye*freq%k0) - 2*Hp_a*(dom%Lz-mesh%eta)/(dom%Lz-H_a)
    gammap_a = 2*eye*freq%k0 - gamma_a/(2*eye*freq%k0)

    ! Boundary condition on the ground v3 (cf Sak et Wes)
    !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    A_a = -Hp_a/(2*dom%dx)
    B_a = (1+Hp_a**2)/(2*dom%dz)*dom%Lz/(dom%Lz-H_a)
    C_a = (eye*freq%k0*sqrt(1+Hp_a**2)*imp%beta - eye*freq%k0*Hp_a)
    !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

    ! Init solution
    !-----------------------------------------------------------------------
    allocate(sol%phi(dom%nz))
    allocate(phi_a(dom%nz))
    allocate(sol%phi_temp(dom%nz))
    allocate(sol%deltaL(dom%nz))

    ! Calcul du starter : starter de Salomons (Eqs. (G75) et (G76))
    ! sol%phi = sqrt(eye*freq%k0)*((1.3717-0.3701*(freq%k0*(z_a-src%pos_z))**2)* &
    !        & (exp(-((freq%k0*(z_a-src%pos_z))**2)/3)) + &
    !         & (1-imp%beta)/(1+imp%beta)*(1.3717-0.3701*(freq%k0*(z_a+src%pos_z))**2)* &
    !         & (exp(-((freq%k0*(z_a+src%pos_z))**2)/3)))

    sol%phi = sqrt(eye*freq%k0) * (1.3717 - 0.3701*(freq%k0*(z_a-src%pos_z))**2)*exp(-(1./3.)*(freq%k0*(z_a-src%pos_z))**2)
    phi_abarre = 0.
    ! x advancement
    !-----------------------------------------------------------------------
    write(kthread,*) "begin x loop ..."
    CALL CPU_TIME(start0)
    do kk = 2,dom%nx-1

      ! init B
      !-----------------------------------------------------------------------
      !init Height
      H_b  = H(kk)
      Hp_b = Hp(kk)
      Hpp_b = Hpp(kk)
      z_b = (mesh%eta*(dom%Lz - H_b)/dom%Lz) + H_b
      !init pml
      pml%izb = minloc(abs(z_b-dom%Lz+pml%size*dom%dz),1)
      if (z_b(pml%izb)<(dom%Lz-pml%size*dom%dz)) then
        pml%izb=pml%izb+1
      endif

      pml%sigma_b = 0.
      pml%sigmap_b = 0.
      do ii = pml%izb, dom%nz
          pml%sigma_b(ii) = pml%param*(abs((z_b(ii)-dom%Lz+pml%size*dom%dz)/(pml%size*dom%dz)))**pml%n
          pml%sigmap_b(ii) = pml%param*pml%n*(abs(z_b(ii)- dom%Lz + pml%size*dom%dz))**(pml%n-1)/(((pml%size*dom%dz)**pml%n))
      enddo
      Apml_b = 1./(1+eye*pml%sigma_b/freq%omega)**2
      Bpml_b =-(eye*pml%sigmap_b/freq%omega)/((1+eye*pml%sigma_b/freq%omega)**3)

      CALL CPU_TIME(start1)
      ! init alpha, beta, chi,gamma
      
      !>>>>>>>>>>>>>>>>>>>>>>>>>> without intermediate
      alpha_b = Apml_b*dom%Lz**2./(dom%Lz-H_b)**2 + (Hp_b**2)*(dom%Lz-mesh%eta)**2/((dom%Lz-H_b)**2)

      beta_b = Bpml_b*dom%Lz/(dom%Lz-H_b) - Hpp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b) &
              - 2*Hp_b**2*(dom%Lz-mesh%eta)/(dom%Lz-H_b)**2 - 2*eye*freq%k0*Hp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b)
      chi_b =  Bpml_b*dom%Lz/(dom%Lz-H_b) + Hpp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b) - &
              2*eye*freq%k0*Hp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b)
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< with intermediate 
      ! intermediate1 = (dom%Lz-mesh%eta)/(dom%Lz-H_b)
      ! alpha_b = Apml_b*dom%Lz**2./(dom%Lz-H_b)**2 + (Hp_b**2)*intermediate1**2

      ! beta_b = Bpml_b*dom%Lz/(dom%Lz-H_b) - Hpp_b*intermediate1 &
      !         - 2*Hp_b**2*intermediate1**2 - 2*eye*freq%k0*Hp_b*intermediate1
      ! chi_b =  Bpml_b*dom%Lz/(dom%Lz-H_b) + Hpp_b*intermediate1 - &
      !         2*eye*freq%k0*Hp_b*intermediate1
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< with intermediate 


      gamma_b = freq%k0**2*flow2D%epsilon(floor((kk)/nbout + 1.),:)

      ! init alphap, betap, gammap
      !>>>>>>>>>>>>>>>>>>>>>>>>>> without intermediate
      ! alphap_b = -alpha_b/(2*eye*freq%k0)
      ! betap_b = -beta_b/(2*eye*freq%k0) - 2*Hp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b)
      ! gammap_b = 2*eye*freq%k0 - gamma_b/(2*eye*freq%k0)
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< with intermediate 
      alphap_b = -alpha_b*one_2ik0
      betap_b = -beta_b*one_2ik0 - 2*Hp_b*(dom%Lz-mesh%eta)/(dom%Lz-H_b)
      gammap_b = 2*eye*freq%k0 - gamma_b*one_2ik0
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< with intermediate 

      ! calculate intermediate value
      A_alpha = dom%dx*(alpha_a/3 + alpha_b/6)
      B_alpha = dom%dx*(alpha_a/6 + alpha_b/3)

      A_chi = dom%dx*(chi_a/3 + chi_b/6)
      B_chi = dom%dx*(chi_a/6 + chi_b/3)

      A_gamma = dom%dx*(gamma_a/3 + gamma_b/6)
      B_gamma = dom%dx*(gamma_a/6 + gamma_b/3)

      ! calculate matrix coeficients
      B_l = (alphap_b + B_alpha)/(dom%dz**2) - (betap_b + B_chi)/(2*dom%dz)
      B_u = (alphap_b + B_alpha)/(dom%dz**2) + (betap_b + B_chi)/(2*dom%dz)
      B_d = -2*(alphap_b + B_alpha)/(dom%dz**2) + (gammap_b + B_gamma);

      A_l = (alphap_a - A_alpha)/(dom%dz**2) - (betap_a - A_chi)/(2*dom%dz)
      A_u = (alphap_a - A_alpha)/(dom%dz**2) + (betap_a - A_chi)/(2*dom%dz)
      A_d = -2*(alphap_a - A_alpha)/(dom%dz**2) + (gammap_a - A_gamma)


      CALL CPU_TIME(finish)
      Tquantity = Tquantity + (finish-start1)

      CALL CPU_TIME(start1)

      ! boundary condition v3 saak et Wes
      ! !>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
      A_b = -Hp_b/(2*dom%dx)
      B_b = (1+Hp_b**2)/(2*dom%dz)*dom%Lz/(dom%Lz-H_b)
      C_b = (eye*freq%k0*sqrt(1+Hp_b**2)*imp%beta - eye*freq%k0*Hp_b)

      !>>>>>>>>>>>>>>>>>>>>>>>>>> without intermediate
      ! L_CL = 1 + A_a/(3*B_a-C_a)*(4*A_b)/(3*B_b-C_b-3*A_b)
      ! M_CL = 4*B_a/(3*B_a-C_a)
      ! P_CL = -B_a/(3*B_a-C_a)
      ! N_CL = A_a/(3*B_a-C_a)*4*B_b/(3*B_b-C_b-3*A_b)
      ! K_CL = -A_a/(3*B_a-C_a)*B_b/(3*B_b-C_b-3*A_b)
      ! O_CL = A_a/(3*B_a-C_a)*A_b/(3*B_b-C_b-3*A_b) - A_a/(3*B_a-C_a)
      ! Q_CL = -4*A_b/(3*B_b-C_b-3*A_b)*4*B_a/(3*B_a-C_a)
      ! T_CL = 4*A_b/(3*B_b-C_b-3*A_b)*B_a/(3*B_a-C_a)
      ! R_CL = 4*B_b/(3*B_b-C_b-3*A_b)
      ! U_CL = -B_b/(3*B_b-C_b-3*A_b)
      ! S_CL = A_b/(3*B_b-C_b-3*A_b) + (4*A_b)/(3*B_b-C_b-3*A_b)*A_a/(3*B_a-C_a)
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< with intermediate 
      intermediate2 = 1/(3*B_a-C_a)
      intermediate3 = 1/(3*B_b-C_b-3*A_b)

      L_CL = 1 + A_a*intermediate2*(4*A_b)*intermediate3
      M_CL = 4*B_a*intermediate2
      P_CL = -B_a*intermediate2
      N_CL = A_a*intermediate2*4*B_b*intermediate3
      K_CL = -A_a*intermediate2*B_b*intermediate3
      O_CL = A_a*intermediate2*A_b*intermediate3 - A_a*intermediate2
      Q_CL = -4*A_b*intermediate3*4*B_a*intermediate2
      T_CL = 4*A_b*intermediate3*B_a*intermediate2
      R_CL = 4*B_b*intermediate3
      U_CL = -B_b*intermediate3
      S_CL = A_b*intermediate3 + (4*A_b)*intermediate3*A_a*intermediate2
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<< with intermediate 


      B_d(2) = L_CL*B_d(2) + R_CL*B_l(2) - N_CL*A_l(2)
      B_u(2) = L_CL*B_u(2) + U_CL*B_l(2) - K_CL*A_l(2)


      A_d(2) = L_CL*A_d(2) + M_CL*A_l(2) - Q_CL*B_l(2)
      A_u(2) = L_CL*A_u(2) + P_CL*A_l(2) - T_CL*B_l(2)
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<

      CALL CPU_TIME(finish)
      Tcl = Tcl + (finish-start1)
      CALL CPU_TIME(start1)

      !>>>>>>>>>>>>>>>>>>>>>>>>>>>> v3 Saak et We
      ! sol%phi_temp = 0.
      ! sol%phi_temp(2) = A_d(2)*sol%phi(2) + A_u(2)*sol%phi(3)
      ! sol%phi_temp(3:dom%nz-1) = A_l(3:dom%nz-1)*sol%phi(2:dom%nz-2) + A_d(3:dom%nz-1)*sol%phi(3:dom%nz-1) &
      !     & + A_u(3:dom%nz-1)*sol%phi(4:dom%nz)
      ! sol%phi_temp(dom%nz) = A_l(dom%nz)*sol%phi(dom%nz-1) + A_d(dom%nz)*sol%phi(dom%nz)
      ! sol%phi_temp(2) = sol%phi_temp(2) + (O_CL*A_l(2) - S_CL*B_l(2))*phi_abarre
      ! !sol%phi = sol%phi_temp
      ! call res_trid(sol%phi_temp(2:dom%nz), B_l(3:dom%nz), B_d(2:dom%nz), B_u(2:dom%nz-1),dom%nz-1)
      !
      ! sol%phi(1) = M_CL/L_CL*sol%phi(2) + P_CL/L_CL*sol%phi(3) + &
      !   N_CL/L_CL*sol%phi_temp(2) + K_CL/L_CL*sol%phi_temp(3) + O_CL/L_CL*phi_abarre
      !
      ! sol%phi_temp(1) = Q_CL/L_CL*sol%phi(2) + T_CL/L_CL*sol%phi(3) + &
      !     R_CL/L_CL*sol%phi_temp(2) + U_CL/L_CL*sol%phi_temp(3) + S_CL/L_CL*phi_abarre
      ! sol%phi(dom%nz) = 0
      ! phi_abarre = sol%phi(1)
      ! sol%phi = sol%phi_temp
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

      !>>>>>>>>>>>>>>>>>>>>>>>>>>>> v3 Saak et We
      phi_a = sol%phi
      ! A*phi(a) 
      sol%phi_temp(2) = A_d(2)*sol%phi(2) + A_u(2)*sol%phi(3)
      sol%phi_temp(3:dom%nz-1) = A_l(3:dom%nz-1)*sol%phi(2:dom%nz-2) + A_d(3:dom%nz-1)*sol%phi(3:dom%nz-1) &
          & + A_u(3:dom%nz-1)*sol%phi(4:dom%nz)
      sol%phi_temp(dom%nz) = A_l(dom%nz)*sol%phi(dom%nz-1) + A_d(dom%nz)*sol%phi(dom%nz)


      sol%phi_temp(2) = sol%phi_temp(2) + (O_CL*A_l(2) - S_CL*B_l(2))*phi_abarre

      call res_trid(sol%phi_temp(2:dom%nz),B_l(3:dom%nz), B_d(2:dom%nz), B_u(2:dom%nz-1),dom%nz-1)

      sol%phi = sol%phi_temp
      phi_a(1) = M_CL/L_CL*phi_a(2) + P_CL/L_CL*phi_a(3) + &
        N_CL/L_CL*sol%phi(2) + K_CL/L_CL*sol%phi(3) + O_CL/L_CL*phi_abarre

      sol%phi(1) = Q_CL/L_CL*phi_a(2) + T_CL/L_CL*phi_a(3) + &
          R_CL/L_CL*sol%phi(2) + U_CL/L_CL*sol%phi(3) + S_CL/L_CL*phi_abarre

      sol%phi(dom%nz) = 0
      !<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

      CALL CPU_TIME(finish)
      Tsolve = Tsolve + (finish-start1)
      CALL CPU_TIME(start1)

      if (kk>=2) then
        ! Interpolation for carto
        do ii=1,dom%nz
        sol%deltaL(ii) =  20*log10(MAX(abs(sol%phi(ii)/sqrt(mesh%xi(kk))*exp(eye*freq%k0*mesh%xi(kk)))* &
                                            & sqrt(mesh%xi(kk-1)**2 +(z_b(ii)-src%pos_z)**2),1e-10))
        enddo
        zb_coarse = (mesh%eta_coarse*(dom%Lz-H_b)/dom%Lz)+H_b

        call interplog(z_b,sol%deltaL,zb_coarse,sol%deltaL_vect(kk,:))
        call interplog(z_b,sol%deltaL,output%heights+H_b,sol%receiver(kk,:))

      endif


      CALL CPU_TIME(finish)
      Twrite = Twrite + (finish-start1)

      H_a  =H_b
      Hp_a = Hp_b
      Hpp_a = Hpp_b
      z_a = z_b
      !init pml
      pml%iza = pml%izb
      pml%sigma_a = pml%sigma_b
      pml%sigmap_a = pml%sigmap_b
      Apml_a = Apml_b
      Bpml_a =Bpml_b
      ! init alpha, beta, chi,gamma
      alpha_a = alpha_b
      beta_a = beta_b
      chi_a = chi_b
      gamma_a = gamma_b
      ! init alphap, betap, gammap
      alphap_a = alphap_b
      betap_a = betap_b
      gammap_a =gammap_b
      ! Boundary condition on the ground
      A_a = A_b
      B_a = B_b
      C_a = C_b
      phi_abarre = phi_a(1)
    enddo
    CALL CPU_TIME(finish)
    Ttotal = finish-start0
    write(kthread,*) 'done.'
    write(kthread,*)  'x loop time : ', Ttotal, 's'
    write(kthread,*) 'Quantity : ', Tquantity/Ttotal*100, '%'
    write(kthread,*) 'CL : ', Tcl/Ttotal*100,'%'
    write(kthread,*)  'Solve : ', Tsolve/Ttotal *100, '%'
    write(kthread,*)  'Interpo :', Twrite/Ttotal*100, '%'

    deallocate(pml%sigma_a)
    deallocate(pml%sigmap_a)
    deallocate(pml%sigma_b)
    deallocate(pml%sigmap_b)
    deallocate(Apml_a,Apml_b,Bpml_a,Bpml_b)

    ! deallocate coef
    deallocate(alpha_a, beta_a,chi_a, gamma_a)
    deallocate(alphap_a, betap_a, gammap_a)
    deallocate(alpha_b, beta_b,chi_b, gamma_b,intermediate1)
    deallocate(alphap_b, betap_b, gammap_b)
    deallocate(A_alpha, B_alpha, A_chi, B_chi,  A_gamma, B_gamma)
    deallocate(B_l,B_u,B_d)
    deallocate(A_l,A_u,A_d)
    deallocate(H)
    deallocate(Hp)
    deallocate(Hpp)
    deallocate(z_a)
    deallocate(z_b)

    !dealocate solution
    deallocate(sol%phi)
    deallocate(sol%phi_temp)
    deallocate(sol%deltaL)
    deallocate(phi_a)

end subroutine propa_1angle_1freq_sw
end module gtpe

