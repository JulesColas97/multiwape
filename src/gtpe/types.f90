
!! Types module for definition of all the customs types of the progra=
module types

    ! SImulation global parameters
    type simulation
        integer                             :: nb_theta
        integer                             :: nb_freq
        real, allocatable,dimension (:)     :: theta
        real, allocatable,dimension (:)     :: frequencies

        real                                :: Lx1,Lx2,Ly,Lz
        real                                :: dx
        real                                :: cfl 

        logical                             :: external_flow
        logical                             :: interpolation
        logical                             :: uniform
        logical                             :: logarithmic
        real                                :: u0

        logical                             :: continuation

    end type simulation

    !hill parameters
    type hill_param
      real                                :: h,l, pos
    end type hill_param
    ! 2D mesh parameters
    type domain
        integer                             :: nx
        integer                             :: nz
        real                                :: dx
        real                                :: dz
        real                                :: Lx
        real                                :: Lz
        real                                :: x0
        real                                :: z0

        integer                             :: nx_coarse
        integer                             :: nz_coarse
        real                                :: Lx_coarse
        real                                :: Lz_coarse
    end type domain

    ! 2D mesh vector
    type mesh_2D
        real, allocatable, dimension(:)     :: x
        real, allocatable, dimension(:)     :: z
        real, allocatable, dimension(:)     :: xi, xi_coarse
        real, allocatable, dimension(:)     :: eta, eta_coarse
    end type mesh_2D

    !impedance parameters
    type impedance
        real                                :: sigmae
        real                                :: alphae
        complex                             :: Zs
        complex                             :: beta
        logical                             :: rigid
    end type impedance

    type meanflow3D
        logical                             :: ext
        character(len=100)                  :: fdir
        character(len=100)                  :: fname
        real, allocatable,dimension(:,:,:)  :: u, v, w
        real, allocatable,dimension(:)      :: x, y, z
        real                                :: Xs, Ys, Zs, theta
    end type meanflow3D

    type meanflow2D
        logical                             :: ext
        character(len=100)                  :: fname
        real, allocatable,dimension(:,:)    :: u, v, epsilon
        real, allocatable,dimension(:,:)    :: x, z
        real                                :: Xs, Ys, Zs, theta
    end type meanflow2D

    type variables_0
        real                                :: rho    !masse volumique
        real                                :: c      !vitesse du son
        real                                :: gamma  !indice adiabatique
    end type variables_0

    type frequency
        integer                             :: nb
        real                                :: freq
        real                                :: omega
        real                                :: lambda
        real                                :: k0
    end type frequency

    type twente_input
        real                                :: delta ! adimensional parameter
        real                                :: z_i ! adimensional lenth parameter
        real                                :: Lx, Ly, Lz ! adimensional size of the domain
        real                                :: posx,posy,posz ! adimensional position of the source
        real                                :: ratio ! to redimension the flow
    end type twente_input

    type source
        real                                :: pos_x
        real                                :: pos_z
        real                                :: amp
    end type source

    type perfectly_matched_layer
        integer                             :: size
        real                                :: param
        real                                :: n
        integer                             :: iza,izb
        real, allocatable, dimension(:)     :: sigma_a, sigma_b
        real, allocatable, dimension(:)     :: sigmap_a,sigmap_b
    end type perfectly_matched_layer

    type sound_speed
        real, allocatable, dimension(:)     :: c_z
        real, allocatable, dimension(:)     :: n_z
        real, allocatable, dimension(:,:)   :: epsilon
    end type sound_speed

    type solve
        complex                             :: nu
        complex                             :: mu
        complex, allocatable,dimension(:)   :: nu_vect
        complex, allocatable,dimension(:)   :: mu_vect

        complex, allocatable,dimension(:)   :: a_vect
        complex, allocatable,dimension(:)   :: b_vect
        complex, allocatable,dimension(:)   :: c_vect

        complex, allocatable,dimension(:)   :: d_vect
        complex, allocatable,dimension(:)   :: e_vect
        complex, allocatable,dimension(:)   :: f_vect
    end type solve

    type solution
        complex, allocatable,dimension(:)   :: phi, phi_temp
        complex, allocatable,dimension(:,:) :: phi_vect
        complex, allocatable,dimension(:,:) :: p_vect
        real, allocatable,dimension(:)      :: deltaL
        real, allocatable,dimension(:,:)    :: deltaL_vect
        real, allocatable,dimension(:,:)    :: deltaL_int
        real,allocatable,dimension(:,:)     :: receiver
        real,allocatable,dimension(:,:)     :: receiver_int
        integer                             :: nbout
    end type solution

    type output_parameters
        real                                :: dout
        integer                             :: nbout
        integer                             :: nb_receiver
        real, allocatable,dimension(:)      :: heights
        logical                             :: side
        logical                             :: top
    end type output_parameters

end module types

