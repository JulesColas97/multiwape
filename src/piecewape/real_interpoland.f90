module interpoland_1D
    implicit none

    ! Define the generic interface
    interface create_interpoland
        module procedure create_1D_interpoland
    end interface
    
    interface interpolate_1D
        module procedure interpolate_1D_vector, interpolate_1D_value
    end interface

    private :: create_1D_interpoland
    private :: interpolate_1D_vector
    private :: interpolate_1D_value

contains

subroutine create_1D_interpoland(val, x1, Knot,tx)
    use bspline_sub_module
    implicit none

    ! inout variables
    real, dimension(:), intent(inout)                         :: val
    real, dimension(:), intent(inout)                         :: x1
    real,allocatable,  dimension (:),intent(inout)            :: Knot
    real,allocatable,  dimension (:),intent(inout)            :: tx


    ! local variables
    integer                                                   :: kx = 3     !! order in x
    integer                                                   :: iknot = 0
    integer                                                   :: iflag, nx1
    integer                                                   :: inbvx, idx

    nx1 = size(x1)

    if (.not. allocated(Knot)) allocate(Knot(nx1))
    if (.not. allocated(tx)) allocate(tx(nx1+4))

    idx = 0
    inbvx = 1

    ! real part interpolation
    call db1ink(x1,nx1,val,kx,iknot,tx,Knot,iflag)
end subroutine create_1D_interpoland

function interpolate_1D_vector(Knot,tx, x2) result(val2)
    use bspline_sub_module

    implicit none
    ! input variables
    !-------------------------------------------------------------------------------

    real, dimension (:),intent(in)        :: Knot
    real,  dimension (:),intent(in)       :: tx

    real, dimension (:),intent(in)        :: x2
    real,allocatable,  dimension (:)      :: val2

    ! local variables
    integer                                             :: nx1
    integer                                             :: nx2
    integer                                             :: ii

    !         Declaration of locale variabales used for the interpolation
    !-------------------------------------------------------------------------------
    integer,parameter                                   :: kx=3     !! order in x
    real,dimension(3*4)                                 :: w1
    integer                                             :: inbvx, idx, iflag

    ! initialisation
    !-------------------------------------------------------------------------------
    nx1 = size(Knot)
    nx2 = size(x2)

    if(.not. allocated(val2)) allocate(val2(nx2))

    !have to set these before the first evaluate call:
    idx = 0
    inbvx = 1

    ! evalutae function 
    do ii = 1,nx2
        call db1val(x2(ii),idx,tx,nx1,kx,Knot,val2(ii),iflag,inbvx,w1)
    enddo
end function

function interpolate_1D_value(Knot,tx, x2) result(val2)
    use bspline_sub_module

    implicit none
    ! input variables
    !-------------------------------------------------------------------------------

    real, dimension (:),intent(in)         :: Knot
    real,  dimension (:),intent(in)         :: tx

    real, intent(in)                        :: x2
    real                                    :: val2

    ! local variables
    integer                                             :: nx1
    integer                                             :: nx2
    integer                                             :: ii

    !         Declaration of locale variabales used for the interpolation
    !-------------------------------------------------------------------------------
    integer,parameter                                   :: kx=3     !! order in x
    real,dimension(3*4)                                 :: w1
    integer                                             :: inbvx, idx, iflag

    ! initialisation
    !-------------------------------------------------------------------------------
    nx1 = size(Knot)

    !have to set these before the first evaluate call:
    idx = 0
    inbvx = 1

    ! evalutae function 
    call db1val(x2,idx,tx,nx1,kx,Knot,val2,iflag,inbvx,w1)
end function
end module 
