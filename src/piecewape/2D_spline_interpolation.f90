module interp_2D_spline
    implicit none

    ! Define the generic interface
    interface spline2D_interp
        module procedure interp_real_1d, interp_real_2d
        module procedure interp_cmplx_1d, interp_cmplx_2d
    end interface

    private :: interp_core_real, interp_core_complex

contains
    ! --- 2D WRAPPERS ---
    subroutine interp_real_2d(values, x1, y1, x, y, res)
        real, intent(in)  :: values(:,:),x1(:), y1(:), x(:,:), y(:,:)
        real, intent(out) :: res(:,:)
        call interp_core_real(values, x1, y1, size(values,1), size(values,2), &
                               x, y, size(x), res)
    end subroutine

    subroutine interp_cmplx_2d(values, x1, y1, x, y, res)
        real, intent(in)     :: x1(:), y1(:), x(:,:), y(:,:)
        complex, intent(in)  :: values(:,:)
        complex, intent(out) :: res(:,:)
        call interp_core_complex(values, x1, y1, size(values,1), size(values,2), &
                               x, y, size(x), res)
    end subroutine

    ! --- 1D WRAPPERS ---
    subroutine interp_real_1d(values, x1, y1, x, y, res)
        real, intent(in)  :: values(:,:), x1(:), y1(:), x(:), y(:)
        real, intent(out) :: res(:)
        call interp_core_real(values, x1, y1, size(values,1), size(values,2), &
                               x, y, size(x), res)
    end subroutine

    subroutine interp_cmplx_1d(values, x1, y1, x, y, res)
        real, intent(in)     :: x1(:), y1(:), x(:), y(:)
        complex, intent(in)  :: values(:,:)
        complex, intent(out) :: res(:)
        call interp_core_complex(values, x1, y1, size(values,1), size(values,2), &
                               x, y, size(x), res)
    end subroutine

    subroutine interp_core_real(values, x1, y1, nx, ny,  x2, y2, n_pts, res)

        use bspline_sub_module
        integer, intent(in) :: nx, ny, n_pts
        real, intent(in) :: values(nx, ny)
        real, intent(in) :: x1(nx), y1(ny)
        real, intent(in) :: x2(n_pts), y2(n_pts)
        real, intent(out) :: res(n_pts)

        integer :: ii
        !         Declaration of locale variabales used for the interpolation
        !-------------------------------------------------------------------------------
        integer,parameter :: kx=3, ky=3 , iknot=0
        real, allocatable, dimension(:) :: tx,ty
        real,allocatable, dimension (:,:) :: fKnot

        real,dimension(ky) :: w1
        real,dimension(3*max(kx,ky)) :: w2
        integer :: inbvx,inbvy,iloy, idx,idy, iflag


        ! if (.not. allocated(res)) allocate(res(n_pts))
        allocate(tx(nx+kx))
        allocate(ty(ny+ky))
        allocate(fKnot(nx,ny))

        !have to set these before the first evaluate call:
        inbvx = 1
        inbvy = 1
        iloy  = 1
        idx = 0
        idy = 0
        ! create knots for interpolation
        call db2ink(x1,nx,y1,ny,real(values), &
            & kx,ky,iknot,tx(:),ty(:),fKnot,iflag)

        ! loop over the 2D points of the domain
        do ii = 1,n_pts
        ! interpolation of c
        if (x1(1)<x2(ii) .and. x2(ii)<x1(nx) &
            .and. y1(1)<y2(ii)  .and. y2(ii)<y1(ny)) then 
            call db2val(x2(ii),y2(ii),idx,idy,&
                tx(:),ty(:),nx,ny,kx,ky,&
                fKnot,res(ii) ,iflag,&
                inbvy,inbvy,iloy,&
                w1(:),w2(:),.true.)
        endif 
        enddo
    end subroutine

    ! --- Version for COMPLEX (Double Precision) ---
    subroutine interp_core_complex(values, x1, y1, nx, ny,  x2, y2, n_pts, res)
        use bspline_sub_module
        integer, intent(in) :: nx, ny, n_pts
        complex, intent(in) :: values(nx, ny)
        real, intent(in) :: x1(nx), y1(ny)
        real, intent(in) :: x2(n_pts), y2(n_pts)
        complex, intent(out) :: res(n_pts)

        integer :: ii
        !         Declaration of locale variabales used for the interpolation
        !-------------------------------------------------------------------------------
        integer,parameter :: kx=3, ky=3 , iknot=0
        real, allocatable, dimension(:) :: tx,ty
        real,allocatable, dimension (:,:) :: fKnot
        real, allocatable,  dimension (:) :: f2i, f2r

        real,dimension(ky) :: w1
        real,dimension(3*max(kx,ky)) :: w2
        integer :: inbvx,inbvy,iloy, idx,idy, iflag


        if (.not. allocated(f2i)) allocate(f2i(n_pts))
        if (.not. allocated(f2r)) allocate(f2r(n_pts))
        allocate(tx(nx+kx))
        allocate(ty(ny+ky))
        allocate(fKnot(nx,ny))

        !have to set these before the first evaluate call:
        inbvx = 1
        inbvy = 1
        iloy  = 1
        idx = 0
        idy = 0
        ! create knots for interpolation
        call db2ink(x1,nx,y1,ny,real(values), &
            & kx,ky,iknot,tx(:),ty(:),fKnot,iflag)

        ! loop over the 2D points of the domain
        do ii = 1,n_pts
        ! interpolation of c
        if (x1(1)<x2(ii) .and. x2(ii)<x1(nx) &
            .and. y1(1)<y2(ii)  .and. y2(ii)<y1(ny)) then 
            call db2val(x2(ii),y2(ii),idx,idy,&
                tx(:),ty(:),nx,ny,kx,ky,&
                fKnot,f2r(ii) ,iflag,&
                inbvy,inbvy,iloy,&
                w1(:),w2(:),.true.)
        endif 
        enddo

        inbvx = 1
        inbvy = 1
        iloy  = 1
        idx = 0
        idy = 0
        ! create knots for interpolation
        call db2ink(x1,nx,y1,ny,aimag(values), &
            & kx,ky,iknot,tx(:),ty(:),fKnot,iflag)

        ! loop over the 2D points of the domain
        do ii = 1,n_pts
        ! interpolation of c
        if (x1(1)<x2(ii) .and. x2(ii)<x1(nx) &
            .and. y1(1)<y2(ii)  .and. y2(ii)<y1(ny)) then 
            call db2val(x2(ii),y2(ii),idx,idy,&
                tx(:),ty(:),nx,ny,kx,ky,&
                fKnot,f2i(ii) ,iflag,&
                inbvy,inbvy,iloy,&
                w1(:),w2(:),.true.)
        endif 
        enddo

        res = cmplx(f2r, f2i)
        deallocate(f2r)
        deallocate(f2i)
    end subroutine

end module interp_2D_spline
