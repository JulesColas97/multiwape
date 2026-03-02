module fast_interp
    implicit none

    ! Define the generic interface
    interface bilinear_interp
        module procedure interp_real_1d, interp_real_2d
        module procedure interp_cmplx_1d, interp_cmplx_2d
    end interface

    private :: interp_core_real, interp_core_complex

contains
    ! --- 2D WRAPPERS ---
    subroutine interp_real_2d(values, x_min, y_min, dx, dy, x, y, res)
        real, intent(in)  :: values(:,:), x(:,:), y(:,:), x_min, y_min, dx, dy
        real, intent(out) :: res(:,:)
        call interp_core_real(values, size(values,1), size(values,2), x_min, y_min, dx, dy, &
                              x, y, size(x), res)
    end subroutine

    subroutine interp_cmplx_2d(values, x_min, y_min, dx, dy, x, y, res)
        real, intent(in)     :: x_min, y_min, dx, dy, x(:,:), y(:,:)
        complex, intent(in)  :: values(:,:)
        complex, intent(out) :: res(:,:)
        call interp_core_complex(values, size(values,1), size(values,2), x_min, y_min, dx, dy, &
                               x, y, size(x), res)
    end subroutine

    ! --- 1D WRAPPERS ---
    subroutine interp_real_1d(values, x_min, y_min, dx, dy, x, y, res)
        real, intent(in)  :: values(:,:), x(:), y(:), x_min, y_min, dx, dy
        real, intent(out) :: res(:)
        call interp_core_real(values, size(values,1), size(values,2), x_min, y_min, dx, dy, &
                              x, y, size(x), res)
    end subroutine

    subroutine interp_cmplx_1d(values, x_min, y_min, dx, dy, x, y, res)
        real, intent(in)     :: x_min, y_min, dx, dy, x(:), y(:)
        complex, intent(in)  :: values(:,:)
        complex, intent(out) :: res(:)
        call interp_core_complex(values, size(values,1), size(values,2), x_min, y_min, dx, dy, &
                               x, y, size(x), res)
    end subroutine

    ! --- Version for REAL (Double Precision) ---
    subroutine interp_core_real(values, nx, ny, x_min, y_min, dx, dy, x, y, n_pts, res)
        integer, intent(in) :: nx, ny, n_pts
        real, intent(in) :: x_min, y_min, dx, dy
        real, intent(in) :: values(nx, ny)
        real, intent(in) :: x(n_pts), y(n_pts)
        real, intent(out) :: res(n_pts)

        integer :: i, ix, iy
        real :: x_rel, y_rel, fx, fy, inv_dx, inv_dy

        inv_dx = 1.0 / dx
        inv_dy = 1.0 / dy

        do i = 1, n_pts
            x_rel = (x(i) - x_min) * inv_dx
            y_rel = (y(i) - y_min) * inv_dy

            ix = int(x_rel) + 1
            iy = int(y_rel) + 1
            if (ix < 1 .or. ix >= nx-1 .or. iy < 1 .or. iy >= ny-1) then
                ! res(i) = 0.0
                cycle
            end if

            fx = x_rel - floor(x_rel)
            fy = y_rel - floor(y_rel)

            res(i) = (1.0 - fx) * (1.0 - fy) * values(ix, iy)     + &
                     fx * (1.0 - fy) * values(ix+1, iy)   + &
                     (1.0 - fx) * fy * values(ix, iy+1)   + &
                     fx * fy * values(ix+1, iy+1)
        end do
    end subroutine 

    ! --- Version for COMPLEX (Double Precision) ---
    subroutine interp_core_complex(values, nx, ny, x_min, y_min, dx, dy, x, y, n_pts, res)
        integer, intent(in) :: nx, ny, n_pts
        real, intent(in) :: x_min, y_min, dx, dy
        complex, intent(in) :: values(nx, ny)
        real, intent(in) :: x(n_pts), y(n_pts)
        complex, intent(out) :: res(n_pts)

        integer :: i, ix, iy
        real :: x_rel, y_rel, fx, fy, inv_dx, inv_dy

        inv_dx = 1.0 / dx
        inv_dy = 1.0 / dy

        do i = 1, n_pts
            x_rel = (x(i) - x_min) * inv_dx
            y_rel = (y(i) - y_min) * inv_dy

            ix = int(x_rel) + 1
            iy = int(y_rel) + 1
            if (ix < 1 .or. ix >= nx-1 .or. iy < 1 .or. iy >= ny-1) then
                ! res(i) = 0.0
                cycle
            end if

            fx = x_rel - floor(x_rel)
            fy = y_rel - floor(y_rel)

            ! Weights are real, values values are complex
            res(i) = (1.0 - fx) * (1.0 - fy) * values(ix, iy)     + &
                     fx * (1.0 - fy) * values(ix+1, iy)   + &
                     (1.0 - fx) * fy * values(ix, iy+1)   + &
                     fx * fy * values(ix+1, iy+1)
        end do
    end subroutine


!     subroutine interp_core_complex(values, nx, ny, x_min, y_min, dx, dy, x, y, n_pts, res)
!     integer, intent(in) :: nx, ny, n_pts
!     real, intent(in) :: x_min, y_min, dx, dy
!     complex, intent(in) :: values(nx, ny)
!     real, intent(in) :: x(n_pts), y(n_pts)
!     complex, intent(out) :: res(n_pts)
!
!     integer :: i, j, k, ix, iy
!     real :: x_rel, y_rel, fx, fy
!     real :: wx(3), wy(3)  ! Weights for the 3x3 stencil
!
!     do i = 1, n_pts
!         x_rel = (x(i) - x_min) / dx
!         y_rel = (y(i) - y_min) / dy
!
!         ! Get the central index (rounding to nearest)
!         ix = nint(x_rel) + 1
!         iy = nint(y_rel) + 1
!
!         ! Check boundaries for a 3x3 stencil (needs 1 node buffer on all sides)
!         if (ix < 2 .or. ix > nx-1 .or. iy < 2 .or. iy > ny-1) then
!             ! res(i) = 0.0 ! Or handle extrapolation
!             cycle
!         end if
!
!         ! Distance from the central node ix, iy
!         fx = x_rel - (ix - 1)
!         fy = y_rel - (iy - 1)
!
!         ! Quadratic Lagrange weights for X direction
!         wx(1) = 0.5 * fx * (fx - 1.0)             ! Weight for ix-1
!         wx(2) = (1.0 - fx**2)                    ! Weight for ix
!         wx(3) = 0.5 * fx * (fx + 1.0)             ! Weight for ix+1
!
!         ! Quadratic Lagrange weights for Y direction
!         wy(1) = 0.5 * fy * (fy - 1.0)             ! Weight for iy-1
!         wy(2) = (1.0 - fy**2)                    ! Weight for iy
!         wy(3) = 0.5 * fy * (fy + 1.0)             ! Weight for iy+1
!
!         ! Accumulate the 3x3 weighted sum
!         res(i) = 0.0
!         do k = 1, 3
!             do j = 1, 3
!                 res(i) = res(i) + wx(j) * wy(k) * values(ix + j - 2, iy + k - 2)
!             end do
!         end do
!     end do
! end subroutine

end module fast_interp
