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

    ! bi cubic interpolation
!     subroutine interp_core_complex(values, nx, ny, x_min, y_min, dx, dy, x, y, n_pts, res)
!     integer, intent(in) :: nx, ny, n_pts
!     real, intent(in) :: x_min, y_min, dx, dy
!     complex, intent(in) :: values(nx, ny)
!     real, intent(in) :: x(n_pts), y(n_pts)
!     complex, intent(out) :: res(n_pts)
!
!     integer :: i, j, k, ix, iy
!     real :: x_rel, y_rel, fx, fy
!     real :: wx(4), wy(4) ! 4x4 stencil for smoother results
!
!     do i = 1, n_pts
!         x_rel = (x(i) - x_min) / dx
!         y_rel = (y(i) - y_min) / dy
!
!         ! Get the "left-most" index of the 4-point block
!         ix = floor(x_rel) 
!         iy = floor(y_rel)
!
!         ! Check boundaries for 4x4 (needs nodes: ix-1, ix, ix+1, ix+2)
!         if (ix < 2 .or. ix > nx-2 .or. iy < 2 .or. iy > ny-2) then
!             cycle
!         end if
!
!         ! Distance from the node 'ix'
!         fx = x_rel - real(ix)
!         fy = y_rel - real(iy)
!
!         ! Catmull-Rom Cubic Weights (Smoother than Lagrange)
!         ! These reduce the "ringing" (oscillations) significantly
!         wx(1) = -0.5*fx + fx**2 - 0.5*fx**3
!         wx(2) = 1.0 - 2.5*fx**2 + 1.5*fx**3
!         wx(3) = 0.5*fx + 2.0*fx**2 - 1.5*fx**3
!         wx(4) = -0.5*fx**2 + 0.5*fx**3
!
!         wy(1) = -0.5*fy + fy**2 - 0.5*fy**3
!         wy(2) = 1.0 - 2.5*fy**2 + 1.5*fy**3
!         wy(3) = 0.5*fy + 2.0*fy**2 - 1.5*fy**3
!         wy(4) = -0.5*fy**2 + 0.5*fy**3
!
!         res(i) = 0.0
!         do k = 1, 4
!             do j = 1, 4
!                 res(i) = res(i) + wx(j) * wy(k) * values(ix + j - 2, iy + k - 2)
!             end do
!         end do
!     end do
! end subroutine
!
! subroutine interp_core_complex(values, nx, ny, x_min, y_min, dx, dy, x, y, n_pts, res)
!     integer, intent(in) :: nx, ny, n_pts
!     real, intent(in) :: x_min, y_min, dx, dy
!     complex, intent(in) :: values(nx, ny)
!     real, intent(in) :: x(n_pts), y(n_pts)
!     complex, intent(out) :: res(n_pts)
!
!     integer :: i, j, k, ix, iy
!     real :: x_rel, y_rel, fx, fy
!     real :: wx(4), wy(4)
!     real, parameter :: one_sixth = 1.0 / 6.0
!
!     do i = 1, n_pts
!         x_rel = (x(i) - x_min) / dx
!         y_rel = (y(i) - y_min) / dy
!
!         ! ix is the index of the grid point to the immediate left of the target x
!         ix = floor(x_rel) + 1
!         iy = floor(y_rel) + 1
!
!         ! Boundary check for a 4x4 stencil: 
!         ! We need to access (ix-1) through (ix+2).
!         ! So ix-1 >= 1  =>  ix >= 2
!         ! And ix+2 <= nx =>  ix <= nx-2
!         if (ix < 2 .or. ix > nx - 2 .or. iy < 2 .or. iy > ny - 2) then
!             ! res(i) = (0.0, 0.0)
!             cycle
!         end if
!
!         ! fx is the distance from the node 'ix' (ranges 0 to 1)
!         fx = x_rel - floor(x_rel)
!         fy = y_rel - floor(y_rel)
!
!         ! Cubic B-Spline Weights
!         wx(1) = one_sixth * (1.0 - fx)**3
!         wx(2) = one_sixth * (3.0*fx**3 - 6.0*fx**2 + 4.0)
!         wx(3) = one_sixth * (-3.0*fx**3 + 3.0*fx**2 + 3.0*fx + 1.0)
!         wx(4) = one_sixth * fx**3
!
!         wy(1) = one_sixth * (1.0 - fy)**3
!         wy(2) = one_sixth * (3.0*fy**3 - 6.0*fy**2 + 4.0)
!         wy(3) = one_sixth * (-3.0*fy**3 + 3.0*fy**2 + 3.0*fy + 1.0)
!         wy(4) = one_sixth * fy**3
!
!         ! Accumulate 4x4 sum using the corrected offset
!         res(i) = (0.0, 0.0)
!         do k = 1, 4
!             do j = 1, 4
!                 ! Accessing: (ix-1, iy-1), (ix, iy), (ix+1, iy+1), (ix+2, iy+2)
!                 res(i) = res(i) + wx(j) * wy(k) * values(ix + j - 2, iy + k - 2)
!             end do
!         end do
!     end do
! end subroutine
!
!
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
