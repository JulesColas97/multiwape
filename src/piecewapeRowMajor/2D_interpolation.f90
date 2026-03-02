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

end module fast_interp
