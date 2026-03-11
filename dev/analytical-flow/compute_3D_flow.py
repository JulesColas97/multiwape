import numpy as np
import matplotlib.pyplot as plt
from scipy.fft import fft2, ifft2, fftshift
import h5py

def compute_3D_wind_speed(x, y, z, h, uref=15, zref=90, alpha=0.2, wind_dir_deg=90):
    """
    Computes the 3D wind speed field over arbitrary terrain h(x,y).
    
    x, y, z: 1D arrays defining the axes
    h: 2D array of terrain elevation h(x, y)
    wind_dir_deg: Wind direction in degrees (0 = North/from top, 90 = East/from right)
    """
    # Create 3D Meshgrid for the flow field
    # Assuming z is height ABOVE LOCAL GROUND
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
    
    # Power Law Profile
    U0 = uref * (Z / zref)**alpha
    
    # Convert wind direction to radians and unit vector
    # Adjusting so 0 deg is 'up' (positive y) and 90 deg is 'right' (positive x)
    phi = np.radians(90 - wind_dir_deg)
    nx, ny = np.cos(phi), np.sin(phi)
    
    # 4. Calculate Terrain Gradients
    dx_res = x[1] - x[0]
    dy_res = y[1] - y[0]
    grad_h_y, grad_h_x = np.gradient(h, dy_res, dx_res)
    
    # Directional derivative (slope in the direction of the wind)
    dh_ds = grad_h_x * nx + grad_h_y * ny
    
    # 5. 3D Convolution for Speed-up Delta S
    # Delta S(x,y,z) = (1/2pi) * double_integral [ dh/ds * (dist_s) / (dist_r^3) ] dA
    delta_s = np.zeros_like(X, dtype=float)
    
    dA = dx_res * dy_res
    
    # Iterate over every terrain element (xi, yi)
    # Note: For large grids, consider using FFT for speed
    for i in range(len(x)):
        for j in range(len(y)):
            xi, yi = x[i], y[j]
            slope = dh_ds[j, i] # dh/ds at this terrain point
            
            if abs(slope) < 1e-6: continue
            
            # Relative distances from all mesh points to this terrain element
            DX = X - xi
            DY = Y - yi
            
            # Distance along the wind direction (s) and total 3D distance (r)
            dist_s = DX * nx + DY * ny
            dist_r_sq = DX**2 + DY**2 + Z**2
            
            # 3D Potential Flow Kernel
            kernel = dist_s / (dist_r_sq**1.5 + 1e-9)
            
            delta_s += (1 / (2 * np.pi)) * slope * kernel * dA
            
    # 6. Final 3D Velocity Field
    U_mag = U0 * (1 + delta_s)
    
    U_field = U_mag * nx
    V_field = U_mag * ny
    
    L_eff = (x[-1] - x[0])/50 # Adjust based on your terrain scale
    W_field = U_mag * np.repeat(dh_ds.T[:, :, np.newaxis], len(z), axis=2) * np.exp(-2*np.pi*Z/L_eff)
    
    return U_field, V_field, W_field

def compute_3D_wind_speed_vectorized(x, y, z, h, uref=15, zref=90, alpha=0.2, wind_dir_deg=90):
    """
    Vectorized 3D wind speed calculation using FFT Convolution.
    """
    nx, ny, nz = len(x), len(y), len(z)
    dx, dy = x[1] - x[0], y[1] - y[0]

    # 1. Base Power Law Profile (3D)
    # Z_grid is height above ground
    _, _, Z_grid = np.meshgrid(x, y, z, indexing='ij')
    U0 = uref * (Z_grid / zref)**alpha

    # 2. Directional Slope Matrix (2D)
    phi = np.radians(90 - wind_dir_deg) # standard meteorological to polar
    vec_n = np.array([np.cos(phi), np.sin(phi)])

    grad_h_y, grad_h_x = np.gradient(h, dy, dx)
    dh_ds = grad_h_x * vec_n[0] + grad_h_y * vec_n[1]

    # 3. FFT of the Slope
    # We pad to avoid edge wrap-around artifacts
    pad_x, pad_y = nx // 2, ny // 2
    dh_ds_padded = np.pad(dh_ds, ((pad_y, pad_y), (pad_x, pad_x)), mode='constant')
    H_hat = fft2(dh_ds_padded)

    # 4. Kernel Computation and Convolution per Height slice
    delta_s = np.zeros((ny, nx, nz))

    # Create a local coordinate system for the kernel (same size as padded slope)
    xk = np.linspace(-dx*(nx+pad_x), dx*(nx+pad_x), dh_ds_padded.shape[1])
    yk = np.linspace(-dy*(ny+pad_y), dy*(ny+pad_y), dh_ds_padded.shape[0])
    XK, YK = np.meshgrid(xk, yk)
    dist_s = XK * vec_n[0] + YK * vec_n[1]

    for k in range(nz):
        zk = z[k]
        # 3D Potential Flow Kernel: s / (s^2 + n^2 + z^2)^1.5
        R = np.sqrt(XK**2 + YK**2 + zk**2)
        Kernel = (1 / (2 * np.pi)) * dist_s / (R**3 + 1e-9)

        # FFT Convolution (Matrix Multiplication in Frequency Domain)
        K_hat = fft2(fftshift(Kernel))
        DS_padded = np.real(ifft2(H_hat * K_hat))

        # Unpad
        delta_s[:, :, k] = DS_padded[pad_y:-pad_y, pad_x:-pad_x]

    # 5. Final 3D Velocity Field
    # Transpose to match (x, y, z) if necessary
    U_mag = U0 * (1 + delta_s.transpose(1, 0, 2))
    # Components
    U_field = U_mag * vec_n[0]
    V_field = U_mag * vec_n[1]

    # 6. Vertical Velocity (W_field) for Streamline following
    # W approx U_mag * (dh/ds) * exp(-k*z)
    # Note: k = 2*pi / L_hill (characteristic wavenumber)
    L_hill = 100 # Adjust based on your terrain scale
    W_field = U_mag * np.repeat(dh_ds.T[:, :, np.newaxis], nz, axis=2) * np.exp(-2*np.pi*Z/L_hill)

    return U_field, V_field, W_field


if __name__ == "__main__":


    fname = "../read-ign_map/drome_1.h5"
    with h5py.File(fname,'r') as f:
        h = np.array(f.get("h"))
        x = np.array(f.get("x"))
        y = np.array(f.get("y"))
    
    plt.pcolormesh(x, y, h.T)
    plt.xlabel('longitude (m)')
    plt.ylabel('latitude (m)')
    plt.colorbar()
    plt.gca().set_aspect('equal', adjustable='box')
    plt.tight_layout()
    
    plt.figure()
    plt.plot(x, h[:,50])


    z = np.linspace(0,300) + 0.01
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

    #
    # h = 500 * np.exp(-((X[:,:,0]-3000) / 400)**2) 
    Z_abs  = Z + h[:,:,None]

    #
    U_field = compute_3D_wind_speed(x, y, z, h, wind_dir_deg=90)
    # U_field, V_field, W_field = compute_3D_wind_speed_vectorized(x, y, z, h)


    # Visualization
    plt.figure(figsize=(6, 7))
    # Interpolate terrain for absolute plotting height
    # cp = plt.contourf(X, Z_abs, U_field, levels=20, cmap='Spectral_r')
    plt.subplot(311)
    cp = plt.pcolormesh(x, y, U_field[:,:,10],  cmap='coolwarm')
    # plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='U [m/s]')
    # plt.clim(0,30)
    # plt.xlabel("x [m]")
    plt.ylabel("z [m]")
    plt.gca().set_aspect("equal")
    
    plt.subplot(312)
    cp = plt.pcolormesh(x, y, V_field[:,:,10],  cmap='coolwarm')
    # plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='U [m/s]')
    # plt.clim(0,30)
    # plt.xlabel("x [m]")
    plt.ylabel("z [m]")
    plt.gca().set_aspect("equal")
    
    plt.subplot(313)
    cp = plt.pcolormesh(x, y, W_field[:,:,10],  cmap='coolwarm')
    # plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='U [m/s]')
    # plt.clim(0,30)
    # plt.xlabel("x [m]")
    plt.ylabel("z [m]")
    plt.gca().set_aspect("equal")
    
    # Interpolate terrain for absolute plotting height
    # cp = plt.contourf(X, Z_abs, U_field, levels=20, cmap='Spectral_r')
    plt.figure(figsize=(6, 7))
    plt.subplot(311)
    cp = plt.pcolormesh(X[:,50,:], Z_abs[:,50,:], U_field[:,50,:],  cmap='coolwarm')
    plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='U [m/s]')
    # plt.clim(0,30)
    # plt.xlabel("x [m]")
    plt.ylabel("z [m]")
    plt.gca().set_aspect("equal")
    
    plt.subplot(312)
    cp = plt.pcolormesh(X[:,50,:], Z_abs[:,50,:], V_field[:,50,:],  cmap='coolwarm')
    plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='U [m/s]')
    # plt.clim(0,30)
    # plt.xlabel("x [m]")
    plt.ylabel("z [m]")
    plt.gca().set_aspect("equal")
    
    plt.subplot(313)
    cp = plt.pcolormesh(X[:,50,:], Z_abs[:,50,:], W_field[:,50,:],  cmap='coolwarm')
    plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='U [m/s]')
    # plt.clim(0,30)
    # plt.xlabel("x [m]")
    plt.ylabel("z [m]")
    plt.gca().set_aspect("equal")
    
    plt.show()
    plt.show()

