"""
Implemenet analytical model to account for topography 
based on several articles :
- https://link.springer.com/article/10.1007/s10546-020-00564-3

Jules Colas 06/03/2026
"""
import numpy as np 
import matplotlib.pyplot as plt 
from scipy.fft import fft, fftfreq, ifft, fft2, ifft2
from most import calculate_power_profile, calculate_most_profiles


def calculate_delta_s(X, Z, x_terrain, h_terrain):
    """
    x and z are 2D mesh grid 
    we assume that the terrain height is given by z[:,0]
    """
    dh_dx = np.gradient(h_terrain, x_terrain)

    # Initialize the Delta S grid
    delta_s = np.zeros_like(X)
    
    #  Perform the Convolution Integral
    # DeltaS(x, z) = (1/pi) * integral [ h'(xi) * (x - xi) / ((x - xi)^2 + z^2) ] dxi
    # We iterate over the terrain points (xi) to sum their contributions
    d_xi = np.diff(x_terrain)
    # Append last element to match length
    d_xi = np.append(d_xi, d_xi[-1]) 
    
    for i in range(len(x_terrain)):
        xi = x_terrain[i]
        slope = dh_dx[i]
        
        # Distance from every mesh point to this specific terrain element
        dx = X - xi
        
        # Contribution of this terrain element to the speed-up at all (X, Z)
        # The kernel is (x - xi) / ((x - xi)**2 + Z**2)
        kernel = dx / (dx**2 + Z**2 + 1e-9) # small epsilon to avoid div by zero
        
        delta_s += (1/np.pi) * slope * kernel * d_xi[i]
        
    return delta_s

def calculate_delta_s_fft(X, Z, x_terrain, h_terrain):
    """
    Fourier domain implementation of the speed-up convolution.
    
    Parameters:
    X, Z       : 2D meshgrids (from np.meshgrid)
    x_terrain  : 1D array of horizontal coordinates
    h_terrain  : 1D array of terrain elevation
    """
    nx = len(x_terrain)
    dx = x_terrain[1] - x_terrain[0]
    
    # 1. Prepare Wavenumbers (k)
    # fftfreq returns [0, 1, ..., n/2, -n/2, ..., -1] / (d*n)
    # We multiply by 2*pi to get angular wavenumber
    k = 2 * np.pi * fftfreq(nx, d=dx)
    
    # 2. Compute FFT of the Slope (h')
    dh_dx = np.gradient(h_terrain, dx)
    h_prime_hat = fft(dh_dx)
    
    # 3. Initialize Delta S grid
    delta_s = np.zeros_like(X)
    
    # 4. Apply Transfer Function per height slice
    # We iterate over heights (rows of the grid)
    # because the decay factor exp(-|k|z) depends on z
    for i in range(Z.shape[1]):
        z_val = Z[0, i] # Height for this horizontal slice
        
        # The Transfer Function for the kernel: (x / (x^2 + z^2)) / pi
        # In Fourier space, this is: -i * sgn(k) * exp(-|k|*z)
        kernel_hat = -1j * np.sign(k) * np.exp(-np.abs(k) * z_val)
        
        # Point-wise multiplication (Convolution in space)
        ds_hat = h_prime_hat * kernel_hat

        # Inverse FFT to return to spatial domain
        delta_s[:,i] = np.real(ifft(ds_hat))
        
    return delta_s



def calculate_delta_s_fft_2D(x, y, z, h, uref=15, zref=90, alpha=0.2, wind_dir_deg=90):
    """
    Computes 3D fractional speed-up Delta S using the spectral BZ/JH method.
    
    x, y        : 1D arrays of coordinates (m)
    z_height    : Scalar height above ground to evaluate (m)
    h_terrain   : 2D array of elevation data h[y, x] (m)
    wind_dir_deg: Wind direction in meteorological degrees (0=N, 90=E, 180=S, 270=W)
    """
    
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

    nx, ny, nz = X.shape
    dx = x[1] - x[0]
    dy = y[1] - y[0]
    
    # compute base profile 
    U0 = uref * (Z / zref)**alpha

    # compute fft of terrain elevation
    pad_x, pad_y = nx // 2, ny // 2
    h_padded = np.pad(h, ((pad_x, pad_x), (pad_y, pad_y)), mode='edge')
    h_hat = fft2(h_padded)

    kx = 2 * np.pi * fftfreq(nx+2*(nx//2), d=dx)
    ky = 2 * np.pi * fftfreq(ny+2*(ny//2), d=dy)
    KX, KY = np.meshgrid(kx,ky, indexing="ij")

    K_mag = np.sqrt(KX**2 + KY**2)
    K_safe = np.where(K_mag == 0, 1e-9, K_mag)
    
    
    # Convert Met degrees to Math radians (phi=0 is East, phi=pi/2 is North)
    # phi = np.radians(270 - wind_dir_deg)
    phi = np.radians(wind_dir_deg - 90)
    nx_v = np.cos(phi)
    ny_v = np.sin(phi)
    ks = KX * nx_v + KY * ny_v

    # compute directional gradient
    grad_h_x, grad_h_y = np.gradient(h, dx, dy)
    dh_ds = grad_h_x * nx_v + grad_h_y * ny_v

    # compute inner layer depth (need to be adjusted maybe)
    L_domain = x[-1] - x[0]
    L_eff = L_domain/10
    kappa = 0.4
    z0 = 0.01
    # Solved implicitly: (l/L) * ln(l/z0) = 2 * kappa^2
    # Simple iterative solver for l
    l = 0.05 * L_eff
    for _ in range(5):
        l = (2 * kappa**2 * L_eff) / np.log(l / z0)
    
    delta_s = np.zeros((nx,ny,nz))
    for ii,z_ii in enumerate(z):
        # Transfer function: (ks^2 / K) * exp(-K*z)
        transfer_function = (ks**2 / K_safe) * np.exp(-K_safe * z_ii)
        asymmetry_factor = 1.0 + 0.5j * np.sign(ks) * (z_ii / L_eff)
        transfer_function = transfer_function *  asymmetry_factor

        delta_s_hat = h_hat * transfer_function
        # 6. Inverse FFT
        delta_s[:,:,ii] = np.real(ifft2(delta_s_hat))[pad_x:-pad_x, pad_y:-pad_y]


    U_mag = U0 * (1 + delta_s)
    
    U_field = U_mag * nx_v
    V_field = U_mag * ny_v
    W_field = U_mag * np.repeat(dh_ds[:, :, np.newaxis], nz, axis=2) * np.exp(-2*np.pi*Z/L_eff)

    return U_field, V_field, W_field, delta_s


if __name__ == "__main__":
    x = np.linspace(-500,500,200)
    y = np.linspace(-200,200,100)
    z = np.linspace(0,300,300) + 0.01
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

    # gaussian hill
    h = 40 * np.exp(-(np.sqrt(X[:,:,0]**2 +Y[:,:,0]**2)/ 60)**2) 
    h = 40 * np.exp(-(X[:,:,0]/ 60)**2) 
    # h = 500 * np.exp(-((X[:,:,0]-3000) / 400)**2) 
    Z_abs  = Z + h[:,:,None]

    # 1D terrain profile
    # -------------------------------------------------------------------------
    y_index = 50
    # Base Power Law Profile U(z)
    z0=0.1; u_star=0.4; kappa=0.4
    U_base = (u_star / kappa) * np.log(np.maximum(Z[:,y_index,:], z0) / z0)
    
    # Modified Profile U(x, z)
    ds = calculate_delta_s_fft(X[:,y_index,:], Z[:,y_index,:], x, h[:,y_index])
    U_modified = U_base * (1 + ds)
    
    plt.figure(figsize=(12, 6))
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], U_modified, cmap='coolwarm')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.clim(0,8)
    plt.gca().set_aspect("equal")


    # 2D terrain profile
    # -------------------------------------------------------------------------
    y_index = 50
    # Base Power Law Profile U(z)
    z0=0.1; u_star=0.4; kappa=0.4
    U_base = (u_star / kappa) * np.log(np.maximum(Z, z0) / z0)
    
    # Modified Profile U(x, z)
    u,v,w, ds = calculate_delta_s_fft_2D(x,y,z,h,wind_dir_deg=-90)
    U_modified = U_base * (1 + ds)
    
    plt.figure(figsize=(12, 6))
    plt.subplot(311)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], u[:,y_index,:], cmap='coolwarm')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    # plt.clim(0,8)
    plt.gca().set_aspect("equal")
    
    plt.subplot(312)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], v[:,y_index,:], cmap='coolwarm')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    # plt.clim(0,8)
    plt.gca().set_aspect("equal")

    plt.subplot(313)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], w[:,y_index,:], cmap='coolwarm')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    # plt.clim(0,8)
    plt.gca().set_aspect("equal")




    plt.figure()
    z_index = 10
    cp = plt.pcolormesh(X[:,:,z_index], Y[:,:,z_index], U_modified[:,:,z_index], cmap='coolwarm')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.gca().set_aspect("equal")


    plt.show()
