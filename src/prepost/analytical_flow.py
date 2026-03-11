import numpy as np 
import matplotlib.pyplot as plt 
from scipy.fft import fft, fftfreq, ifft, fft2, ifft2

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
