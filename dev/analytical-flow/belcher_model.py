import numpy as np
from scipy.interpolate import RegularGridInterpolator, LinearNDInterpolator
import matplotlib.pyplot as plt

def belcher_model(x_terrain, h_terrain, z_grid, kappa=0.4, z0=0.01):
    """
    Implements a Linearized Spectral Model (based on Belcher 1993 principles)
    to calculate the wind speed field over arbitrary terrain h(x).
    """
    N = len(x_terrain)
    dx = x_terrain[1] - x_terrain[0]
    L_domain = x_terrain[-1] - x_terrain[0]
    
    # Fourier Transform of the Terrain
    # Belcher models solve the perturbation in the frequency (wavenumber) domain.
    h_hat = np.fft.fft(h_terrain)
    k = 2 * np.pi * np.fft.fftfreq(N, d=dx) # Wavenumbers
    
    # Characteristic Scale: Hill Length L
    # Estimated as the effective half-width of the largest feature
    L_eff = L_domain / 10 
    
    # Inner Layer Depth (l)
    # Solved implicitly: (l/L) * ln(l/z0) = 2 * kappa^2
    # Simple iterative solver for l
    l = 0.05 * L_eff
    for _ in range(5):
        l = (2 * kappa**2 * L_eff) / np.log(l / z0)
    
    # Vertical Velocity Profile Construction
    # We evaluate for each height z in the input z_grid
    # U_total = np.zeros((len(z_grid), N))
    delta_s_x = np.zeros((len(z_grid), N))
    
    for i, z in enumerate(z_grid):
        # Background Upwind Profile U_B(z)
        # U_B_z = (u_star / kappa) * np.log(np.maximum(z, z0) / z0)
        
        # Spectral Speed-up Delta_S_hat(k, z)
        # The transfer function contains:
        # - Potential flow decay: exp(-|k|z)
        # - Phase shift/asymmetry: 1j * k * ... (Separated Sheltering)
        
        # Linearized Transfer Function
        # We include the 'asymmetry' term for the separated wake effect
        transfer_func = np.abs(k) * np.exp(-np.abs(k) * z)
        
        # Belcher 1993 refinement: The pressure drag/sheltering shift
        # This adds an imaginary component that shifts the 'wake' downwind
        asymmetry_factor = 1.0 + 0.5j * np.sign(k) * (z / L_eff)
        
        delta_s_hat = h_hat * transfer_func * asymmetry_factor
        
        # Inverse FFT to return to spatial domain
        delta_s_x[i,:] = np.real(np.fft.ifft(delta_s_hat))[pad_y:-pad_y, pad_x:-pad_x]
        
    return delta_s_x 


def calculate_w_field(X, Z_rel, x_t, h_t, U_field):
    """
    Computes the vertical velocity component W.
    Z_rel: Height above local ground.
    """
    # 1. Calculate the local slope dh/dx
    dh_dx = np.gradient(h_t, x_t)
    
    # 2. Map slope to the 2D grid
    slope_grid = np.interp(X, x_t, dh_dx)
    
    # Characteristic Scale: Hill Length L
    # Estimated as the effective half-width of the largest feature
    L_domain = x_t[-1] - x_t[0]
    L_eff = L_domain / 10 
    
    # 3. Apply the decay function
    # Note: 2*pi/L is the theoretical decay for a periodic ridge
    decay = np.exp(-2 * np.pi * Z_rel / L_eff)
    
    # 4. W = U * slope * decay
    W_field = U_field * slope_grid * decay
    
    return W_field

# --- Example Usage ---
if __name__ == "__main__":
    x = np.linspace(-500, 500, 504)
    # Create a steep hill where separation is likely
    h = 40 * np.exp(-(x / 60)**2) 
    z = np.linspace(1, 200, 200)
    X, Z = np.meshgrid(x, z,indexing="ij")
    # Z_abs = Z + h
    
    
    z0=0.1; u_star=0.4; kappa=0.4
    # U_base = (u_star / kappa) * np.log(np.maximum(Z, z0) / z0)
    uref = 12
    zref = 90
    alpha = 0.2
    U_base = uref * (Z/zref)**alpha
    delta_s_x = belcher_model(x, h, z)
    U_field = U_base * (1 + delta_s_x.T)

    W_field = calculate_w_field(X, Z, x, h, U_field)
    

    Z_abs = Z + np.interp(X, x, h)
    points = np.column_stack((X.flatten(), Z_abs.flatten()))
    # interpoland = RegularGridInterpolator((X,Z_abs),U_field)
    interpoland = LinearNDInterpolator(points,U_field.flatten())
    U_interp  = interpoland((X,Z))


    
    # Visualization
    plt.figure(figsize=(12, 6))
    # Interpolate terrain for absolute plotting height
    # cp = plt.contourf(X, Z_abs, U_field, levels=20, cmap='Spectral_r')
    cp = plt.pcolormesh(X, Z_abs, U_field,  cmap='coolwarm')
    plt.fill_between(x, 0, h, color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.title("Belcher Model Implementation: Asymmetric 'Separated Sheltering' Flow")
    plt.xlabel("Distance [m]")
    plt.ylabel("Height [m]")
    plt.ylim(0, 200)
    plt.gca().set_aspect("equal")
    
    plt.figure(figsize=(12, 6))
    # Interpolate terrain for absolute plotting height
    # cp = plt.contourf(X, Z_abs, U_field, levels=20, cmap='Spectral_r')
    cp = plt.pcolormesh(X, Z, U_interp,  cmap='coolwarm')
    # plt.fill_between(x, 0, h, color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.title("Belcher Model Implementation: Asymmetric 'Separated Sheltering' Flow")
    plt.xlabel("Distance [m]")
    plt.ylabel("Height [m]")
    plt.ylim(0, 200)
    plt.gca().set_aspect("equal")
    
    # Visualization
    plt.figure(figsize=(12, 6))
    # Interpolate terrain for absolute plotting height
    # cp = plt.contourf(X, Z_abs, U_field, levels=20, cmap='Spectral_r')
    cp = plt.pcolormesh(X, Z_abs, W_field,  cmap='coolwarm')
    plt.fill_between(x, 0, h, color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.title("Belcher Model Implementation: Asymmetric 'Separated Sheltering' Flow")
    plt.xlabel("Distance [m]")
    plt.ylabel("Height [m]")
    plt.ylim(0, 200)
    plt.gca().set_aspect("equal")
    plt.show()
