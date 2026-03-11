"""
Implemenet analytical model to account for topography 
based on several articles :
- https://link.springer.com/article/10.1007/s10546-020-00564-3

Jules Colas 06/03/2026
"""
import numpy as np 
import matplotlib.pyplot as plt 
from scipy.fft import fft, fftfreq, ifft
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
    for i in range(X.shape[0]):
        z_val = Z[i, 0] # Height for this horizontal slice
        
        # The Transfer Function for the kernel: (x / (x^2 + z^2)) / pi
        # In Fourier space, this is: -i * sgn(k) * exp(-|k|*z)
        kernel_hat = -1j * np.sign(k) * np.exp(-np.abs(k) * z_val)
        
        # Point-wise multiplication (Convolution in space)
        ds_hat = h_prime_hat * kernel_hat
        
        # Inverse FFT to return to spatial domain
        delta_s[i, :] = np.real(ifft(ds_hat))
        
    return delta_s


if __name__ == "__main__":
    # Example Usage 1D :
    
    x_terrain = np.linspace(-500, 500, 1000)
    h_terrain = 40 * np.exp(-(x_terrain / 60)**2) 
    
    x_flow = np.linspace(-500, 500, 1000)
    z_flow = np.linspace(1, 200, 500) # Height above terrain
    X, Z = np.meshgrid(x_flow, z_flow)
    
    h_interp = np.interp(X, x_terrain, h_terrain)
    Z_abs = Z + h_interp # Absolute vertical coordinate for plotting
    
    # Base Power Law Profile U(z)
    z0=0.1; u_star=0.4; kappa=0.4
    U_base = (u_star / kappa) * np.log(np.maximum(Z, z0) / z0)
    
    # Modified Profile U(x, z)
    ds = calculate_delta_s_fft(X, Z, x_terrain, h_terrain)
    U_modified = U_base * (1 + ds)
    
    # 4. Plotting
    plt.figure(figsize=(12, 6))
    # Contour plot of wind speed
    # cp = plt.contourf(X, Z_abs, U_modified, levels=20, cmap='viridis')
    cp = plt.pcolormesh(X, Z_abs, U_modified, cmap='coolwarm')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.gca().set_aspect("equal")
    plt.show()
    quit()
    
    
    # Fill the terrain
    plt.fill_between(x_terrain, 0, h_terrain, color='gray', alpha=0.5, label='Terrain')
    
    # Plot streamlines to show "bending"
    plt.streamplot(X, Z_abs, U_modified, np.zeros_like(U_modified), color='white', linewidth=0.5, density=1.2)
    
    plt.title("Wind Profile Modification over Arbitrary Terrain")
    plt.xlabel("Distance x [m]")
    plt.ylabel("Absolute Height [m]")
    plt.ylim(0, 100)
    plt.legend()
    plt.show()
    
    
