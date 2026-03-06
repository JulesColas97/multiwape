"""
Implemenet analytical model to account for topography 
based on several articles :
- https://link.springer.com/article/10.1007/s10546-020-00564-3


Jules Colas 06/03/2026
"""
import numpy as np 
import matplotlib.pyplot as plt 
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


# # Example Usage:
# x = np.linspace(-100, 100, 200)
# z = np.linspace(0.01, 100, 100)
# X, Z = np.meshgrid(x, z)
# h = 10 * np.exp(-(x/20)**2)  # A simple Gaussian hill
# ds = calculate_delta_s(X, Z, x, h)

# 1. Define Terrain h(x)
x_terrain = np.linspace(-500, 500, 1000)
# Example: An asymmetric hill (steeper on the left)
# h_terrain = 40 * np.exp(-(x_terrain + 20)**2 / (2 * 30**2)) 
h_terrain = 40 * np.exp(-(x_terrain / 60)**2) 

# 2. Create Meshgrid for the flow field (Height Z is above LOCAL ground)
x_flow = np.linspace(-500, 500, 1000)
z_flow = np.linspace(1, 200, 500) # Height above terrain
X, Z = np.meshgrid(x_flow, z_flow)

# Interpolate h(x) onto the flow grid to get absolute height
h_interp = np.interp(X, x_terrain, h_terrain)
Z_abs = Z + h_interp # Absolute vertical coordinate for plotting

# 3. Calculate Speed-up and Power Law Profile
u_ref = 10    # m/s
z_ref = 10    # m
alpha = 0.14  # Stability exponent (0.14 is typical for neutral)

# Base Power Law Profile U(z)
# U_base = u_ref * (Z / z_ref)**alpha
z0=0.1; u_star=0.4; kappa=0.4
U_base = (u_star / kappa) * np.log(np.maximum(Z, z0) / z0)

# Modified Profile U(x, z)
ds = calculate_delta_s(X, Z, x_terrain, h_terrain)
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


