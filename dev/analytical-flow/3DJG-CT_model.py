import numpy as np 
from scipy.interpolate import LinearNDInterpolator
import matplotlib.pyplot as plt
from scipy.integrate import odeint
from belcher_model import belcher_model, calculate_w_field


def compute_turbine_wake(X, Y, Z, turbine_pos, D, Ct, U_base, TI=0.1, terrain_slope=0.0):
    """
    Implements the 3D Jensen-Gaussian wake model for complex terrain.
    
    Parameters:
    X, Y, Z       : 3D meshgrids (Z is absolute height).
    turbine_pos   : (xt, yt, zhub) center of the rotor.
    D             : Rotor diameter.
    Ct            : Thrust coefficient.
    U_base        : 3D array of background wind speed (e.g., from Belcher/HLR88).
    TI            : Turbulence intensity (affects expansion).
    terrain_slope : Local terrain slope (anisotropy factor k* from the paper).
    
    Returns:
    U_wake        : The modified wind speed field.
    """
    xt, yt, zhub = turbine_pos
    
    # 1. Calculate relative distance from turbine
    dx = X - xt
    dy = Y - yt
    dz = Z - zhub
    
    # The wake only exists downstream (dx > 0)
    downstream_mask = (dx > 0)
    
    # 2. Sample Inflow Velocity at Hub Height from Terrain Model
    # We find the index or interpolate the background flow at the turbine location
    # For simplicity, we'll assume U_hub is sampled from U_base at (xt, yt, zhub)
    # Here we take the average U_base at the turbine disk location
    U_hub = np.mean(U_base[(np.abs(X-xt)<1) & (np.abs(Y-yt)<D/2) & (np.abs(Z-zhub)<D/2)])
    
    # 3. Wake Expansion Coefficient (k) modified by Terrain (Xu et al., 2024)
    # k_base is usually 0.5 * TI. The paper suggests k is higher over complex terrain.
    k_star = 0.5 * TI * (1 + 2 * np.abs(terrain_slope)) 
    
    # 4. Standard Deviation of Gaussian Wake (sigma)
    epsilon = 0.25 * np.sqrt(0.5 * (1 + np.sqrt(1 - Ct)) / np.sqrt(1 - Ct))
    sigma = k_star * dx + epsilon * D
    
    # 5. Velocity Deficit (C(x)) at the wake center
    # Based on mass conservation for a Gaussian profile
    # delta_u/U = (1 - sqrt(1 - Ct / (8 * (sigma/D)**2)))
    # We clip the denominator to avoid singularities at the rotor plane
    C_x = (1 - np.sqrt(1 - np.clip(Ct / (8 * (sigma/D)**2), 0, 0.99)))
    
    # 6. 3D Gaussian Distribution
    # The wake follows the terrain, so (dy, dz) are relative to hub center
    radial_dist_sq = dy**2 + dz**2
    exponent = -radial_dist_sq / (2 * sigma**2)
    
    # Calculate deficit field
    deficit = C_x * np.exp(exponent) * downstream_mask
    
    # 7. Final Wind Speed Field
    # Applying the deficit to the terrain-modified background flow
    U_wake = U_base * (1 - deficit)
    
    return deficit

def compute_streamline(x_grid, z_grid, U_field, W_field, x_start, z_start):
    """
    Integrates the background flow velocity field to find the streamline
    starting from the turbine hub (x_start, z_start).
    """
    from scipy.interpolate import RegularGridInterpolator
    
    # Create interpolators for u and w components
    u_interp = RegularGridInterpolator((x_grid, z_grid), U_field, bounds_error=False, fill_value=None)
    w_interp = RegularGridInterpolator((x_grid, z_grid), W_field, bounds_error=False, fill_value=None)
    
    def dz_dx(z, x):
        u = u_interp((x, z))
        w = w_interp((x, z))
        return w / u if u > 1e-3 else 0

    # Solve for z_trajectory across the domain
    x_eval = x_grid[x_grid >= x_start]
    z_traj = odeint(dz_dx, z_start, x_eval).flatten()
    
    return x_eval, z_traj

def xu_2024_wake_model(X, Z, U_base, W_base, turbine_pos,  D, Ct, TI):
    """
    Implements the 3DJG-CT model where the wake center follows the streamline.
    """
    # 1. Integrate the streamline trajectory starting from the hub
    
    x_turb, y_turb, z_hub = turbine_pos
    
    x_line, z_line = compute_streamline(X[:,0], Z[0,:], U_base, W_base, x_turb, z_hub)
    
    # Map the trajectory back to the full grid
    z_center = np.interp(X, x_line, z_line, left=z_hub, right=z_line[-1])
    
    # 2. Topology Anisotropy (k*)
    # The expansion coefficients k_y and k_z are modified by local terrain 
    # factors as described in the paper[cite: 5, 535].
    k_base = 0.5 * TI # Simplified baseline
    # Xu et al. note that expansion is higher in complex terrain due to mixing[cite: 467].
    k_star = k_base * 1.15  
    
    # 3. Gaussian Deficit with Streamline Center
    dx = X - x_turb
    dz = Z - z_center # The crucial change: Z relative to the streamline
    
    mask = (dx > 0)
    epsilon = 0.25 * np.sqrt(0.5 * (1 + np.sqrt(1 - Ct)) / np.sqrt(1 - Ct))
    sigma = k_star * dx + epsilon * D
    
    # Gaussian Deficit Formula [cite: 630]
    C_x = (1 - np.sqrt(1 - np.clip(Ct / (8 * (sigma/D)**2), 0, 0.99)))
    deficit = C_x * np.exp(-(dz**2) / (2 * sigma**2)) * mask
    
    return deficit, x_line, z_line


if __name__ == "__main__":

    x = np.linspace(-500,1000,500)
    z = np.linspace(0,400,200)
    y = np.array([0])

    X,Z = np.meshgrid(x,z, indexing="ij")

    turbine_pos = (0, 0, 190)
    D = 120
    Ct = 0.74

    uref = 12
    zref = 90
    alpha = 0.2
    U_base = uref * (Z/zref)**alpha

    # Create a steep hill where separation is likely
    h = 100 * np.exp(-((x) / 100)**2) 

    delta_s_x = belcher_model(x, h, z)
    U_field = U_base   * (1 + delta_s_x.T)
    W_field = calculate_w_field(X, Z,  x, h, U_field) 



    Z_abs = Z + np.interp(X, x, h)
    points = np.column_stack((X.flatten(), Z_abs.flatten()))
    # interpoland = RegularGridInterpolator((X,Z_abs),U_field)
    interpoland = LinearNDInterpolator(points,U_field.flatten())
    U_field  = interpoland((X,Z))
    
    interpoland = LinearNDInterpolator(points,W_field.flatten())
    W_field  = interpoland((X,Z))

    # deficit = compute_turbine_wake(X, Y, Z, turbine_pos, D, Ct, U_field)
    # U_wake = U_field * (1-deficit)

    deficit, x_line, z_line = xu_2024_wake_model(X, Z, U_field, W_field, turbine_pos, D, Ct, TI=0.01)
    U_wake = U_field * (1-deficit)

    # plt.pcolormesh(X[:,0,:],Z_abs[:,0,:], U_wake[:,0,:], cmap="coolwarm")
    plt.subplot(311)
    plt.pcolormesh(X,Z, U_field, cmap="coolwarm")
    plt.plot(x_line, z_line,'k')
    
    plt.subplot(312)
    plt.pcolormesh(X,Z, W_field, cmap="coolwarm")
    plt.plot(x_line, z_line,'k')
    
    
    plt.subplot(313)
    plt.pcolormesh(X,Z, U_wake, cmap="coolwarm")
    plt.plot(x_line, z_line,'k')
    plt.gca().set_aspect("equal")
    plt.show()




