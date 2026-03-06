import numpy as np 
import matplotlib.pyplot as plt
from belcher_model import belcher_model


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



if __name__ == "__main__":

    x = np.linspace(-500,1000,1000)
    z = np.linspace(0,400,1000)
    y = np.array([0])

    X,Y,Z = np.meshgrid(x,y,z, indexing="ij")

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
    U_field = U_base   * (1 + delta_s_x[:,None,:].T)
    print(U_field.shape)

    deficit = compute_turbine_wake(X, Y, Z, turbine_pos, D, Ct, U_field)
    U_wake = U_field * (1-deficit)

    Z_abs = Z + np.interp(X, x, h)
    plt.pcolormesh(X[:,0,:],Z_abs[:,0,:], U_wake[:,0,:], cmap="coolwarm")
    plt.gca().set_aspect("equal")
    plt.show()




