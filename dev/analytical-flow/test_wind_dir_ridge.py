from topography_2D import calculate_delta_s_fft_2D,calculate_delta_s_fft
import numpy as np
import matplotlib.pyplot as plt

if __name__=="__main__":
    x = np.linspace(-500,500,200)
    y = np.linspace(-200,200,100)
    z = np.linspace(0,300,100) + 0.01
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

    # gaussian hill
    h = 40 * np.exp(-(np.sqrt(X[:,:,0]**2 +Y[:,:,0]**2)/ 60)**2) 
    h = 40 * np.exp(-(Y[:,:,0]/ 60)**2) 
    # h = 500 * np.exp(-((X[:,:,0]-3000) / 400)**2) 
    Z_abs  = Z + h[:,:,None]

    # 1D terrain profile
    # -------------------------------------------------------------------------
    x_index = 100
    # Base Power Law Profile U(z)
    z0=0.1; u_star=0.4; kappa=0.4
    U_base = (u_star / kappa) * np.log(np.maximum(Z[x_index,:,:], z0) / z0)
    
    # Modified Profile U(x, z)
    ds = calculate_delta_s_fft(Y[x_index,:,:], Z[x_index,:,:], y, h[x_index,:])
    U_modified = U_base * (1 + ds)
    
    plt.figure(figsize=(12, 6))
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], U_modified, cmap='coolwarm')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.clim(0,8)
    plt.gca().set_aspect("equal")


    # 2D terrain profile
    # -------------------------------------------------------------------------
    x_index = 100
    # Base Power Law Profile U(z)
    z0=0.1; u_star=0.4; kappa=0.4
    U_base = (u_star / kappa) * np.log(np.maximum(Z, z0) / z0)
    
    # Modified Profile U(x, z)
    ds = calculate_delta_s_fft_2D(x,y,z,h,wind_dir_deg=180)
    U_modified = U_base * (1 + ds)
    
    plt.figure(figsize=(12, 6))
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], U_modified[x_index,:,:], cmap='coolwarm')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.clim(0,8)
    plt.gca().set_aspect("equal")






    plt.show()
