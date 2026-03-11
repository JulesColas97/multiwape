import numpy as np
import h5py 
import matplotlib.pyplot as plt
from topography_2D import calculate_delta_s_fft_2D,calculate_delta_s_fft

if __name__=="__main__":
    fname = "../read-ign_map/drome_1.h5"
    with h5py.File(fname,'r') as f:
        h = np.array(f.get("h"))
        x = np.array(f.get("x"))
        y = np.array(f.get("y"))

    # x = np.linspace(-500,500,200)
    # y = np.linspace(-200,200,100)
    z = np.linspace(0,300,300) + 0.01
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

    # gaussian hill
    # h = 40 * np.exp(-(np.sqrt(X[:,:,0]**2 +Y[:,:,0]**2)/ 60)**2) 
    # h = 40 * np.exp(-(Y[:,:,0]/ 60)**2) 
    # h = 500 * np.exp(-((X[:,:,0]-3000) / 400)**2) 
    Z_abs  = Z + h[:,:,None]

    # 1D terrain profile
    # -------------------------------------------------------------------------
    x_index = 50
    # Base Power Law Profile U(z)
    z0=0.1; u_star=0.4; kappa=0.4
    U_base = (u_star / kappa) * np.log(np.maximum(Z[x_index,:,:], z0) / z0)
    
    # Modified Profile U(x, z)
    ds = calculate_delta_s_fft(Y[x_index,:,:], Z[x_index,:,:], y, h[x_index,:])
    U_modified = U_base * (1 + ds)
    
    plt.figure(figsize=(12, 6))
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], U_modified, cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.clim(0,12)
    plt.gca().set_aspect("equal")


    # 2D terrain profile
    # -------------------------------------------------------------------------
    # Base Power Law Profile U(z)
    z0=0.1; u_star=0.4; kappa=0.4
    U_base = (u_star / kappa) * np.log(np.maximum(Z, z0) / z0)
    
    # Modified Profile U(x, z)
    u,v,w,ds = calculate_delta_s_fft_2D(x,y,z,h,wind_dir_deg=90)
    U_modified = U_base * (1 + ds)
    
    plt.figure(figsize=(6, 8))
    plt.subplot(311)
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], u[x_index,:,:], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    # plt.clim(0,12)
    plt.gca().set_aspect("equal")
    plt.subplot(312)
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], v[x_index,:,:], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    # plt.clim(0,12)
    plt.gca().set_aspect("equal")
    plt.subplot(313)
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], w[x_index,:,:], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    # plt.clim(0,12)
    plt.gca().set_aspect("equal")
    
    plt.figure(figsize=(6, 8))
    y_index = 50
    plt.subplot(311)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], u[:,y_index,:], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.gca().set_aspect("equal")

    plt.subplot(312)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], v[:,y_index,:], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.gca().set_aspect("equal")

    plt.subplot(313)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], w[:,y_index,:], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.gca().set_aspect("equal")

    plt.figure(figsize=(6, 8))
    z_index = 10
    plt.subplot(311)
    cp = plt.pcolormesh(X[:,:,z_index], Y[:,:,z_index], u[:,:,z_index], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.gca().set_aspect("equal")
    plt.subplot(312)
    cp = plt.pcolormesh(X[:,:,z_index], Y[:,:,z_index], v[:,:,z_index], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.gca().set_aspect("equal")
    plt.subplot(313)
    cp = plt.pcolormesh(X[:,:,z_index], Y[:,:,z_index], w[:,:,z_index], cmap='YlGnBu_r')
    plt.colorbar(cp, label='Wind Speed [m/s]')
    plt.gca().set_aspect("equal")
    
    plt.figure(0)
    step = 4
    plt.pcolormesh(x, y, h.T)
    plt.xlabel('x (m)')
    plt.ylabel('y (m)')
    plt.colorbar()
    plt.gca().set_aspect('equal', adjustable='box')
    plt.quiver(X[::step,::step,z_index], Y[::step,::step,z_index],
               u[::step,::step,z_index], v[::step,::step,z_index],
               units='width', ) #scale=1 / 0.0015, pivot="tip")
    plt.tight_layout()
    plt.show()
