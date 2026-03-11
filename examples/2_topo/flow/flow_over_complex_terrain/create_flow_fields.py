import numpy as np
import h5py 
import matplotlib.pyplot as plt
from prepost import calculate_delta_s_fft_2D
from prepost import get_altitudes
from scipy.interpolate import RegularGridInterpolator
PLOT = True

fname = "drome_topo.h5"
with h5py.File(fname,'r') as f:
    h = np.array(f.get("h"))
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))


z = np.linspace(0,400,400) + 0.01
X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
Z_abs  = Z + h[:,:,None]

u,v,w,ds = calculate_delta_s_fft_2D(x,y,z,h,wind_dir_deg=90)


# Interpolation on regular grid with absolute z heights
# -----------------------------------------------------------------------------
points = np.column_stack((X.flatten(), Y.flatten(), Z.flatten()))

z_abs = np.linspace(0, np.max(h)+np.max(z), 1000)
X_new, Y_new, Z_new = np.meshgrid(x, y, z_abs,indexing="ij")
Z_rel  = Z_new - h[:,:,None]

# interpoland = LinearNDInterpolator(points, u.flatten(), fill_value=0)
interpoland = RegularGridInterpolator((x,y,z), u, bounds_error=False, fill_value=0)
u_interp  = interpoland((X_new,Y_new,Z_rel))

interpoland = RegularGridInterpolator((x,y,z), v, bounds_error=False, fill_value=0)
v_interp  = interpoland((X_new,Y_new,Z_rel))

interpoland = RegularGridInterpolator((x,y,z), w, bounds_error=False, fill_value=0)
w_interp  = interpoland((X_new,Y_new,Z_rel))


fname = "./drome_flow.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("u", data=u_interp)
    f.create_dataset("v", data=v_interp)
    f.create_dataset("w", data=w_interp)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)
    f.create_dataset("z", data=z_abs)

if PLOT:
    x_index = 50
    plt.figure(figsize=(7, 5))
    plt.subplot(311)
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], u[x_index,:,:], cmap='YlGnBu_r')
    plt.fill_between(y, 0, h[x_index,:], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='u [m/s]')
    plt.ylabel("z (m)")
    # plt.clim(0,12)
    plt.gca().set_aspect("equal")
    plt.subplot(312)
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], v[x_index,:,:], cmap='YlGnBu_r')
    plt.fill_between(y, 0, h[x_index,:], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='v [m/s]')
    plt.ylabel("z (m)")
    # plt.clim(0,12)
    plt.gca().set_aspect("equal")
    plt.subplot(313)
    cp = plt.pcolormesh(Y[x_index,:,:], Z_abs[x_index,:,:], w[x_index,:,:], cmap='YlGnBu_r')
    plt.fill_between(y, 0, h[x_index,:], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='w [m/s]')
    # plt.clim(0,12)
    plt.gca().set_aspect("equal")
    plt.xlabel("y (m)")
    plt.ylabel("z (m)")
    plt.tight_layout()
    
    plt.figure(figsize=(7, 5))
    y_index = 50
    plt.subplot(311)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], u[:,y_index,:], cmap='YlGnBu_r')
    plt.fill_between(x, 0, h[:,y_index], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='u [m/s]')
    plt.gca().set_aspect("equal")
    plt.ylabel("z (m)")

    plt.subplot(312)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], v[:,y_index,:], cmap='YlGnBu_r')
    plt.fill_between(x, 0, h[:,y_index], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='v [m/s]')
    plt.gca().set_aspect("equal")
    plt.ylabel("z (m)")

    plt.subplot(313)
    cp = plt.pcolormesh(X[:,y_index,:], Z_abs[:,y_index,:], w[:,y_index,:], cmap='YlGnBu_r')
    plt.fill_between(x, 0, h[:,y_index], color='dimgray', alpha=0.9)
    plt.colorbar(cp, label='w [m/s]')
    plt.clim(-10,10)
    plt.gca().set_aspect("equal")
    plt.xlabel("x (m)")
    plt.ylabel("z (m)")
    plt.tight_layout()

    plt.figure(figsize=(7, 5))
    y_index = 50
    plt.subplot(311)
    cp = plt.pcolormesh(X_new[:,y_index,:], Z_new[:,y_index,:], u_interp[:,y_index,:], cmap='YlGnBu_r')
    plt.plot(x, h[:,y_index], color='k', alpha=0.9)
    plt.colorbar(cp, label='u [m/s]')
    plt.gca().set_aspect("equal")
    plt.ylabel("z (m)")

    plt.subplot(312)
    cp = plt.pcolormesh(X_new[:,y_index,:], Z_new[:,y_index,:], v_interp[:,y_index,:], cmap='YlGnBu_r')
    plt.plot(x, h[:,y_index], color='k', alpha=0.9)
    plt.colorbar(cp, label='v [m/s]')
    plt.gca().set_aspect("equal")
    plt.ylabel("z (m)")

    plt.subplot(313)
    cp = plt.pcolormesh(X_new[:,y_index,:], Z_new[:,y_index,:], w_interp[:,y_index,:], cmap='YlGnBu_r')
    plt.fill_between(x, 0, h[:,y_index], color='dimgray', alpha=0.9)
    plt.plot(x, h[:,y_index], color='k', alpha=0.9)
    plt.colorbar(cp, label='w [m/s]')
    plt.clim(-10,10)
    plt.gca().set_aspect("equal")
    plt.xlabel("x (m)")
    plt.ylabel("z (m)")
    plt.tight_layout()




    plt.figure(figsize=(9, 3))
    z_index = 10
    plt.subplot(131)
    cp = plt.pcolormesh(X[:,:,z_index], Y[:,:,z_index], u[:,:,z_index], cmap='YlGnBu_r')
    plt.colorbar(cp, label='u [m/s]')
    plt.gca().set_aspect("equal")
    plt.xlabel("x (m)")
    plt.ylabel("y (m)")
    plt.subplot(132)
    cp = plt.pcolormesh(X[:,:,z_index], Y[:,:,z_index], v[:,:,z_index], cmap='YlGnBu_r')
    plt.colorbar(cp, label='v [m/s]')
    plt.gca().set_aspect("equal")
    plt.xlabel("x (m)")
    plt.subplot(133)
    cp = plt.pcolormesh(X[:,:,z_index], Y[:,:,z_index], w[:,:,z_index], cmap='YlGnBu_r')
    plt.clim(-10,10)
    plt.colorbar(cp, label='w [m/s]')
    plt.gca().set_aspect("equal")
    plt.xlabel("x (m)")
    plt.tight_layout()
    
    plt.figure(0)
    step = 4
    plt.pcolormesh(x, y, h.T)
    plt.xlabel('longitude (m)')
    plt.ylabel('latitude (m)')
    plt.colorbar()
    plt.gca().set_aspect('equal', adjustable='box')
    plt.tight_layout()
    plt.quiver(X[::step,::step,z_index], Y[::step,::step,z_index],
               u[::step,::step,z_index], v[::step,::step,z_index],
               units='width', scale=1 / 0.002, pivot="tip")
    plt.show()
