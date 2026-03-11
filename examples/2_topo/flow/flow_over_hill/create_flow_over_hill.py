from prepost import calculate_delta_s_fft_2D
import numpy as np
import h5py 
from scipy.interpolate import  LinearNDInterpolator, RegularGridInterpolator
import matplotlib.pyplot as plt


# Define mesh 
# -----------------------------------------------------------------------------
x = np.linspace(-500,500,200)
y = np.linspace(-100,100,20)
z = np.linspace(0,300,400) + 0.01
X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

# gaussian hill
h = 40 * np.exp(-(X[:,:,0]/ 60)**2) 
# h = 500 * np.exp(-((X[:,:,0]-3000) / 400)**2) 
Z_abs  = Z + h[:,:,None]

# Compute wind speed 
# -----------------------------------------------------------------------------
u,v,w, ds = calculate_delta_s_fft_2D(x,y,z,h,wind_dir_deg=90)

# Interpolation on regular grid with absolute z heights
# -----------------------------------------------------------------------------
points = np.column_stack((X.flatten(), Y.flatten(), Z.flatten()))

z_abs = np.linspace(0, np.max(h)+np.max(z), 300)
X, Y, Z = np.meshgrid(x, y, z_abs,indexing="ij")
Z_rel  = Z - h[:,:,None]

print(u.shape)
print(points.shape)

# interpoland = LinearNDInterpolator(points, u.flatten(), fill_value=0)
interpoland = RegularGridInterpolator((x,y,z), u, bounds_error=False, fill_value=0)
u_interp  = interpoland((X,Y,Z_rel))

interpoland = RegularGridInterpolator((x,y,z), v, bounds_error=False, fill_value=0)
v_interp  = interpoland((X,Y,Z_rel))

interpoland = RegularGridInterpolator((x,y,z), w, bounds_error=False, fill_value=0)
w_interp  = interpoland((X,Y,Z_rel))



# Plots 
# -----------------------------------------------------------------------------
plt.figure(figsize=(6, 7))
# Interpolate terrain for absolute plotting height
# cp = plt.contourf(X, Z_abs, U_field, levels=20, cmap='Spectral_r')
plt.subplot(311)
cp = plt.pcolormesh(x, z_abs, u_interp[:,10,:].T,  cmap='YlGnBu_r')
plt.fill_between(x, 0, h[:,10], color='dimgray', alpha=0.9)
plt.colorbar(cp, label='u [m/s]')
plt.ylabel("z [m]")
plt.gca().set_aspect("equal")

plt.subplot(312)
cp = plt.pcolormesh(x, z_abs, v_interp[:,10,:].T,  cmap='YlGnBu_r')
plt.fill_between(x, 0, h[:,10], color='dimgray', alpha=0.9)
plt.colorbar(cp, label='v [m/s]')
plt.ylabel("z [m]")
plt.gca().set_aspect("equal")

plt.subplot(313)
cp = plt.pcolormesh(x, z_abs, w_interp[:,10,:].T,  cmap='YlGnBu_r')
plt.fill_between(x, 0, h[:,10], color='dimgray', alpha=0.9)
plt.colorbar(cp, label='w [m/s]')
plt.ylabel("z [m]")
plt.gca().set_aspect("equal")
plt.show()
quit()

fname = "./ridge_flow.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("u", data=u_interp)
    f.create_dataset("v", data=v_interp)
    f.create_dataset("w", data=w_interp)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)
    f.create_dataset("z", data=z_abs)


fname = "./ridge_topo.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("h", data=h)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)

plt.show()
