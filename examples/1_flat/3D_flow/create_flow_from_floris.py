import matplotlib.pyplot as plt
import numpy as np
import h5py
import yaml

from floris import FlorisModel
from floris.flow_visualization import visualize_cut_plane


# User options
floris_model = "cc"  # Try "gch", "cc", "jensen", "emgauss", "turboparkgauss"

# Instantiate FLORIS model
fmodel = FlorisModel("./" + floris_model + ".yaml")

# Set up a two-turbine farm
D = 126
xturb = [1000, 1500]
yturb = [1000, 1500]

fmodel.set(layout_x=xturb, layout_y=yturb)
fmodel.set(wind_speeds=[12.0], wind_directions=[-90.0])
fmodel.set(wind_shear=0.2)
fmodel.set(wind_veer=0.0)

# save config 
fmodel.show_config(full=True)
config = fmodel.core.as_dict()
fname = './config_full.yaml'
with open(fname, "w") as f:
    yaml.dump(config, f, sort_keys=False, default_flow_style=False)


# define 3D grid 
nx = 400
nz = 50
ny = 400
x = np.linspace(500,4000, nx)
y = np.linspace(500,3000, nx)
z = np.linspace(0,400, nz)
points_x, points_y, points_z = np.meshgrid(x,y,z,indexing='ij')

# compute values at points with floris
u = fmodel.sample_flow_at_points(points_x.reshape(-1), points_y.reshape(-1), points_z.reshape(-1))


# save 3D field to h5 file 
u = u.reshape(nx, ny, nz)
u[:,:, 0] = 0.0
fname = "./floris3D.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("u", data=u)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)
    f.create_dataset("z", data=z)


# Plot 3D field 
plt.figure()
# top view 
plt.subplot(221)
iz= np.argmin(np.abs(z - 90))
plt.pcolormesh(x,y,u[:,:,iz].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')
# plt.clim(0,6)

# side view 
plt.subplot(223)
iy= np.argmin(np.abs(y - 1000))
plt.pcolormesh(x,z,u[:,iy,:].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')
# plt.clim(0,6)

# front view 
plt.subplot(222)
ix= np.argmin(np.abs(x - 2000))
plt.pcolormesh(y,z,u[ix,:,:].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')

# plt.clim(0,6)

plt.figure()
plt.plot(u[1,0,:],z,'-')
plt.plot(u[10,0,:],z,'--')

plt.show()
quit()
