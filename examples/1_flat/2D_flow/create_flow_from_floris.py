import matplotlib.pyplot as plt
import numpy as np
import h5py

from floris import FlorisModel
from floris.flow_visualization import visualize_cut_plane

# create a Flow profile from floris 

# User options
floris_model = "cc"  # Try "gch", "cc", "jensen", "emgauss", "turboparkgauss"

# Instantiate FLORIS model
fmodel = FlorisModel("./" + floris_model + ".yaml")

# Set up a one-turbine case
xturb = [1200]
yturb = [1000]

Xturb, Yturb = np.meshgrid(xturb,yturb,indexing='ij')
fmodel.set(layout_x=Xturb.flatten(), layout_y=Yturb.flatten())
fmodel.set(wind_speeds=[15.0], wind_directions=[-90.0])
fmodel.set(wind_shear=0.2)
fmodel.set(wind_veer=0.0)

# define a 2D grid for the flow 
nx = 400
nz = 50
ny = 1
x = np.linspace(500,4000,nx)
y = np.array([1000])
z = np.linspace(0,400,nz)

# create flow 
points_x, points_y, points_z = np.meshgrid(x,y,z,indexing='ij')
u = fmodel.sample_flow_at_points(points_x.reshape(-1), points_y.reshape(-1), points_z.reshape(-1))

print(u.shape)


# save flow fiels (must be 3D shaped to be read by the Fortran code)
u = u.reshape(nx, ny, nz)
u[:,:, 0] = 0.0
fname = "./floris2D.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("u", data=u)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)
    f.create_dataset("z", data=z)



# plot results 
plt.figure()

# side view 
iy= np.argmin(np.abs(y - 1000))
plt.pcolormesh(x,z,u[:,0,:].T,shading='auto',cmap='coolwarm')
plt.clim(10,20)
plt.colorbar()
plt.gca().set_aspect('equal')
# plt.clim(0,6)

plt.figure()
plt.plot(u[1,0,:],z,'-')
plt.plot(u[10,0,:],z,'--')

plt.show()
quit()
