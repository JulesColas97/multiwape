import matplotlib.pyplot as plt
import numpy as np

from floris import FlorisModel
from floris.flow_visualization import visualize_cut_plane


# User options
# FLORIS model to use (legacy Turbopark not available)
floris_model = "turboparkgauss"  # Try "gch", "cc", "jensen", "emgauss", "turboparkgauss"
# floris_model = "jensen"  # Try "gch", "cc", "jensen", "emgauss", "turboparkgauss"
floris_model = "gch_test"  # Try "gch", "cc", "jensen", "emgauss", "turboparkgauss"
floris_model = "cc"  # Try "gch", "cc", "jensen", "emgauss", "turboparkgauss"
# floris_model = "emgausshelix"  # Try "gch", "cc", "jensen", "emgauss", "turboparkgauss"


# Instantiate FLORIS model
fmodel = FlorisModel("./" + floris_model + ".yaml")

# Set up a two-turbine farm
D = 126

xturb = [1000,1480,1960,2440]
yturb = [1000, 1480]

Xturb, Yturb = np.meshgrid(xturb,yturb,indexing='ij')
#fmodel.set(layout_y=[0, 2 * D, 4 * D, 0, 2*D, 4*D], layout_x=[0, 0, 0,4*D, 4*D, 4*D])
fmodel.set(layout_x=Xturb.flatten(), layout_y=Yturb.flatten())
fmodel.set(wind_speeds=[10.0], wind_directions=[-90.0])
fmodel.set(wind_shear=0.12)
fmodel.set(wind_veer=0.0)



nx = 400
ny = 200
nz = 50
x = np.linspace(500,4000,nx)
y = np.linspace(500,2000,ny)
z = np.linspace(0,400,nz)



## create heterpgeneous map for input flow
# -----------------------------------------------------------------------------
ustar = 1.2
kappa = 0.4
z0 = 4e-1
Uinf = np.zeros_like(z)
Uinf[1:] = ustar/kappa * np.log10(z[1:]/z0)
plt.figure(10)
plt.plot(Uinf,z)

x_bounds = (np.min(x)-1, np.max(x)+1)
y_bounds = (np.min(y)-1, np.max(y)+1)

X,Y,Z = np.meshgrid(x_bounds,y_bounds,z,indexing='ij')
X = X.flatten()
Y = Y.flatten()
Z = Z.flatten()

Uinf = np.repeat(Uinf[np.newaxis,:],2,axis=0)
Uinf = np.repeat(Uinf[np.newaxis,:,:],2,axis=0)
Uinf = Uinf.flatten()

heterogeneous_inflow_config={
        "speed_multipliers": [list(Uinf)],
        "x": list(X),
        "y": list(Y),
        "z": list(Z)}
# fmodel.set(heterogeneous_inflow_config=heterogeneous_inflow_config)
# -----------------------------------------------------------------------------


points_x, points_y, points_z = np.meshgrid(x,y,z,indexing='ij')
u, v, w = fmodel.sample_flow_at_points(points_x.reshape(-1), points_y.reshape(-1), points_z.reshape(-1))

u = u.reshape(nx, ny, nz)
v = v.reshape(nx, ny, nz)
w = w.reshape(nx, ny, nz)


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
plt.subplot(221)
iz= np.argmin(np.abs(z - 90))
plt.pcolormesh(x,y,v[:,:,iz].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')
# plt.clim(0,6)

# side view 
plt.subplot(223)
iy= np.argmin(np.abs(y - 1000))
plt.pcolormesh(x,z,v[:,iy,:].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')
# plt.clim(0,6)

# front view 
plt.subplot(222)
ix= np.argmin(np.abs(x - 2000))
plt.pcolormesh(y,z,v[ix,:,:].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')



# plt.clim(0,6)
plt.figure(10)
plt.plot(u[1,50,:],z,'--')
plt.figure()

plt.plot(x, u[:,iy,iz])

plt.show()
quit()


