from belcher_model import belcher_model, calculate_w_field
from scipy.interpolate import LinearNDInterpolator
from topography import calculate_delta_s
import h5py 
import matplotlib.pyplot as plt 
import numpy as np 

# read terrain Drome 
# -----------------------------------------------------------------------------
fname = "../read-ign_map/drome_1.h5"
with h5py.File(fname,'r') as f:
    h = np.array(f.get("h"))
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))

plt.pcolormesh(x, y, h.T)
plt.xlabel('longitude (m)')
plt.ylabel('latitude (m)')
plt.colorbar()
plt.gca().set_aspect('equal', adjustable='box')
plt.tight_layout()

plt.figure()
plt.plot(x, h[:,50])


# Create grid for flow 
# Z_rel: height above the ground 
# Z_abs: abolute z position
# -----------------------------------------------------------------------------
z = np.linspace(1, 300, 300)
X_rel, Z_rel = np.meshgrid(x, z,indexing="ij")
Z_abs = Z_rel + np.interp(X_rel, x, h[:,50])


# create power profile above ground 
# -----------------------------------------------------------------------------
z0=0.1; u_star=0.4; kappa=0.4
uref = 15
zref = 90
alpha = 0.2
U_base = uref * (Z_rel/zref)**alpha

# compute belcher acceleartion above ground 
# delta_s_x = belcher_model(x, h[:,50], z)
delta_s_x = calculate_delta_s(X_rel, Z_rel, x, h[:,50])
U_field = U_base * (1 + delta_s_x)
W_field = calculate_w_field(X_rel, Z_rel, x, h[:,50], U_field)

# interpolate results on absolute grid
z_abs = np.linspace(1, 1400, 1000)
X, Z = np.meshgrid(x, z_abs,indexing="ij")
points = np.column_stack((X_rel.flatten(), Z_abs.flatten()))
interpoland = LinearNDInterpolator(points,U_field.flatten(), fill_value=0)
U_interp  = interpoland((X,Z))
interpoland = LinearNDInterpolator(points,W_field.flatten(), fill_value=0)
W_interp  = interpoland((X,Z))


# Visualization
plt.figure(figsize=(6, 7))
# Interpolate terrain for absolute plotting height
# cp = plt.contourf(X, Z_abs, U_field, levels=20, cmap='Spectral_r')
plt.subplot(411)
cp = plt.pcolormesh(X_rel, Z_abs, U_field,  cmap='coolwarm')
plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
plt.colorbar(cp, label='U [m/s]')
plt.clim(0,30)
# plt.xlabel("x [m]")
plt.ylabel("z [m]")
plt.gca().set_aspect("equal")

plt.subplot(412)
cp = plt.pcolormesh(X_rel, Z_abs, W_field,  cmap='coolwarm')
plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
plt.colorbar(cp, label='W [m/s]')
plt.clim(-10,10)
# plt.xlabel("x [m]")
plt.ylabel("z [m]")
plt.gca().set_aspect("equal")

plt.subplot(413)
cp = plt.pcolormesh(X, Z, U_interp,  cmap='coolwarm')
plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
plt.colorbar(cp, label='U_interp [m/s]')
plt.clim(0,30)
# plt.xlabel("x [m]")
plt.ylabel("z [m]")
plt.gca().set_aspect("equal")

plt.subplot(414)
cp = plt.pcolormesh(X, Z, W_interp,  cmap='coolwarm')
plt.fill_between(x, 0, h[:,50], color='dimgray', alpha=0.9)
plt.colorbar(cp, label='W_interp [m/s]')
plt.clim(-10,10)
plt.xlabel("x [m]")
plt.ylabel("z [m]")
plt.gca().set_aspect("equal")
plt.tight_layout()
plt.show()
