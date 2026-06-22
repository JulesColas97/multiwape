import numpy as np
import pandas as pd
import h5py 
import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter


BN=20
# Read HDF5 topo 
df = pd.read_csv('../../simu/measurements/data_2022_with_ds_15m.csv')
df = df.sort_values(by=f"req_{BN}")

station = df.iloc[1]
with h5py.File(f"./../../simu/2022_bis/topo/data/{station['id']}.h5", "r") as f:
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))
    h = np.array(f.get("h"))
h = gaussian_filter(h, sigma=1)

X, Y = np.meshgrid(x,y,indexing="ij")

h_interpoland = RegularGridInterpolator((x,y), h)

# interpolate in polar coordinate system
tau = np.arange(0,360, 5)
r = np.arange(0,1000,5)

R, TAU = np.meshgrid(r, tau, indexing="ij")
TAU_rad = TAU * np.pi /180
X_polar = R * np.cos(TAU_rad)
Y_polar = R * np.sin(TAU_rad)

h_polar = h_interpoland((X_polar, Y_polar))


plt.figure()
plt.subplot(121)
plt.pcolormesh(x,y,h.T, cmap="gist_earth")
plt.xlim(-1000,1000)
plt.ylim(-1000,1000)
plt.gca().set_aspect('equal', adjustable='box')
plt.subplot(122)

plt.pcolormesh(X_polar, Y_polar, h_polar, cmap="gist_earth")
plt.xlim(-1000,1000)
plt.ylim(-1000,1000)
plt.gca().set_aspect('equal', adjustable='box')


# compute ilumination for one point
itau = 0
ir = 50
xR, yR, zR = 0,0, 1.5
zS = 10

r_profile = R[:,itau]
h_profile = h_polar[:,itau]

xS = r_profile[ir]
slope = ((zS+h_profile[ir]) - (zR +h_profile[0])) / (xS - xR)
z_ray = slope * r_profile  + (zR+h_profile[0])

illuminated = not((z_ray[:ir]<h_profile[:ir]).any())
print(illuminated)

plt.figure()
plt.plot(r_profile, h_profile , "k")
if illuminated:
    plt.plot(r_profile[:ir], z_ray[:ir], "r:")
else:
    plt.plot(r_profile[:ir], z_ray[:ir], "b:")

# compute illumination for all points 
xR, yR, zR = 0,0, 1.5
zS = 10
def compute_illumination(R, H, zR, zS):
    nr, ntau = R.shape
    illumination = np.zeros((nr, ntau))
    # Precompute lower-triangular mask once (True where j < ir)
    tril_mask = np.tril(np.ones((nr, nr), dtype=bool), k=-1)
    for itau in range(ntau):
        r_profile = R[:, itau]          # (nr,)
        h_profile = h_polar[:, itau]    # (nr,)
        base_z    = zR + h_profile[0]   # scalar
        # One slope per source point ir → shape (nr,)
        with np.errstate(divide='ignore', invalid='ignore'):
            slopes = ((zS + h_profile) - base_z) / (r_profile - xR)
        z_ray_2d = slopes[:, np.newaxis] * r_profile[np.newaxis, :] + base_z
        blocked = (z_ray_2d < h_profile[np.newaxis, :]) & tril_mask
        illumination[:, itau] = ~blocked.any(axis=1)
        illumination[illumination==False] = np.nan
    return illumination

illumination = compute_illumination(R, h_polar, 1.5, 15)

plt.figure()
plt.pcolormesh(X_polar, Y_polar, illumination,cmap="YlGnBu_r")
contour = np.arange(0, 1000, 50)
CS = plt.contour(X,Y, h, levels=contour,colors="k", linewidths=0.3,)
plt.show()


# plot all station illumination
sp_n = int(np.floor(np.sqrt(df.shape[0]))) + 1
ii=1
fig, axs = plt.subplots(sp_n, sp_n, figsize=(8, 8))
plt.subplots_adjust(wspace=0, hspace=0)
for id, station in df.iterrows():
    try:
        name = station["id"]
        path = dir_simu + name +"/"
        path = f"{dir_simu}simulations/{name}/"
        dl = DeltaLField(nml_path=path+"input.nml",side=False)
        dl.load(f"{path}/dl15_{name}.dat")
        # dl.load(f"./../post2/{name}/dl_{name}.dat")
        # dl.load(f"./../post/dl_{name}.dat")
        
        alpha = atm_absorption(T0=0+273, p0=750e2, rh=80, f=1000)
        R = np.sqrt(dl.mesh.x_grid**2 + dl.mesh.y_grid**2 + (dl.terrain[:,:,None]+dl.mesh.z_array[0])**2)
        PL = dl.deltaL[:,:,0,0,0] - 20 * np.log10(R[:,:,0]) - alpha * R[:,:,0]
        PL_smoothed = gaussian_filter(PL, sigma=4)
        PL[PL<BN+SNR-SL] = np.nan
        
        plt.subplot(sp_n,sp_n,ii)
        plt.pcolormesh(dl.mesh.x_grid[::5,::5,0], dl.mesh.y_grid[::5,::5,0], PL[::5,::5],cmap="YlGnBu_r")
        plt.clim(-50,-20)
        # plt.colorbar()
        contour = np.arange(-400, 400, 50)
        CS = plt.contour(dl.mesh.x_grid[:,:,0], dl.mesh.y_grid[:,:,0], dl.terrain, levels=contour,colors="k", linewidths=0.3,)
        # plt.gca().clabel(CS, fontsize=10)
        plt.xlim(-1000,1000)
        plt.ylim(-1000,1000)
        plt.gca().set_aspect("equal", adjustable='box')
    except FileNotFoundError:
        print("file not found")
    ii+=1

plt.tight_layout(pad=0)
# fig.savefig('./all_ds_30db.pdf', format='pdf', dpi=100, bbox_inches='tight', pad_inches=0)
