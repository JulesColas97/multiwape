
import numpy as np
import pandas as pd
import h5py 
import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator
plt.rcParams['contour.negative_linestyle'] = 'solid'
plt.rcParams['axes.titlesize'] = 8
plt.rcParams['xtick.labelbottom'] = False
plt.rcParams['ytick.labelleft'] = False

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
            slopes = ((zS + h_profile) - base_z) / (r_profile )
        z_ray_2d = slopes[:, np.newaxis] * r_profile[np.newaxis, :] + base_z
        blocked = (z_ray_2d < h_profile[np.newaxis, :]) & tril_mask
        illumination[:, itau] = ~blocked.any(axis=1)
        # illumination[illumination==False] = np.nan
    return illumination

BN=20
# Read HDF5 topo 
df = pd.read_csv('../../simu/measurements/data_2022_with_ds_15m.csv')
df = df.sort_values(by=f"req_{BN}")

zR = 1.5
zS = 15
# plot all station illumination
sp_n = int(np.floor(np.sqrt(df.shape[0]))) + 1
ii=1
fig, axs = plt.subplots(sp_n, sp_n, figsize=(8, 8))
plt.psubplots_adjust(wspace=0, hspace=0)
for id, station in df.iterrows():
    with h5py.File(f"./../../simu/2022_bis/topo/data/{station['id']}.h5", "r") as f:
        x = np.array(f.get("x"))
        y = np.array(f.get("y"))
        h = np.array(f.get("h"))
    
    X, Y = np.meshgrid(x,y,indexing="ij")
    h_interpoland = RegularGridInterpolator((x,y), h, bounds_error=False)
    # interpolate in polar coordinate system
    tau = np.arange(0,360, 5)
    r = np.arange(0,1500,5)
    R, TAU = np.meshgrid(r, tau, indexing="ij")
    TAU_rad = TAU * np.pi /180
    X_polar = R * np.cos(TAU_rad)
    Y_polar = R * np.sin(TAU_rad)
    h_polar = h_interpoland((X_polar, Y_polar))
    illumination = compute_illumination(R, h_polar, zR, zS)
    illumination_float = illumination.astype(float)
    plt.subplot(sp_n,sp_n,ii)

    illumination[illumination==False] = np.nan
    # plt.pcolormesh(X_polar, Y_polar, illumination,cmap="YlGnBu_r")
    CS = plt.contour(X_polar, Y_polar, illumination_float, levels=[0.5],colors="r", linewidths=0.7,)

    contour = np.arange(0, 1000, 50)
    CS = plt.contour(X,Y, h, levels=contour,colors="k", linewidths=0.3,)
    plt.xlim(-1000,1000)
    plt.ylim(-1000,1000)
    plt.gca().set_aspect("equal", adjustable='box')

    ii+=1

plt.tight_layout(pad=0)
# plt.savefig("illumination.png",dpi=300)
plt.show()
