import h5py
import matplotlib.pyplot as plt
import numpy as np

f = h5py.File("./flow_0000.h5", "r")
xstep=2
zstep=2
cmap = "YlGnBu_r"

# read mesh
x = np.array(f["x"])
z = np.array(f["z"])

# read flow
u = np.array(f["u"])
c = np.array(f["c"])
fig, ax = plt.subplots(figsize=(10, 1.8))
cax = ax.pcolormesh(
    x[::xstep, ::zstep],
    z[::xstep, ::zstep],
    u[::xstep, ::zstep],
    cmap=cmap,
    shading="gouraud",
)
ax.set_xlabel("$x$ (m)")
ax.set_ylabel("$z$ (m)")
plt.tight_layout()


fig, ax = plt.subplots(figsize=(10, 1.8))
cax = ax.pcolormesh(
    x[::xstep, ::zstep],
    z[::xstep, ::zstep],
    c[::xstep, ::zstep],
    cmap=cmap,
    shading="gouraud",
)
ax.set_aspect("equal", adjustable="box")
ax.set_xlabel("$x$ (m)")
ax.set_ylabel("$z$ (m)")
plt.tight_layout()
plt.show()
