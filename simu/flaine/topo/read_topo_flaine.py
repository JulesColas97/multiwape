from prepost import read_topography
import numpy as np
import matplotlib.pyplot as plt
import h5py

# Flaine
lat_center = 45.99
lon_center = 6.73
R = 6000
N = 200 

x, y, altitudes = read_topography(lat_center, lon_center, R, N, set_0_to_corner=True)

plt.pcolormesh(x, y, altitudes.T)
plt.xlabel('longitude (m)')
plt.ylabel('latitude (m)')
plt.colorbar()
plt.gca().set_aspect('equal', adjustable='box')
plt.tight_layout()


plt.figure()
plt.plot(x, altitudes[:,50])

# save flow 
fname = "./flaine_0.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("h", data=altitudes)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)


plt.show()
