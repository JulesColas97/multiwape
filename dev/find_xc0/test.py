import h5py
import matplotlib.pyplot as plt
import numpy as np 
from scipy.interpolate import interp1d

with h5py.File(f"./flaine_P1.h5", "r") as f:
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))
    h = np.array(f.get("h"))

step = 1
x = x[::step]
h = h[::step,:]
contour = np.arange(0, 2000, 20)
plt.pcolormesh(x, y, h.T, cmap="gist_earth")
plt.colorbar()
# plt.colorbar()
plt.contour(x, y, h.T, levels=contour,colors='k',linewidths=0.5 ) 
# plt.xlabel('longitude (m)')
# plt.ylabel('latitude (m)')
plt.gca().set_aspect('equal', adjustable='box')

plt.figure()




z0 = 80
x0 = 2.51
iy = 20
H = interp1d(x,h[:,iy])

z0 = z0 + h[100,iy]
i0c = 0
for ii in range(len(x) -5):
    slope = (H(x[ii]+5) - H(x[ii]))/(5)

    x_candidate = slope * (z0 - H(x[ii])) 
    # x_candidate = (slope * (z0 - h[ii,iy] + slope * x[ii])) / (1.0 + slope**2)

    if (x_candidate >= x[ii]) and (x_candidate <= x[ii+1]):
        x0c = x_candidate
        i0c = ii
        break 


print(i0c) 

plt.figure()
plt.plot([x0],[z0], '+r')
plt.plot([x[i0c]],[h[i0c, iy]], '+b')
plt.plot(x, h[:,iy])

plt.plot([x[ii], x[ii+5]], [h[ii,iy], h[ii+5, iy]], '--')
plt.plot([x[ii], x0], [h[ii,iy], z0], '--')
plt.gca().set_aspect("equal")

plt.figure()
plt.plot([x0],[z0], '+r')
plt.plot([x0c],[H(x0c)], '+b')
plt.plot(x, h[:,iy])

plt.plot([x0c, x0c+5], [H(x0c), H(x0c+5)], '--')
plt.plot([x0c, x0], [H(x0c), z0], '--')
plt.gca().set_aspect("equal")

plt.show()
