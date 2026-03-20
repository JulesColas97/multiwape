import h5py
import matplotlib.pyplot as plt
import numpy as np 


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


z0 = 90
x0 = 0

iy = 50


z0 = z0 + h[100,iy]
for ii, xi in enumerate(x):
    slope = (h[ii +1,iy] - h[ii,iy])/(x[ii+1] - x[ii])

    x_candidate = slope * (z0 - h[ii,iy]) 
    # x_candidate = (slope * (z0 - h[ii,iy] + slope * x[ii])) / (1.0 + slope**2)

    if (x_candidate >= x[ii]) and (x_candidate <= x[ii+1]):
        x0c = x_candidate
        i0c = ii
        break 


    
plt.plot([x0],[z0], '+r')
plt.plot([x[i0c]],[h[i0c, iy]], '+b')
plt.plot(x, h[:,iy])
plt.gca().set_aspect("equal")

plt.show()
