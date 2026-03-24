from prepost import PeResults
import numpy as np
from math import cos, sin
import matplotlib.pyplot as plt

import h5py 
# dark_markdown()
freq = 50
tau = 0
# Inputs
# ------------------------------------------------------------------------------

tau_op = (tau +180) % 360
pe = PeResults()

plt.figure()
pe.read_carto(f"./no_flow/p1_{tau:04d}.h5")
pe.plotSide(freq=freq,cmap="RdBu_r")
plt.clim(-10,10)
plt.colorbar()

# plt.figure()
# pe.read_carto(f"./no_flow/p1_{tau_op:04d}.h5")
# pe.x_grid = -pe.x_grid
# pe.x = -pe.x
# pe.plotSide(freq=freq,cmap="RdBu_r")
# plt.clim(-10,10)



plt.ylabel("z (m)")

fname = f"./no_flow/p1_{tau:04d}.h5"
file = h5py.File(fname, "r")
solutions = file.get("solution")
frequencies = list(solutions.keys())
sol = solutions.get(frequencies[0])

Lxc = np.array(sol["Lxc"]) 
Lzc = np.array(sol["Lzc"])
ac = np.array(sol["ac"])
xc = np.array(sol["xc"])
zc = np.array(sol["zc"])



print(ac[0])
print(xc[0])
print(zc[0])



x_coarse_grid_rot = (-10-xc[0])*cos(ac[0]) + (210-zc[0])*sin(ac[0])
z_coarse_grid_rot = -(-10-xc[0])*sin(ac[0]) +(210-zc[0])*cos(ac[0])

print(x_coarse_grid_rot)
print(z_coarse_grid_rot)
for ii in range(0,Lxc.size, 5):
    x0 = xc[ii] 
    z0 = zc[ii]

    x1 = x0 + Lxc[ii] * np.cos(ac[ii]) 
    z1 = z0 + Lxc[ii] * np.sin(ac[ii]) 

    x2 = x0 + Lxc[ii] * np.cos(ac[ii]) - Lzc[ii] * np.sin(ac[ii])
    z2 = z0 + Lxc[ii] * np.sin(ac[ii]) + Lzc[ii] * np.cos(ac[ii])
    
    x3 = x0  - Lzc[ii] * np.sin(ac[ii])
    z3 = z0  + Lzc[ii] * np.cos(ac[ii])
    # plt.plot([x0, x1, x2, x3, x0],[z0, z1, z2, z3, z0]
    #          , linewidth='1', color="k")

plt.gca().set_aspect("equal")

plt.show()
#
# plt.subplot(312)
# pe.read_carto("./simulations/007/gtpe_0000.h5")
# freq = pe.frequencies[0]
# pe.plotSide(freq=freq,cmap="bwr")
# plt.xlim(0,800)
# # plt.ylim(0,300)
# plt.clim(-10,10)
# plt.ylabel("z (m)")
#


