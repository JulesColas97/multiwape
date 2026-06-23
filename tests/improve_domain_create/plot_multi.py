from prepost import PeResults
from matplotlib.patches import Polygon
import numpy as np
import time
import matplotlib.pyplot as plt
import h5py 

# Inputs
# ------------------------------------------------------------------------------
fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/tests/bug_intel/S4A08567_0140.h5"
fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/simu/2022_large/simulations/S4A08532/S4A08532_0000.h5"
fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/simu/2022_large/simulations/SMA01818/SMA01818_0110.h5"
# fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/simu/2022_large/simulations/SMA02980/SMA02980_0145.h5"
fname = "./SMA01818_0110.h5"
# fname = "./SMA02980_0150.h5"
file = h5py.File(fname, "r")
solutions = file.get("solution")
mesh = file.get("mesh")
frequencies = list(solutions.keys())
x = np.array(mesh["x"])
h = np.array(mesh["h"])

sol = solutions.get(frequencies[0])

Lxc = np.array(sol["Lxc"]) 
Lzc = np.array(sol["Lzc"])
xc = np.array(sol["xc"])
zc = np.array(sol["zc"])
ac = np.array(sol["ac"])
print(max(ac *180/np.pi))

x1  = 333 
i1 = np.argmin(np.abs(x-x1))
a1 = np.atan2((h[i1+1] - h[i1]),(x[i1+1]-x[i1]))

x2 = 343
i2 = np.argmin(np.abs(x-x2))
a2 = np.atan2((h[i2+1] - h[i2]),(x[i2+1]-x[i2]))

print(a1*180/np.pi)
print(a2*180/np.pi)


plt.figure()
for ii in range(len(xc)):
    if ii%2 ==0:
        color = "b"
        ls ="--"
    else:
        color = "r"
        ls ="-"

    x1 = xc[ii] 
    z1 = zc[ii]

    x2 = xc[ii] + Lxc[ii]*np.cos(ac[ii])
    z2 = zc[ii] + Lxc[ii]*np.sin(ac[ii]) 

    x3 = xc[ii] + Lxc[ii]*np.cos(ac[ii]) - Lzc[ii]*np.sin(ac[ii])
    z3 = zc[ii] + Lxc[ii]*np.sin(ac[ii]) + Lzc[ii]*np.cos(ac[ii]) 

    x4 = xc[ii] - Lzc[ii]*np.sin(ac[ii])
    z4 = zc[ii] + Lzc[ii]*np.cos(ac[ii]) 

    plt.plot([x1, x2, x3, x4, x1], [z1, z2, z3, z4, z1], color, linestyle=ls, linewidth="1")

plt.plot(x,h,'k')
plt.gca().set_aspect('equal', adjustable='box')

plt.figure()
plt.plot(xc,zc, 'r+')
plt.plot(x,h,'k')
plt.gca().set_aspect('equal', adjustable='box')

# --------------------------------------------------------------------
pe = PeResults()

plt.figure()
pe.read_carto(fname)
pe.plotSide(freq=100)
plt.gca().set_aspect('equal', adjustable='box')
plt.clim(-100, 0)
# plt.xlabel("x (m)")
plt.ylabel("z (m)")
plt.colorbar()
plt.show()

plt.show()
