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
fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/simu/arsine_bis/simulations/ars_1/ars_1_0270.h5"
# fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/simu/2022_large/simulations/SMA02980/SMA02980_0145.h5"

file = h5py.File(fname, "r")
solutions = file.get("solution")
mesh = file.get("mesh")
frequencies = list(solutions.keys())

x = np.array(mesh["x"])
z = np.array(mesh["z"])

x_grid = np.array(mesh["x_grid"]).T
z_grid = np.array(mesh["z_grid"]).T
h = np.array(mesh["h"])

sol = solutions.get(frequencies[0])

deltaL = np.transpose(np.array(sol["deltaL"]))
# deltaL_int = np.transpose(np.array(sol["deltaL_full"]))
# x_grid = np.array(sol["x_grid"]).T
# z_grid = np.array(sol["z_grid"]).T


Lxc = np.array(sol["Lxc"]) 
Lzc = np.array(sol["Lzc"])
xc = np.array(sol["xc"])
zc = np.array(sol["zc"])
ac = np.array(sol["ac"])
print(5/np.cos(ac[72]))

dx = x_grid[1,0] - x_grid[0,0]
nxc = (Lxc/dx).astype(int)
nzc = (Lzc/dx).astype(int)

print(x_grid.shape)
# print(deltaL_int.shape)

plt.figure()
# for ii in range(0,21):
for ii in range(len(Lxc)):
# for ii in (8, 9,10,11):
# for ii in range(10):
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

    # plt.plot([x_grid[0,0,ii], x_grid[nxc[ii],0,ii],x_grid[nxc[ii],nzc[ii],ii],x_grid[0,nzc[ii],ii],x_grid[0,0,ii]],
    #          [z_grid[0,0,ii], z_grid[nxc[ii],0,ii],z_grid[nxc[ii],nzc[ii],ii],z_grid[0,nzc[ii],ii],z_grid[0,0,ii]]
    #          ,color, linestyle=ls, linewidth='1')

    # pts_pml = [(x_grid[0,nzc[ii],ii], z_grid[0,nzc[ii],ii]),
    #                 (x_grid[nxc[ii],nzc[ii],ii], z_grid[nxc[ii],nzc[ii],ii]),
    #                 (x_grid[nxc[ii], nzc[ii]-30,ii], z_grid[nxc[ii],nzc[ii]-30,ii]),
    #                 (x_grid[0,nzc[ii]-30,ii], z_grid[0,nzc[ii]-30,ii])
    #                ]
    # poly = Polygon(pts_pml, 
    #            closed=True, 
    #            facecolor=color, 
    #            alpha=0.3)
    #
    # plt.plot(x_grid[ii,:,:,],z_grid[ii,:,:,],linewidth=0.5, color=color)
    # plt.plot(x_grid[ii,:,:,].T,z_grid[ii,:,:,].T,linewidth=0.5, color=color)
    # plt.pcolormesh(x_grid[:,:,ii],
    #                z_grid[:,:,ii],
    #                20*np.log10(deltaL_int[:,:,ii]),cmap="RdBu_r")
    #plt.clim(-5,5)
    # plt.gca().add_patch(poly)
    # plt.xlim(50,150)
    # plt.ylim(-10,10)
    # plt.xlim(0,400)
    # plt.ylim(0,100)


plt.plot(x,h,'k')
# plt.xlim(0,150)
# plt.xlim(0,400)
# plt.ylim(0,300)
# plt.ylim(0,100)
plt.gca().set_aspect('equal', adjustable='box')
plt.show()
quit()
print(deltaL[4,-2:,0])
print(deltaL[5,0,0])


# plt.figure()
# plt.pcolormesh(x,z,deltaL_int.T,cmap="RdBu_r")
# plt.xlim(0,400)
# plt.ylim(0,100)
# plt.clim(-10,10)
# plt.gca().set_aspect('equal', adjustable='box')
# plt.show()
#
# plt.show()
quit()
