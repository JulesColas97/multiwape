from prepost import PeResults
from matplotlib.patches import Polygon
import numpy as np
import time
import matplotlib.pyplot as plt
import h5py 


# Define how many discrete colors you want
num_colors = 5
cm = plt.get_cmap('viridis')
discrete_colors = [cm(i) for i in np.linspace(0, 1, num_colors)]
plt.rcParams['axes.prop_cycle'] = plt.cycler(color=discrete_colors)

# Inputs
# ------------------------------------------------------------------------------
fname = './multi_0000.h5'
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
deltaL_int = np.transpose(np.array(sol["deltaL_full"]))
x_grid = np.array(sol["x_grid"]).T
z_grid = np.array(sol["z_grid"]).T


Lxc = np.array(sol["Lxc"]) 
Lzc = np.array(sol["Lzc"])
angles = np.array(sol["ac"])

dx = x_grid[1,0,0] - x_grid[0,0,0]
nxc = (Lxc/dx).astype(int)
nzc = (Lzc/dx).astype(int)

print(x_grid.shape)
print(deltaL_int.shape)

plt.figure()
# for ii in range(0,21):
for ii in range(x_grid.shape[-1]-1):
# for ii in (8, 9,10,11):
# for ii in range(10):
    if ii%2 ==0:
        color = "b"
        ls ="--"
    else:
        color = "r"
        ls ="--"

    xc = x_grid[0,0,ii]
    zc = z_grid[0,0,ii]
    ac = angles[ii]

    x0 = (x_grid[0,0,ii+1]-xc)*np.cos(ac) + (z_grid[0,0,ii+1]-zc)*np.sin(ac)
    z0 = -(x_grid[0,0,ii+1]-xc)*np.sin(ac) + (z_grid[0,0,ii+1]-zc)*np.cos(ac)
    # print('----')
    # print(ii)
    # print(z0)
    # print(x0)


    # plt.plot(x0,z0,'k')

    # plt.plot([x_grid[0,0,ii], x_grid[nxc[ii],0,ii],x_grid[nxc[ii],nzc[ii],ii],x_grid[0,nzc[ii],ii],x_grid[0,0,ii]],
    #          [z_grid[0,0,ii], z_grid[nxc[ii],0,ii],z_grid[nxc[ii],nzc[ii],ii],z_grid[0,nzc[ii],ii],z_grid[0,0,ii]]
    #          , linestyle=ls, linewidth='1')
    plt.plot([x_grid[0,0,ii], x_grid[0,nzc[ii],ii]],
             [z_grid[0,0,ii], z_grid[0,nzc[ii],ii]]
             , linestyle=ls, linewidth='1')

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
    plt.pcolormesh(x_grid[:,:,ii],
                   z_grid[:,:,ii],
                   20*np.log10(deltaL_int[:,:,ii]),cmap="RdBu_r")
    plt.clim(-5,5)
    # plt.gca().add_patch(poly)
    # plt.xlim(50,150)
    # plt.ylim(-10,10)
    # plt.xlim(0,400)
    # plt.ylim(0,100)


plt.plot(x,h,'k')
# plt.xlim(0,150)
# plt.xlim(0,400)
plt.ylim(0,300)
# plt.ylim(0,100)
plt.gca().set_aspect('equal', adjustable='box')
plt.show()
quit()
print(deltaL[4,-2:,0])
print(deltaL[5,0,0])


plt.figure()
plt.pcolormesh(x,z,deltaL_int.T,cmap="RdBu_r")
plt.xlim(0,400)
plt.ylim(0,100)
plt.clim(-10,10)
plt.gca().set_aspect('equal', adjustable='box')
plt.show()

plt.show()
quit()
