from prepost import PeResults
from matplotlib.patches import Polygon
import numpy as np
import time
import matplotlib.pyplot as plt

import h5py 

# Inputs
# ------------------------------------------------------------------------------
pe = PeResults(casename='c0', iTurb=0, height=90, tau=0)
fname = './pieceHill_0000.h5'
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
deltaL_int = np.transpose(np.array(sol["deltaL_int"]))
x_grid = np.array(sol["x_grid"]).T
z_grid = np.array(sol["z_grid"]).T

Lxc =np.array(sol["Lxc"]) 
Lzc =np.array(sol["Lzc"])
print(x_grid.shape)


dx = x_grid[1,0,0] - x_grid[0,0,0]
nxc = (Lxc/dx).astype(int)
nzc = (Lzc/dx).astype(int)

print(Lxc)
print(deltaL.shape)


# plt.figure()
# for ii in range(0,21):
# for ii in range(x_grid.shape[-1]):
jj = 12
nz = nzc[jj]

plt.figure()
ii = 8
plt.plot([x_grid[0,218,jj], x_grid[-1,218,jj],x_grid[-1,nz,jj],x_grid[0,nz,jj],x_grid[0,218,jj]],
         [z_grid[0,218,jj], z_grid[-1,218,jj],z_grid[-1,nz,jj],z_grid[0,nz,jj],z_grid[0,218,jj]]
         ,'b', linewidth='1')
plt.pcolormesh(x_grid[:,:,ii],
               z_grid[:,:,ii],
               20*np.log10(deltaL[:,:,ii]),cmap="RdBu_r")
plt.clim(-10,10)
plt.pcolormesh(x_grid[:,:,12],
               z_grid[:,:,12],
               20*np.log10(deltaL[:,:,12]),cmap="RdBu_r")
plt.clim(-10,10)
# plt.gca().add_patch(poly)
# plt.xlim(50,150)
# plt.ylim(-10,10)
plt.xlim(0,400)
# plt.ylim(0,100)
plt.gca().set_aspect('equal', adjustable='box')


#------------------------------------------------------------------------------
plt.figure()
ii = 9
plt.plot([x_grid[0,154,jj], x_grid[-1,154,jj],x_grid[-1,nz,jj],x_grid[0,nz,jj],x_grid[0,154,jj]],
         [z_grid[0,154,jj], z_grid[-1,154,jj],z_grid[-1,nz,jj],z_grid[0,nz,jj],z_grid[0,154,jj]]
         ,'b', linewidth='1')
plt.pcolormesh(x_grid[:,:,ii],
               z_grid[:,:,ii],
               20*np.log10(deltaL[:,:,ii]),cmap="RdBu_r")
plt.clim(-10,10)
plt.pcolormesh(x_grid[:,:,12],
               z_grid[:,:,12],
               20*np.log10(deltaL[:,:,12]),cmap="RdBu_r")
plt.clim(-10,10)
# plt.gca().add_patch(poly)
# plt.xlim(50,150)
# plt.ylim(-10,10)
plt.xlim(0,400)
# plt.ylim(0,100)
plt.gca().set_aspect('equal', adjustable='box')


#------------------------------------------------------------------------------
plt.figure()
ii = 10
plt.plot([x_grid[0,8,jj], x_grid[-1,8,jj],x_grid[-1,281,jj],x_grid[0,281,jj],x_grid[0,8,jj]],
         [z_grid[0,8,jj], z_grid[-1,8,jj],z_grid[-1,281,jj],z_grid[0,281,jj],z_grid[0,8,jj]]
         ,'b', linewidth='1')
plt.plot([x_grid[0,403,jj], x_grid[-1,403,jj],x_grid[-1,nz,jj],x_grid[0,nz,jj],x_grid[0,403,jj]],
         [z_grid[0,403,jj], z_grid[-1,403,jj],z_grid[-1,nz,jj],z_grid[0,nz,jj],z_grid[0,403,jj]]
         ,'b', linewidth='1')
plt.pcolormesh(x_grid[:,:,ii],
               z_grid[:,:,ii],
               20*np.log10(deltaL[:,:,ii]),cmap="RdBu_r")
plt.clim(-10,10)
plt.pcolormesh(x_grid[:,:,12],
               z_grid[:,:,12],
               20*np.log10(deltaL[:,:,12]),cmap="RdBu_r")
plt.clim(-10,10)
# plt.gca().add_patch(poly)
# plt.xlim(50,150)
# plt.ylim(-10,10)
plt.xlim(0,400)
# plt.ylim(0,100)
plt.gca().set_aspect('equal', adjustable='box')


plt.show()
quit()

for ii in (8, 9,10,11):
# for ii in range(10):
    if ii%2 ==0:
        color = "b"
        ls ="--"
    else:
        color = "r"
        ls ="-"
    # plt.plot([x_grid[0,0,ii], x_grid[nxc[ii],0,ii],x_grid[nxc[ii],nzc[ii],ii],x_grid[0,nzc[ii],ii],x_grid[0,0,ii]],
    #          [z_grid[0,0,ii], z_grid[nxc[ii],0,ii],z_grid[nxc[ii],nzc[ii],ii],z_grid[0,nzc[ii],ii],z_grid[0,0,ii]]
    #          ,color, linestyle=ls, linewidth='1')
    print(nzc[ii])
    if True:
        plt.plot([x_grid[0,403,jj], x_grid[-1,403,jj],x_grid[-1,-1,jj],x_grid[0,-1,jj],x_grid[0,403,jj]],
                 [z_grid[0,403,jj], z_grid[-1,403,jj],z_grid[-1,-1,jj],z_grid[0,-1,jj],z_grid[0,403,jj]]
                 ,'r', linestyle=ls, linewidth='1')
        plt.plot([x_grid[0,8,jj], x_grid[-1,8,jj],x_grid[-1,281,jj],x_grid[0,281,jj],x_grid[0,8,jj]],
                 [z_grid[0,8,jj], z_grid[-1,8,jj],z_grid[-1,281,jj],z_grid[0,281,jj],z_grid[0,8,jj]]
                 ,'k', linestyle=ls, linewidth='1')
        plt.plot([x_grid[0,0,jj], x_grid[-1,0,jj],x_grid[-1,215,jj],x_grid[0,215,jj],x_grid[0,0,jj]],
                 [z_grid[0,0,jj], z_grid[-1,0,jj],z_grid[-1,215,jj],z_grid[0,215,jj],z_grid[0,0,jj]]
                 ,'g', linestyle=ls, linewidth='1')

    pts_pml = [(x_grid[0,nzc[ii],ii], z_grid[0,nzc[ii],ii]),
                    (x_grid[nxc[ii],nzc[ii],ii], z_grid[nxc[ii],nzc[ii],ii]),
                    (x_grid[nxc[ii], nzc[ii]-30,ii], z_grid[nxc[ii],nzc[ii]-30,ii]),
                    (x_grid[0,nzc[ii]-30,ii], z_grid[0,nzc[ii]-30,ii])
                   ]
    poly = Polygon(pts_pml, 
               closed=True, 
               facecolor=color, 
               alpha=0.3)
    #
    # plt.plot(x_grid[ii,:,:,],z_grid[ii,:,:,],linewidth=0.5, color=color)
    # plt.plot(x_grid[ii,:,:,].T,z_grid[ii,:,:,].T,linewidth=0.5, color=color)
    plt.pcolormesh(x_grid[:,:,ii],
                   z_grid[:,:,ii],
                   20*np.log10(deltaL[:,:,ii]),cmap="RdBu_r")
    plt.clim(-10,10)
    plt.pcolormesh(x_grid[:,:,12],
                   z_grid[:,:,12],
                   20*np.log10(deltaL[:,:,12]),cmap="RdBu_r")
    plt.clim(-10,10)
    # plt.gca().add_patch(poly)
    # plt.xlim(50,150)
    # plt.ylim(-10,10)
    plt.xlim(0,400)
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

# plt.subplot(212)


plt.show()
    # time.sleep(10)
quit()
