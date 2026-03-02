from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# Inputs
# ------------------------------------------------------------------------------
pe = PeResults(casename='c0', iTurb=0, height=90, tau=0)


file = h5py.File("floris_flow.h5","r")
x = np.array(file.get("x"))
y = np.array(file.get("y"))
z = np.array(file.get("z"))
u = np.array(file.get("u"))



plt.figure()
# top view 
plt.subplot(221)
iz= np.argmin(np.abs(z - 90))
plt.pcolormesh(x,y,u[:,:,iz].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')
# plt.clim(0,6)

# side view 
plt.figure()
iy= np.argmin(np.abs(y - 1000))
plt.pcolormesh(x,z,u[:,iy,:].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')
# plt.clim(0,6)

# front view 
plt.figure()
ix= np.argmin(np.abs(x - 2000))
plt.pcolormesh(y,z,u[ix,:,:].T,shading='auto',cmap='coolwarm')
plt.colorbar()
plt.gca().set_aspect('equal')

# # plt.clim(0,6)
# plt.figure(10)
# plt.plot(u[1,50,:],z,'--')
# plt.figure()
# plt.plot(x, u[:,iy,iz])
#



pe.plotFlowSide(fname='./flow_0000.h5', cmap='coolwarm')
pe.read_carto('./c0_0000.h5')
# pe.read_receiver('./c0_0000.h5')

plt.figure()
pe.plotSide(freq=100)
# pe.plotLine(freq=500, z=2)
plt.clim(-10, 10)
plt.show()
