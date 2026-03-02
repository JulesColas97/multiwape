from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# Inputs
# ------------------------------------------------------------------------------
pe = PeResults(casename='c', iTurb=0, height=90, tau=0)
# pe.read_receiver('./c0_0000.h5')

f = h5py.File("flow_0025.h5", "r")

# read mesh
x = np.array(f["x"])
z = np.array(f["z"])

# read flow
u = np.array(f["u"])
c = np.array(f["c"])


f = h5py.File("flow_old_0025.h5", "r")
# read flow
err_u = u - np.array(f["u"])
err_c = c - np.array(f["c"])
plt.subplot(211)
plt.pcolormesh(x,z, err_u, cmap='coolwarm')
# plt.clim(-1,1)
plt.colorbar()
plt.subplot(212)
plt.pcolormesh(x,z, err_c, cmap='coolwarm')
# plt.clim(-1,1)
plt.colorbar()
plt.show()





plt.figure()
pe.read_carto('./c_0025.h5')
plt.subplot(211)
pe.plotSide(freq=100)
# pe.plotLine(freq=500, z=2)
plt.clim(-10, 10)
pe.read_carto('./cnew_0025.h5')
plt.subplot(212)
pe.plotSide(freq=100)
# pe.plotLine(freq=500, z=2)
plt.clim(-10, 10)

#
# pe.read_carto('./c1_0000.h5')
# plt.subplot(512)
# pe.plotSide(freq=100)
# # pe.plotline(freq=500, z=2)
# plt.clim(-10, 10)
#
# pe.read_carto('./c2_0000.h5')
# plt.subplot(513)
# pe.plotSide(freq=100)
# # pe.plotline(freq=500, z=2)
# plt.clim(-10, 10)
#
# pe.read_carto('./c3_0000.h5')
# plt.subplot(514)
# pe.plotSide(freq=100)
# # pe.plotline(freq=500, z=2)
# plt.clim(-10, 10)
#
# pe.read_carto('./c4_0000.h5')
# plt.subplot(515)
# pe.plotSide(freq=100)
# # pe.plotline(freq=500, z=2)
# plt.clim(-10, 10)
plt.show()
