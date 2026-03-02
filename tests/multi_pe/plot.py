from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# Inputs
# ------------------------------------------------------------------------------
pe = PeResults(casename='c0', iTurb=0, height=90, tau=0)
# pe.read_receiver('./c0_0000.h5')
# pe.plotFlowSide(fname='./flow_0000.h5', cmap='coolwarm')
# # plt.clim(0,20)
#
# pe.plotFlowSide(fname='./flow_0090.h5', cmap='coolwarm')
# plt.clim(0,20)

plt.figure()
pe.read_carto('./3D_flow_0090.h5')
plt.subplot(511)
pe.plotSide(freq=100)
# pe.plotLine(freq=500, z=2)
plt.clim(-10, 10)



pe.read_carto('./2D_flow_0090.h5')
plt.subplot(512)
pe.plotSide(freq=100)
# pe.plotLine(freq=500, z=2)
plt.clim(-10, 10)


pe.read_carto('./1D_flow_0090.h5')
plt.subplot(513)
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
