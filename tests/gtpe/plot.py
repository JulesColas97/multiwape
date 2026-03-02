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
f = 100
theta = "0065"

# plt.figure()
# pe.read_carto('./analytical_%s.h5'%theta)
# # print(pe.deltaL)
# plt.subplot(311)
# pe.plotSide(freq=f)
# # pe.plotLine(freq=500, z=2)
# plt.clim(-10, 10)
#
# pe.read_receiver('./analytical_%s.h5'%theta)
# # print(pe.deltaL)
# plt.subplot(313)
# pe.plotLine(z=2,freq=f)
# # pe.plotLine(freq=500, z=2)
#
# pe.read_carto('./fromfile_%s.h5'%theta)
# # print(pe.deltaL)
# plt.subplot(312)
# pe.plotSide(freq=f)
# # pe.plotLine(freq=500, z=2)
# plt.clim(-10, 10)
#
# pe.read_receiver('./fromfile_%s.h5'%theta)
# # print(pe.deltaL)
# plt.subplot(313)
# pe.plotLine(z=2,freq=f)
# # pe.plotLine(freq=500, z=2)
# plt.ylim(-40, 10)
#
#





plt.figure()
pe.read_carto('./analyticalTop_%s.h5'%theta)
# print(pe.deltaL)
plt.subplot(311)
pe.plotSide(freq=f)
# pe.plotLine(freq=500, z=2)
plt.clim(-10, 10)


pe.read_receiver('./analyticalTop_%s.h5'%theta)
# print(pe.deltaL)
plt.subplot(313)
pe.plotLine(z=2,freq=f)
# pe.plotLine(freq=500, z=2)


pe.read_carto('./fromfileTop_%s.h5'%theta)
# print(pe.deltaL)
plt.subplot(312)
pe.plotSide(freq=f)
# pe.plotLine(freq=500, z=2)
plt.clim(-10, 10)

pe.read_receiver('./fromfileTop_%s.h5'%theta)
# print(pe.deltaL)
plt.subplot(313)
pe.plotLine(z=2,freq=f)
# pe.plotLine(freq=500, z=2)
plt.ylim(-20, 10)

plt.show()
