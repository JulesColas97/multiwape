from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 

# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()
pe.read_carto("./2Dflow_0000.h5")

plt.figure()
plt.subplot(211)
pe.plotSide(freq=50)
plt.xlim(0,2000)
plt.clim(-10,10)

plt.subplot(212)
pe.read_receiver("./2Dflow_0000.h5")
pe.plotLine(freq=50,z=2)
plt.xlim(0,2000)
plt.ylim(-20,10)

pe.plotFlowSide("./flow_0000.h5")

plt.show()
