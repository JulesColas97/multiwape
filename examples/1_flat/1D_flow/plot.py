from prepost import PeResults, dark_markdown, colorbar_same_height
import numpy as np
import matplotlib.pyplot as plt
import h5py 
dark_markdown()

# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()

pe.read_carto("./u12_0000.h5")
plt.subplot(211)
pe.plotSide(freq=100)
plt.xlim(0,500)
plt.clim(-10,10)

plt.subplot(212)
pe.read_receiver("./u12_0000.h5")
pe.plotLine(freq=100,z=2)

plt.legend(['u12'])
plt.xlim(0,500)
plt.ylabel("$\Delta L$  (dB)")
plt.xlabel('x  (m)')
plt.tight_layout()

plt.show()
