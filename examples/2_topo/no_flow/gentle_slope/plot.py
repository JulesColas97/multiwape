from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# dark_markdown()

# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()

plt.figure()
plt.subplot(311)
pe.read_carto("./gtpeSlope_0000.h5")
pe.plotSide(freq=50)
plt.xlim(0,400)
plt.ylim(0,300)
plt.clim(-10,10)
plt.xlabel("x (m)")
plt.ylabel("z (m)")
plt.colorbar()

plt.subplot(312)
pe.read_carto("./multiSlope_0000.h5")
pe.plotSide(freq=50)
plt.xlim(0,400)
plt.ylim(0,300)
plt.clim(-10,10)
plt.xlabel("x (m)")
plt.ylabel("z (m)")
plt.colorbar()
# dark_markdown_style(plt.gca())

plt.subplot(313)
pe.read_receiver("./gtpeSlope_0000.h5")
pe.plotLine(freq=50,z=2)

pe.read_receiver("./multiSlope_0000.h5")
pe.plotLine(freq=50,z=2)
plt.xlim(0,500)
plt.ylim(-20,10)
plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())

plt.show()

