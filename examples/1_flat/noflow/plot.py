from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# dark_markdown()

# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()
pe.read_carto("./noFlow_0000.h5")

plt.figure()
plt.subplot(211)
pe.plotSide(freq=100)
plt.xlim(0,500)
plt.clim(-10,10)
plt.xlabel("x (m)")
plt.ylabel("z (m)")
plt.colorbar()


# dark_markdown_style(plt.gca())

plt.subplot(212)
pe.read_receiver("./noFlow_0000.h5")
pe.plotLine(freq=100,z=2)
plt.xlim(0,500)
plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())

plt.savefig("no_flow_propa.png", transparent=True, bbox_inches="tight", pad_inches=0)
plt.show()

