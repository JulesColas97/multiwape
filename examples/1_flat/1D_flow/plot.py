from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# dark_markdown()

import scipy.special as sc


# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()

plt.figure()
plt.subplot(411)
pe.read_carto("./wape_u12_0000.h5")
pe.plotSide(freq=100)
plt.xlim(0,500)
plt.ylim(0,100)
plt.clim(-10,10)
plt.ylabel("z (m)")
plt.subplot(412)
pe.read_carto("./pwape_u12_0000.h5")
pe.plotSide(freq=100)
plt.xlim(0,500)
plt.ylim(0,100)
plt.clim(-10,10)
plt.ylabel("z (m)")
plt.subplot(413)
pe.read_carto("./gtpe_u12_0000.h5")
pe.plotSide(freq=100)
plt.xlim(0,500)
plt.ylim(0,100)
plt.clim(-10,10)
plt.ylabel("z (m)")


# dark_markdown_style(plt.gca())

plt.subplot(414)

pe.read_receiver("./wape_u12_0000.h5")
pe.plotLine(freq=100,z=10,color="b",linestyle="--")

pe.read_receiver("./pwape_u12_0000.h5")
pe.plotLine(freq=100,z=10,color="r",linestyle=":")

pe.read_receiver("./gtpe_u12_0000.h5")
pe.plotLine(freq=100,z=10,color="g",linestyle="-.")

plt.xlim(0,500)
plt.ylim(-30,20)
plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())

plt.savefig("log_flow_propa.png", transparent=True, bbox_inches="tight", pad_inches=0)
plt.tight_layout()
plt.show()

