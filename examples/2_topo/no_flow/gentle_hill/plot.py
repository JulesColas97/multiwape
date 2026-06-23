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
pe.read_carto("./gtpe_0000.h5")
pe.plotSide(freq=500)
plt.xlim(0,500)
plt.ylim(0,300)
plt.clim(-10,10)
# plt.xlabel("x (m)")
plt.ylabel("z (m)")
# plt.colorbar()

plt.subplot(312)
pe.read_carto("./pwape_0000.h5")
pe.plotSide(freq=500)
plt.xlim(0,500)
plt.ylim(0,300)
plt.clim(-10,10)
# plt.xlabel("x (m)")
plt.ylabel("z (m)")
# plt.colorbar()
# dark_markdown_style(plt.gca())

plt.subplot(313)
pe.read_receiver("./gtpe_0000.h5")
pe.plotLine(freq=500,z=2)

pe.read_receiver("./pwape_0000.h5")
pe.plotLine(freq=500,z=2, linestyle="--")
plt.xlim(0,500)
plt.ylim(-30,10)
plt.legend(["GTPE", "Piecewape"])
plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())
plt.tight_layout()
plt.savefig("comparison_gentle_hill.png",dpi=300)

plt.show()
