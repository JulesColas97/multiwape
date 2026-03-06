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
pe.plotSide(freq=50)
plt.xlim(0,3000)
plt.ylim(np.min(pe.h), np.max(pe.h)+300)
plt.clim(-10,10)
plt.ylabel("z (m)")

plt.subplot(312)
pe.read_carto("./multi_0000.h5")
pe.plotSide(freq=50)
plt.xlim(0,3000)
plt.ylim(np.min(pe.h), np.max(pe.h)+300)
plt.clim(-10,10)
plt.ylabel("z (m)")

plt.subplot(313)
pe.read_receiver("./gtpe_0000.h5")
pe.plotLine(freq=50,z=2)

pe.read_receiver("./multi_0000.h5")
pe.plotLine(freq=50,z=2, linestyle="--")
plt.xlim(0,3000)
plt.ylim(-20,10)
# plt.legend(["GTPE", "Piecewape"])
plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())
plt.tight_layout()
plt.savefig("comparison_gentle_hill.png",dpi=300)

plt.show()

