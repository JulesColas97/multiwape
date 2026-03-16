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
pe.plotSide(freq=1000,cmap="bwr")
plt.xlim(0,800)
plt.ylim(0,450)
plt.clim(-10,10)
plt.ylabel("z (m)")
plt.colorbar()
plt.gca().set_aspect('equal', adjustable='box')

plt.subplot(312)
# plt.figure()
pe.read_carto("./multi_0000.h5")
pe.plotSide(freq=1000,cmap="bwr")
plt.xlim(0,800)
plt.ylim(0,450)
plt.clim(-10,10)
plt.ylabel("z (m)")
plt.colorbar()
plt.gca().set_aspect('equal', adjustable='box')
# plt.show()

plt.subplot(313)
pe.read_receiver("./gtpe_0000.h5")
pe.plotLine(freq=1000,z=2,color="k",linestyle='-')
# pe.read_receiver("./gtpeFlow_0000.h5")
# pe.plotLine(freq=50,z=2,color="k",linestyle='--')

pe.read_receiver("./multi_0000.h5")
pe.plotLine(freq=1000,z=2, color='r', linestyle="-")

pe.read_receiver("./multi_ref_0000.h5")
pe.plotLine(freq=1000,z=2, color='k', linestyle="--")

# pe.read_receiver("./multiFlow_0000.h5")
# pe.plotLine(freq=50,z=2, color='r', linestyle="--")
# pe.read_receiver("./multiFlowW_0000.h5")
# pe.plotLine(freq=50,z=2, color='r', linestyle=":")
plt.xlim(0,800)
# plt.ylim(-20,15)
plt.legend(["gtpe-noflow", "pwape-noflow", "pwape-ref"], 
           bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0.)

plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())
plt.tight_layout()
# plt.savefig("comparison_gentle_hill.png",dpi=300)
plt.show()
