from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# dark_markdown()

# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()
f = 1000
plt.figure()
plt.subplot(311)
pe.read_carto("./gtpeFlow_0000.h5")
pe.plotSide(freq=f,cmap="bwr")
plt.xlim(0,800)
# plt.ylim(0,300)
plt.clim(-10,10)
plt.ylabel("z (m)")

plt.subplot(312)
pe.read_carto("./multiFlow_0000.h5")
pe.plotSide(freq=f,cmap="bwr")
# plt.xlim(0,10)
# plt.ylim(0,300)
plt.clim(-10,10)
plt.ylabel("z (m)")

plt.subplot(313)
pe.read_carto("./multiFlowNew_0000.h5")
pe.plotSide(freq=f,cmap="bwr")
# plt.xlim(0,10)
# plt.ylim(0,300)
plt.clim(-10,10)
plt.ylabel("z (m)")
plt.xlabel("x (m)")
plt.tight_layout()
# plt.colorbar()
# plt.gca().set_aspect('equal', adjustable='box')
# plt.xlim(0,30)
# plt.ylim(-1,30)
# plt.show()

plt.figure()
pe.read_receiver("./gtpeFlow_0000.h5")
pe.plotLine(freq=f,z=2, color='k', linestyle="-")

pe.read_receiver("./multiNoW_0000.h5")
pe.plotLine(freq=f,z=2, color='tab:orange', linestyle="--")

pe.read_receiver("./multiUproj_0000.h5")
pe.plotLine(freq=f,z=2, color='tab:green', linestyle=":")

pe.read_receiver("./multiFlow_0000.h5")
pe.plotLine(freq=f,z=2, color='tab:blue', linestyle="-.")
plt.xlim(0,800)
plt.ylim(-50,15)
plt.legend(["gtpe", "u", "u_projected", "uw_projected"])
plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())
plt.tight_layout()

plt.figure()
pe.read_receiver("./multiFlow_0000.h5")
pe.plotLine(freq=f,z=2, color='tab:blue', linestyle="-")

pe.read_receiver("./multiFlowNew_0000.h5")
pe.plotLine(freq=f,z=2, color='tab:orange', linestyle="-.")
# pe.read_receiver("./multiFlow_0000.h5")
# pe.plotLine(freq=50,z=2, color='r', linestyle="--")

# pe.read_receiver("./multiFlowNew_0000.h5")
# pe.plotLine(freq=f,z=2, color='b', linestyle=":")
# pe.read_receiver("./multi_ref_0000.h5")
# pe.plotLine(freq=1000,z=2, color='k', linestyle="--")

# pe.read_receiver("./multiFlow_0000.h5")
# pe.plotLine(freq=50,z=2, color='r', linestyle="--")
# pe.read_receiver("./multiFlowW_0000.h5")
# pe.plotLine(freq=50,z=2, color='r', linestyle=":")
plt.xlim(0,800)
plt.ylim(-50,15)
plt.legend(["bspline-fortran", "mybspline"])
           # bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0.)

plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())
plt.tight_layout()
# plt.savefig("comparison_gentle_hill.png",dpi=300)
plt.show()
