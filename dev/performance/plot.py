from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# dark_markdown()

# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()

# plt.figure()
# plt.subplot(311)
# pe.read_carto("./simulations/007/multi_0000.h5")
# freq = pe.frequencies[0]
# pe.plotSide(freq=freq,cmap="bwr")
# plt.xlim(0,800)
# # plt.ylim(0,300)
# plt.clim(-10,10)
# plt.ylabel("z (m)")
#
# plt.subplot(312)
# pe.read_carto("./simulations/007/gtpe_0000.h5")
# freq = pe.frequencies[0]
# pe.plotSide(freq=freq,cmap="bwr")
# plt.xlim(0,800)
# # plt.ylim(0,300)
# plt.clim(-10,10)
# plt.ylabel("z (m)")
#


plt.figure()
Lz = [50,  100, 125, 150, 200, 250, 300]
for ii, z in enumerate(Lz):
    if ii%2 ==0:
        plt.figure(0)
        pe.read_receiver(f"./simulations/{ii:03d}/gtpe_0000.h5")
        f = pe.frequencies
        pe.plotLine(f, 2)
        plt.figure(1)
        plt.subplot(411+ii//2)
        pe.read_carto(f"./simulations/{ii:03d}/gtpe_0000.h5")
        pe.plotSide(freq=f,cmap="bwr")
        plt.xlim(0,800)
        plt.clim(-10,10)
        plt.ylabel("z (m)")



plt.figure(0)
plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")
plt.legend([ f"Lz={z}m" for z in [50,125, 150, 250]])
plt.tight_layout()

plt.figure(1)
plt.xlabel("x (m)")
plt.tight_layout()
plt.show()
