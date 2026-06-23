import pandas as pd
from prepost import DeltaLField, PeResults
from prepost.utils import atm_absorption
import matplotlib.pyplot as plt 
import seaborn as sns 
import numpy as np
from scipy.ndimage import gaussian_filter
plt.rcParams['contour.negative_linestyle'] = 'solid'
plt.rcParams['axes.titlesize'] = 8
# plt.rcParams['xtick.labelbottom'] = False
# plt.rcParams['ytick.labelleft'] = False
#
BN = 36
SNR = 1
SL = 85
dir_simu = "."
name = "a"
path = f"{dir_simu}/{name}/"


plt.figure()
pe = PeResults()
pe.read_receiver(fname=f"a1pwape_0000.h5")
plt.subplot(313)
pe.plotLine(freq=100, z=15,color="k")
plt.xlim(0,1000)
plt.ylim(-10,10)

pe.read_carto(fname=f"a1pwape_0000.h5")
pe.z_grid = pe.z_grid - pe.h[0]
pe.h = pe.h - pe.h[0]
plt.subplot(311)
pe.plotSide(freq=100)
plt.clim(-10,10)
plt.xlim(0,1000)
plt.tight_layout()
# plt.ylim(0,100)


pe = PeResults()
pe.read_receiver(fname=f"a1gtpe_0000.h5")
plt.subplot(313)
pe.plotLine(freq=100, z=15, color="b")
plt.xlim(0,1000)
plt.ylim(-10,10)

pe.read_carto(fname=f"a1gtpe_0000.h5")
# pe.z_grid = pe.z_grid - pe.h[0]
# pe.h = pe.h - pe.h[0]
plt.subplot(312)
pe.plotSide(freq=100)
plt.clim(-10,10)
plt.xlim(0,1000)
# plt.ylim(0,100)
plt.tight_layout()
plt.show()
