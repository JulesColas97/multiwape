from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt
from prepost.utils import save_simple_figure

import h5py 
# dark_markdown()

dir_simu = "/home/jcolas/Documents/dev_newton/bioac/multiwape/tests/bug_intel/"

fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/simu/arsine_bis/simulations/ars_1/ars_1_0270.h5"



with h5py.File("ars_1.h5", "r") as f:
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))
    h = np.array(f.get("h"))


iy0 = np.argmin(np.abs(y-0))
print(iy0)

plt.plot(x, h[:,iy0])

# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()


plt.figure()
plt.subplot(311)
pe.read_carto("./ars_1_direct_0270.h5")
pe.deltaL[pe.deltaL>120] = np.nan
pe.plotSide(freq=100)
plt.xlim(0,1000)
print(np.max(pe.deltaL))
plt.clim(-5,5)
# plt.xlabel("x (m)")
plt.ylabel("z (m)")
plt.colorbar()

plt.subplot(312)
pe.read_carto("./ars_1_recip10_0090.h5")
pe.deltaL[pe.deltaL>120] = np.nan
pe.x_grid = 700 - pe.x_grid
pe.x = 700 - pe.x
pe.plotSide(freq=100)
print(np.max(pe.deltaL))
plt.clim(-5,5)
# plt.xlabel("x (m)")
plt.ylabel("z (m)")
plt.xlim(0,1000)
plt.colorbar()

plt.subplot(313)
pe.read_carto("./ars_1_recip50_0090.h5")
pe.deltaL[pe.deltaL>120] = np.nan
pe.x_grid = 700 - pe.x_grid
pe.x = 700 - pe.x
pe.plotSide(freq=100)
print(np.max(pe.deltaL))
plt.clim(-5,5)
# plt.xlabel("x (m)")
plt.ylabel("z (m)")
plt.xlim(0,1000)
plt.colorbar()
savename = "/home/jcolas/Documents/dev/bioac/slides/jjba-2026/plot/piecewape_plot/carto.tex"
save_simple_figure(savename,clean=False)

plt.show()

