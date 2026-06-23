from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt
from prepost.utils import save_simple_figure

import h5py 
# dark_markdown()

dir_simu = "/home/jcolas/Documents/dev_newton/bioac/multiwape/tests/bug_intel/"

fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/simu/arsine_bis/simulations/ars_1/ars_1_0270.h5"
# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()

plt.figure()
plt.subplot(311)
pe.read_carto(fname)
pe.deltaL[pe.deltaL>120] = np.nan
pe.plotSide(freq=1000)
print(np.max(pe.deltaL))
plt.clim(-5,5)
# plt.xlabel("x (m)")
plt.ylabel("z (m)")
plt.colorbar()

savename = "/home/jcolas/Documents/dev/bioac/slides/jjba-2026/plot/piecewape_plot/main.tex"
save_simple_figure(savename,clean=False)

plt.show()

