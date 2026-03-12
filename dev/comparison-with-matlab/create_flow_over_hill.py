from prepost import calculate_delta_s_fft_2D
import numpy as np
import h5py 
from scipy.interpolate import  LinearNDInterpolator, RegularGridInterpolator
import matplotlib.pyplot as plt


# Define mesh 
# -----------------------------------------------------------------------------
x = np.linspace(0,800,200)
y = np.linspace(-100,100,20)
z = np.linspace(0,300,400) + 0.01
X, Y, Z = np.meshgrid(x, y, z, indexing='ij')

# gaussian hill
h = 40 * np.exp(-((X[:,:,0]-200)/ 60)**2) 

fname = "./ridge_topo.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("h", data=h)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)
