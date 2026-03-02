import numpy as np 
import h5py
import matplotlib.pyplot as plt 


x = np.linspace(0,1000,200)
y = np.linspace(0,1000,100)

X,Y = np.meshgrid(x,y, indexing='ij')


hl = 100
hh = 10
hpos = 150


mask = ((X>=(hpos-hl)) & (X<(hpos+hl)))
elevation = np.zeros_like(X)
elevation[mask] = hh * np.cos(np.pi * (X[mask]-hpos)/(2*hl))**2

plt.plot(x, elevation[:,0])


# save flow 
fname = "./simple_hill.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("h", data=elevation)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)

plt.show()
