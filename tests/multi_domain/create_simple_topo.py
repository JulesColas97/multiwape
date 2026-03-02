import numpy as np 
import h5py
import matplotlib.pyplot as plt 


x = np.linspace(0,1000,200)
y = np.linspace(0,1000,100)

X,Y = np.meshgrid(x,y, indexing='ij')

hl = 100
hpos = 100
hh = hpos * np.tan(15*np.pi/180)
# mask = ((X>=(hpos-hl)) & (X<(hpos+hl)))
# elevation = np.zeros_like(X)
# elevation[mask] = hh * np.cos(np.pi * (X[mask]-hpos)/(2*hl))**2



mask = ((X>(hpos)))
elevation = np.zeros_like(X)
elevation[mask] = hh/hl * (X[mask]-hpos)



# save flow 
fname = "./simple_slope2.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("h", data=elevation)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)



plt.plot(x, elevation[:,0])
plt.show()
