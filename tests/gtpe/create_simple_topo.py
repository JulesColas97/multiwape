import numpy as np 
import h5py
import matplotlib.pyplot as plt 


x = np.linspace(0,1000,500)
y = np.linspace(0,300,50)

X,Y = np.meshgrid(x,y, indexing='ij')


hl = 100
hh = -50
hpos = 150


mask = ((x>=(hpos-hl)) & (x<(hpos+hl)))
elevation = np.zeros_like(x)
elevation[mask] = hh * np.cos(np.pi * (x[mask]-hpos)/(2*hl))**2

plt.plot(x, elevation[:])


zmax = 300
Z = Y * (zmax - elevation[:,np.newaxis])/zmax +elevation[:,None]
print(Y.shape)
print(Z.shape)


for ii in range(50):
    plt.plot(X[:,ii],Z[:,ii],"k", linewidth=0.2)

for ii in range(20):
    plt.plot(X[ii*10,:],Z[ii*10,:],"k", linewidth=0.2)
plt.gca().set_aspect("equal")
plt.show()


# save flow 
fname = "./simple_hill.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("h", data=elevation)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)

plt.show()
