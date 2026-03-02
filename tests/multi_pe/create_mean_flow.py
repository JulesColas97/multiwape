import numpy as np 
import h5py
import matplotlib.pyplot as plt 


x = np.linspace(0,2000,100)
y = np.array([0])
x = np.array([0])
z = np.linspace(0,300,50)

X,Y,Z = np.meshgrid(x,y,z,indexing='ij')
print(X.shape)


c0 = 343 #m.s-1
alpha = 1 #s-1
u0 = 9 # m.s-1
beta = 0.1 #s-1

c = c0 + alpha * Z 
u = u0 * np.log(1+ beta * Z)

print(u.shape)
# save flow 
fname = "./simple_1D_flow.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("u", data=u)
    f.create_dataset("c", data=c)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)
    f.create_dataset("z", data=z)



plt.pcolormesh(x,z,u[:,0,:].T,cmap='coolwarm')


plt.figure()
plt.pcolormesh(x,z,c[:,0,:].T, cmap='coolwarm')
plt.show()
