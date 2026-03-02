# Create a simple log profile for the wind speed and linear profile for the sound speed 
import numpy as np 
import h5py
import matplotlib.pyplot as plt 
from prepost import dark_markdown
dark_markdown()

# create 1d grid 
y = np.array([0])
x = np.array([0])
z = np.linspace(0,300,50)
X,Y,Z = np.meshgrid(x,y,z,indexing='ij')

# Define profiles parameters 
c0 = 343 #m.s-1
alpha = 1 #s-1
beta = 0.1 #s-1
# different wind speed
u0s = [6, 9 ,12] # m.s-1

plt.figure()
for u0 in u0s:
    # create profiles 
    u = u0 * np.log(1+ beta * Z)
    c = c0 + alpha * Z
    
    plt.plot(u[0,0,:],z)
    
    # save flow 
    fname = f"./logProfile_{u0}ms.h5"
    with h5py.File(fname,'w') as f:
        f.create_dataset("u", data=u)
        # f.create_dataset("c", data=c)
        f.create_dataset("x", data=x)
        f.create_dataset("y", data=y)
        f.create_dataset("z", data=z)

# plot the wind speed 
plt.legend(["u6", "u9", "u12"])
plt.xlabel("u (m/s)")
plt.ylabel("z (m)")
# plt.savefig("simple_profile.png", transparent=True, bbox_inches="tight", pad_inches=0)
plt.show()
