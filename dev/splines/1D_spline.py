import numpy as np 
import matplotlib.pyplot as plt


# Cubic interolation 
def interp(f, xmin, dx, xnew):
    x_rel = (xnew - xmin)/dx
    nx = f.size

    ix = int(np.floor(x_rel))
    
    if (ix < 0) or (ix>nx-1): 
        return None 
    
    t = x_rel - ix
    a = -0.5

    M = np.array([[0, 1, 0 , 0],
                  [a, 0, -a ,0],
                  [-2*a, -a -3, 2*a+3, a],
                  [a, a+2, -a-2, -a]])

    T = np.array([1, t, t**2, t**3])
    sx = np.array([ix-1, ix, ix+1, ix+2])
    sx = np.clip(np.clip(sx,a_min=None, a_max=nx-1),a_max=None, a_min=0)
    F = np.array(f[sx]).T

    # if ix == 0 :
    #     F = np.array([f[ix], f[ix], f[ix+1], f[ix+2]]).T
    # elif ix==nx-2:
    #     F = np.array([f[ix-1], f[ix], f[ix+1], f[ix+1]]).T
    # else:
    #     F = np.array([f[ix-1], f[ix], f[ix+1], f[ix+2]]).T

    return  T @ M @ F

Npoint = 25
f = np.random.random(Npoint)
x = np.linspace(2,10,Npoint)
dx = x[1] - x[0]


x_new = list(np.linspace(2,10,100))
f_new = []
for xi in x_new:
    f_new.append(interp(f,2,dx, xi))

plt.plot(x, f, '+k')
plt.plot(x_new, f_new, 'r:')
plt.xlabel("x")
plt.ylabel("f")
plt.show()


