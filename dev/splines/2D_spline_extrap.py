import numpy as np 
import matplotlib.pyplot as plt


# Cubic interolation 
def interp(f, xmin, dx, ymin, dy, xnew, ynew):
    x_rel = (xnew - xmin)/dx
    y_rel = (ynew - ymin)/dy
    nx, ny = f.shape

    ix = int(np.floor(x_rel))
    iy = int(np.floor(y_rel))
    
    if (ix < 0) or (ix>nx-1) or (iy<0) or (iy>ny-1): 
        return None 
    
    tx = x_rel - ix
    ty = y_rel - iy
    a = -0.5

    M = np.array([[0, 1, 0 , 0],
                  [a, 0, -a ,0],
                  [-2*a, -a -3, 2*a+3, a],
                  [a, a+2, -a-2, -a]])

    Tx = np.array([1, tx, tx**2, tx**3])
    Ty = np.array([1, ty, ty**2, ty**3])
    
    sx = np.array([ix-1, ix, ix+1, ix+2])
    sy = np.array([iy-1, iy, iy+1, iy+2])
    sx = np.clip(np.clip(sx,a_min=None, a_max=nx-1),a_max=None, a_min=0)
    sy = np.clip(np.clip(sy,a_min=None, a_max=ny-1),a_max=None, a_min=0)
    
    F = f[np.ix_(sx,sy)]
    
    B_1 = Tx @ M @ F[:,0]
    B0 = Tx @ M @ F[:,1]
    B1 = Tx @ M @ F[:,2]
    B2 = Tx @ M @ F[:,3]
    BB = np.array([B_1,B0,B1,B2]).T
    return  Ty @ M @ BB

def interp2(f, xmin, dx, ymin, dy, xnew, ynew, extrap = False):
    
    nx, ny = f.shape
    print(xmin +nx*dx)
    if extrap :
        xnew = max(xmin, min(xnew, xmin+(nx-1)*dx))
        ynew = max(ymin, min(ynew, ymin+(ny-1)*dy))

    x_rel = (xnew - xmin)/dx
    y_rel = (ynew - ymin)/dy

    ix = int(np.floor(x_rel))
    iy = int(np.floor(y_rel))
    
    if (ix < 0) or (ix>nx-1) or (iy<0) or (iy>ny-1): 
        return None 
    
    tx = x_rel - ix
    ty = y_rel - iy
    a = -0.5

    wx = np.array([ a*tx*(1-tx)**2, 
                   1 - tx**2*(a + 3 - (a+2)*tx),
                   tx*(-a + (2*a +3)*tx - (a+2)*tx**2),
                   a*tx**2*(1-tx)])

    wy = np.array([ a*ty*(1-ty)**2, 
                   1 - ty**2*(a + 3 - (a+2)*ty),
                   ty*(-a + (2*a +3)*ty - (a+2)*ty**2),
                   a*ty**2*(1-ty)])

    sx = np.array([ix-1, ix, ix+1, ix+2])
    sy = np.array([iy-1, iy, iy+1, iy+2])
    sx = np.clip(np.clip(sx,a_min=None, a_max=nx-1),a_max=None, a_min=0)
    sy = np.clip(np.clip(sy,a_min=None, a_max=ny-1),a_max=None, a_min=0)
    
    F = f[np.ix_(sx,sy)]

    res = 0
    for ii in range(4):
        for jj in range(4):
            res += wx[ii] * wy[jj] * F[ii,jj]
    
    return res

Nx = 4
Ny = 5
f = np.random.random((Nx, Ny))
x = np.linspace(2,10,Nx)
y = np.linspace(34,37,Ny)
dx = x[1] - x[0]
dy = y[1] - y[0]
X,Y = np.meshgrid(x,y,indexing="ij")




Nx_new= 50
Ny_new = 50
x_new = list(np.linspace(0,20,Nx_new))
y_new = list(np.linspace(31,40,Ny_new))
f_new = np.zeros((Nx_new,Ny_new))
for ii, xi in enumerate(x_new):
    for jj, yj in enumerate(y_new):
        f_new[ii,jj] = interp2(f,2,dx,34,dy,xi,yj, True)


plt.pcolormesh(x_new, y_new, f_new.T)

plt.scatter(X, Y, c=f, cmap='viridis', s=50, alpha=1,edgecolors="white")
plt.colorbar()
plt.xlabel("x")
plt.ylabel("y")
plt.show()


