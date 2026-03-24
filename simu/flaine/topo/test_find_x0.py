import h5py
import matplotlib.pyplot as plt
import numpy as np 
from scipy.interpolate import interp1d


with h5py.File(f"./flaine_P1.h5", "r") as f:
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))
    h = np.array(f.get("h"))

plt.figure()
plt.plot(x, h[:,24])

z0 = 20
x0 = 0
iy = 25
print(y[iy])

H = interp1d(x,h[:,iy])
z_target = z0 + H(x0)
i0c = 0
x0c = 0

dx=1
found = False
x_min = x[0]
x_max = x[-1]

steps = 100
x_step = (x[-1] - x[0])/steps
found_bracket = False

WINDOW = 5
def get_slope(x_val):
    return (H(x_val+WINDOW) - H(x_val))/WINDOW

def g_func(x_val, z_target):
    val = (z_target - H(x_val))*get_slope(x_val) - x_val
    return val

plt.figure()
# Global scan : look for a sign change in gfunc 
for ii in range(steps):
    x_left = x_min + ii * x_step
    x_right = x_left + x_step
            
    g_left = g_func(x_left, z_target)
    g_right = g_func(x_right, z_target)

    if (g_left * g_right <=0) :
        found_bracket = True
        break 
plt.plot([x_left],[H(x_left)], '+r')
plt.plot([x_right],[H(x_right)], '+r')

# Bisection method 
iter_max = 20
epsilon = 1e-4
if found_bracket:
    for i in range(iter_max):
        mid = 0.5 * (x_left + x_right)
        g_mid = g_func(mid, z_target)
        if (abs(x_right - x_left)<epsilon):
            break
        if (g_left * g_mid <= 0.0):
            x_right = mid
        else:
            x_left = mid
            g_left = g_mid
    x0_out = mid


x_ii = x_min
while found==False and x_ii<x_max-5:
    slope = (H(x_ii+5) - H(x_ii))/(5)

    x_candidate = slope * (z_target - H(x_ii)) 
    # x_candidate = (slope * (z0 - h[ii,iy] + slope * x[ii])) / (1.0 + slope**2)

    if (x_candidate >= x_ii) and (x_candidate <= (x_ii +dx)):
        x0c = x_candidate
        break 
    x_ii += dx 


plt.plot([x0],[z_target], '+k')
plt.plot([x0c],[H(x0c)], '+b')

plt.plot([x0_out],[H(x0_out)], '+r')
plt.plot(x, h[:,iy])

plt.plot([x0c, x0c+5], [H(x0c), H(x0c+5)], 'b--')
plt.plot([x0c, x0], [H(x0c), z_target], 'b--')
plt.gca().set_aspect("equal")

plt.show()
