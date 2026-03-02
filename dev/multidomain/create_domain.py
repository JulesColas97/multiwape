import numpy as np 
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

def terrain(x, hh, hl, hpos):
    X = np.array(x)
    mask = ((X>=(hpos-hl)) & (X<(hpos+hl)))
    elevation = np.zeros_like(X)
    elevation[mask] = hh * np.cos(np.pi * (X[mask]-hpos)/(2*hl))**2
    return elevation 

def find_height(xc, zc, ac, ax, az, bx, bz):
    # direction vecxtor for the previous to domain boundary 
    vx = bx - ax
    vz = bz - az 

    # angle between new starter and to boundary
    ac = ac + 0.5 * np.pi
    
    # direction vector for the starter
    ux = np.cos(ac)
    uz = np.sin(ac)
    denom = ux * vz - uz * vx

    if (abs(denom) < 1e-12):
        print("lines are parallel")
        # Lines are parallel
        possible = False
        length = 0.0
    else:
        # Length L = det([Cx-Ax, -vx], [Cy-Ay, -vy]) / denom
        length = ((ax - xc) * vz - (az - zc) * vx) / denom
        T = ((ax - xc) * uz - (az - zc) * ux) / denom
        if 0<T<1:
            possible = True
        else:
            possible = False

    return length, possible


# input parameters 
Lz = 100
domain_step = 10.0
Lx = 500
pml_size = 30
dx = 0.5
dz = dx

hpos = 150
hl = 100
hh = 40


# --- 3. Domain Height (with PML) ---
Lz_total = Lz + pml_size * dz

print("Initializing with multi-domain...")

# 4. Compute number of domains
ndomain = int(np.floor(Lx / domain_step)) + 1

# 5. Set X-coordinates for sub-domain starts
xc = np.arange(ndomain + 1) * domain_step

# 6. Terrain Elevation (zc)
zc = terrain(xc, hh, hl, hpos)


plt.plot(xc,zc)


# 7. Compute Angles (ac) and Lengths (Lxc)
ac = np.arctan(np.diff(zc) / domain_step)
Lxc = (domain_step / np.cos(ac))


# 8. Height and Overlap Correction Logic
Lzc = np.zeros(ndomain)
nxc = np.zeros(ndomain, dtype=int)
nzc = np.zeros(ndomain, dtype=int)

# First Domain
i = 0
Lzc[i] = Lz_total - zc[i]

# if ac[i+1] <= ac[i] :
#     Lxc[i] += np.tan(ac[i] - ac[i+1]) * Lzc[i]
#     Lzc[i+1] = Lzc[i] / np.cos(ac[i] - ac[i+1])
# else: 
#     if np.tan(ac[i+1] - ac[i]) < (Lxc[i] / Lzc[i]) :
#         Lzc[i+1] = Lzc[i] / np.cos(ac[i] - ac[i+1])
#     else:
#


nxc[0] = int(np.floor(Lxc[0] / dx)) + 1
nzc[0] = int(np.floor(Lzc[0] / dz)) + 1

# Intermediate Domains
for i in range(1, ndomain - 1):
    print("domain", i)
    print(ac[i]*180/np.pi)
    diff_prev = ac[i-1] - ac[i]
    diff_next = ac[i] - ac[i+1]

    if ac[i+1] <= ac[i] :
        Lzc[i] = Lzc[i-1] / np.cos(ac[i-1] - ac[i])
        Lxc[i] += np.tan(diff_next) * Lzc[i]
    else: 
        if np.tan(ac[i] - ac[i-1]) < (Lxc[i-1] / Lzc[i-1]) : 
            
            Lzc[i] = Lzc[i-1] / np.cos(ac[i-1] - ac[i])
        else:
            possible = False
            jj= i-1
            while not possible and jj>0:
                print("top domain intesecting... - ",jj)
                # set point of the top of doman jj 
                l_pml = pml_size*dz
                ax = xc[jj] - (Lzc[jj]-l_pml) * np.sin(ac[jj])
                az = zc[jj] + (Lzc[jj]-l_pml) * np.cos(ac[jj])
                bx = xc[jj] + Lxc[jj] * np.cos(ac[jj]) - (Lzc[jj]-l_pml) * np.sin(ac[jj])
                bz = zc[jj]+ Lxc[jj] * np.sin(ac[jj]) + (Lzc[jj]-l_pml) * np.cos(ac[jj])
                
                Lzc[i], possible = find_height(xc[i], zc[i], ac[i],
                                               ax, az, bx, bz)
                Lzc[i] += l_pml
                jj -= 1
                print(Lzc[i])



    nxc[i] = int(np.floor(Lxc[i] / dx)) + 1
    nzc[i] = int(np.floor(Lzc[i] / dz)) + 1

# Last Domain
if ndomain > 1:
    i = ndomain - 1
    Lzc[i] = Lzc[i-1] / np.cos(ac[i-1] - ac[i])
    nxc[i] = int(np.floor(Lxc[i] / dx)) + 1
    nzc[i] = int(np.floor(Lzc[i] / dz)) + 1



# 9. Max Grid Sizes
nxmax = np.max(nxc)
nzmax = np.max(nzc)

# 10. Generate Coordinate Grids (Vectorized)
jj = np.arange(nxmax)
kk = np.arange(nzmax)

# Create 3D arrays [domain_index, x_index, z_index]
JJ = jj[np.newaxis, :, np.newaxis]
KK = kk[np.newaxis, np.newaxis, :]
XC_base = xc[:-1, np.newaxis, np.newaxis]
ZC_base = zc[:-1, np.newaxis, np.newaxis]
AC_base = ac[:, np.newaxis, np.newaxis]

print(ac)


# x_grid = np.zeros(ndomain, nxmax, nzmax)
# z_grid = np.zeros(ndomain, nxmax, nzmax)


# for ii in range(ndomain):
#     for jj in range(nxmax):
#         for k in range(nzmax):
#             x_grid[ii,jj,kk] = xc + jj*dx

x_grid = XC_base + JJ * dx * np.cos(AC_base) - KK * dz * np.sin(AC_base)
z_grid = ZC_base + JJ * dx * np.sin(AC_base) + KK * dz * np.cos(AC_base)

for ii in range(0,ndomain):
    if ii%2 == 0:
        color = "b"
    else:
        color = "r"
    plt.plot([x_grid[ii,0,0], x_grid[ii,nxc[ii]-1,0],x_grid[ii,nxc[ii]-1,nzc[ii]-1],x_grid[ii,0,nzc[ii]-1],x_grid[ii,0,0]],
             [z_grid[ii,0,0], z_grid[ii,nxc[ii]-1,0],z_grid[ii,nxc[ii]-1,nzc[ii]-1],z_grid[ii,0,nzc[ii]-1],z_grid[ii,0,0]],
             color)


    pts_pml = [(x_grid[ii,0,nzc[ii]-1], z_grid[ii,0,nzc[ii]-1]),
                (x_grid[ii,nxc[ii]-1,nzc[ii]-1], z_grid[ii,nxc[ii]-1,nzc[ii]-1]),
                (x_grid[ii,nxc[ii]-1,nzc[ii]-30], z_grid[ii,nxc[ii]-1,nzc[ii]-30]),
                (x_grid[ii,0,nzc[ii]-30], z_grid[ii,0,nzc[ii]-30])
               ]
    poly = Polygon(pts_pml, 
               closed=True, 
               facecolor=color, 
               alpha=0.3)
    plt.gca().add_patch(poly)
    # plt.plot([x_grid[ii,0,0], x_grid[ii,-1,0],x_grid[ii,-1,-1],x_grid[ii,0,-1],x_grid[ii,0,0]],
    #          [z_grid[ii,0,0], z_grid[ii,-1,0],z_grid[ii,-1,-1],z_grid[ii,0,-1],z_grid[ii,0,0]]
    #          )


plt.axis("equal")
plt.show()
