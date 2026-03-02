# Propagation sur un sol impedant avec equation parabolique WAPE avec
# variation de l'indice de refraction
# Starter de Salomons
# 22/01/2024 - ECL
import numpy as np
import matplotlib.pyplot as plt

from utils import mul_trid, res_trid
from vk_turbulence import vk_turbulence

# Global parameters
# -----------------------------------------------------------------------------
pi = np.pi
freq = 100              # frequency
omega = 2*pi*freq       # pulsation
c0 = 340                # sound speed (reference)
rho0 = 1.2              # air density
lambda0 = c0/freq       # wave length
k0 = 2*pi/lambda0       # wave number

zS = 30                 # source height

# Ground impedence model: variable porosity model (peut être modifie)
sigmae = 50e3           # resistivite effective au passage de l'air
alphae = 100            # rate of change of porosity
gamma = 1.4             # constante adiabatique
Zs = np.sqrt(4*sigmae/(-1j*omega*gamma*rho0)) + c0 * \
    alphae/(-1j*omega*4*gamma)  # surface impedance

Beta = 1/Zs             # surface admittance
# Beta = 0.             # for a rigid ground

# To make unbounded simulation set to true
unbounded = False

# Solver parameters
# -----------------------------------------------------------------------------
rlim = 1000             # domain length
zlim = 330              # domain height

dr = lambda0/10         # r step
dz = lambda0/10         # z step

# definition of vector z and r for solving
z = np.arange(0, zlim, dz)
r = np.arange(1, rlim, dr)
nbr = r.size
nbz = z.size

#  definition of rout and zout for interpolation
drout = 2
dzout = 2
zout = np.arange(0, zlim, dzout)
rout = np.arange(0, rlim, drout)
nbrout = rout.size
nbzout = zout.size


# definition of r_c et z_c (pour recording)
nboutr = 4
nboutz = 4
z_c = z[::nboutz]
r_c = r[::nboutr]
nbr_c = r_c.size
nbz_c = z_c.size

# Sound speed profile
# -----------------------------------------------------------------------------

Uref = 50     # wind speed at z_ref
u_rms = 0.5   # to add turbulence (0 for smooth profile)
zref = 90     # reference height
alpha = 0.5   # power profile (set to 0.2 for neutral profile)
K_array = np.logspace(np.log10(0.01), np.log10(1), 200)
[R, Z] = np.meshgrid(r, z, indexing='ij')
u_turb, v_turb = vk_turbulence(L0=5, l0=0.05, u_rms=u_rms, K=K_array, X=R, Y=Z)

U = Uref*(Z/zref)**alpha + u_turb
c_z = c0 + U
n_z = c0/c_z
epsilon = n_z**2-1

plt.plot(c_z[0], z, label='upward refraction')
plt.figure()
plt.pcolormesh(r, z, U.T)

# set up PML (top boundary)
# -----------------------------------------------------------------------------
sigma = np.zeros((nbz))
sigma_de = np.zeros((nbz))

d_PML = 30  # nombre de points dans la PML
z_PML = nbz-d_PML  # hauteur de début de la PML
param = 5e4
n = 2.5

sigma[z_PML:nbz] = param*((z[z_PML:nbz]-z[z_PML])/(d_PML*dz))**n
sigma_de[z_PML:nbz] = param*n*((z[z_PML:nbz]-z[z_PML]))**(n-1)/(d_PML*dz)**n
if unbounded:
    sigma[0:d_PML] = param*((z[d_PML]-z[0:d_PML])/(d_PML*dz))**n
    sigma_de[0:d_PML] = -param*n*((z[d_PML]-z[0:d_PML]))**(n-1)/(d_PML*dz)**n

# definition of vectors for solution
# -----------------------------------------------------------------------------
nu = (1-1j*k0*dr)/4
mu = (1+1j*k0*dr)/4

a_array = 1+nu*epsilon-2*nu/((k0+1j*sigma/c0)**2*dz**2)
d_array = 1+mu*epsilon-2*mu/((k0+1j*sigma/c0)**2*dz**2)

a_vect = a_array[0]
d_vect = d_array[0]

c_vect = nu/((k0+1j*sigma/c0)**2)*(1/dz**2-1j*sigma_de/((omega+1j*sigma)*2*dz))
f_vect = mu/((k0+1j*sigma/c0)**2)*(1/dz**2-1j*sigma_de/((omega+1j*sigma)*2*dz))
b_vect = nu/((k0+1j*sigma/c0)**2)*(1/dz**2+1j*sigma_de/((omega+1j*sigma)*2*dz))
e_vect = mu/((k0+1j*sigma/c0)**2)*(1/dz**2+1j*sigma_de/((omega+1j*sigma)*2*dz))


# bottom condition modification
if not unbounded:
    c_vect[0] = c_vect[0]+b_vect[0]
    a_vect[0] = a_vect[0]+2j*k0*Beta*dz*b_vect[0]

    f_vect[0] = f_vect[0]+e_vect[0]
    d_vect[0] = d_vect[0]+2j*k0*Beta*dz*e_vect[0]


# Propa
# Calcul du starter : starter de Salomons (Eqs. (G75) et (G76))
phi = np.sqrt(1j*k0)*((1.3717-0.3701*(k0*(z-zS))**2)*(np.exp(-1/3*(k0*(z-zS))**2)) +
                      (1-Beta)/(1+Beta)*(1.3717-0.3701*(k0*(z+zS))**2)*(np.exp(-1/3*(k0*(z+zS))**2)))





# Calcul de la pression
phi_vect = np.zeros((nbr_c, nbz_c), dtype=np.cdouble)  # variable de l'EP
phi_vect[0, :] = phi[::nboutz]

# calcul de la pression acoustique
p_vect = np.zeros((nbr_c, nbz_c), dtype=np.cdouble)
p_vect[0, :] = phi[::nboutz]/np.sqrt(r_c[0])*np.exp(11*k0*r_c[0])

deltaL_vect = np.zeros((nbr_c, nbz_c))
deltaL_vect[0, :] = 20 * \
    np.log10(np.abs(p_vect[0, :]) * np.sqrt(r_c[0]**2 + (z_c-zS)**2))


# Marching scheme 
# -----------------------------------------------------------------------------
for kk in range(1, nbr):
    a_vect = a_array[kk]
    d_vect = d_array[kk]

    phi = mul_trid(e_vect[1:nbz], d_vect, f_vect[0:nbz-1],
                   phi, nbz)  # multiplication
    phi = res_trid(b_vect[1:nbz], a_vect,
                   c_vect[0:nbz-1], phi, nbz)  # inversion
    phi[nbz-1] = 0

    if (kk % nboutr == 0):  # on stocke l'info dans phi_vect et p_vect
        index = int(kk/nboutr)
        phi_vect[index, :] = phi[::nboutz]  # calcul de p
        p_vect[index, :] = phi[::nboutz] / \
            np.sqrt(r_c[index])*np.exp(1j*k0*r_c[index])
        deltaL_vect[index, :] = 20*np.log10(np.abs(p_vect[index, :])
                                            * np.sqrt(r_c[index]**2 + (z_c-zS)**2))


# Interpolate
# -----------------------------------------------------------------------------
# [R_grid,Z_grid] = meshgrid(z_c,r_c);
#
# [R_out,Z_out] = meshgrid(zout,rout);
#
# size(p_vect)
# size(R_grid)
# p_interp = interp2(R_grid,Z_grid,abs(p_vect),R_out,Z_out,'linear');
# Lp_interp = 20*log10(abs(p_interp)/2e-5);
# size(Lp_interp)

# Plot
# -----------------------------------------------------------------------------
Lp_vect = 20*np.log10(np.abs(p_vect)/2e-5)  # niveau sonore

plt.figure(5)
plt.pcolormesh(r_c, z_c, Lp_vect.T, cmap='RdYlBu_r', shading="gouraud")
plt.colorbar()
plt.gca().set_aspect('equal', 'box')
plt.clim(30, 80)
plt.ylim(0, 300)
plt.xlabel('$x$ (m)')
plt.ylabel('$z$ (m)')

plt.show()
quit()
