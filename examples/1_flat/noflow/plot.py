from prepost import PeResults
import numpy as np
import matplotlib.pyplot as plt

import h5py 
# dark_markdown()

import scipy.special as sc

def analytical(xS,zS,x, z, freq, c0=343, rigid=True):
    pi = np.pi
    omega = 2*pi*freq
    rho0 = 1.2 # masse volumique de l'air au sol
    lamb = c0/freq #longueur d'onde
    k0 = 2*pi/lamb #nombre d'onde

    # Sol impedant : porosite variable (peut être modifie)

    sigmae = 50e3 # resistivite effective au passage de l'air
    alphae = 100 # rate of change of porosity
    gamma = 1.4 # constante adiabatique
    Zs = np.sqrt(4*sigmae/(-1j*omega*gamma*rho0)) + c0*alphae/(-1j*omega*4*gamma) # impedance de surface
    Beta = 1/Zs # admittance de surface
    if rigid == True :
        Beta = 0

    R1 = np.sqrt(x**2 + (z-zS)**2);
    R2 = np.sqrt(x**2 + (z+zS)**2);

    costheta = (z+zS)/R2;

    d  = np.sqrt(1j*k0*R2/2)*(Beta + costheta);
    Rp = (costheta - Beta)/(costheta + Beta);
    F = 1 + 1j*d*np.sqrt(pi)*sc.wofz(d)
    Q = Rp + (1-Rp)*F;

    deltaL =20*np.log10(np.abs(1 + Q*np.exp(1j*k0*(R2-R1))*R1/R2))

    # p_ana = np.exp(1j*k0*R1)/R1 + Q*np.exp(1j*k0*R2)/R2
    # p_ana2 = (sc.hankel1(0,k0*R1)/np.sqrt(R1) + sc.hankel1(0,k0*R2)/np.sqrt(R2))
    # #p ana for comsol
    # #p_ana = (np.exp(1j*k0*R1)/np.sqrt(R1) + Q*np.exp(1j*k0*R2)/R2*np.sqrt(R1)) * np.sqrt(1.2*340/np.pi)
    # p_ana[0]=0
    # Lp_ana = 20*np.log10(np.abs(p_ana)/2e-5)
    # Lp_ana2 = 20*np.log10(np.abs(p_ana2)/2e-5);
    return deltaL
# Inputs
# ------------------------------------------------------------------------------
pe = PeResults()

plt.figure()
plt.subplot(411)
pe.read_carto("./wape_0000.h5")
pe.plotSide(freq=100)
plt.xlim(0,500)
plt.ylim(0,100)
plt.clim(-10,10)
plt.ylabel("z (m)")
plt.subplot(412)
pe.read_carto("./pwape_0000.h5")
pe.plotSide(freq=100)
plt.xlim(0,500)
plt.ylim(0,100)
plt.clim(-10,10)
plt.ylabel("z (m)")
plt.subplot(413)
pe.read_carto("./gtpe_0000.h5")
pe.plotSide(freq=100)
plt.xlim(0,500)
plt.ylim(0,100)
plt.clim(-10,10)
plt.ylabel("z (m)")


# dark_markdown_style(plt.gca())

plt.subplot(414)
x = np.linspace(0,500, 1000)
dl = analytical(0, zS=10, x=x, z=10, freq=100)
plt.plot(x, dl,"k-")

pe.read_receiver("./wape_0000.h5")
pe.plotLine(freq=100,z=10,color="b",linestyle="--")

pe.read_receiver("./pwape_0000.h5")
pe.plotLine(freq=100,z=10,color="r",linestyle=":")

pe.read_receiver("./gtpe_0000.h5")
pe.plotLine(freq=100,z=10,color="g",linestyle="-.")

plt.xlim(0,500)
plt.ylim(-30,10)
plt.xlabel("x (m)")
plt.ylabel("$\\Delta L$ (m)")

# dark_markdown_style(plt.gca())

plt.savefig("no_flow_propa.png", transparent=True, bbox_inches="tight", pad_inches=0)
plt.tight_layout()
plt.show()

