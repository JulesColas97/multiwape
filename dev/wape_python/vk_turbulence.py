import numpy as np


def vonKarmanSpectra(u_rms, K, L0, l0):
    Km = 5.92/l0
    return 8*u_rms**2 * L0**(-2/3) * K**3 * (K**2 + 1/L0**2)**(-14/6) * np.exp(-K**2/Km**2)


def vk_turbulence(L0, l0, u_rms, K, X, Y):
    nx, ny = X.shape
    u = np.zeros((nx, ny))
    v = np.zeros((nx, ny))
    Jmax = K.size
    for ii in range(Jmax):
        theta = np.random.rand(1)*2*np.pi
        phi = np.random.rand(1)*2*np.pi
        Ev = vonKarmanSpectra(u_rms, K[ii], L0, l0)
        u += -np.cos(theta)*Ev * \
            np.cos(K[ii]*(np.cos(theta)*X + np.sin(theta)*Y) + phi)
        v += np.sin(theta)*Ev * \
            np.cos(K[ii]*(np.cos(theta)*X + np.sin(theta)*Y) + phi)

    return u, v
