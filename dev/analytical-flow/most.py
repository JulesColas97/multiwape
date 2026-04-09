"""
Implement Monin obhukov log profile for ATmospheric boundary layer 
and power profile 

Jules Colas 06/03/2026
"""
import numpy as np
import matplotlib.pyplot as plt

# MOST 
#------------------------------------------------------------------------------
def psi_m(z, L):
    """Stability correction for momentum (Psi_m)."""
    zeta =z / L
    if 500 > L > 0:  # Stable
        return -5 * zeta
    elif -500< L < 0:      # Unstable
        x = (1 - 16 * zeta)**0.25
        return 2 * np.log((1 + x) / 2) + np.log((1 + x**2) / 2) - 2 * np.arctan(x) + np.pi / 2
    else: # neutral 
        return 0

def psi_h(z, L):
    """Stability correction for heat (Psi_h)."""
    zeta = z / L
    if 500 > L > 0:  # Stable
        return -5 * zeta
    elif -500< L < 0:      # Unstable
        x = (1 - 16 * zeta)**0.25
        return 2 * np.log((1 + x**2) / 2)
    else: # neutral 
        return 0 

def calculate_most_profiles(z_array, u_star, z0=0.01, L=1000, theta_star=0.0, theta_ref=293):
    kappa = 0.41
    if L is not None:
        psi_m_z = psi_m(z_array, L)
        psi_h_z = psi_h(z_array, L)
    else :
        psi_m_z = 0
        psi_h_z = 0

    u = (u_star / kappa) * (np.log((z_array+z0) / z0)- psi_m_z)
    theta = theta_ref + (theta_star / kappa) * (np.log((z_array+z0) / z0) - psi_h_z)
    return u, theta


# power profile 
#------------------------------------------------------------------------------
def calculate_power_profile(z_array, u_ref, zref, alpha):
    return u_ref * (z_array/z_ref)**alpha


# plot
#------------------------------------------------------------------------------
if __name__ == "__main__":
    z = np.linspace(0,200,1000)
    z[0] += 0.001
    # Parameters
    kappa = 0.41      # von Karman constant
    z0 = 0.05          # Roughness length (m)
    theta_star = 0.1  # Scaling temperature (K)
    theta_ref = 290   # Surface potential temperature (K)
    u_target = 12
    
    # unstable 
    L = -50           # Obukhov Length (m) -> Negative implies Unstable
    u_100, _ = calculate_most_profiles(100, 1,  z0, L, theta_star, theta_ref)
    u_star = u_target/u_100
    u_unstable, theta_unstable = calculate_most_profiles(z, u_star,  z0, L, theta_star, theta_ref)
    
    # stable 
    L = 50           # Obukhov Length (m) -> Negative implies Unstable
    u_100, _ = calculate_most_profiles(100, 1,  z0, L, theta_star, theta_ref)
    u_star = u_target/u_100
    u_stable, theta_stable = calculate_most_profiles(z, u_star,  z0, L, theta_star, theta_ref)
    
    # neutral
    L = 1000           # Obukhov Length (m) -> Negative implies Unstable
    u_100, _ = calculate_most_profiles(100, 1, z0, L, theta_star, theta_ref)
    u_star = u_target/u_100
    u_neutral, theta_neutral = calculate_most_profiles(z, u_star, z0, L, theta_star, theta_ref)
    
    
    
    plt.figure(1)
    plt.subplot(121)
    plt.plot(u_unstable, z,'r')
    plt.plot(u_stable, z,'b')
    plt.plot(u_neutral, z,'k')
    plt.xlabel('u (m/s)')
    plt.ylabel('z (m)')
    plt.subplot(122)
    plt.plot(theta_unstable,z,'r')
    plt.plot(theta_stable,z,'b')
    plt.plot(theta_neutral, z,'k')
    plt.xlabel("theta (K)")
    plt.ylabel('z (m)')
    plt.tight_layout()
    
    
    
    u_ref = 12
    z_ref = 100
    
    alpha = 0.08
    u_unstable = calculate_power_profile(z, u_ref, z_ref, alpha)
    
    alpha = 0.5
    u_stable = calculate_power_profile(z, u_ref, z_ref, alpha)
    
    alpha = 0.14
    u_neutral = calculate_power_profile(z, u_ref, z_ref, alpha)
    
    
    plt.figure(1)
    plt.subplot(121)
    plt.plot(u_unstable, z,'r:')
    plt.plot(u_stable, z,'b:')
    plt.plot(u_neutral, z,'k:')
    plt.legend(["unstable","stable","neutral", "$\\alpha=0.08$", "$\\alpha=0.5$", "$\\alpha=0.14$"])
    
    plt.show()
