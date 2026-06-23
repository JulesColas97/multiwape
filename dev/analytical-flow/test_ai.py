import numpy as np
from scipy.special import jv, jn_zeros  # Bessel functions and zeros
from scipy.interpolate import interp1d, RegularGridInterpolator
from scipy.integrate import simpson
import matplotlib.pyplot as plt
from dataclasses import dataclass
from typing import Tuple, Optional


@dataclass
class ModelConfig:
    """Configuration for the spectral flow model"""
    kappa: float = 0.4          # von Kármán constant
    z0: float = 0.03            # roughness length [m]
    u_star: float = 0.5         # friction velocity [m/s]
    num_azimuth: int = 72       # 5° resolution as in paper
    num_radial: int = 100       # radial stations
    expansion_coeff: float = 1.06  # 6% radial growth factor
    max_radius: float = 20000   # R [m] - domain size
    a1: float = 1.0             # inner layer constant (Eq. 9)
    a4: float = 0.3             # power law exponent (Eq. 12)


def compute_inner_layer_thickness(L: np.ndarray, z0: float, 
                                   method: str = 'power_law',
                                   a1: float = 1.0, 
                                   a4: float = 0.3) -> np.ndarray:
    """
    Compute inner layer thickness l for given length scales L.
    
    Two methods available:
    - 'implicit': Solve l * ln(l/z0) = a1 * L  (Jackson-Hunt)
    - 'power_law': l/z0 = a4 * (L/z0)^0.8  (Troen Eq. 12)
    """
    if method == 'power_law':
        # Troen Eq. 12: l/z0 = a4 * (L/z0)^0.8
        return z0 * a4 * (L / z0) ** 0.8
    
    elif method == 'implicit':
        # Solve l * ln(l/z0) = a1 * L iteratively
        l = np.sqrt(2 * 0.4**2 * L * z0)  # initial guess from JH theory
        
        for _ in range(20):  # Newton-Raphson iteration
            f = l * np.log(l / z0) - a1 * L
            df = np.log(l / z0) + 1
            l_new = l - f / df
            l = np.where(l_new > z0, l_new, l)
        
        return l
    
    else:
        raise ValueError(f"Unknown method: {method}")

def create_zooming_grid(config: ModelConfig) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Create polar zooming grid: 72 azimuthal rays, 100 radial stations
    with 6% growth factor between intervals.
    """
    # Azimuthal angles (72 rays, 5° apart)
    phi = np.linspace(0, 2*np.pi, config.num_azimuth, endpoint=False)
    
    # Radial stations with exponential growth (6% larger each interval)
    dr = np.ones(config.num_radial)
    for i in range(1, config.num_radial):
        dr[i] = dr[i-1] * config.expansion_coeff
    
    # Normalize so outermost radius = R
    r = np.cumsum(dr)
    r = r / r[-1] * config.max_radius
    
    return phi, r, dr


class BesselExpansion:
    def __init__(self, max_radius: float, num_terms: int = 2500, 
                 contracted_terms: int = 6200):
        """
        Precompute Bessel function matrix for spectral expansion.
        
        The model uses Fourier-Bessel series with contraction from
        ~250,000 to ~6,200 terms by grouping similar length scales.
        """
        self.R = max_radius
        self.num_terms = num_terms
        
        # Zeros of J1 Bessel function: J1(cj) = 0
        self.cj = jn_zeros(1, num_terms)
        
        # Length scales: Lj = R / cj
        self.Lj = self.R / self.cj
        
        # Inner layer thickness for each mode
        self.lj = self._compute_lj()
        
    def _compute_lj(self, z0: float = 0.03, a4: float = 0.3) -> np.ndarray:
        """Compute inner layer thickness for each spectral mode."""
        return compute_inner_layer_thickness(self.Lj, z0, method='power_law', a4=a4)
    
    def precompute_matrix(self, r_grid: np.ndarray, 
                          contraction_tol: float = 0.05) -> np.ndarray:
        """
        Precompute matrix M_jk for coefficient calculation (Eq. 16).
        
        M_jk = integral of Bessel functions over radial intervals.
        With contraction: group modes with length scales within 5%.
        """
        num_radial = len(r_grid)
        
        # Full matrix (before contraction)
        M_full = np.zeros((self.num_terms, num_radial))
        
        for j, cj in enumerate(self.cj):
            for k, r in enumerate(r_grid):
                # Simplified: evaluate Bessel function at grid points
                # Full implementation would integrate over finite elements
                M_full[j, k] = jv(1, cj * r / self.R)
        
        # Contraction: group similar length scales (within 5%)
        contracted_indices = self._contract_modes(contraction_tol)
        
        # Return contracted matrix
        M_contracted = np.zeros((len(contracted_indices), num_radial))
        for i, idx_group in enumerate(contracted_indices):
            M_contracted[i, :] = np.sum(M_full[idx_group, :], axis=0)
        
        return M_contracted
    
    def _contract_modes(self, tol: float) -> list:
        """Group mode indices with similar length scales."""
        groups = []
        current_group = [0]
        
        for j in range(1, self.num_terms):
            if abs(self.Lj[j] - self.Lj[current_group[0]]) / self.Lj[current_group[0]] < tol:
                current_group.append(j)
            else:
                groups.append(current_group)
                current_group = [j]
        
        if current_group:
            groups.append(current_group)
        
        return groups



def integrate_terrain(terrain_func, phi: np.ndarray, r: np.ndarray,
                     num_azimuth: int = 72) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute terrain integrals Ice, Ics, Iss (Eq. 13-14).
    
    These are integrals of terrain height multiplied by:
    - Ice: cos2(ψ)
    - Ics: cos(ψ)sin(ψ)  
    - Iss: sin2(ψ)
    """
    num_radial = len(r)
    Ice = np.zeros(num_radial)
    Ics = np.zeros(num_radial)
    Iss = np.zeros(num_radial)
    
    # Azimuthal integration by summation (5° steps)
    dphi = 2 * np.pi / num_azimuth
    
    for i_r, ri in enumerate(r):
        integral_ee = 0.0
        integral_es = 0.0
        integral_ss = 0.0
        
        for phi_k in phi:
            h_val = terrain_func(ri * np.cos(phi_k), ri * np.sin(phi_k))
            
            c = np.cos(phi_k)
            s = np.sin(phi_k)
            
            integral_ee += h_val * c * c
            integral_es += h_val * c * s
            integral_ss += h_val * s * s
        
        Ice[i_r] = integral_ee * dphi
        Ics[i_r] = integral_es * dphi
        Iss[i_r] = integral_ss * dphi
    
    return Ice, Ics, Iss


class SpectralFlowModel:
    def __init__(self, config: ModelConfig):
        self.config = config
        self.phi, self.r, self.dr = create_zooming_grid(config)
        self.bessel = BesselExpansion(config.max_radius)
        self.M_matrix = self.bessel.precompute_matrix(self.r)
        
    def compute_reference_velocity(self, z: np.ndarray, 
                                    L_scale: float) -> np.ndarray:
        """
        Compute reference velocity u0(L) for each height level.
        Uses logarithmic profile: u0(z) = (u*/κ) * ln(z/z0)
        """
        z_safe = np.maximum(z, self.config.z0 * 1.001)
        u0 = (self.config.u_star / self.config.kappa) * np.log(z_safe / self.config.z0)
        return u0
    
    def solve_inviscid_perturbation(self, terrain_func, 
                                    u0_ref: float) -> Tuple[np.ndarray, np.ndarray]:
        """
        Solve for inviscid flow perturbation using Fourier-Bessel expansion.
        
        Returns horizontal velocity perturbation components (u, v).
        """
        # Integrate terrain
        Ice, Ics, Iss = integrate_terrain(terrain_func, self.phi, self.r)
        
        # Compute Hx, Hy (Eq. 14)
        dIce_dr = np.gradient(Ice, self.r)
        dIcs_dr = np.gradient(Ics, self.r)
        dIss_dr = np.gradient(Iss, self.r)
        
        # Simplified - full implementation needs proper radial derivatives
        Hx = (1/(2*np.pi)) * (dIce_dr/self.r - dIss_dr/self.r + 
                              (1/self.r) * (Ice - Iss))
        Hy = (1/(2*np.pi)) * (2 * dIcs_dr/self.r + (2/self.r) * Ics)
        
        # Compute expansion coefficients via matrix multiplication (Eq. 17)
        aj = self.M_matrix @ Hx / self.config.max_radius
        a_j_cross = self.M_matrix @ Hy / self.config.max_radius
        
        return aj, a_j_cross
    
    def compute_velocity_profile(self, x: float, y: float, z_levels: np.ndarray,
                                  u0_direction: Tuple[float, float] = (1.0, 0.0)):
        """
        Compute velocity profile at point (x, y) for given height levels.
        
        Three-layer approach (p. 3):
        1. z >> l: Inviscid solution with scale velocity |u0(L)|
        2. z ~ l: Inviscid but with velocity scale |u0(z)| (shear correction)
        3. z < l: Inner layer - perturbation constant with height
        """
        # Distance from center
        r_point = np.sqrt(x**2 + y**2)
        phi_point = np.arctan2(y, x)
        
        # Get relevant length scales at this point
        # This would use the precomputed Bessel expansion
        
        u0_z = self.compute_reference_velocity(z_levels, 
                                               self.config.max_radius)
        
        # Initialize perturbation array
        n_z = len(z_levels)
        delta_u = np.zeros(n_z)
        delta_v = np.zeros(n_z)
        
        # Three-layer treatment
        for i_z, z in enumerate(z_levels):
            # Find relevant length scale and inner layer thickness
            # Simplified: use characteristic length at this location
            
            lj = compute_inner_layer_thickness(
                self.config.max_radius, 
                self.config.z0,
                a4=self.config.a4
            )
            
            if z > 3 * lj:  # Outer layer - inviscid
                scale = np.interp(self.config.max_radius, 
                                 self.r, 
                                 self.compute_reference_velocity(self.r, self.config.max_radius))
                
            elif z > lj:  # Middle layer - shear-corrected inviscid
                scale = u0_z[i_z]
                
            else:  # Inner layer - constant perturbation
                scale = np.interp(lj, self.r, 
                                self.compute_reference_velocity(self.r, self.config.max_radius))
            
            # Apply velocity perturbation (would come from full spectral solution)
            # This is simplified - full implementation needs all Bessel modes
            delta_u[i_z] = 0.1 * scale  # Placeholder
            
        # Total velocity
        u_total = u0_z * u0_direction[0] + delta_u
        v_total = u0_z * u0_direction[1] + delta_v
        
        return u_total, v_total, u0_z


def example_gaussian_hill():
    """Example: Flow over a Gaussian hill (common test case)"""
    
    config = ModelConfig(
        z0=0.03,
        u_star=0.5,
        max_radius=1000,  # 1 km domain
        num_radial=100
    )
    
    # Gaussian hill: h(x,y) = H * exp(-(x2+y2)/(2L2))
    H = 50    # Hill height [m]
    L = 200   # Hill half-length [m]
    
    def terrain_func(x, y):
        return H * np.exp(-(x**2 + y**2) / (2 * L**2))
    
    # Initialize model
    model = SpectralFlowModel(config)
    
    # Compute velocity profile at hilltop
    x_point, y_point = 0, 0  # Hilltop
    z_levels = np.logspace(np.log10(0.1), np.log10(200), 50)
    
    x_points = np.linspace(-100,100,100)
    y_point = 0
    for ii, x_point in enumerate(x_points):
        u, v, u0 = model.compute_velocity_profile(x_point, y_point, z_levels)
    
    # Speed-up ratio
    speedup = np.sqrt(u**2 + v**2) / u0
    
    # Plot
    plt.figure(figsize=(10, 6))
    plt.semilogx(z_levels, speedup, 'b-', label='Speed-up ratio')
    plt.axvline(x=compute_inner_layer_thickness(L, config.z0, a4=0.3), 
                color='r', linestyle='--', label='Inner layer thickness')
    plt.xlabel('Height z [m]')
    plt.ylabel('Speed-up ratio Δu/u0')
    plt.title('Velocity Speed-up Over Gaussian Hill')
    plt.legend()
    plt.grid(True)
    plt.show()
    
    return speedup

# Run example
if __name__ == "__main__":
    speedup = example_gaussian_hill()
