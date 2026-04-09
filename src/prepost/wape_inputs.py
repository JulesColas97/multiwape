from __future__ import annotations
import os
import re
import shutil
import pickle
import yaml
import numpy as np
from cattrs import structure, unstructure
import cattrs
from attrs import define
from dataclasses import dataclass, field, asdict
from typing import Optional, List, Tuple, Dict, Type, Union, Any

import inspect

# from .source.mesh import Mesh
# from .source.main import Source
# from .source.utils import interp_3D_atmos_data
# from .source.wind_turbine import WindTurbine
from .utils import computeThirdOctaveFrequencies

def structure_ndarray(value, _):
    if value is None:
        return None
    return np.asarray(value, dtype=float)

cattrs.register_structure_hook(np.ndarray, structure_ndarray)

@dataclass
class WapeInputs:
    """Dataclass to store input parameters for WAPE (Wide Angle Parabolic Equation) simulations.

        Attributes:
        case_name: Name of the simulation case.
        c0: Reference speed of sound in the medium.
        rho0: Reference density of the medium.
        gamma0: Reference ratio of specific heats.
        frequencies: List of frequencies for the simulation. Defaults to an empty list.
        tau: List of propagation angles for the simulation. Defaults to an empty list.
        Lx1: Length of the domain in the positive x-direction. Defaults to None.
        Lx2: Length of the domain in the negative x-direction. Defaults to None.
        Ly1: Length of the domain in the positive y-direction. Defaults to None.
        Ly2: Length of the domain in the negative y-direction. Defaults to None.
        Lz: Height of the domain. Defaults to None.
        source_height: Height of the source. Defaults to None.
        pe_model: Parabolic equation model type. Defaults to 0.
        cfl: CFL number for numerical stability. Defaults to 0.1.
        pml_size: Size of the Perfectly Matched Layer (PML) for boundary absorption. Defaults to 30.
        pml_param: PML parameter for absorption strength. Defaults to 5e4.
        pml_n: PML exponent. Defaults to 2.5.
        impedance_sigmae: Impedance parameter for ground effect. Defaults to 50e3.
        impedance_alphae: Impedance parameter for ground effect. Defaults to 100.0.
        impedance_rigid: Boolean to enable rigid ground impedance. Defaults to False.
        external_flow: Boolean to enable external flow input. Defaults to None.
        uniform: Boolean to enable uniform flow. Defaults to None.
        logarithmic: Boolean to enable logarithmic flow profile. Defaults to None.
        u0: Reference wind speed. Defaults to None.
        fname_flow: Filename for external flow data. Defaults to None.
        Xs_flow: X-coordinate shift for flow data. Defaults to None.
        Ys_flow: Y-coordinate shift for flow data. Defaults to None.
        external_terrain: Boolean to enable external terrain input. Defaults to None.
        fname_terrain: Filename for external terrain data. Defaults to None.
        Xs_terrain: X-coordinate shift for terrain data. Defaults to None.
        Ys_terrain: Y-coordinate shift for terrain data. Defaults to None.
        gaussian_hill: Boolean to enable Gaussian hill terrain. Defaults to None.
        hill_length: Length scale for Gaussian hill. Defaults to None.
        hill_pos: Position of the Gaussian hill. Defaults to None.
        hill_height: Height of the Gaussian hill. Defaults to None.
        dout: Output interval for saving results. Defaults to 1.
        receiver_heights: List of receiver heights. Defaults to an empty list.
        side: Boolean to enable side output. Defaults to True.
        continuation: Boolean to enable continuation of a previous simulation. Defaults to None.
        xplane: List of x-coordinates for output planes. Defaults to None.
        yplane: List of y-coordinates for output planes. Defaults to None.
    """
    # General parameters
    case_name: Optional[str]="c0"
    c0: Optional[float]=343
    rho0: Optional[float]=1.2
    gamma0: Optional[float]=1.4
    T0: Optional[float]=276
    P0: Optional[float]=7.6
    # Frequencies
    frequencies: Optional[List[float]] = field(default_factory=list)
    # Angles
    tau: Optional[List[float]] = field(default_factory=list)
    nb_tau: int = 0  
    taumin: float = None
    taumax: float = None
    # Domain definition
    Lx1: Optional[float] = None
    Lx2: Optional[float] = None
    Ly1: Optional[float] = None
    Ly2: Optional[float] = None
    Lz: Optional[float] = None
    source_height: Optional[float] = None
    # PE model
    pe_model: Optional[int] = 0
    multi_domain: Optional[bool] = True
    domain_step: Optional[int] = 5
    # Numerical parameters
    cfl: float = 0.1
    pml_size: int = 30
    pml_param: float = 5e4
    pml_n: float = 2.5
    impedance_mode=2
    impedance_Rs: Optional[float] = 20e3
    impedance_Om: Optional[float] = 0.6
    impedance_q2: Optional[float] = 1.66
    impedance_e: Optional[float] = 0.15
    impedance_sigmae: Optional[float] =50000.0
    impedance_alphae: Optional[float] =100.0
    # External flow
    external_flow: Optional[bool] = None
    uniform: Optional[bool] = None
    logarithmic: Optional[bool] = None
    u0: Optional[float] = None
    fname_flow: Optional[str] = None
    Xs_flow: Optional[float] = None
    Ys_flow: Optional[float] = None
    # External topography
    external_terrain: Optional[bool] = None
    fname_terrain: Optional[str] = None
    Xs_terrain: Optional[float] = None
    Ys_terrain: Optional[float] = None
    gaussian_hill: Optional[bool] = None
    hill_length: Optional[float] = None
    hill_pos: Optional[float] = None
    hill_height: Optional[float] = None
    # Output parameters
    dout: int = 1
    receiver_heights: List[float] = field(default_factory=list)
    side: bool = True
    continuation: Optional[bool] = None
    xplane: Optional[List[float]] = None
    yplane: Optional[List[float]] = None


def parse_nml_value(val: str) -> Any:
    """Helper to convert string namelist values to Python types."""
    val = val.strip().strip("'")
    if val.lower() == '.true.': return True
    if val.lower() == '.false.': return False
    try:
        if '.' in val or 'e' in val.lower():
            return float(val)
        return int(val)
    except ValueError:
        return val


def read_wape_inputs(nml_path: str) -> WapeInputs:
    """Populates a WapeInputs object from a Fortran input.nml file."""
    with open(nml_path, 'r') as f:
        content = f.read()

    # Extract key-value pairs using regex
    # Handles simple keys and array-like keys: frequencies(1)=...
    pattern = re.compile(r'(\w+)(?:\(1\))?\s*=\s*([^!\n$]+)')
    matches = pattern.findall(content)
    
    data = {}
    for key, value in matches:
        # Split by comma for potential arrays
        parts = [parse_nml_value(p) for p in value.split(',') if p.strip()]
        if len(parts) == 1:
            data[key] = parts[0]
        else:
            data[key] = parts

    valid_keys = inspect.signature(WapeInputs).parameters.keys()
    filtered_data = {k: v for k, v in data.items() if k in valid_keys}
    
    inputs = WapeInputs(**filtered_data)

    if inputs.taumin is not None and inputs.taumax is not None and inputs.nb_tau > 0:
        dtau = (inputs.taumax - inputs.taumin)/inputs.nb_tau
        inputs.tau = np.arange(inputs.taumin, inputs.taumax,dtau)
        # inputs.tau = np.linspace(inputs.taumin, inputs.taumax, inputs.nb_tau)
    return inputs 

    
def write_wape_inputs(wape_inputs: WapeInputs, directory: str = './'):
    """Creates an input.nml file for the WAPE simulations from the `self.wape_inputs` dictionary.

    Args:
        directory (str, optional): Directory to save the input file. Defaults to './'.
    """
    wape_inputs = unstructure(wape_inputs)

    f = open(directory + '/input.nml', 'w')
    f.write("$input\n")
    for key, value in wape_inputs.items():
        if value is not None:
            if type(value) == str:
                f.write("%s='%s'\n" % (key, value))
            elif type(value) == bool:
                if value:
                    f.write("%s=%s\n" % (key, '.true.'))
                else:
                    f.write("%s=%s\n" % (key, '.false.'))
            elif isinstance(value, list):
                f.write("%s=%s\n" % ("nb_"+key, str(len(value))))
                f.write("%s=%s\n" % (key+"(1)", str(value)[1:-1]))
            elif isinstance(value, np.ndarray):
                f.write("%s=%s\n" % ("nb_"+key, str(value.size)))
                f.write("%s=%s\n" % (key+"(1)", [str(val) for val in value]))
            else:
                f.write("%s=%s\n" % (key, str(value)))
    f.write("$end input\n")
    f.close()
    return
