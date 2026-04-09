from __future__ import annotations
import os
import shutil
import pickle
import yaml
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from copy import deepcopy
from .les import Les
from cattrs import structure, unstructure
import cattrs
from attrs import define
from dataclasses import dataclass, field, asdict
from typing import Optional, List, Tuple, Dict, Type, Union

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
    
    return WapeInputs(**filtered_data)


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
    # Frequencies
    frequencies: Optional[List[float]] = field(default_factory=list)
    # Angles
    tau: Optional[List[float]] = field(default_factory=list)
    # Domain definition
    Lx1: Optional[float] = None
    Lx2: Optional[float] = None
    Ly1: Optional[float] = None
    Ly2: Optional[float] = None
    Lz: Optional[float] = None
    source_height: Optional[float] = None
    # PE model
    pe_model: Optional[int] = 0
    # Numerical parameters
    cfl: float = 0.1
    pml_size: int = 30
    pml_param: float = 5e4
    pml_n: float = 2.5
    impedance_sigmae: float = 50e3
    impedance_alphae: float = 100.0
    impedance_rigid: bool = False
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
    
    def writeWapeInputs(self, directory: str = './'):
        """Creates an input.nml file for the WAPE simulations from the `self.wape_inputs` dictionary.

        Args:
            directory (str, optional): Directory to save the input file. Defaults to './'.
        """
        wape_inputs = unstructure(self.config.wape_inputs)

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


def prepare_for_yaml(data):
    """
    Recursively converts NumPy arrays to lists and removes None values.
    """
    if isinstance(data, dict):
        return {
            k: prepare_for_yaml(v) 
            for k, v in data.items() 
            if v is not None  # This discards null values
        }
    elif isinstance(data, list):
        return [prepare_for_yaml(i) for i in data if i is not None]
    elif isinstance(data, np.ndarray):
        return data.tolist()
    elif isinstance(data, (np.float64, np.float32)):
        return float(data)
    elif isinstance(data, (np.int64, np.int32)):
        return int(data)
    return data

@dataclass
class Config:
    """Dataclass to store configuration parameters for Multi source WAPE simulations.

    Attributes:
        wape_inputs: Instance of `WapeInputs` containing simulation parameters.
        mesh: Instance of `Mesh` defining the spatial domain. Defaults to None.
        launcher: Instance of `Launcher` for job submission. Defaults to `LocalLauncher`.
        flow: Instance of `Flow` for flow data. Defaults to None.
        source_heights: List of source heights. Defaults to an empty list.
        nb_source_heights: Number of source heights. Defaults to None.
        source_position: List of source positions as tuples. Defaults to an empty list.
        tau: List of propagation angles. Defaults to an empty list.
        distribute_tau: Flag to distribute propagation angles. Defaults to None.
        frequencies: List of frequencies. Defaults to an empty list.
    """
    wape_inputs: Optional[WapeInputs] = field(default_factory=WapeInputs)
    mesh: Optional[Mesh] = None
    launcher: Optional[Launcher] = field(default_factory=LocalLauncher) 
    flow: Optional[Flow] = None
    source_heights: List[float] = field(default_factory=list)
    nb_source_heights: Optional[int] = None
    source_position: List[Tuple[float,float]] = field(default_factory=list)
    tau: List[float] = field(default_factory=list)
    distribute_tau: int = None
    frequencies: List[float] = field(default_factory=list)
    side: Optional[bool]=False

    def __post_init__(self):
        """Post-initialization method to populate missing fields from `wape_inputs`.
        If a flow is define in the yaml file, the `wape_inputs` is modified accordingly 
        """
        # Populate missing fields from wape_inputs
        if not self.tau:
            self.tau = self.wape_inputs.tau
        if not self.frequencies:
            self.frequencies = self.wape_inputs.frequencies
        if not self.source_heights and self.wape_inputs.source_height is not None:
            self.source_heights = [self.wape_inputs.source_height]
        
        self.wape_inputs.frequencies = self.frequencies
        
        # set the executable file if not defined in the launcher config
        if self.launcher.src_path is None:
            self.launcher.src_path = os.path.join(os.path.dirname(__file__),"../wape/2D_WAPE")
        
        if not os.path.exists(self.launcher.src_path):
            raise FileNotFoundError(f"The WAPE_2D source file does not exist at {self.launcher.src_path}. Maybe you just need to compile it.")

        # add flow configuration from fload files to Config class 
        if self.flow is not None: 
            local_dir = os.getcwd()
            absolute_path = os.path.abspath(os.path.join(local_dir, self.flow.flow_field_path))
            self.wape_inputs.fname_flow = absolute_path
            self.wape_inputs.external_flow = True
            error = self.flow.read_flow_config()
            if error == -1:
                return 

            if not self.source_position:
                # compute source position from flow 
                self.source_position = [[float(x), float(y)] for x, y in zip(self.flow.tx, self.flow.ty)]

            if not self.source_heights and self.flow.rotor_diameter and self.nb_source_heights:
                # discretize a rotor of D with N source height in this case
                self.source_heights = discretize_rotor(self.flow.hub_height, 
                                                              self.flow.rotor_diameter,
                                                              self.nb_source_heights)

    def save_to_yaml(self, yaml_fname:str):
        raw_dict = asdict(self)
        clean_dict = prepare_for_yaml(raw_dict)
        
        # add a check to remove flow fields from flow before saving 
        # rmove flow var from clea
        if "flow" in clean_dict and isinstance(clean_dict["flow"], dict):
            flow_vars = ["u", "v", "w", "x", "y", "z", "c", "rho", "temp"]
            for var in flow_vars:
                # .pop(var, None) removes the key if it exists, safely doing nothing if it doesn't
                clean_dict["flow"].pop(var, None)
        
        try:
            with open(yaml_fname, 'w') as f:
                yaml.dump(clean_dict, f, default_flow_style=False, sort_keys=False)
            logging.info(f"Configuration saved to {yaml_fname}")
        except Exception as e:
            logging.error(f"Failed to save config to {yaml_fname}: {e}")        


@dataclass
class Simu():
    """Create an Instance Simu, with a dictionnary of input for a PE simulation.
    This class is used to define the complete simulation of a wind farm. 
    It allows to set the global input parameters for the PE simulations, to define a LES as input for the simulation. 
    This will set the number of turbine and ther position inside the flow. 
    The acoustic domain for the simulation can also be defines allong with the number of propagation angle and source height for each turbine. 
    
    The global parameter for the PE simulation are saved in a dictionary self.inputs.
    Methods are also define to create the different input file the fortran PE simulation. 
    The source code used for the PE simulation can be found in `src/kernel/New_PE_c/`.

    """
    yaml_fname: str=None
    config: Config = field(default_factory=Config)
    launcher: Launcher = field(default_factory=Launcher)
    flow: Flow = field(default_factory=Flow)
    mesh: Mesh = field(default_factory=Mesh)

    def __post_init__(self):
        """Initialize the `Simu` instance by reading the YAML configuration file."""
        if self.yaml_fname is None: 
            self.yaml_fname = os.path.join(os.path.dirname(__file__), "input_default.yaml")
        self.read_yaml_file(self.yaml_fname)
        # self.wape_inputs = self.config["wape_inputs"]


    def read_yaml_file(self, fname: str):
        """Read and parse the YAML configuration file.

        Args:
            fname: Path to the YAML configuration file.
        """
        if not os.path.exists(fname):
            raise FileNotFoundError(f"The input file {fname} does not exists.")

        logging.info(f"reading config file :{fname}")
        with open(fname, "r") as file:
            config = yaml.safe_load(file)
        self.config = structure(config, Config)
        self.launcher = self.config.launcher
        self.flow = self.config.flow
        self.mesh = self.config.mesh


    def writeWapeInputs(self, directory: str = './'):
        """Creates an input.nml file for the WAPE simulations from the `self.wape_inputs` dictionary.

        Args:
            directory (str, optional): Directory to save the input file. Defaults to './'.
        """
        wape_inputs = unstructure(self.config.wape_inputs)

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


    def setLocalDomain(self, sourceIndex):
        """Set the local domain parameters for a specific source. 
        For each WAPE simulation the source is consider at the center of domain (x,y) = (0,0)

        Args:
            sourceIndex: Index of the source for which to set the domain.
        """
        if self.config.mesh is None:
            logging.warning("no mesh is define mesh is set from the wape_inputs")
            return
        Lx1 = self.config.mesh.xmax-self.config.source_position[sourceIndex][0]
        Lx2 = self.config.source_position[sourceIndex][0] - self.config.mesh.xmin
        Ly1 = self.config.mesh.ymax - self.config.source_position[sourceIndex][1]
        Ly2 = self.config.source_position[sourceIndex][1] - self.config.mesh.ymin
        Lz = self.config.mesh.zmax

        self.config.wape_inputs.Lx1 = Lx1
        self.config.wape_inputs.Lx2 = Lx2
        self.config.wape_inputs.Ly1 = Ly1
        self.config.wape_inputs.Ly2 = Ly2
        self.config.wape_inputs.Lz = Lz

        self.config.wape_inputs.Xs_flow = self.config.source_position[sourceIndex][0]
        self.config.wape_inputs.Ys_flow = self.config.source_position[sourceIndex][1]
        
        self.config.wape_inputs.Xs_terrain = self.config.source_position[sourceIndex][0]
        self.config.wape_inputs.Ys_terrain = self.config.source_position[sourceIndex][1]
 

    def distributeCases(self):
        # convert possible numpy array set by a user to list format 
        if isinstance(self.config.source_heights,np.ndarray):
            self.config.source_heights = self.config.source_heights.tolist()
        if isinstance(self.config.source_position,np.ndarray):
            self.config.source_position = self.config.source_position.tolist()
        if isinstance(self.config.tau,np.ndarray):
            self.config.tau = self.config.tau.tolist()
        """Distribute simulation cases based on source positions, heights, and angles."""
        if not(self.config.source_heights) or not(self.config.source_position):
            loggging.warning("No source heights or position defined, running single WAPE simulation")
            self.writeWapeInputs()
            return

        logging.info("Setting folder and input for  multiple wape simulation")
        for isource in range(len(self.config.source_position)):
            self.setLocalDomain(isource)
            for iheight in range(len(self.config.source_heights)):
                self.config.wape_inputs.source_height = self.config.source_heights[iheight]

                if self.config.distribute_tau is not None:
                    pass
                else: 
                    self.config.wape_inputs.tau = self.config.tau
                    dir = os.getcwd()
                    path = "%s/t%s/%s/"%(dir, isource, int(self.config.source_heights[iheight]))
                    os.makedirs(path, exist_ok=True)
                    self.writeWapeInputs(directory=path)
                    shutil.copy(self.config.launcher.src_path, path+'/2D_WAPE')
        logging.info(f"creating launch files for wape simulation using {self.launcher.type} launcher.") 
        self.launcher.createLaunchFiles(self.config)
        logging.info("done")
