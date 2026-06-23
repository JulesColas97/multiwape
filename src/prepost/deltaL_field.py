import numpy as np
import h5py
from scipy.interpolate import (
    bisplrep,
    bisplev,
    RectBivariateSpline,
    RegularGridInterpolator,
    LinearNDInterpolator,
)
import pickle
import os.path
import time 
import logging     
from cattrs import structure, unstructure
import yaml
from dataclasses import dataclass, field

# from .simu import Simu, Config
from .mesh import Mesh
from .wape import PeResults
from .wape_inputs import read_wape_inputs


@dataclass
class DeltaLField:
    """Class for managing and processing delta L fields in polar and cartesian coordinates for acoustic simulations.

    Attributes:
        config (Config): Configuration object for the simulation.
        isource (int): Index of the source/turbine.
        dirname (str): Directory where simulation results are stored.
        Lx1 (float): Distance from the source to the domain's xmax.
        Lx2 (float): Distance from the source to the domain's xmin.
        Ly1 (float): Distance from the source to the domain's ymax.
        Ly2 (float): Distance from the source to the domain's ymin.
        Lz (float): Maximum height of the domain.
        xS (float): X- coordinate of the source position.
        yS (float): Y-coordinate of the source position.
        r_array (np.ndarray): Array of radial distances.
        tau_array (np.ndarray): Array of angles in degrees.
        source_heights (np.ndarray): Array of source heights.
        z_array (np.ndarray): Array of receiver heights.
        frequencies (np.ndarray): Array of frequencies.
        POLAR (bool): Flag indicating if the grid is in polar coordinates.
        deltaL_polar (np.ndarray): 5D array storing delta L values in polar coordinates.
    """
    yaml_fname: str = None
    nml_path: str = None
    config = None
    mesh: Mesh = None
    isource: int = 0
    dirname: str="./"
    out_dir: str = "./"
    case_name: str = "dl"
    side: bool = None

    def __post_init__(self):
        """
        Initializes the delta L field for a given turbine.

        This function sets up the delta L field with the necessary parameters and
        dimensions based on the simulation data `Simu`.
          Args:
            config (Config): Configuration object for the simulation.
            isource (int, optional): Index of the source/turbine. Defaults to 0.
            dirname (str, optional): Directory where simulation results are stored. Defaults to "./".
        """
        if self.yaml_fname:
            self.read_yaml_file(self.yaml_fname)
        
        if self.config is not None:
            logging.info("initializing deltaL from Config class")
            self.initialize_from_config()
        elif  self.nml_path is not None:
            logging.info(f"initializing deltaL from '{self.nml_path}'")
            self.initialize_from_input_nml(self.nml_path) 
        else:
            print("deltaL not initialized")

    def initialize_from_config(self, yaml_fname):
        self.yaml_fname = yaml_fname
        self.read_yaml_fil(self.yaml_fname)
        # define polar geometry to concatenate all wape simu
        Lx1 = self.config.mesh.xmax-self.xS
        Lx2 = self.xS - self.config.mesh.xmin
        Ly1 = self.config.mesh.ymax - self.yS 
        Ly2 = self.yS - self.config.mesh.ymin
        Lz = self.config.mesh.zmax
        
        # define max length for polar concatenation of Delta L
        margin = 50
        rmax = np.sqrt(max(Lx1,Lx2)**2 + max(Ly1,Ly2)**2) + margin
        dr = self.config.wape_inputs.dout

        self.mesh = Mesh()
        self.mesh.r_array = np.arange(0, rmax + dr , dr)
        self.mesh.tau_array = np.array(self.config.tau)
        
        if self.side is None:
            self.side = self.config.side

        if self.side:
            # read ful side plane of the wape simulation
            self.mesh.z_array =  np.arange(0,Lz, dr)
        else:
            # only consider the recorded receiver
            self.mesh.z_array =  np.array(self.config.wape_inputs.receiver_heights)

        self.mesh.xS = self.config.source_position[self.isource][0]
        self.mesh.yS = self.config.source_position[self.isource][1]
        self.mesh.createPolarGrid()
        self.source_heights = np.array(self.config.source_heights)
        self.frequencies = np.array(self.config.wape_inputs.frequencies)
        
        # create matrice for deltaL polar 
        self.deltaL = np.zeros(
            (self.mesh.nr, self.mesh.ntau, self.mesh.nz, self.nfreq, self.nheight)
        )


    def initialize_from_input_nml(self, nml_path):
        self.nml_path = nml_path
        inputs = read_wape_inputs(nml_path) 

        self.dirname, _ = os.path.split(nml_path)
        self.case_name = inputs.case_name.strip('"')
        # define polar geometry to concatenate all wape simu
        
        # define max length for polar concatenation of Delta L
        margin = 50
        rmax = np.sqrt(max(inputs.Lx1,inputs.Lx2)**2 + max(inputs.Ly1,inputs.Ly2)**2) + margin
        dr = inputs.dout

        self.mesh = Mesh()
        self.mesh.r_array = np.arange(0, rmax + dr , dr)
        self.mesh.tau_array = np.array(inputs.tau)
        
        if self.side is None:
            self.side = inputs.side

        if self.side:
            # read ful side plane of the wape simulation
            self.mesh.z_array =  np.arange(0,inputs.Lz, dr)
        else:
            # only consider the recorded receiver
            self.mesh.z_array =  np.array(inputs.receiver_heights)
            

        self.mesh.xS = inputs.Xs_flow 
        self.mesh.yS = inputs.Ys_flow
        self.mesh.createPolarGrid()
        self.source_heights = np.array([inputs.source_height])
        self.frequencies = np.atleast_1d(inputs.frequencies)
        
        # create matrice for deltaL polar 
        self.deltaL = np.zeros(
            (self.mesh.nr, self.mesh.ntau, self.mesh.nz, self.nfreq, self.nheight)
        )
        
        self.terrain = np.zeros((self.mesh.nr, self.mesh.ntau))
        self.terrain[...] = np.nan

    def read_yaml_file(self, fname: str):
        """Read and parse the YAML configuration file.

        Args:
            fname: Path to the YAML configuration file.
        """
        logging.info(f"reading config file :{fname}")
        with open(fname, "r") as file:
            config = yaml.safe_load(file)
        self.config = structure(config, Config)

    
    def verify_simulation_files(self):
        """Checks for the existence of {id}_{angle}.h5 for every expected angle."""
        print(f"--- Verifying {self.case_name} stations with {len(self.mesh.tau_array)} angles each ---")
    
        missing_angles = []
        
        for tau in self.mesh.tau_array:
            if not os.path.exists(self.fname(tau)):
                missing_angles.append(tau)
        
    
        # Final Report
        if not missing_angles:
            print("✅ All .h5 files are present.")
            return True
        else:
            print(f"❌ missing {len(missing_angles)} files.")
            return False

    @property
    def xS(self):
        return self.config.source_position[self.isource][0]
    
    @property
    def yS(self):
        return self.config.source_position[self.isource][1]

    def set_isource(self, value):
        self.isource = value 
        if self.config.source_position is not None:
            self.mesh.xS = self.xS
            self.mesh.yS = self.yS
            if self.mesh.POLAR:
                self.mesh.createPolarGrid()
            if self.mesh.CARTESIAN:
                self.mesh.createCartesianGrid()

    @property
    def savename(self):
        return f"{self.case_name}_{self.isource}.dat"

    @property
    def nfreq(self) -> int:
        """Returns the size of the frequencies array.

        Returns:
            int: Size of the frequencies array.
        """
        return self.frequencies.size

    @property
    def nheight(self) -> int:
        """Returns the size of the source_heights array.

        Returns:
            int: Size of the source_heights array.
        """
        return self.source_heights.size

    def fname(self, tau: float, height: float=None, iTurb: int=None) -> str:
        """construct the name of th h5 file storing the pe results.
            the data stucture is such that if tau is not distibuted:
              <self.dirname>/t<iTurb>/<height>/<self.casename>_<tau>.h5
            if tau is distributed
              <self.dirname>/t<iTurb>/<height>/tau<itau>/<self.casename>_<tau>.h5

        Args:
            iTurb (int): Index of the turbine.
            tau (float): Angle in degrees.
            height (float): Source height.
            distribute_tau (int): Number of distributed tau angles, if any.


        Returns:
            str: return the string for the complete path to the h5 file
        """

        # convert angle to str format
        if int(tau) == tau:
            tau_str = format(int(tau), "04d")
        else:
            tau_str = str(tau)

        path = self.dirname
        if not path.endswith('/'):
            path += '/'

        filename = f"{self.case_name}_{tau_str}.h5"
        candidate_path = os.path.join(path, filename)
        if os.path.isfile(candidate_path):
            return candidate_path

        if height is not None:
            candidate_path = os.path.join(path, f"{int(height)}/", filename)
        if os.path.isfile(candidate_path):
            return candidate_path

        if iTurb is not None:
            candidate_path = os.path.join(path, f"t{iTurb}/{int(height)}/", filename)
        if os.path.isfile(candidate_path):
            return candidate_path
        
        # raise Warning(f"No path found for delta L fields: '{candidate_path}'")
        logging.warning(f"No path found for delta L fields: '{candidate_path}'")
        return candidate_path




    def add_1simu_to_polar_field(self, height: float, tau: float ) -> None:
        """
        Adds Pe results to the delta L field for a given turbine, height, and tau.
    
        This function reads the receiver data from the Pe results and updates the
        `deltaL_polar` field accordingly.
    
        Args:
            height (float): Source height.
            tau (float): Angle in degrees.
        Returns:
            None
        """
        if not self.mesh.POLAR:
            print("mesh must be in polar shape to allow accumulation of wape simulation")
            return -1
        res = PeResults()
    
        fname = self.fname(tau, height, self.isource)
        if self.side:
            res.read_carto(fname)
        else:
            res.read_receiver(fname)
        # find height and tau index of the simulation
        if (res.frequencies!=self.frequencies).any():
            logging.warning("frequencies not the same")
            mask = np.isin(res.frequencies, self.frequencies)
        if (res.z!=self.mesh.z_array).any():
            print(res.z)
            print(self.mesh.z_array)
            logging.warning("heights not the same")
    
        iheight = np.argmin(abs(self.source_heights - height))
        itau = np.argmin(abs(self.mesh.tau_array - tau))
        # find corresponding index
        ixmin = np.argmin(abs(self.mesh.r_array - res.x[0]))
        ixmax = np.argmin(abs(self.mesh.r_array - res.x[-1]))
        # logging.info(f"height = {height}, tau = {tau}")
        self.deltaL[ixmin : ixmax + 1, itau, :, :, iheight] = res.deltaL
        self.terrain[ixmin : ixmax + 1, itau] = res.h
        last_x_index = np.where(res.deltaL > -180)[0][-1]
        # copy last values
        self.deltaL[last_x_index:, itau , :, :, iheight] = self.deltaL[last_x_index-1, itau, :, :, iheight][None,:,:,]
        self.terrain[last_x_index : , itau] = self.terrain[last_x_index-1,itau][None]


    def concatenateAllAngles(self):
        """Concatenates delta L fields for all angles and source_heights specify in Config"""
        if not self.mesh.POLAR:
            print("mesh must be in polar shape to allow accumulation of wape simulation")
            return -1
        for h in self.source_heights:
            for tau in self.mesh.tau_array:
                self.add_1simu_to_polar_field(int(h),tau)


    def loopAngle(self):
        """Loops the angle array to ensure continuity at 360 degrees."""
        if not self.mesh.POLAR:
            logging.error("delta L not in polar coordinate")
            quit()

        # create the new deltaL 
        deltaL = np.zeros((self.mesh.nr, self.mesh.ntau + 1,self.mesh.nz, self.nfreq, self.nheight))
        tau = np.zeros((self.mesh.ntau + 1,))
        deltaL[:, 0:-1, :, :, :] = self.deltaL
        deltaL[:, -1, :, :, :] = self.deltaL[:, 0, :, :, :]
        
        terrain = np.zeros((self.mesh.nr, self.mesh.ntau + 1))
        terrain[:, 0:-1] = self.terrain
        terrain[:, -1] = self.terrain[:, 0]



        tau[0:-1] = self.mesh.tau_array
        tau[-1] = 360
        self.mesh.tau_array = tau
        self.deltaL = deltaL
        self.terrain = terrain
        
        self.mesh.createPolarGrid()


    def refineAngle(self):
        """
        Refines the angle by creating a new deltaL field with twice the number of angles.
        """
        if not self.mesh.POLAR:
            logging.error("delta L not in polar coordinate")
            quit()

        deltaL = np.zeros(
            (self.mesh.nr, 2 * self.mesh.ntau - 1, self.mesh.nz, self.nfreq, self.nheight)
        )
        terrain = np.zeros(
            (self.mesh.nr, 2 * self.mesh.ntau - 1)
        )
        tau = np.zeros((2 * self.mesh.ntau - 1))

        for ii in range(self.mesh.ntau - 1):
            deltaL[:, 2 * ii,:, :] = self.deltaL[:, ii, :, :, :]
            deltaL[:, 2 * ii + 1, :, :] = 0.5 * (
                    self.deltaL[:, ii, :, :, :]
                    + self.deltaL[:, ii + 1, :, :, :]
            )
            
            terrain[:, 2 * ii] = self.terrain[:, ii]
            terrain[:, 2 * ii + 1] = 0.5 * (
                    self.terrain[:, ii]
                    + self.terrain[:, ii + 1]
            )
            
            tau[2 * ii] = self.mesh.tau_array[ii]
            tau[2 * ii + 1] = 0.5 * (self.mesh.tau_array[ii] + self.mesh.tau_array[ii + 1])

        deltaL[:, -1, :, :] = self.deltaL[:, -1, :, :]
        terrain[:, -1] = self.terrain[:, -1]
        tau[-1] = self.mesh.tau_array[-1]

        self.deltaL = deltaL
        self.terrain = terrain
        self.mesh.tau_array = tau

        self.mesh.createPolarGrid()

    def save(self,fname: str=None):
        """
        Saves data in a pickle .dat file. Big matrix are stored in h5 files in order to open only part of the data.

        Args:
            fname (str): File name to save the data.
        """
        if fname is None:
            fname = self.savename
        print('saving Delta L ...')
        with  h5py.File(fname[:-3]+'h5', "w") as f:
            if self.deltaL is not None:
                f.create_dataset('deltaL', data=self.deltaL)
                self.deltaL = None

            if self.mesh.x_grid is not None:
                f.create_dataset('x_grid', data=self.mesh.x_grid)
                self.x_grid = None

            if self.mesh.y_grid is not None:
                f.create_dataset('y_grid', data=self.mesh.y_grid)
                self.mesh.y_grid= None

            if self.mesh.z_grid is not None:
                f.create_dataset('z_grid', data=self.mesh.z_grid)
                self.mesh.z_grid= None

        """save class as self.name.dat"""
        with open(fname,'wb') as file:
            pickle.dump(self.__dict__,file)
        print('done.')

    def load(self, fname: str=None):
        """
        Loads the class from a .dat file using pickle format.

        Args:
            fname (str): File name to load the class.
            polar (bool, optional): Whether to load polar data. Defaults to True.
            cart (bool, optional): Whether to load cartesian data. Defaults to True.
        """

        if fname is None:
            fname = self.savename
        print('loading delta L ...')
        start = time.time()
        with open(fname,'rb') as file:
            self.__dict__ = pickle.load(file)
        print('done loading pickle')
        pickle_time = time.time()

        with h5py.File(fname[:-3]+'h5', "r") as f:
            if ('deltaL' in f):
                self.deltaL = np.array(f['deltaL'])
                # self.mesh = Mesh()
                self.mesh.x_grid = np.array(f['x_grid'])
                self.mesh.y_grid = np.array(f['y_grid'])
                self.mesh.z_grid = np.array(f['z_grid'])
        h5= time.time()
        print("pickle load=", pickle_time - start)
        print("h5 load=", h5 - pickle_time)
        print('done.')

    def interpolate(self, new_mesh: Mesh):
        """
        Interpolates deltaL onto a new mesh, choosing the fastest method
        based on the source and target mesh geometries.

        If the original mesh is in polar coordinates, the new mesh is transformed so a regular grid interpolation can be use. 
        Linear grid interpolator is used only if CARTESIAN and POLAR are false. 
        """

        # define target coordinates 
        xi_target = (new_mesh.x_grid, new_mesh.y_grid, new_mesh.z_grid)
        
        # Determine Interpolation Strategy
        if self.mesh.CARTESIAN:
            logging.info("Interpolating from Cartesian grid using RegularGrid")

            points_3d = (self.mesh.x_array, self.mesh.y_array, self.mesh.z_array)
            interp_3d = RegularGridInterpolator(points_3d, self.deltaL, bounds_error=False, fill_value=-1000.0)
            self.deltaL = interp_3d(xi_target)

            points_2d = (self.mesh.x_array, self.mesh.y_array)
            targets_2d = (new_mesh.x_grid[:,:,0], new_mesh.y_grid[:,:,0])
            interp_2d = RegularGridInterpolator(points_2d, self.terrain, bounds_error=False, fill_value=-1000.0)
            # For Cartesian RegularGrid, we can pass targets as a tuple of arrays or stacked
            self.terrain = interp_2d(np.stack(targets_2d, axis=-1))
    
        elif self.mesh.POLAR:
            # if the orignal mesh is in Polar coordinate 
            logging.info("Interpolating from Polar grid")
            # Transform target Cartesian to source Polar
            dx = new_mesh.x_grid - self.mesh.xS
            dy = new_mesh.y_grid - self.mesh.yS
            
            new_r = np.sqrt(dx**2 + dy**2)
            new_tau = np.degrees(np.arctan2(dy, dx)) % 360

            # --- INTERPOLATE DELTA L (3D) ---
            points_3d = (self.mesh.r_array, self.mesh.tau_array, self.mesh.z_array)
            targets_3d = np.stack([new_r, new_tau, new_mesh.z_grid], axis=-1)
            
            interp_3d = RegularGridInterpolator(points_3d, self.deltaL, bounds_error=False, fill_value=0.0)
            self.deltaL = interp_3d(targets_3d)

            # --- INTERPOLATE TERRAIN (2D) ---
            # only need the surface grid (x, y), so we take the first "slice" of the 3D grid
            points_2d = (self.mesh.r_array, self.mesh.tau_array)
            # targets_2d: we only need (r, tau) for every (x, y) point on the new surface
            targets_2d = np.stack([new_r[:,:,0], new_tau[:,:,0]], axis=-1) 
            
            interp_2d = RegularGridInterpolator(points_2d, self.terrain, bounds_error=False, fill_value=0.0)
            self.terrain = interp_2d(targets_2d)
    
        else:
            logging.warning("Unstructured mesh detected: cant interpolate .")
            # Fallback to Unstructured
            src_coords = (self.mesh.x_grid.ravel(), self.mesh.y_grid.ravel(), self.mesh.z_grid.ravel())
            # Reshape deltaL to (N_points, N_extra_dims)
            flat_shape = (self.mesh.x_grid.size, -1)
            values_src = self.deltaL.reshape(flat_shape)
            interp_points = xi_target
            method = "unstructured"
    
            interp = LinearNDInterpolator(src_coords, values_src)
            raw_interp = interp(interp_points)
            # Reshape back to (nx, ny, nz, nfreq, nheight)
            final_shape = (new_mesh.nx, new_mesh.ny, new_mesh.nz, self.nfreq, self.nheight)
            self.deltaL = raw_interp.reshape(final_shape)
    
        # 4. Finalize Mesh Update (Common to all paths)
        new_mesh.xS, new_mesh.yS = self.mesh.xS, self.mesh.yS
        self.mesh = new_mesh
        logging.info("Interpolation complete.")

