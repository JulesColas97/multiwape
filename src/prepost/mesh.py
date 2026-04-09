import numpy as np
import yaml
import attr
import cattrs
from dataclasses import dataclass
from typing import Optional
from typing import Sequence

def structure_ndarray(value, _):
    if value is None:
        return None
    return np.asarray(value, dtype=float)

cattrs.register_structure_hook(np.ndarray, structure_ndarray)

def structure_mesh(data, cls):
    obj = cls()
    for k, v in data.items():
        setattr(obj, k, v)  # <-- triggers property setters
    return obj

@dataclass
class Mesh():
    yaml_fname: str=None 
    # input for the domain 
    rmax: Optional[float]=None
    taumax: Optional[float]=None
    _nr: Optional[int]=None
    _ntau: Optional[int]=None

    xmin: Optional[float]=None
    xmax: Optional[float]=None
    ymin: Optional[float]=None
    ymax: Optional[float]=None
    zmin: Optional[float]=None
    zmax: Optional[float]=None
    _nx: Optional[int]=None
    _ny: Optional[int]=None
    _nz: Optional[int]=None

    # domain
    # polar system
    _r_array: Optional[np.ndarray] = None
    _tau_array: Optional[np.ndarray] = None
    POLAR = False
    CARTESIAN = False

    # caretsian system
    _x_array: Optional[np.ndarray] = None
    _y_array: Optional[np.ndarray] = None
    _z_array: Optional[np.ndarray] = None
    
    x_grid: Optional[np.ndarray] = None
    y_grid: Optional[np.ndarray] = None
    z_grid: Optional[np.ndarray] = None

    xS: Optional[float] = 0.0
    yS: Optional[float] = 0.0
    zS: Optional[float] = 0.0

    def __post_init__(self):
        if self.yaml_fname:
            with open(self.yaml_fname, "r") as f:
                yaml_data = yaml.safe_load(f)
            if "mesh" in yaml_data:
                for key, value in yaml_data["mesh"].items():
                    if hasattr(self, key):
                        setattr(self, key, value)
            if self.CARTESIAN:
                self.createCartesianGrid()
            if self.POLAR:
                self.createPolarGrid()

    # define nr and r_array 
    @property
    def r_array(self) -> Optional[np.ndarray]:
        return self._r_array

    @r_array.setter
    def r_array(self, value):
        arr = np.asarray(value, dtype=float)
        if arr.ndim != 1:
            raise ValueError("r_array must be 1D")
        self._r_array = arr
        self._nr = arr.size
    
    @property
    def nr(self) -> Optional[int]:
        if self._r_array is not None:
            return self._r_array.size
        return self._nr

    @nr.setter
    def nr(self, value: int):
        if value <= 0:
            raise ValueError("nr must be positive")
        self._nr = int(value)
        # build r_array ONLY if it does not exist
        if self._r_array is None:
            self._r_array = np.linspace(0,self.rmax,self._nr, dtype=float)

    # define ntau and tau_array 
    @property
    def tau_array(self) -> Optional[np.ndarray]:
        return self._tau_array

    @tau_array.setter
    def tau_array(self, value):
        arr = np.asarray(value, dtype=float)
        if arr.ndim != 1:
            raise ValueError("tau_array must be 1D")

        self._tau_array = arr
        self._ntau = arr.size
    
    @property
    def ntau(self) -> Optional[int]:
        if self._tau_array is not None:
            return self._tau_array.size
        return self._ntau

    @ntau.setter
    def ntau(self, value: int):
        if value <= 0:
            raise ValueError("nr must be positive")
    
        self._ntau = int(value)
        # build tau_array ONLY if it does not exist
        if self._tau_array is None:
            self._tau_array = np.linspace(0,self.taumax,self._ntau, dtype=float)


    # define nx and x_array 
    @property
    def x_array(self) -> Optional[np.ndarray]:
        return self._x_array

    @x_array.setter
    def x_array(self, value):
        arr = np.asarray(value, dtype=float)
        if arr.ndim != 1:
            raise ValueError("tau_array must be 1D")

        self._x_array = arr
        self._nx = arr.size
        self.xmax = np.max(arr)
        self.xmin = np.min(arr)
    
    @property
    def nx(self) -> Optional[int]:
        if self._x_array is not None:
            return self._x_array.size
        return self._nx

    @nx.setter
    def nx(self, value: int):
        if value <= 0:
            raise ValueError("nr must be positive")
    
        self._nx = int(value)
        # build tau_array ONLY if it does not exist
        if self._x_array is None:
            self._x_array = np.linspace(self.xmin,self.xmax,self._nx, dtype=float)


    # define ny and y_array 
    @property
    def y_array(self) -> Optional[np.ndarray]:
        return self._y_array

    @y_array.setter
    def y_array(self, value):
        arr = np.asarray(value, dtype=float)
        if arr.ndim != 1:
            raise ValueError("tau_array must be 1D")

        self._y_array = arr
        self._ny = arr.size
        self.ymax = np.max(arr)
        self.ymin = np.min(arr)
    
    @property
    def ny(self) -> Optional[int]:
        if self._y_array is not None:
            return self._y_array.size
        return self._ny

    @ny.setter
    def ny(self, value: int):
        if value <= 0:
            raise ValueError("nr must be positive")
    
        self._ny = int(value)
        # build tau_array ONLY if it does not exist
        if self._y_array is None:
            self._y_array = np.linspace(self.ymin,self.ymax,self._ny, dtype=float)


    # define ny and y_array 
    @property
    def z_array(self) -> Optional[np.ndarray]:
        return self._z_array

    @z_array.setter
    def z_array(self, value):
        arr = np.asarray(value, dtype=float)
        if arr.ndim != 1:
            raise ValueError("tau_array must be 1D")

        self._z_array = arr
        self._nz = arr.size
        self.zmax = np.max(arr)
        self.zmin = np.min(arr)
    
    @property
    def nz(self) -> Optional[int]:
        if self._z_array is not None:
            return self._z_array.size
        return self._nz

    @nz.setter
    def nz(self, value: int):
        if value <= 0:
            raise ValueError("nr must be positive")
    
        self._nz = int(value)
        # build tau_array ONLY if it does not exist
        if self._z_array is None:
            self._z_array = np.linspace(self.zmin,self.zmax,self._nz, dtype=float)



    @property
    def nheight(self) -> int:
        """Returns the size of the source_heights array.

        Returns:
            int: Size of the source_heights array.
        """
        return self.source_heights.size

    def createPolarGrid(self) -> None:
        """Creates a polar grid for the delta L field.
            Note that the grid is shifted by xS and yS so that the source is at the center.
        """
        # building the grid coordinates 
        self.tau_rad = self.tau_array * np.pi /180
        self.x_2D_grid = self.r_array.reshape(-1,1) * np.cos(self.tau_rad).reshape(1,-1) + self.xS
        self.y_2D_grid = self.r_array.reshape(-1,1) * np.sin(self.tau_rad).reshape(1,-1) + self.yS

        self.x_grid = np.broadcast_to(self.x_2D_grid.reshape(self.nr,self.ntau,1),
                                      (self.nr, self.ntau, self.nz))
        self.y_grid = np.broadcast_to(self.y_2D_grid.reshape(self.nr,self.ntau,1),
                                      (self.nr, self.ntau, self.nz))
        self.z_grid = np.broadcast_to(self.z_array.reshape(1,1,-1),
                                      (self.nr, self.ntau, self.nz))
        self.POLAR = True
        self.CARTESIAN = False

    def createCartesianGrid(self):
        self.x_grid, self.y_grid, self.z_grid = np.meshgrid(self.x_array, 
                                                            self.y_array,
                                                            self.z_array,
                                                            indexing='ij')
        self.POLAR = False
        self.CARTESIAN = True


    def shiftDomain(self, xshift: float, yshift:float):
        """Shifts the domain by the specified x and y shifts.

        Args:
            xshift (float): Shift in the x-direction.
            yshift (float): Shift in the y-direction.
        """

        self.xS += xshift
        self.yS += yshift 

        if self.POLAR:
            self.createPolarGrid()
        else :
            self.x_array += self.xS
            self.y_array += self.yS
            self.createCartesianGrid()

cattrs.register_structure_hook(Mesh, structure_mesh)
