import h5py 
import numpy as np
from prepost import read_topography
import matplotlib.pyplot as plt 
import matplotlib.patches as patches

points =  {
        "P1" : (2510, 3370),
    "P2" : (1360, 1780),
    "P3" : (3840, 3340),
    "P4" : (4730, 2220),
}

# convert point to longitude/lattitude: 
# Flaine
lat_center = 45.99
lon_center = 6.73

lat_step = 1.0 / 111111
lon_step = 1.0 / (111111 * np.cos(np.radians(lat_center)))

points_gps = {}
for name, (x,y) in points.items():
    points_gps[name]  = (lon_center + (x-3000)*lon_step,
                         lat_center + (y-3000)*lat_step)
    
R = 1000
N = 200
for name, (lon_center, lat_center) in points_gps.items():
    x, y, altitudes = read_topography(lat_center, lon_center, R, N, normalized=True)
    fname = f"./flaine_{name}.h5"
    with h5py.File(fname,'w') as f:
        f.create_dataset("h", data=altitudes)
        f.create_dataset("x", data=x)
        f.create_dataset("y", data=y)
