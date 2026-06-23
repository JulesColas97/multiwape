import os
import h5py
import numpy as np
import pandas as pd

# Define data export directories matching target layout template
savedir = "/home/jcolas/Documents/dev/bioac/slides/jjba-2026/plot/"
data_out_dir = os.path.join(savedir, "piecewape_schema/data/")
os.makedirs(data_out_dir, exist_ok=True)

# Select Input File
fname = "/home/jcolas/Documents/dev_newton/bioac/multiwape/simu/arsine_bis/simulations/ars_1/ars_1_0270.h5"

with h5py.File(fname, "r") as file:
    solutions = file.get("solution")
    mesh = file.get("mesh")
    frequencies = list(solutions.keys())

    x = np.array(mesh["x"])
    z = np.array(mesh["z"])
    h = np.array(mesh["h"])

    sol = solutions.get(frequencies[0])
    Lxc = np.array(sol["Lxc"]) 
    Lzc = np.array(sol["Lzc"])
    xc = np.array(sol["xc"])
    zc = np.array(sol["zc"])
    ac = np.array(sol["ac"])

# 1. Export Ground Terrain Elevation Line
df_terrain = pd.DataFrame({"x": x, "h": h})
df_terrain.to_csv(os.path.join(data_out_dir, "mesh_terrain.dat"), index=False)

# 2. Build Mesh Segment Coordinates
blue_segments = []
red_segments = []

for ii in range(len(Lxc)):
    # Calculate box corners matching matplotlib geometry transformations
    x1, z1 = xc[ii], zc[ii]
    x2 = xc[ii] + Lxc[ii] * np.cos(ac[ii])
    z2 = zc[ii] + Lxc[ii] * np.sin(ac[ii]) 
    x3 = xc[ii] + Lxc[ii] * np.cos(ac[ii]) - Lzc[ii] * np.sin(ac[ii])
    z3 = zc[ii] + Lxc[ii] * np.sin(ac[ii]) + Lzc[ii] * np.cos(ac[ii]) 
    x4 = xc[ii] - Lzc[ii] * np.sin(ac[ii])
    z4 = zc[ii] + Lzc[ii] * np.cos(ac[ii]) 

    # Close the polygon loop cleanly by repeating the first vertex
    box_vertices = [
        (x1, z1), (x2, z2), (x3, z3), (x4, z4), (x1, z1),
        (np.nan, np.nan)  # Inject NaN break row so pgfplots knows to lift pen between boxes
    ]
    
    if ii % 2 == 0:
        blue_segments.extend(box_vertices)
    else:
        red_segments.extend(box_vertices)

# Export structural blue sequence data
df_blue = pd.DataFrame(blue_segments, columns=["x", "z"])
df_blue.to_csv(os.path.join(data_out_dir, "mesh_boxes_blue.dat"), index=False)

# Export structural red sequence data
df_red = pd.DataFrame(red_segments, columns=["x", "z"])
df_red.to_csv(os.path.join(data_out_dir, "mesh_boxes_red.dat"), index=False)

print(f"Mesh geometry and terrain coordinates successfully saved to {data_out_dir}")
