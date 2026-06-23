import numpy as np 
import pandas as pd 
from prepost import read_topography
import matplotlib.pyplot as plt
import h5py


# Load the Excel file
file_path = "../../data/POIA_2021-2022.ods"
xls = pd.ExcelFile(file_path)

# List all sheet names to choose from
sheet_names = xls.sheet_names
print("Available sheets:", sheet_names)

# Select a specific sheet
sheet_name = "Info enregistreurs 2021"  # Replace with your sheet name
data_type = {"Longitude": np.float64, "Latitude": np.float64, "Altitude": np.float64}
df = pd.read_excel(file_path, sheet_name=sheet_name)
df["Latitude"] = pd.to_numeric(df["Latitude"], errors="coerce")

# Select specific columns (e.g., columns A, C, and E)
columns_to_select = ["N° de serie", "Longitude", "Latitude", "Altitude"]  # Replace with your column names
df_selected = df[columns_to_select]

# Select specific rows (e.g., rows 5 to 20)
df1 = df_selected.iloc[1:72]  # Python uses 0-based indexing; 5:21 means rows 6 to 21 in Excel


# Select a specific sheet
sheet_name = "Info enregistreurs 2022"  # Replace with your sheet name
df = pd.read_excel(file_path, sheet_name=sheet_name)
df["Latitude"] = pd.to_numeric(df["Latitude"], errors="coerce")
df["Longitude"] = pd.to_numeric(df["Longitude"], errors="coerce")

# Select specific columns (e.g., columns A, C, and E)
columns_to_select = ["N° de serie", "Longitude", "Latitude", "Altitude"]  # Replace with your column names
df_selected = df[columns_to_select]

# Select specific rows (e.g., rows 5 to 20)
df2 = df_selected.iloc[1:82]  # Python uses 0-based indexing; 5:21 means rows 6 to 21 in Excel
print(df2["Longitude"])
print(df2["Latitude"])


# Find lattitude and longitude min max 
lon_min = np.min(df2["Longitude"])
lon_max = np.max(df2["Longitude"])
lon_center = 0.5*(lon_min+lon_max)

lat_min = np.min(df2["Latitude"])
lat_max = np.max(df2["Latitude"])
lat_center = 0.5*(lat_min+lat_max)

lat_step = 1 / 111111
lon_step = 1 / (111111 * np.cos(np.radians(lat_center)))

R = max((lat_max - lat_min)/lat_step, (lon_max - lon_min)/lon_step)
print(R)
N = 400
x, y, altitudes = read_topography(lon_center, lat_center, R, N, set_0_to_center=False)
x = x* lon_step
y = y*lat_step 
    
fname = f"./alpes_coarse2.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("h", data=altitudes)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)
