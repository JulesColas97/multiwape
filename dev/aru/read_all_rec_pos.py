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


fname = "rec_2021.csv"
df1 = df1.rename(columns={"Longitude":"lon", "Latitude": "lat", "Altitude": "alt", "N° de serie":"id"})
df1.to_csv(fname)


fname = "rec_2022.csv"
df2 = df2.rename(columns={"Longitude":"lon", "Latitude": "lat", "Altitude": "alt", "N° de serie":"id"})
df2.to_csv(fname)
