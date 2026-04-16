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
sheet_name = "Feuille 12"  # Replace with your sheet name
data_type = {"NB enr. (j)": np.int32, 
             "NB enr. bruité (j)": np.int32, 
             "NB chants total": np.int32, 
             "Indice activité vocale": np.float64,
             }
df = pd.read_excel(file_path, sheet_name=sheet_name)

# Select specific columns (e.g., columns A, C, and E)
columns_to_select = ["Massif", "N° de serie", "Date_inst", "NB enr. (j)", "NB enr. bruité (j)", "NB chants total", "Indice activité vocale" ]  # Replace with your column names
df_selected = df[columns_to_select]

# Select specific rows (e.g., rows 5 to 20)
df1 = df_selected.iloc[1:84]  # Python uses 0-based indexing; 5:21 means rows 6 to 21 in Excel


aru_2022 = pd.read_csv("./rec_2022.csv")
df1 = df1.rename(columns={"N° de serie":"id",
                          "NB chants total":"vocalization",
                          "NB enr. (j)":"nb_rec", 
                          "NB enr. bruité (j)": "nb_rec_noise",
                          "Indice activité vocale": "vocal activity",
                          "Massif":"massif"})

df1["vocalization"] = pd.to_numeric(df1["vocalization"], errors="coerce")
df1["nb_rec"] = pd.to_numeric(df1["nb_rec"], errors="coerce")
df1["nb_rec_noise"] = pd.to_numeric(df1["nb_rec_noise"], errors="coerce")
df1["vocal activity"] = pd.to_numeric(df1["vocal activity"], errors="coerce")

merged_df = pd.merge(aru_2022, df1, on='id')
print(merged_df)
merged_df.to_csv("data_2022.csv")

