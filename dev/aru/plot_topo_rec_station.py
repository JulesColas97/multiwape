import h5py 
import numpy as np
import pandas as pd 
import matplotlib.pyplot as plt 

# read topo data 
with h5py.File(f"./alpes_coarse.h5", "r") as f:
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))
    h = np.array(f.get("h"))

plt.pcolormesh(x, y , h.T, cmap="gist_earth")
plt.clim(0,3700)

# read meteo station data :
meteo_station = pd.read_csv("./meteo_stations_vent.csv")

# read ARU position 
aru_2022 = pd.read_csv("./rec_2021.csv")
data_2022 = pd.read_csv("./data_2022.csv")
# plt.plot(meteo_station["lon"], meteo_station["lat"], "bv", markersize=4)
print(data_2022["massif"].drop_duplicates())
data_filter = data_2022[data_2022["massif"]=="VAN"]
# data_filter = data_2022

# plt.scatter(data_2022["lon"], data_2022["lat"], c=data_2022["vocalization"], cmap="inferno")
plt.scatter(data_filter["lon"], data_filter["lat"], c=data_filter["vocalization"], cmap="inferno")
plt.colorbar()
# plt.plot(aru_2022["lon"], aru_2022["lat"], "r+")
plt.xlim(5.7, 7.21)
plt.ylim(44.11, 46)

plt.show()
