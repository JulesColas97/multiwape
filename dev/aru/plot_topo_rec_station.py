import h5py 
from prepost.utils import save_simple_figure
import numpy as np
import pandas as pd 
import seaborn as sns 
import matplotlib.pyplot as plt 
colors = sns.color_palette("Dark2")
# read topo data 
with h5py.File(f"./alpes_coarse2.h5", "r") as f:
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))
    h = np.array(f.get("h"))

plt.pcolormesh(x, y , h.T, cmap="gray", shading="gouraud")
plt.clim(0,3700)

# read meteo station data :
meteo_station = pd.read_csv("./meteo_stations_vent.csv")

# read ARU position 
# aru_2022 = pd.read_csv("./rec_2021.csv")
data_2022 = pd.read_csv("./data_2022.csv")
# plt.plot(meteo_station["lon"], meteo_station["lat"], "bv", markersize=4)
massif_list = data_2022["massif"].drop_duplicates()
# data_filter = data_2022[data_2022["massif"]=="VAN"]

# plt.scatter(data_2022["lon"], data_2022["lat"], c=data_2022["vocalization"], cmap="inferno")
for ii, massif in enumerate(massif_list):
    data_filter = data_2022[data_2022["massif"]==massif]
    plt.scatter(data_filter["lon"], data_filter["lat"], c=colors[ii], edgecolors="k",linewidth=0.1, s=10,label=massif)


plt.legend(title="Massifs", loc="best", markerscale=2)
# plt.plot(aru_2022["lon"], aru_2022["lat"], "r+")
plt.xlabel("Lon (°)")
plt.ylabel("Lat (°)")
plt.xlim(5.7, 7.21)
plt.ylim(44.11, 46)
plt.gca().set_aspect("equal", adjustable='box')


savedir = "/home/jcolas/Documents/dev/bioac/slides/jjba-2026/plot"
save_simple_figure(savedir+"POIA/all_rec_pos/main.tex")
plt.show()
