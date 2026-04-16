import requests
import time
import h5py
import matplotlib.pyplot as plt
import numpy as np
from windrose import WindroseAxes
import pandas as pd
import csv
import os
import io
from dotenv import load_dotenv

# load token store in .env
load_dotenv()
API_TOKEN = os.getenv("METEO_API_TOKEN")

BASE_URL = "https://public-api.meteofrance.fr/public/DPClim/v1"
HEADERS = {
    "apikey": f"{API_TOKEN}",
    "accept": "*/*"
}
def get_empty_meteo_df():
    # Define the column names
    columns = ['DATE', 'T', 'FF', "DD"]
    
    # Create the empty dataframe
    df = pd.DataFrame(columns=columns)
    
    return df


def plot_wind_rose(df):
    # Ensure we don't have NaNs for the plot to work
    clean_df = df.dropna(subset=['FF', 'DD'])
    
    # Create the figure and polar axes
    if clean_df.empty:
        return 
    
    # Plot the windrose
    # direction (DXI) comes first, then speed (FFM)
    fig = plt.figure(figsize=(3, 3))
    ax = WindroseAxes.from_ax(fig=fig)
    ax.bar(clean_df['DD'], clean_df['FF'], 
           normed=True,      # Show percentage of time
           opening=0.8,      # Width of the bars
           edgecolor='white')
    
    # Add legend
    ax.set_legend(title="Wind Speed (m/s)", loc='best')
    plt.title("Wind Rose Map")
    plt.tight_layout()

def haversine_distance(lat1, lon1, lat2, lon2):
    """Calculates the distance between two GPS points in km."""
    p = np.pi/180
    a = 0.5 - np.cos((lat2 - lat1) * p)/2 + \
        np.cos(lat1 * p) * np.cos(lat2 * p) * (1 - np.cos((lon2 - lon1) * p)) / 2
    return 12742 * np.asin(np.sqrt(a))

def get_closest_station(target_lat, target_lon, N=6):
    stations = pd.read_csv("./meteo_stations_vent.csv")
    stations['distance'] = stations.apply(
        lambda row: haversine_distance(target_lat, target_lon, row['lat'], row['lon']), 
        axis=1
    )
    
    closest_stations = stations.sort_values('distance').head(N)
    return closest_stations['id'].tolist() 

def fetch_climatology_data(station_id, start_date, end_date, daily=False):
    """Orders and downloads hourly data."""
    # 1. Place the order
    if daily: 
        order_url = f"{BASE_URL}/commande-station/quotidienne"
    else:
        order_url = f"{BASE_URL}/commande-station/horaire"

    params = {
            "id-station": f"{station_id:08}",
        "date-deb-periode": f"{start_date}T00:00:00Z",
        "date-fin-periode": f"{end_date}T23:59:59Z"
    }
    order_resp = requests.get(order_url, headers=HEADERS, params=params)
    order_resp.raise_for_status()
    order_id = order_resp.json()["elaboreProduitAvecDemandeResponse"]["return"]
    print(f"Order placed. ID: {order_id}. Waiting for processing...")

    # 2. Wait and Download
    download_url = f"{BASE_URL}/commande/fichier"
    while True:
        dl_resp = requests.get(download_url, headers=HEADERS, params={"id-cmde": order_id})
        if dl_resp.status_code == 201: # Created / Ready
            print("Data ready! Downloading...")
            # The API returns a CSV file
            df = pd.read_csv(io.StringIO(dl_resp.text), sep=';', parse_dates=['DATE'], decimal=",")
            return df
        elif dl_resp.status_code == 204: # No content (Still processing)
            time.sleep(5)
        else:
            print(f"Error details: {dl_resp.text}")
            return get_empty_meteo_df()
            # dl_resp.raise_for_status()


if __name__ == "__main__":
    # read ARU position 
    aru = pd.read_csv("./rec_2022.csv")

    rec = aru.iloc[5]

    station_ids = get_closest_station(rec["lat"], rec["lon"])
    station_ids = station_ids[0:1]
    print(rec)
    print("--------------------")
    print(station_ids)
    START = "2022-01-01"
    END = "2022-02-01"
    data_all = []
    daily=True
    for id in station_ids:
        data = fetch_climatology_data(station_id=id, start_date=START, end_date=END, daily=daily)
        # data_all.append(data[["DATE", "FFM", "DXI", "TM"]])
        if daily : 
            data = data.rename( columns={"FFM":"FF", "DXI":"DD", "TM":"T"})
        data_all.append(data[["DATE", "FF", "DD", "T"]])

    # -------------------------------------------------------------------------
    # read topo data 
    with h5py.File(f"./alpes_coarse.h5", "r") as f:
        x = np.array(f.get("x"))
        y = np.array(f.get("y"))
        h = np.array(f.get("h"))
    
    # read meteo station data :
    meteo_station = pd.read_csv("./meteo_stations_vent.csv", index_col="id")
    
    # read ARU position 
    aru_2021 = pd.read_csv("./rec_2022.csv")
    
    plt.figure(0)    
    plt.pcolormesh(x, y , h.T, cmap="gist_earth")
    plt.clim(0,3700)
    plt.plot(meteo_station["lon"], meteo_station["lat"], color="gray",linestyle="None",marker="v", markersize=4)
    plt.plot(aru_2021["lon"], aru_2021["lat"], color="k",linestyle="None", marker="+")

    for id in station_ids:
        plt.plot(meteo_station.loc[int(id),"lon"],
                meteo_station.loc[int(id),"lat"], "v")
    plt.plot(rec["lon"], rec["lat"], "r+")
    plt.xlim(5.7, 7.21)
    plt.ylim(44.11, 46)


    print(len(data_all))
    print(len(station_ids))


    # -------------------------------------------------------------------------
    for ii in range(len(station_ids)):
        data = data_all[ii]
        plt.figure(1)
        plt.subplot(311)
        plt.plot(data["DATE"].tolist(), data["FF"].tolist())
        plt.ylabel("windspeed at 10m (m/s)")
        plt.xlabel("date")
        plt.subplot(312)
        plt.plot(data["DATE"].tolist(), data["DD"].tolist())
        plt.ylabel("wind direction (°)")
        plt.xlabel("date")
        plt.subplot(313)
        plt.plot(data["DATE"].tolist(), data["T"].tolist())
        plt.xlabel("date")
        plt.ylabel("Temperature (°C)")
        plt.tight_layout()

        plot_wind_rose(data)
    plt.show()


