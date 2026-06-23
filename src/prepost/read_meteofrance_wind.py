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
import matplotlib.dates as mdates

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
    columns = ['DATE', 'TM', 'FFM', "DXI"]
    # Create the empty dataframe
    df = pd.DataFrame(columns=columns)
    return df


def plot_wind_rose(df, ax=None):
    # Ensure we don't have NaNs for the plot to work
    clean_df = df.dropna(subset=['FFM', 'DXI'])
    
    # Create the figure and polar axes
    if clean_df.empty:
        return 

    if ax is None:
        # Check if a figure already exists, if not, create one
        fig = plt.gcf() if plt.get_fignums() else plt.figure(figsize=(6, 6))
        # Add a windrose axis to the figure
        ax = WindroseAxes.from_ax(fig=fig)
    if not isinstance(ax, WindroseAxes):
        # This is the trick: get the geometry of the current subplot
        # and replace it with a windrose-compatible one
        pos = ax.get_subplotspec()
        fig = ax.get_figure()
        ax.remove() # Remove the 'standard' axis
        ax = fig.add_subplot(pos, projection='windrose')
    
    # Plot the windrose
    # direction (DXI) comes first, then speed (FFM)
    # fig = plt.figure(figsize=(3, 3))
    # ax = WindroseAxes.from_ax(fig=fig)
    ax.bar(clean_df['DXI'], clean_df['FFM'], 
           # normed=True,      # Show percentage of time
           opening=0.8,      # Width of the bars
           edgecolor='white')
    
    # Add legend
    # ax.set_legend(title="Wind Speed (m/s)", loc='best')
    plt.title("Wind Rose Map")
    plt.tight_layout()

def haversine_distance(lat1, lon1, lat2, lon2):
    """Calculates the distance between two GPS points in km."""
    p = np.pi/180
    a = 0.5 - np.cos((lat2 - lat1) * p)/2 + \
        np.cos(lat1 * p) * np.cos(lat2 * p) * (1 - np.cos((lon2 - lon1) * p)) / 2
    return 12742 * np.asin(np.sqrt(a))

def get_closest_station(target_lat, target_lon, N=6, station_file="./meteo_stations_vent.csv"):
    stations = pd.read_csv(station_file)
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
        order_url = f"{BASE_URL}/commande-station/quotidienne"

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
            return df[["DATE", "FFM", "DXI", "TM"]]
        elif dl_resp.status_code == 204: # No content (Still processing)
            time.sleep(5)
        else:
            print(f"Error details: {dl_resp.text}")
            return get_empty_meteo_df()
            # dl_resp.raise_for_status()
