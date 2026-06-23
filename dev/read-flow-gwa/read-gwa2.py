import rasterio
import numpy as np
from rasterio.sample import sample_gen
import matplotlib.pyplot as plt
import pandas as pd
import requests

center_lat = 44.936833  
center_lon = 6.346167
grid_size_km = 3
res = 0.0025
half = (grid_size_km / 111) / 2


def get_grid_points(lat, lon, size):
    lats = np.arange(lat - size, lat + size, res)
    lons = np.arange(lon - size, lon + size, res)
    return [(lo, la) for la in lats for lo in lons]

points = get_grid_points(center_lat, center_lon, half)
target_height=100
print(f"Requesting data for {len(points)} points...")
all_data = []
for lat, lon in points: 
    url = f"<https://globalwindatlas.info/api/gwc/point/{lat}/{lon}>"

    try:
        response = requests.get(url, timeout=10)
        if response.status_code == 200:
            data = response.json()
            
            # Navigate the JSON structure
            # Structure: data['layers'][roughness_idx]['heights'][height_idx]
            # We find the height object that matches target_height
            layers = data.get('layers', [])
            roughness_layer = layers[target_roughness_idx]
            height_data = next(h for h in roughness_layer['heights'] if h['height'] == target_height)
            
            # Extract Weibull A, k, and frequency arrays (usually 12 sectors)
            A_list = height_data['weibull_A']
            k_list = height_data['weibull_k']
            f_list = height_data['frequencies']
            
            # Calculate total mean speed and mean direction
            sector_speeds = [A * gamma(1 + 1/k) for A, k in zip(A_list, k_list)]
            total_mean_speed = sum(s * (f/100) for s, f in zip(sector_speeds, f_list))
            
            # Dominant direction (the sector with highest frequency)
            max_freq_idx = f_list.index(max(f_list))
            dominant_direction = max_freq_idx * 30 # 12 sectors * 30 deg = 360
            
            all_data.append({
                'lat': lat,
                'lon': lon,
                'speed': total_mean_speed,
                'direction': dominant_direction
            })
        
        # Respectful delay to avoid rate limiting
        time.sleep(0.1)
        
    except Exception as e:
        print(f"Error at {lat}, {lon}: {e}")

df = pd.DataFrame(all_data)

