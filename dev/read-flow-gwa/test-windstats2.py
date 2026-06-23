import numpy as np
from scipy.special import gamma
import wind_stats
import matplotlib.pyplot as plt 
import pandas as pd

# 1. Configuration
# List of points (lat, lon) in the Alps
points = [
    (45.8326, 6.8651), 
    (44.9750, 6.4000)
]

center_lat = 44.930
center_lon = 6.3428
grid_size_km = 5
res = 0.005
half = (grid_size_km / 111) / 2

def get_grid_points(lat, lon, size):
    lats = np.arange(lat - size, lat + size, res)
    lons = np.arange(lon - size, lon + size, res)
    return [(lo, la) for la in lats for lo in lons]

points = get_grid_points(center_lat, center_lon, half)
print(len(points))
# Standard heights provided by GWA
heights = [10, 50, 100, 150, 200]
target_roughness = 0.03  # Standard roughness for open terrain

def get_gwa_dataframe(gps_points):
    data_list = []

    for lat, lon in gps_points:
        print(f"Fetching data for: {lat}, {lon}...")
        try:
            # Fetch the GWC dataset
            gwc = wind_stats.get_gwc_data(lat, lon)
            
            for h in heights:
                # Select data for the specific height and roughness
                subset = gwc.sel(height=h, roughness=target_roughness)
                
                # Loop through the 12 wind sectors (0, 30, 60... 330)
                for sector_idx in range(len(subset.sector)):
                    A = float(subset.A.isel(sector=sector_idx))
                    k = float(subset.k.isel(sector=sector_idx))
                    freq = float(subset.frequency.isel(sector=sector_idx))
                    direction = float(subset.sector.isel(sector=sector_idx))
                    
                    # Calculate Mean Wind Speed for this sector: U = A * gamma(1 + 1/k)
                    mean_speed = A * gamma(1 + 1/k)
                    
                    data_list.append({
                        "latitude": lat,
                        "longitude": lon,
                        "height_m": h,
                        "direction_deg": direction,
                        "frequency_pct": freq,
                        "mean_speed_ms": mean_speed,
                        "weibull_A": A,
                        "weibull_k": k
                    })
        except Exception as e:
            print(f"Error at {lat}, {lon}: {e}")

    return pd.DataFrame(data_list)

def plot_top_view(df, target_height=100):
    # 1. Filter for the height and calculate the weighted Mean Wind Speed per point
    grid_data = df[df['height_m'] == target_height].copy()
    
    # Calculate the contribution of each row: speed * (freq/100)
    grid_data['weighted_speed'] = grid_data['mean_speed_ms'] * (grid_data['frequency_pct'] / 100)
    
    # Group by lat/lon to get the total mean speed at each coordinate
    summary = grid_data.groupby(['latitude', 'longitude']).agg(
        total_mean_speed=('weighted_speed', 'sum')
    ).reset_index()

    # 2. Reshape data into a 2D grid for pcolormesh
    # We use pivot to create the matrix structure
    pivot_df = summary.pivot(index='latitude', columns='longitude', values='total_mean_speed')
    
    X = pivot_df.columns.values
    Y = pivot_df.index.values
    Z = pivot_df.values

    # 3. Create the Plot
    plt.figure(figsize=(12, 8))
    
    # shading='auto' handles the coordinates as centers of the pixels
    mesh = plt.pcolormesh(X, Y, Z, cmap='viridis', shading='auto')
    
    # Add Colorbar
    cbar = plt.colorbar(mesh)
    cbar.set_label(f'Weighted Mean Wind Speed (m/s) at {target_height}m')

    # Optional: Overlay main wind direction using quiver arrows
    # We find the dominant direction for each point again
    dominant_sectors = grid_data.loc[grid_data.groupby(['latitude', 'longitude'])['frequency_pct'].idxmax()]
    
    # Convert direction to U/V vectors
    rad = np.radians(dominant_sectors['direction_deg'])
    u = -np.sin(rad) # Normalized arrows (length handled by speed heatmap)
    v = -np.cos(rad)
    
    plt.quiver(dominant_sectors['longitude'], dominant_sectors['latitude'], 
               u, v, color='white', alpha=0.5, pivot='mid', scale=40, width=0.002)

    plt.title(f"GWA Top View: Wind Speed Mesh & Dominant Directions ({target_height}m)")
    plt.xlabel("Longitude")
    plt.ylabel("Latitude")
    plt.show()

# 2. Execution
df = get_gwa_dataframe(points)

# 3. View the Result
print("\n--- Resulting DataFrame (Head) ---")
print(df.head(15))
plot_top_view(df, 100)

# Optional: Save to CSV
df.to_csv("alps_wind_data.csv", index=False)
