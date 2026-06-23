import rasterio
import numpy as np
from rasterio.sample import sample_gen
import matplotlib.pyplot as plt
import pandas as pd

# Center Point (Example: near Mont Blanc in the Alps)
center_lat = 44.936833  
center_lon = 6.346167
grid_size_km = 10
res = 0.002
half = (grid_size_km / 111) / 2

# URLs for Mean Speed and the 12 Directional Frequency sectors
base_url = "https://globalwindatlas.info/api/gis/country/FRA"
speed_url = f"{base_url}/wind-speed/100"
# speed_url = f"{base_url}/combined-Weibull-A/100"

def get_grid_points(lat, lon, size):
    lats = np.arange(lat - size, lat + size, res)
    lons = np.arange(lon - size, lon + size, res)
    return [(lo, la) for la in lats for lo in lons]

points = get_grid_points(center_lat, center_lon, half)
results_data = {"speed": []} # List of lists for frequencies

# 2. Sample Speed

with rasterio.open(f"/vsicurl/{speed_url}") as src:
    print(src.profile.keys())
    for val in src.sample(points):
        print(val)
        quit()
    results_data["speed"] = [val[0] for val in src.sample(points)]

lons = [p[0] for p in points]
lats = [p[1] for p in points]

# 2. Create the DataFrame
df = pd.DataFrame({
    'lat': lats,
    'lon': lons,
    'speed': results_data["speed"]
})

unique_lons = np.unique(df['lon'])
unique_lats = np.unique(df['lat'])

# Create a 2D matrix for the speed values
# We pivot the dataframe so latitudes are rows and longitudes are columns
Z = df.pivot(index='lat', columns='lon', values='speed').values

# 3. Create the pcolormesh plot
plt.figure(figsize=(10, 7))

# X and Y represent the corners of the pixels
# shading='auto' is best for structured grids like this
mesh = plt.pcolormesh(unique_lons, unique_lats, Z, 
                      cmap='viridis', 
                      shading='auto')
plt.colorbar()



plt.show()

print(results_data)

