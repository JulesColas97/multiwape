import pandas as pd
import rasterio
import os
import numpy as np
import glob

# --- CONFIGURATION ---
DATE_START = "2025-01-01"
DATE_END = "2025-01-10"
OUTPUT_DIR = "./snow_cache"
os.makedirs(OUTPUT_DIR, exist_ok=True)

def fetch_snow_for_points(points):
    """
    df: Pandas DataFrame containing GPS points
    returns: DataFrame with an added 'snow_fraction' column
    """
    # 1. Find a "center" point to download the tile
    # Since points are close, one tile likely covers all of them
    lon = [p[0] for p in points]
    lat = [p[1] for p in points]
    min_lat = np.min(lat)
    max_lat = np.max(lat)
    min_lon = np.min(lon)
    max_lon = np.max(lon)
    wkt_point = f"POLYGON (({min_lon:.3f} {min_lat:.3f}, {max_lon:.3f} {min_lat:.3f}, {max_lon:.3f} {max_lat:.3f}, {min_lon:.3f} {max_lat:.3f}, {min_lon:.3f} {min_lat:.3f}))"

    print(f"Downloading satellite tile for area around {min_lat}, {min_lon}...")
    
    # Run the EEA downloader for the area
    cmd = (
        f"python s3_hrwsi_downloader.py {OUTPUT_DIR} "
        f"-query_and_download -wkt \"{wkt_point}\" -epsg 4326 "
        f"-productType GFSC -dateStart {DATE_START} -dateEnd {DATE_END}"
    )
    print(cmd)
    os.system(cmd)

    # Find the downloaded file (looking for .tif or .nc)
    # The downloader creates nested folders, so we search recursively
    file_list = glob.glob(f"{OUTPUT_DIR}/**/*FSC*.tif", recursive=True)
    
    if not file_list:
        print("No snow data files found for this date/location.")
        results = None
        return results

    latest_file = file_list[0] # Take the first match
    print(f"Sampling from: {os.path.basename(latest_file)}")

    # Open the raster and sample all points at once
    results = []
    with rasterio.open(latest_file) as src:
        # Create a list of (lon, lat) tuples for rasterio
        # coords = zip(df[lon_col], df[lat_col])
        
        # src.sample is very fast even for thousands of points
        for val in src.sample(points):
            results.append(val[0])

    # df['snow_fraction'] = results
    return results

if __name__ == "__main__":
    # Example using your ARU data

    lon_center = 6.41
    lat_center = 44.99
    N = 10
    R = 1000

    lat_step = 1 / 111111
    lon_step = 1 / (111111 * np.cos(np.radians(lat_center)))

    lon_min = lon_center - 0.5 * R * lon_step
    lon_max = lon_center + 0.5 * R * lon_step

    lat_min = lat_center - 0.5 * R * lat_step
    lat_max = lat_center + 0.5 * R * lat_step

    lon = np.linspace(lon_min, lon_max, N)
    lat = np.linspace(lat_min, lat_max, N)

    lons, lats = np.meshgrid(lon,lat,indexing="ij")
    points_gps = list(zip(lons.ravel(), lats.ravel()))
    

    updated_df = fetch_snow_for_points(points_gps)
    
    print("\n--- Results ---")
    # print(updated_df[[ 'lat', 'lon', 'snow_fraction']])



