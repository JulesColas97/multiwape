import math
import numpy as np
import requests
from PIL import Image, PngImagePlugin
from io import BytesIO
import pandas as pd

def deg_to_tile_coords(lat, lon, zoom):
    """Converts lat/lon to exact floating-point tile coordinates."""
    lat_rad = math.radians(lat)
    n = 2.0 ** zoom
    xtile = (lon + 180.0) / 360.0 * n
    ytile = (1.0 - math.log(math.tan(lat_rad) + (1 / math.cos(lat_rad))) / math.pi) / 2.0 * n
    return xtile, ytile

def tile_to_deg(x, y, zoom):
    """Converts tile x, y coordinates back to exact Lat/Lon decimal degrees."""
    n = 2.0 ** zoom
    lon = x / n * 360.0 - 180.0
    lat_rad = math.atan(math.sinh(math.pi * (1 - 2 * y / n)))
    lat = math.degrees(lat_rad)
    return lat, lon


def get_exact_borders(lat_top, lon_left, lat_bottom, lon_right, zoom):
    # 1. Replicate how the grid logic finds the tiles
    # (Assuming deg_to_tile_coords function from the previous step is present)
    x_start_float, y_start_float = deg_to_tile_coords(lat_top, lon_left, zoom)
    x_end_float, y_end_float = deg_to_tile_coords(lat_bottom, lon_right, zoom)
    
    x_min, x_max = min(int(x_start_float), int(x_end_float)), max(int(x_start_float), int(x_end_float))
    y_min, y_max = min(int(y_start_float), int(y_end_float)), max(int(y_start_float), int(y_end_float))
    
    # 2. Calculate the exact outer boundaries
    # Top-Left edge is the top-left of the minimum tile
    exact_lat_top, exact_lon_left = tile_to_deg(x_min, y_min, zoom)
    
    # Bottom-Right edge is the bottom-right of the maximum tile 
    # (which is mathematically equivalent to the top-left of the next tile over: x + 1, y + 1)
    exact_lat_bottom, exact_lon_right = tile_to_deg(x_max + 1, y_max + 1, zoom)
    
    # 3. Display the results
    print("--- EXACT FINAL IMAGE BOUNDARIES ---")
    print(f"Top-Left Corner:     Lat {exact_lat_top:.6f}, Lon {exact_lon_left:.6f}")
    print(f"Bottom-Right Corner: Lat {exact_lat_bottom:.6f}, Lon {exact_lon_right:.6f}")
    print("------------------------------------")
    print(f"Bounding Box format (Extent): [{exact_lon_left:.6f}, {exact_lat_bottom:.6f}, {exact_lon_right:.6f}, {exact_lat_top:.6f}]")
    return exact_lat_top, exact_lon_left, exact_lat_bottom, exact_lon_right

def save_png_with_geo_metadata(image_object, filename, lat_top, lon_left, lat_bottom, lon_right):
    # 1. Create a metadata dictionary using PngInfo
    meta = PngImagePlugin.PngInfo()
    
    # 2. Add your custom geographical extent tags as strings
    meta.add_text("WScale", str(lon_left))    # Left / Min X
    meta.add_text("EScale", str(lon_right))   # Right / Max X
    meta.add_text("NScale", str(lat_top))     # Top / Max Y
    meta.add_text("SScale", str(lat_bottom))  # Bottom / Min Y
    
    # Optional: Save a unified bounding box string standard for easy reading
    bbox_string = f"{lon_left},{lat_bottom},{lon_right},{lat_top}"
    meta.add_text("Description", f"Georeferenced Satellite Image. BBox: [minLon, minLat, maxLon, maxLat] = {bbox_string}")

    # 3. Save the image, attaching the metadata object
    image_object.save(filename, "PNG", pnginfo=meta)
    print(f"Image successfully saved with embedded spatial metadata to '{filename}'!")



def download_and_stitch_satellite(lat_top, lon_left, lat_bottom, lon_right, zoom, filename="stitched_satellite.png"):
    # 1. Get the bounding tile indexes
    x_start_float, y_start_float = deg_to_tile_coords(lat_top, lon_left, zoom)
    x_end_float, y_end_float = deg_to_tile_coords(lat_bottom, lon_right, zoom)
    
    # Convert to integers to target the specific tile grids
    x_start, y_start = int(x_start_float), int(y_start_float)
    x_end, y_end = int(x_end_float), int(y_end_float)
    
    # Ensure correct ordering if corners were passed inverted
    x_min, x_max = min(x_start, x_end), max(x_start, x_end)
    y_min, y_max = min(y_start, y_end), max(y_start, y_end)
    
    # Calculate grid dimensions
    cols = x_max - x_min + 1
    rows = y_max - y_min + 1
    
    print(f"Downloading a grid of {cols}x{rows} tiles ({cols * rows} total tiles)...")
    
    # Standard Google Web Mercator tiles are always 256x256 pixels
    tile_size = 256
    
    # 2. Create a blank canvas to paste tiles onto
    stitched_image = Image.new("RGB", (cols * tile_size, rows * tile_size))
    
    headers = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}
    
    # 3. Loop through the grid, download, and paste
    for i, x in enumerate(range(x_min, x_max + 1)):
        for j, y in enumerate(range(y_min, y_max + 1)):
            tile_url = f"https://mt.google.com/vt/lyrs=s&x={x}&y={y}&z={zoom}"
            
            try:
                response = requests.get(tile_url, headers=headers, timeout=10)
                if response.status_code == 200:
                    tile_img = Image.open(BytesIO(response.content))
                    
                    # Calculate position on the large canvas
                    x_pos = i * tile_size
                    y_pos = j * tile_size
                    
                    stitched_image.paste(tile_img, (x_pos, y_pos))
                else:
                    print(f"Warning: Failed to fetch tile x={x}, y={y}. Status: {response.status_code}")
            except Exception as e:
                print(f"Error fetching tile x={x}, y={y}: {e}")
    
    exact_lat_top, exact_lon_left, exact_lat_bottom, exact_lon_right = get_exact_borders(lat_top, lon_left, lat_bottom, lon_right, zoom)
    save_png_with_geo_metadata(stitched_image, filename,
                               exact_lat_top, exact_lon_left, exact_lat_bottom, exact_lon_right)

    # 4. Save the finalized large image
    # stitched_image.save(filename)
    print(f"Success! Final image saved as '{filename}' ({cols * tile_size}x{rows * tile_size} pixels).")

# --- Example Usage ---
# Define the geographic box for your target massif/area
df = pd.read_csv('./aru_gps.csv')

LAT_TOP_LEFT = df["lat"].max()   # Northern boundary
LON_TOP_LEFT = df["lon"].min()   # Western boundary

LAT_BOTTOM_RIGHT = df["lat"].min() # Southern boundary
LON_BOTTOM_RIGHT = df["lon"].max() # Eastern boundary

LAT_CENTER = 0.5*(LAT_TOP_LEFT + LAT_BOTTOM_RIGHT)
LON_CENTER = 0.5*(LON_TOP_LEFT + LON_BOTTOM_RIGHT)


margin = 1000 #m 
lat_step = 1 / 111111
lon_step = 1 / (111111 * np.cos(np.radians(LAT_CENTER)))

LAT_BOTTOM_RIGHT += -margin * lat_step
LAT_TOP_LEFT += margin * lat_step
LON_BOTTOM_RIGHT += margin*lon_step
LON_TOP_LEFT += - margin*lon_step


print(LAT_TOP_LEFT)
print(LAT_BOTTOM_RIGHT)

ZOOM_LEVEL = 16 # Adjust zoom level (15-18 works great for details)

download_and_stitch_satellite(
    LAT_TOP_LEFT, LON_TOP_LEFT, 
    LAT_BOTTOM_RIGHT, LON_BOTTOM_RIGHT, 
    ZOOM_LEVEL, "massif_map.png"
)
