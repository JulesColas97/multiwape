import math
import requests
from PIL import Image
from io import BytesIO

def deg_to_tile(lat, lon, zoom):
    """Converts latitude/longitude to Google Maps tile x, y coordinates."""
    lat_rad = math.radians(lat)
    n = 2.0 ** zoom
    xtile = int((lon + 180.0) / 360.0 * n)
    ytile = int((1.0 - math.log(math.tan(lat_rad) + (1 / math.cos(lat_rad))) / math.pi) / 2.0 * n)
    return xtile, ytile

def download_free_satellite(lat, lon, zoom, filename="free_satellite.png"):
    # 1. Get the exact tile coordinates
    x, y = deg_to_tile(lat, lon, zoom)
    
    # 2. Use Google's direct tile URL ('lyrs=s' stands for Satellite)
    tile_url = f"https://mt.google.com/vt/lyrs=s&x={x}&y={y}&z={zoom}"
    
    # 3. Add a user-agent header so the request looks like a standard browser
    headers = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}
    
    response = requests.get(tile_url, headers=headers)
    
    if response.status_code == 200:
        img = Image.open(BytesIO(response.content))
        img.save(filename)
        print(f"Downloaded successfully! Saved to {filename}")
    else:
        print(f"Failed to fetch image. Status code: {response.status_code}")

# --- Example Usage ---
LAT, LON = 45.7640, 4.8357  # Target Coordinates
ZOOM = 11                  # Zoom level (typically 0 - 20)
LAT, LON = 44.97369, 6.4018
download_free_satellite(LAT, LON, ZOOM)
