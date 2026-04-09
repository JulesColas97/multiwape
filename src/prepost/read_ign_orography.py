import requests
import numpy as np
import matplotlib.pyplot as plt
import h5py

def get_altitudes(points, chunk_size=5000):
    """
    Read API using post methods (allow to read up to 5000 points in one request
    """
    url = "https://data.geopf.fr/altimetrie/1.0/calcul/alti/rest/elevation.json"
    
    headers = {
        'accept': 'application/json',
        'Content-Type': 'application/json'
    }
    chunk_size = min(len(points),chunk_size)
    elevations = []
    try:
        for i in range(0, len(points), chunk_size):
            chunk = points[i:i+chunk_size]
            lons = "|".join([str(p[0]) for p in chunk])
            lats = "|".join([str(p[1]) for p in chunk])
            payload = {
                "lon": lons,
                "lat": lats,
                "delimiter": "|",
                "resource": "ign_rge_alti_wld",
                "zonly": "true",
                "delimiter": "|",
                "indent": "false",
                "measures": "false",
            }
            response = requests.post(url, headers=headers, json=payload)
            response.raise_for_status()
            elevations  += response.json().get("elevations")
            # elevations = data.get("elevations")
        return elevations
    except requests.exceptions.HTTPError as e:
        print(f"Erreur HTTP : {e}")
        if response.status_code == 414:
            print("L'URL est encore trop longue (ce qui est étrange en POST).")
        return []
    except Exception as e:
        print(f"Erreur : {e}")
        return []

def read_topography(lon_center, lat_center, R, N, normalized=False, set_0_to_corner=False, set_0_to_center=True):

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

    print(f"Récupération des données IGN...")
    altitudes = np.array(get_altitudes(points_gps)).reshape(lons.shape)

    if normalized:
        altitudes -= np.min(altitudes)
    
    x = (lons[:,0])/lon_step
    y = (lats[0,:])/lat_step
    if set_0_to_corner:
        x -= np.min(x)
        y -= np.min(y)
    elif set_0_to_center: 
        x -= 0.5* (np.max(x) + np.min(x))
        y -= 0.5* (np.max(y) + np.min(y))

    

    return x, y, altitudes
