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
