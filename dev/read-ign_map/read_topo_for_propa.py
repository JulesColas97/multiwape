import requests
import numpy as np
import matplotlib.pyplot as plt
import h5py

def get_altitudes_post(points, chunk_size=5000):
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

# --- CONFIGURATION ---
# Exemple : Une coupe dans les Alpes (autour du Mont Blanc)
lon_min = 4.0 + 40.0/60
lat_min = 44.0

lon_max = 5.0 + 50.0/60
lat_max = 45.0 + 30.0/60

# La drome 
lon_center = 5.53
lat_center = 44.98

# Col du Lac Blanc 
lat_center = 45.13
lon_center = 6.12

# Flaine
lat_center = 45.99
lon_center = 6.73

lat_step = 1 / 111111
lon_step = 1 / (111111 * np.cos(np.radians(lat_center)))

R = 5000
lon_min = lon_center - 0.5 * R * lon_step
lon_max = lon_center + 0.5 * R * lon_step

lat_min = lat_center - 0.5 * R * lat_step
lat_max = lat_center + 0.5 * R * lat_step

# lon_min = 5.2
# lat_min = 44.4


# lon_max = 6
# lat_max = 45.4

N = 200 
lon = np.linspace(lon_min, lon_max, N)
lat = np.linspace(lat_min, lat_max, N)

lons, lats = np.meshgrid(lon,lat,indexing="ij")
points_gps = list(zip(lons.ravel(), lats.ravel()))

print(f"Récupération des données IGN...")
altitudes = np.array(get_altitudes_post(points_gps)).reshape(lons.shape)



# x = (lons[:,0]-lon_center)/lon_step
# y = (lats[0,:]-lat_center)/lat_step

x = (lons[:,0])/lon_step
y = (lats[0,:])/lat_step
x -= np.min(x)
y -= np.min(y)

altitudes -= np.min(altitudes)
# plt.pcolormesh((lons-lon_center)/lon_step,(lats-lat_center)/lat_step, altitudes)
plt.pcolormesh(x, y, altitudes.T)
plt.xlabel('longitude (m)')
plt.ylabel('latitude (m)')
plt.colorbar()
plt.gca().set_aspect('equal', adjustable='box')
plt.tight_layout()


plt.figure()
plt.plot(x, altitudes[:,50])

# save flow 
fname = "./flaine_1.h5"
with h5py.File(fname,'w') as f:
    f.create_dataset("h", data=altitudes)
    f.create_dataset("x", data=x)
    f.create_dataset("y", data=y)


plt.show()
