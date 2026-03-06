import requests
import numpy as np
import matplotlib.pyplot as plt

# def get_elevation_profile(lon_start, lat_start, lon_end, lat_end, sampling=100):
def get_elevation_points(points):
    """
    Récupère le profil altimétrique entre deux points via l'API IGN Géoplateforme.
    """
    # url = "https://data.geopf.fr/altimetrie/1.0/calcul/getProfil.json"
    url = "https://data.geopf.fr/altimetrie/1.0/calcul/alti/rest/elevation.json"
    lons = "|".join([str(p[0]) for p in points])
    lats = "|".join([str(p[1]) for p in points])
    
    # Construction de la requête
    params = {
        "lon": lons,
        "lat": lats,
        "resource": "ign_rge_alti_wld", # Utilise le RGE ALTI par défaut
        "delimiter": "|",
        "zonly": "true",
    }
    
    try:
        response = requests.get(url, params=params)
        response.raise_for_status()
        data = response.json()
        print(data)
        
        # Extraction des altitudes et calcul de la distance progressive
        elevations = data.get("elevations")

        # elevations = [pt['z'] for pt in data.get('elevations', [])]
        # distances = [pt['dist'] for pt in data.get('elevations', [])]
        
        return elevations
    
    except Exception as e:
        print(f"Erreur lors de la requête : {e}")
        return None, None

def get_altitudes_post(points):
    """
    Interroge l'API IGN via POST pour éviter l'erreur 'URI Too Long'.
    Supporte jusqu'à 5000 points.
    """
    url = "https://data.geopf.fr/altimetrie/1.0/calcul/alti/rest/elevation.json"
    
    # Préparation des listes de coordonnées
    lons = "|".join([str(p[0]) for p in points])
    lats = "|".join([str(p[1]) for p in points])
    
    # Pour POST, les paramètres sont envoyés dans le corps de la requête (data ou json)
    # L'API IGN attend les paramètres en tant que données de formulaire (form-data)
    # headers = {'Content-Type': 'application/json'}
    headers = {
        'accept': 'application/json',
        'Content-Type': 'application/json'
    }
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
    
    try:
        # Utilisation de requests.post au lieu de get
        response = requests.post(url, headers=headers, json=payload)
        print(response)
        # response = requests.post(url, data=payload)
        response.raise_for_status()
        data = response.json()
        # Extraction des altitudes et calcul de la distance progressive
        elevations = data.get("elevations")
        return elevations
    except requests.exceptions.HTTPError as e:
        print(f"Erreur HTTP : {e}")
        if response.status_code == 414:
            print("L'URL est encore trop longue (ce qui est étrange en POST).")
        return []
    except Exception as e:
        print(f"Erreur : {e}")
        return []

def get_elevation_Line(start, end, sampling):
    """
    Récupère le profil altimétrique entre deux points via l'API IGN Géoplateforme.
    """
    # url = "https://data.geopf.fr/altimetrie/1.0/calcul/getProfil.json"
    url = "https://data.geopf.fr/altimetrie/1.0/calcul/alti/rest/elevationLine.json"
    # lons = ",".join([str(p[0]) for p in points])
    # lats = ",".join([str(p[1]) for p in points])
    
    # Construction de la requête
    params = {
        "lon": lon,
        "lat": lat,
        "resource": "ign_rge_alti_wld", # Utilise le RGE ALTI par défaut
        "sampling": sampling,
        "zonly": "true",
    }
    
    try:
        response = requests.get(url, params=params)
        response.raise_for_status()
        data = response.json()
        print(data)
        
        # Extraction des altitudes et calcul de la distance progressive
        elevations = [pt['z'] for pt in data.get('elevations', [])]
        # distances = [pt['dist'] for pt in data.get('elevations', [])]
        
        return elevations[0]
    
    except Exception as e:
        print(f"Erreur lors de la requête : {e}")
        return None, None

# --- CONFIGURATION ---
# Exemple : Une coupe dans les Alpes (autour du Mont Blanc)
lon_center = 6.86
lat_center = 45.83
lon_center = 5.0 + 20.0/60
lat_center = 44.0 + 40.0/60
R_max = 10000
dr = 100              # Pas de distance en mètres
d_beta = 10         # Pas angulaire en degrés

# Conversion approximative mètres -> degrés
# 1 degré lat ~ 111111m | 1 degré lon ~ 111111m * cos(lat)
lat_step = 1 / 111111
lon_step = 1 / (111111 * np.cos(np.radians(lat_center)))

points_gps = []
polar_coords = []

r = np.arange(0, R_max+dr,dr)
beta = np.arange(0,360, d_beta)

R, Beta = np.meshgrid(r,beta,indexing="ij")

lats = lat_center + R * np.sin(np.radians(Beta)) * lat_step
lons = lon_center + R * np.cos(np.radians(Beta)) * lon_step

points_gps = list(zip(lons.ravel(), lats.ravel()))

print(f"Récupération des données IGN...")

print(points_gps[0])
# altitudes = np.array(get_elevation_points(points_gps)).reshape(R.shape)
altitudes = np.array(get_altitudes_post(points_gps)).reshape(R.shape)
print(altitudes.shape)


plt.pcolormesh(R*np.cos(np.radians(Beta)),R*np.sin(np.radians(Beta)), altitudes)
plt.show()



for point_gps in points_gps:
    print(point_gps)
    altitudes.append(get_elevation_point(*point_gps))

if altitudes:
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='polar')
    
    r_vals = [p[0] for p in polar_coords]
    theta_vals = [p[1] for p in polar_coords]
    
    sc = ax.scatter(theta_vals, r_vals, c=altitudes, cmap='terrain', s=50)
    plt.colorbar(sc, label='Altitude (m)')
    ax.set_title(f"Topographie radiale autour de {lat_center}, {lon_center}")
    plt.show()

