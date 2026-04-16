import requests
import pandas as pd
import csv
import os
from dotenv import load_dotenv

# load token store in .env
load_dotenv()
API_TOKEN = os.getenv("METEO_API_TOKEN")

BASE_URL = "https://public-api.meteofrance.fr/public/DPClim/v1"
HEADERS = {
    "apikey": f"{API_TOKEN}",
    "accept": "*/*"
}

# concatenate id and position for all stations in the listed departements
stations = []
depts = ["01", "04", "05", "06", "26", "38", "73", "74"]
for dept_code in depts:
    url = f"{BASE_URL}/liste-stations/quotidienne"
    params = {"id-departement": dept_code, 
              "parametre": "vent"}
    
    response = requests.get(url, headers=HEADERS, params=params)
    response.raise_for_status()
    stations += response.json()

# save stations information in csv file
fname = "meteo_stations_daily.csv"
keys = stations[0].keys()
with open(fname, 'w', newline='', encoding='utf-8') as output_file:
    dict_writer = csv.DictWriter(output_file, fieldnames=keys)
    
    # Write the column headers
    dict_writer.writeheader()
    # Write all the dictionary rows at once
    dict_writer.writerows(stations)
