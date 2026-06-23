from wind_stats import get_gwc_data, WindDistribution, GWAReader
import pandas as pd 
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gamma as gamma_fn
from windrose import WindroseAxes

input_file = "./../../simu/measurments/data_2022.csv" 
df = pd.read_csv(input_file)

# filter the simulation we really want to compute 
simulation_list = [
            # "S4A11761", 
             # "S4A11765",
             "S4A11762",
             ]
df = df[df["id"].isin(simulation_list)]
print(df[['lat','lon']])

lat = 44.936833  
lon = 6.346167

# Fetch the full profile (Weibull parameters for all heights)
# gwc = get_gwc_data(df["lat"].values[0], df["lon"].values[0])
gwc = get_gwc_data(lat,lon)
print(gwc)
roughness_idx = 0 
# Display wind speed at different heights
roughness_lengths_distribution = [1, 1, 1, 0.9, 0.7, 0.7, 1, 1 , 1, 1, 1, 1]
roughness = [0.03] * 12   # uniform roughness — adjust per sector if needed
tau = [0, 30, 60, 90, 120, 150, 180, 210, 240, 270, 300, 330]
for height in [10, 50, 100, 150, 200]:
    # This fetches data from the xarray dataset returned by wind-stats
    # ws = gwc.sel(height=height, roughness=0.03).mean_wind_speed.values
    # print(f"Height {height}m: {ws:.2f} m/s")
    sectors   = gwc.sector.values          # [0, 30, 60, …, 330] degrees
    freqs     = gwc.frequency.values[roughness_idx]   # % per sector
    A_vals    = gwc.A.values[roughness_idx]            # shape (height, sector)
    k_vals    = gwc.k.values[roughness_idx]            # shape (height, sector)
    heights   = gwc.height.values
    h_idx     = np.argmin(np.abs(heights - 100))
    A_at_h = A_vals[h_idx]   # Weibull A per sector
    k_at_h = k_vals[h_idx] 
    mean_speed = A_at_h * gamma_fn(1 + 1 / k_at_h)
    fig, ax = plt.subplots(subplot_kw={'projection': 'polar'})

    # The first argument is the angle, the second (bottom) is the speed/length
    # width controls the thickness of the "petal"
    angles_rad = np.array(tau) *np.pi/180
    # bars = ax.bar(angles_rad, mean_speed, width=0.4, bottom=0.0, alpha=0.7, color='teal', edgecolor='black')
    bars = ax.bar(angles_rad, freqs, width=0.4, bottom=0.0, alpha=0.7, color='teal', edgecolor='black')
    
    ax.set_theta_zero_location("N")  # Set 0° to North
    ax.set_theta_direction(-1)

    
    # fig = plt.figure(figsize=(3, 3))
    # ax = WindroseAxes.from_ax(fig=fig)
    # ax.bar(tau, mean_speed, 
    #        normed=False,      # Show percentage of time
    #        opening=0.8,      # Width of the bars
    #        edgecolor='white', nsector=12)
    #
    # # Add legend
    # ax.set_legend(title="Wind Speed (m/s)", loc='best')
    # plt.title("Wind Rose Map")
    plt.tight_layout()

    plt.show()
