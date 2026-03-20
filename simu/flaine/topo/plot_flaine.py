import h5py 
import numpy as np
import matplotlib.pyplot as plt 
import matplotlib.patches as patches

with h5py.File("./flaine_0.h5", "r") as f:
    x = np.array(f.get("x"))
    y = np.array(f.get("y"))
    h = np.array(f.get("h"))

points =  {
        "P1" : (2510, 3370),
    "P2" : (1360, 1780),
    "P3" : (3840, 3340),
    "P4" : (4730, 2220),
}
contour = np.arange(1250, 2700, 50)
plt.figure()
plt.pcolormesh(x, y, h.T, cmap="gist_earth")
plt.colorbar()
plt.contour(x, y, h.T, levels=contour,colors='k',linewidths=0.5 ) 
plt.xlabel('longitude (m)')
plt.ylabel('latitude (m)')
plt.gca().set_aspect('equal', adjustable='box')
plt.tight_layout()


ax = plt.gca()
for name, (x,y) in points.items():
    ax.scatter(x, y, marker='+', color='red', s=100)
    ax.text(x + 50, y + 50, name, fontsize=12, fontweight='bold')
    circle = patches.Circle((x, y), 500, color='k', fill=False, linestyle='-.', linewidth=1)
    ax.add_patch(circle)


plt.figure()
ii = 0
for name, (x,y) in points.items():
    with h5py.File(f"./flaine_{name}.h5", "r") as f:
        x = np.array(f.get("x"))
        y = np.array(f.get("y"))
        h = np.array(f.get("h"))

    # x -= 0.5* (np.max(x) + np.min(x))
    # y -= 0.5* (np.max(y) + np.min(y))

    # with h5py.File(f"./flaine_{name}.h5",'w') as f:
    #     f.create_dataset("h", data=h)
    #     f.create_dataset("x", data=x)
    #     f.create_dataset("y", data=y)
    plt.subplot(141+ii)
    contour = np.arange(0, 2000, 50)
    plt.pcolormesh(x, y, h.T, cmap="gist_earth")
    plt.colorbar()
    # plt.colorbar()
    plt.contour(x, y, h.T, levels=contour,colors='k',linewidths=0.5 ) 
    # plt.xlabel('longitude (m)')
    # plt.ylabel('latitude (m)')
    plt.gca().set_aspect('equal', adjustable='box')
    ii+=1

plt.tight_layout()
plt.show()
