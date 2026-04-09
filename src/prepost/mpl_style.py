import matplotlib as mpl
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib.pyplot as plt

def dark_markdown():
    mpl.rcParams.update({
        "figure.facecolor": "none",
        "savefig.facecolor": "none",
        "savefig.transparent": True,
        "axes.edgecolor": "#E6E6E6",
        "axes.labelcolor": "#E6E6E6",
        "xtick.color": "#E6E6E6",
        "ytick.color": "#E6E6E6",
        "grid.color": "white",
        "grid.alpha": 0.15,
        "axes.titlecolor": "#E6E6E6",
    })
    
def colorbar_same_height(mappable=None, ax=None, size="2%", pad=0.05, **kwargs):
    """
    Add a colorbar that matches the height of the Axes.
    If mappable is None, it is inferred from the Axes.
    """
    if ax is None:
        ax = plt.gca()

    # Infer mappable if not provided
    if mappable is None:
        # 1) Images (imshow)
        if ax.images:
            mappable = ax.images[-1]
        # 2) Collections (pcolormesh, scatter, etc.)
        elif ax.collections:
            mappable = ax.collections[-1]
        # 3) Contour sets (contourf)
        elif hasattr(ax, "collections") and ax.collections:
            mappable = ax.collections[-1]
        else:
            raise RuntimeError(
                "No mappable found in Axes. "
                "Pass mappable explicitly."
            )

    if not isinstance(mappable, mpl.cm.ScalarMappable):
        raise TypeError("Found object is not a ScalarMappable.")

    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size=size, pad=pad)

    return plt.colorbar(mappable, cax=cax, **kwargs)
