import numpy as np
import h5py
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable
from scipy.interpolate import (
    bisplrep,
    bisplev,
    RectBivariateSpline,
    RegularGridInterpolator,
)
import pickle
import os.path
import time 
import logging     
logger = logging.getLogger(__name__)

from .utils import computeThirdOctaveFrequencies, chkList, interp_weights, interpolate


class PeResults:
    """This class is used to handle PE results computed with the code found in `src/kernel/New_PE_c/`.
    This allow to read results from the .h5 files and to plot the $\Delta L$ fields. 


    Args:
        fname (str): File name of the H5 file.
    """
    def __init__(self, fname: str = None):

        self.deltaL = None
        self.receiver = None
        self.THIRD = False
        self.SIDE = True

        if fname is not None:
            self.read_carto(fname)

    def read_carto(self, fname: str):
        """Reads the cartography data from the H5 file.
        These are 2D fields saved for the different frequency.
        They are stored in a matrix `self.deltaL` of shape (Nz,Nx,Nf).

        Args:
            fname (str): File name of the H5 file.
        """
        logger.info("Reading deltaL cartography from : %s"%(fname))
        # with h5py.File(fname, "r") as file:
        file = h5py.File(fname, "r")
        solutions = file.get("solution")
        mesh = file.get("mesh")
        frequencies = list(solutions.keys())

        # except FileNotFoundError:
        #     logger.error("File  %s not found"%fname)
        #     quit()

        self.frequencies = np.array([float(i) for i in frequencies])
        self.x = np.array(mesh["x"])
        self.z = np.array(mesh["z"])
        
        self.x_grid = np.array(mesh["x_grid"]).T
        self.z_grid = np.array(mesh["z_grid"]).T
        self.h = np.array(mesh["h"])
        self.deltaL = np.zeros((len(self.x), len(self.z), len(self.frequencies)))
        # solution matrix (Nz,Nx,Nf)
        for ii in range(len(frequencies)):
            sol = solutions.get(frequencies[ii])
            self.deltaL[:, :, ii] = np.transpose(np.array(sol["deltaL"]))
        self.deltaL[self.deltaL>120]=np.nan
        self.deltaL[self.deltaL<-120]=np.nan
        self.SIDE = True

    def read_receiver(self, fname: str):
        """Reads the receiver data from the H5 file.
        They are 2D field (there can be different receiver heights). 
        They are stored in a matrix `self.receiver` of shape (Nx, Nrec, Nf).

        Args:
            fname (str): File name of the H5 file.
        """
        logger.info("Reading deltaL receiver from : %s"%(fname))
        file = h5py.File(fname, "r")
        mesh = file.get("mesh")
        receivers_all = file.get("receiver")
        frequencies = list(receivers_all.keys())

        # except FilenotFoundError: 
        #     logger.error("File %s not found" % fname)
        #     quit()
        
            
        self.x = np.array(mesh["x"])
        self.h = np.array(mesh["h"])
        self.z = np.array(receivers_all.get("heights"))

        self.x_grid, self.z_grid  = np.meshgrid(self.x, self.z, indexing="ij")
        self.z_grid += self.h[:,None]

        id_height = frequencies.index("heights")
        frequencies.pop(id_height)
        self.frequencies = np.array([float(i) for i in frequencies])

        self.deltaL = np.zeros(
            (len(self.x), len(self.z), len(self.frequencies))
        )
        for ii in range(len(self.frequencies)):
            rec = receivers_all.get(frequencies[ii])
            self.deltaL[:, :, ii] = np.transpose(np.array(rec["deltaL"]))

        self.SIDE = False



    def plotSide(self, freq: float, cmap: str = "RdBu_r"):
        """Plots the side view of the deltaL for a given frequency.
        Must be used after `read_carto()`

        Args:
            freq (float): Frequency to plot.
            cmap (str, optional): Colormap to use. Defaults to "RdBu_r".
        """
        ifreq = np.nonzero(self.frequencies == freq)[0][0]
        if ifreq is None:
            logger.error("Frequency %s was not computed"%freq)
            return
        if not  self.SIDE:
            logger.warning("you are plotting side view but only receivers are loaded.")

        plt.pcolormesh(
            self.x_grid, self.z_grid, self.deltaL[:, :, ifreq], cmap=cmap, shading="gouraud"
        )
        plt.plot(self.x, self.h,'k')



    def plotLine(self, freq: float, z: float, **kwargs):
        """Plots the deltaL along a line at a given frequency and height.
        It must be used after the `read_receiver()`functions.

        Args:
            freq (float): Frequency to plot.
            z (float): Height to plot.
            **kwargs: Additional keyword arguments for plotting.
        """
        ifreq = np.nonzero(self.frequencies == freq)[0][0]
        iz = np.nonzero(self.z == z)[0][0]
        if ifreq is None:
            logger.error("Frequency %s was not calculated."%freq)
            return
        if iz is None:
            print("Receiver's height %s was not calculated."%z)
            return
        
        if self.SIDE:
            logger.warning("you are plotting line from the cartography")
        plt.plot(self.x, self.deltaL[:, iz, ifreq],**kwargs)





    def read_planes(self, fname: str):
        """Reads the plane data from the H5 file.
        Slice of the solution are saved at the different $r$ position. 
        This is done to obtain constan $x$ or $y$ plane solution from different propagation angle around the source.
        The slice used for $x$ constant and $y$ constant planes are saved in two different matrices of size (Nplane, Nz, Nf).

        Args:
            fname (str): File name of the H5 file.
        """
        t0 = time.time()
        file = h5py.File(fname, "r")
        t1 = time.time()
        mesh = file.get("mesh")
        self.z = np.array(mesh["y"])
        self.x = np.array(mesh["x"])

        # read delta L saved at receivers
        planes = file.get("planes")
        frequencies = list(planes.keys())
        self.frequencies = np.array([float(i) for i in frequencies])

        rec = planes.get(frequencies[0])

        self.xycoord = np.array(rec["xycoord"])
        self.xxcoord = np.array(rec["xxcoord"])
        self.xcount = np.array(rec["xcount"])
        self.nxplanes = self.xycoord.size

        self.yxcoord = np.array(rec["yxcoord"])
        self.yycoord = np.array(rec["yycoord"])
        self.ycount = np.array(rec["ycount"])

        self.nyplanes = self.yxcoord.size
        self.xplanes = np.zeros((self.nxplanes, len(self.z), len(self.frequencies)))
        self.yplanes = np.zeros((self.nyplanes, len(self.z), len(self.frequencies)))
        t2 = time.time()
        for ii in range(len(self.frequencies)):
            rec = planes.get(frequencies[ii])
            self.xplanes[:, :, ii] = np.transpose(np.array(rec["xplane"]))
            self.yplanes[:, :, ii] = np.transpose(np.array(rec["yplane"]))

        t_end = time.time()

        t_read =  t1 - t0
        t_info = t2 - t1
        t_get_dat = t_end - t2
        t_tot = t_end - t0 

        print('time -----')
        print(t_read/t_tot, t_info/t_tot, t_get_dat/t_tot) 
        print('----------')



    def plotLineTotalDeltaL(self, height: float):
        """Plots the total deltaL along a line at a given height.
        This does not make much sense.

        Args:
            height (float): Height to plot.
        """
        iheight = np.nonzero(self.heights == height)[0][0]
        plt.plot(
            self.x,
            10 * np.log10(np.sum(10 ** (self.deltaL3octave[:, iheight, :] / 10), 1)),
        )

    def plotSideTotalDeltaL(self, cmap: str = "RdBu_r"):
        """Plots the side view of the total deltaL.
        This does not make much sense.

        Args:
            cmap (str, optional): Colormap to use. Defaults to "RdBu_r".
        """
        plt.pcolormesh(
            self.x,
            self.z,
            10 * np.log10(np.sum(10 ** (self.deltaL3octave[:, :, :] / 10), 2)).T,
            cmap=cmap,
            shading="gouraud",
        )
        plt.clim(-10, 10)
        plt.gca().set_aspect("equal", adjustable="box")
        plt.ylim(0, 300)


    def compute3octave(self, fc: list = None, Nfc: list = None):
        """Computes the third-octave frequency average $\Delta L$. 
        fc and Nfc must corresponds to the `self.frequencies`. read from the H5 files. 
        A check is perfomed at the beginning of the function.

        Args:
            fc (list, optional): List of center frequencies. Defaults to None.
            Nfc (list, optional): List of the number of frequencies per band. Defaults to None.
        """
        if (fc is None) or (Nfc is None):
            fc = [50, 63, 80, 100, 125, 160, 200, 250, 315, 400, 500, 630, 800, 1000]
            Nfc = [1,  1,  1,   1,   1,  1,   2,   2,   3,   4,   4,   4,   5,  5]
            logger.info("set 3rd octave frequency to %s"%fc)
        freq = computeThirdOctaveFrequencies(fc, Nfc)
        if not np.all(freq == self.frequencies):
            logger.warning("Central frequencies are not the same")
            return
        self.fc = np.array(fc)
        self.Nfc = np.array(Nfc)
        if self.deltaL is not None:
            self.deltaL3octave = np.zeros((self.deltaL.shape[0], self.deltaL.shape[1], len(fc)))
        for ifc in range(len(fc)):
            self.deltaL3octave[:, :, ifc] = 10 * np.log10(
            np.sum(10**(self.deltaL[:,:, int(np.sum(self.Nfc[0:ifc])) : np.sum(self.Nfc[0 : ifc + 1]),]/10),2,)/Nfc[ifc])

        self.deltaL = self.deltaL3octave
        self.frequencies = fc
        self.THIRD = True


    def plotFlowSide(self, fname: str, cmap: str = "RdYlBu_r", xstep: int = 1, zstep: int = 1):
        """Plots the side view of the flow field from a given H5 file.
        WARNING: the PE code is note very well implemented. If several angles are run in the same folder the `flow.h5` file will be overwritten. 
        Hence only the flow from the last angle computed can be plotted.

        Args:
            fname (str): File name of the H5 file containing the flow data.
            cmap (str, optional): Colormap to use. Defaults to "RdYlBu_r".
            xstep (int, optional): Step size in the x-direction. Defaults to 1.
            zstep (int, optional): Step size in the z-direction. Defaults to 1.
        """
        f = h5py.File(fname, "r")

        # read mesh
        x = np.array(f["x"])
        z = np.array(f["z"])

        # read flow
        u = np.array(f["u"])
        c = np.array(f["c"])
        fig, ax = plt.subplots(figsize=(10, 1.8))
        cax = ax.pcolormesh(
            x[::xstep, ::zstep],
            z[::xstep, ::zstep],
            u[::xstep, ::zstep],
            cmap=cmap,
            shading="gouraud",
        )
        ax.set_aspect("equal", adjustable="box")
        divider = make_axes_locatable(ax)
        cbax = divider.append_axes("right", size="2%", pad=0.05)
        ax.set_xlabel("$x$ (m)")
        ax.set_ylabel("$z$ (m)")
        fig.colorbar(cax, cax=cbax, label="$u$ (m/s)")
        plt.tight_layout()


        fig, ax = plt.subplots(figsize=(10, 1.8))
        cax = ax.pcolormesh(
            x[::xstep, ::zstep],
            z[::xstep, ::zstep],
            c[::xstep, ::zstep],
            cmap=cmap,
            shading="gouraud",
        )
        ax.set_aspect("equal", adjustable="box")
        divider = make_axes_locatable(ax)
        cbax = divider.append_axes("right", size="2%", pad=0.05)
        ax.set_xlabel("$x$ (m)")
        ax.set_ylabel("$z$ (m)")
        fig.colorbar(cax, cax=cbax, label="$c$ (m/s)")
        plt.tight_layout()
        return u,x,z
