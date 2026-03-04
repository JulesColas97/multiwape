# setup.py
from setuptools import setup, find_packages
import os
import stat
from setuptools.command.install import install

class EnsurePermissions(install):
    def run(self):
        install.run(self)
        # Ensure the binary is executable after installation
        for output in self.get_outputs():
            if output.endswith('2D_WAPE'):
                st = os.stat(output)
                os.chmod(output, st.st_mode | stat.S_IEXEC)


setup(name="prepost",
      packages=["prepost"],
      python_requires=">=3.11",
      install_requires=[
        "cattrs==25.3.0",
        "dash==3.3.0",
        "dash-bootstrap-components==2.0.4",
        "floris==4.5",
        "h5py==3.15.0",
        "joblib==1.5.3",
        "matplotlib==3.10.7",
        "numpy==2.3.3",
        "pandas==2.3.3",
        "plotly==6.5.0",
        "pydoc-markdown==4.8.2",
        "pyvista==0.46.5",
        "PyQt5==5.15.11",
        "PyYAML==6.0.3",
        "h5netcdf==1.7.3",
        "scipy==1.16.2",
        "typer==0.21.1",
        "func_timeout==4.3.5",
          ],
)
