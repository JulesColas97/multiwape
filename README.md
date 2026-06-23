# multiwape
impelmentation of several 2D parabolic equation methods for outdoor sound propagatiob

# installation 

Prerequy :
python 3.11, HDF5, fortran compiler (gcc, gfortran)

## EDITATBLE installation 
    Allow for modification of the Fortran code, and python code on the fly. 

pyenv local 3.11

python -m venv venv 


Need some specific gardrale:
first install meson, meson-python, ninja:

pip install --upgrade meson-python meson ninja


then need to install the package withe specific option :

 pip install --no-build-isolation -e .

## General instalation 

general installation is easyer: 

pip install . 

allow to use the fortran code and python function but without modification 

---

# multiwape

Implementation of several 2D parabolic equation methods for outdoor sound propagation.

---

## Prerequisites

Before installing `multiwape`, your system must have Python 3.11 and the required native system libraries/compilers installed.

| Requirement | Description | Installation Link / Command |
| --- | --- | --- |
| **Python 3.11** | Managed via `pyenv` for version control | [pyenv Installation Guide](https://www.google.com/search?q=https://github.com/pyenv/pyenv%23installation) |
| **GFortran** | GNU Fortran compiler (`gcc`) | [GFortran Binaries & Setup](https://gcc.gnu.org/wiki/GFortranBinaries) <br>

<br> *Ubuntu:* `sudo apt install gfortran` |
| **HDF5 Libraries** | Core data storage dependency | [HDF5 Official Downloads](https://www.hdfgroup.org/downloads/hdf5/) <br>

<br> *Ubuntu:* `sudo apt install libhdf5-dev` |
| **pip** | Python Package Installer | [pip Installation Docs](https://pip.pypa.io/en/stable/installation/) |

---

## Environment Setup

First, navigate to your cloned `multiwape` project directory, lock your Python version, and create a localized virtual environment:

```bash
# Set local directory to use Python 3.11
pyenv local 3.11.13

# Create a clean virtual environment
python -m venv venv

# Activate the virtual environment
source venv/bin/activate

```

---

## Installation Options

Choose **one** of the two deployment methods below depending on your development needs:

### Option 1: Editable Installation 

> **Best for:** Actively modifying the Fortran source code or Python scripts on the fly without needing to re-install every time you save.

Because this build environment bypasses standard isolation to track active file changes, you must pre-install the compiler toolchain dependencies natively inside your virtual environment first:

```bash
# 1. Install persistent backend build tools
pip install --upgrade meson-python meson ninja flit_core

# 2. Compile and link the package in editable mode
pip install --no-build-isolation -e .

```

### Option 2: General Installation (For Users)

> **Best for:** Simply running simulations and using the package's Python functions without making any custom updates to the code base.

A general installation automatically isolates the compilation context, making it cleaner and easier to run:

```bash
pip install .

```

---

## 🔍 Verifying the Installation

Once completed, verify that the package and its accompanying binary launcher are accessible by running:

```bash
wape

```

it should run the fortran code and return the following error:

```
 read parameters
 Using input file: input.nml
 File does not exists... stopping
```



