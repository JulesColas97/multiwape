project('wape_project', 'fortran',
  version: '0.1.0',
  default_options: ['default_library=static', 'optimization=3']
)

# Initialize the python module
py = import('python').find_installation(pure: false)

# 1. Look for HDF5 dependency automatically (replaces manual INC/LIB variables)
hdf5_dep = dependency('hdf5', language: 'fortran', required: true)

# 2. Define Fortran source files in order of module dependencies
fortran_sources = files(
  'src/piecewape/types.f90',
  'src/piecewape/bspline_kinds_module.f90',
  'src/piecewape/bspline_sub_module.f90',
  'src/piecewape/interpo.f90',
  'src/piecewape/2D_interpolation.f90',
  'src/piecewape/2D_splibe_interpolation.f90',
  'src/piecewape/1D_interpolation.f90',
  'src/piecewape/real_interpoland.f90',
  'src/piecewape/lapack.f90',
  'src/piecewape/utils.f90',
  'src/piecewape/geometry_utils.f90',
  'src/piecewape/types_splines.f90',
  'src/piecewape/splines.f90',
  'src/piecewape/read_write.f90',
  'src/piecewape/init_mesh.f90',
  'src/piecewape/init_flow.f90',
  'src/piecewape/impedance_model.f90',
  'src/piecewape/simple_wape.f90',
  'src/piecewape/wape.f90',
  'src/piecewape/pwape.f90',
  'src/piecewape/gtpe.f90',
  'src/piecewape/main.f90'
)

# 3. Compile the executable
wape_exe = executable('2D_WAPE',
  fortran_sources,
  dependencies: hdf5_dep,
  install: true,
  install_dir: py.get_install_dir() / 'prepost' / 'bin' # Places binary inside the python folder
)

py.install_sources(
  install_subdir('src/prepost'),
  strip_directory: true,  # Installs the contents inside site-packages/prepost/
  subdir: 'prepost'
)

