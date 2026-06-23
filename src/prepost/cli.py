import os
import sys
import subprocess
from importlib.resources import files

def main():
    # 1. Locate the compiled Fortran binary inside the package
    binary_path = str(files('prepost').joinpath('scripts/2D_WAPE'))
    
    if not os.path.exists(binary_path):
        print(f"Error: Binary not found at {binary_path}", file=sys.stderr)
        sys.exit(1)
        
    # 2. Pass all terminal arguments directly to the Fortran executable
    # e.g., 'run_2d_wape --some-flag' passes arguments seamlessly
    result = subprocess.run([binary_path] + sys.argv[1:])
    sys.exit(result.returncode)
