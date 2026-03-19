import numpy as np
import os 
import shutil

# Defineparameter names and (min, max) ranges
#------------------------------------------------------------------------------
params = {
    "frequencies": [50, 100, 200, 400, 800, 1000, 1500, 2000],
}

# Convert to a list of dictionaries
# param_names = "frequencies"
# samples = [50, 100, 200, 400, 800, 1000, 1500, 2000]
param_names = "Lz"
samples = [50, 75, 100, 125, 150, 200, 250, 300]



simulation_list = [dict([(param_names, s)]) for s in samples]

# write input files 
#------------------------------------------------------------------------------
template_path = "input_template.nml"
with open(template_path, "r") as f:
    nml_template = f.read()

os.makedirs("simulations", exist_ok=True)

for i, params in enumerate(simulation_list):
    # Add a run_id for tracking inside the file
    params['case_name'] = f"c{i:03d}"
    
    # Generate the file content
    file_content = nml_template.format(**params)
    
    # Write to a new file
    os.makedirs(f"simulations/{i:03d}", exist_ok=True)
    output_filename = f"simulations/{i:03d}/input.nml"
    with open(output_filename, "w") as f:
        f.write(file_content)


# copy the 2D_WAPE executable and create batch file to run the simulation 
#------------------------------------------------------------------------------
directory = os.getcwd()
src_path = "./2D_WAPE"

with open(directory + '/run.sh', 'w') as f:
    f.write("#!/bin/zsh\n")
    for i in range(len(simulation_list)):
        f.write(f"cd simulations/{i:03d}/ \n")
        f.write("time ./2D_WAPE > out.out\n")
        f.write("cd ../../ \n")
        shutil.copy(src_path, f"{directory}/simulations/{i:03d}/2D_WAPE")
f.close()
