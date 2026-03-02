#!/bin/bash
#
#SBATCH --job-name=B1_256_1100
#
#SBATCH --output=outcomes/B1_256_1100.out
#SBATCH --error=outcomes/B1_256_1100.err
#SBATCH --mail-user=arthur.guibard@ec-lyon.fr
#SBATCH --mail-type=ALL
#
#SBATCH --partition=skylake #,cascade,haswell #partition name
#SBATCH --nodes=1   
#SBATCH --cpus-per-task=1
#SBATCH --mem=5500
#SBATCH --time=4:00:00

module purge
export MODULEPATH=/softs/eb/common/modules/all:$MODULEPATH
module load MATLAB/2017a 

# Create a temporary directory
WORKDIR=run-$SLURM_JOB_ID
mkdir -p ${WORKDIR}

# func_ED_V17(numpos,r_max,d_Theta,tt,freq)
matlab  -nosplash -nodesktop -noFigureWindows -r "try; run('func_ED_V17(1,1000,10,256,1100)'); catch ME; save('outcomes/fail_B1_256_1100.mat','ME'); end; quit"

# ls -l 

# Suppress the temporary directory
rm -fr ${WORKDIR} 


