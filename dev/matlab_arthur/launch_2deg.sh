#!/bin/bash
#
#SBATCH --job-name=B1_97_2200
#
#SBATCH --output=outcomes/B1_97_2200.out
#SBATCH --error=outcomes/B1_97_2200.err
#SBATCH --mail-user=arthur.guibard@ec-lyon.fr
#SBATCH --mail-type=ALL
#
#SBATCH --partition=skylake #,cascade,haswell #partition name
#SBATCH --nodes=1   
#SBATCH --cpus-per-task=1
#SBATCH --mem=20000
#SBATCH --time=50:00:00

module purge
export MODULEPATH=/softs/eb/common/modules/all:$MODULEPATH
module load MATLAB/2017a 

# Create a temporary directory
WORKDIR=run-$SLURM_JOB_ID
mkdir -p ${WORKDIR}

# func_ED_V17(numpos,r_max,d_Theta,tt,freq)
matlab  -nosplash -nodesktop -noFigureWindows -r "try; run('func_ED_V17_2deg(1,1000,2,97,2200)'); catch ME; save('outcomes/fail_B1_97_2200.mat','ME'); end; quit"

# ls -l 

# Suppress the temporary directory
rm -fr ${WORKDIR} 


