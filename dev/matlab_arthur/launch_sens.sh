#!/bin/bash
#
#SBATCH --job-name=s_34_2200
#
#SBATCH --output=outcomes/s_34_2200.out
#SBATCH --error=outcomes/s_34_2200.err
#SBATCH --mail-user=arthur.guibard@ec-lyon.fr
#SBATCH --mail-type=ALL
#
#SBATCH --partition=skylake,cascade #,haswell #partition name
#SBATCH --nodes=1   
#SBATCH --cpus-per-task=1
#SBATCH --mem=120000
#SBATCH --time=30:00:00

module purge
export MODULEPATH=/softs/eb/common/modules/all:$MODULEPATH
module load MATLAB/2017a 

# Create a temporary directory
WORKDIR=run-$SLURM_JOB_ID
mkdir -p ${WORKDIR}

# func_ED_V18_sens(tt,r_max,d_Theta,freq)
matlab  -nosplash -nodesktop -noFigureWindows -r "try; run('func_ED_V18_sens(34,1000,10,2200)'); catch ME; save('outcomes/fail_34_2200.mat','ME'); end; quit"

# ls -l 

# Suppress the temporary directory
rm -fr ${WORKDIR} 


