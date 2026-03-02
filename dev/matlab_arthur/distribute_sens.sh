#!/bin/bash

# (exemples boucles for)
# boucle for: for tt in {i1..iend..step}; do
# frequences=( 600 700 )
# for freq in ${frequences[@]}; do

case=s

 tt=$(( 34 )) 
# for tt in {1..39..1}; do
#tts=( 34 35 37)
#for tt in ${tts[@]}; do

dtheta=$(( 10 ))
freq=$(( 2200 ))

# frequences=( 1100 2200 )
#for freq in ${frequences[@]}; do

sed -i "s/#SBATCH --job-name=.*/#SBATCH --job-name=$case\_$tt\_$freq/g" launch_sens.sh #remplace ce texte apres (#SBATCH --job-name=.*) dans le fichier launch
sed -i "s/#SBATCH --output=.*/#SBATCH --output=outcomes\/$case\_$tt\_$freq.out/g" launch_sens.sh
sed -i "s/#SBATCH --error=.*/#SBATCH --error=outcomes\/$case\_$tt\_$freq.err/g" launch_sens.sh

ncpus=$(( 1 ))
memoire=$(( 120000 )) # memoire
hours=$(( 30 )) # temps alloue (15h 1100Hz)  (30h: 2200Hz)
sed -i "s/#SBATCH --cpus-per-task=.*/#SBATCH --cpus-per-task=$ncpus/g" launch_sens.sh
sed -i "s/#SBATCH --mem=.*/#SBATCH --mem=$memoire/g" launch_sens.sh
sed -i "s/#SBATCH --time=.*/#SBATCH --time=$hours:00:00/g" launch_sens.sh

sed -i "s/matlab.*/matlab  -nosplash -nodesktop -noFigureWindows -r \"try; run(\'func\_ED\_V18\_sens($tt,1000,$dtheta,$freq)\'); catch ME; save(\'outcomes\/fail\_$tt\_$freq.mat\',\'ME\'); end; quit\"/g" launch_sens.sh

echo "cas:$tt, freq:$freq submitted"	# affiche tt dans le terminal

sbatch launch_sens.sh

# done
# done


