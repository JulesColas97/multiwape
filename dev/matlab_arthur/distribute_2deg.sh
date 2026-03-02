#!/bin/bash

# (exemples boucles for)
# boucle for: for tt in {i1..iend..step}; do
# frequences=( 600 700 )
# for freq in ${frequences[@]}; do

balise=$(( 1 ))
case=B$balise 

#tts=(27 97)
#for tt in ${tts[@]}; do

# for tt in {201..256..1}; do  # {1..256..1}
tt=$(( 97 ))
dtheta=$(( 2 ))
# for freq in {600..2600..50}; do  # {600..2600..50}
freq=$(( 2200 ))
# frequences=( 1100 2200 )
#for freq in ${frequences[@]}; do

sed -i "s/#SBATCH --job-name=.*/#SBATCH --job-name=$case\_$tt\_$freq/g" launch_2deg.sh #remplace ce texte apres (#SBATCH --job-name=.*) dans le fichier launch
sed -i "s/#SBATCH --output=.*/#SBATCH --output=outcomes\/$case\_$tt\_$freq.out/g" launch_2deg.sh
sed -i "s/#SBATCH --error=.*/#SBATCH --error=outcomes\/$case\_$tt\_$freq.err/g" launch_2deg.sh

ncpus=$(( 1 ))
memoire=$(( 20000 )) #memoire allouee: 5*freq (10deg), 10*freq (1) freq*freq/160+2000 (2) freq*freq/100+4000
hours=$(( 50 )) # temps alloue: 4 (10deg), (attention min 400Hz) freq/24-12 (1) 20*freq*freq/800000+1 (2) 30*freq*freq/800000+1
sed -i "s/#SBATCH --cpus-per-task=.*/#SBATCH --cpus-per-task=$ncpus/g" launch_2deg.sh
sed -i "s/#SBATCH --mem=.*/#SBATCH --mem=$memoire/g" launch_2deg.sh
sed -i "s/#SBATCH --time=.*/#SBATCH --time=$hours:00:00/g" launch_2deg.sh

sed -i "s/matlab.*/matlab  -nosplash -nodesktop -noFigureWindows -r \"try; run(\'func\_ED\_V17\_2deg($balise,1000,$dtheta,$tt,$freq)\'); catch ME; save(\'outcomes\/fail\_B$balise\_$tt\_$freq.mat\',\'ME\'); end; quit\"/g" launch_2deg.sh

echo "balise:$balise, tt:$tt, freq:$freq submitted"	# affiche tt dans le terminal


sbatch launch_2deg.sh

#done
#done


