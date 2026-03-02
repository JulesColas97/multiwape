#!/bin/bash

# (exemples boucles for)
# boucle for: for tt in {i1..iend..step}; do
# frequences=( 600 700 )
# for freq in ${frequences[@]}; do

balise=$(( 2 ))
case=B$balise 
for tt in {7..32..1}; do  # {3..37..1}
#tt=$(( 30 )) 
# for freq in {600..2600..50}; do  # {600..2600..50}
# freq=$(( 1050 ))
frequences=( 1100 2200 )
for freq in ${frequences[@]}; do

sed -i "s/#SBATCH --job-name=.*/#SBATCH --job-name=$case\_$tt\_$freq/g" launch.sh #remplace ce texte apres (#SBATCH --job-name=.*) dans le fichier launch
sed -i "s/#SBATCH --output=.*/#SBATCH --output=outcomes\/$case\_$tt\_$freq.out/g" launch.sh
sed -i "s/#SBATCH --error=.*/#SBATCH --error=outcomes\/$case\_$tt\_$freq.err/g" launch.sh

ncpus=$(( 1 ))
memoire=$(( 10*freq+10 )) # memoire allouee: (1) freq*freq/160+2000 (2) freq*freq/100+4000
hours=$(( freq/24-12 )) # temps alloue: (1) 20*freq*freq/800000+1 (2) 30*freq*freq/800000+1
sed -i "s/#SBATCH --cpus-per-task=.*/#SBATCH --cpus-per-task=$ncpus/g" launch.sh
sed -i "s/#SBATCH --mem=.*/#SBATCH --mem=$memoire/g" launch.sh
sed -i "s/#SBATCH --time=.*/#SBATCH --time=$hours:00:00/g" launch.sh

sed -i "s/matlab.*/matlab  -nosplash -nodesktop -noFigureWindows -r \"try; run(\'func\_ED\_V16($balise,1000,2,$tt,$freq)\'); catch ME; save(\'outcomes\/fail\_B$balise\_$tt\_$freq.mat\',\'ME\'); end; quit\"/g" launch.sh

echo "balise:$balise, tt:$tt, freq:$freq submitted"	# affiche tt dans le terminal

sbatch launch.sh

done
done


