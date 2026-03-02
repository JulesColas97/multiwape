#!/bin/bash

for i in {720506..720526}  # {720485..720505},{720463..720483}, {717216..717256}, {716048..716058}, {716100..716140}, {713162..713202}
do
seff ${i} |grep 'Memory Utilized' > seff_${i}.out
done

cat *.out > seff_all.out

mv -f seff_all.out seff_b3_27_30dB.txt

rm *.out 

