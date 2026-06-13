#!/bin/bash
#PBS -N submit.sh
#PBS -l nodes=1:ppn=40
#PBS -q cpu-debug
#PBS -l mem=350gb
cd $PBS_O_WORKDIR
module load codes/matlab-2020
matlab -nodisplay -nodesktop -noplash -r "run /home/2021RCH2003/iitd/rsquare/Main2.m"
#time -p matlab -logfile matlab.log -batch Main2
