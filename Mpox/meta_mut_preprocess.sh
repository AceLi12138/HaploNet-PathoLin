#!/bin/bash
#PBS -q core40
#PBS -l nodes=1:ppn=10,mem=40gb,walltime=200:00:00
#PBS -e /p300s/apod/lihy/dy_data/rubish/err.out
#PBS -o /p300s/apod/lihy/dy_data/rubish/std.out
#HSCHED -s hschedd
. ~/.bash_profile
conda activate D_division
cd Mpox

python data_process/meta_process_24.py
bash data_process/mut_filter.sh