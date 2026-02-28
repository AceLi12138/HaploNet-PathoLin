#!/bin/sh
#PBS -q core24
#PBS -l nodes=1:ppn=4,mem=30gb,walltime=96:00:00
#PBS -e /p300s/apod/lihy/dy_data/rubish/err.out
#PBS -o /p300s/apod/lihy/dy_data/rubish/std.out
#HSCHED -s hschedd

. ~/.bash_profile
conda activate D_division
# 修改为自己的路径
cd COVID-19

python data_process/meta_process_24.py meta_and_mut . >log/run.log 2>&1
