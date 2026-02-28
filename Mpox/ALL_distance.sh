#!/bin/sh
#PBS -q core40
#PBS -l nodes=1:ppn=4,mem=40gb,walltime=96:00:00
#PBS -e /p300s/apod/lihy/dy_data/rubish/err.out
#PBS -o /p300s/apod/lihy/dy_data/rubish/std.out
#HSCHED -s hschedd

. ~/.bash_profile
conda activate D_division
cd Mpox

# 簇内距离
python compute_dis/inside_lineage_distance_mpox_v2.py >log/run_ind.log 2>&1

# 簇间距离
python compute_dis/outside_lineage_distance_mpox_v3.py >log/run_otd.log 2>&1

# 综合考量
python compute_dis/InAndOut_lineage_distance_mpox.py >log/run_iod.log 2>&1