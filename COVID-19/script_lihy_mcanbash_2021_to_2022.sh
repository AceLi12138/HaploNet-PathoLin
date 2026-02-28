#!/bin/bash
#PBS -q q512G
#PBS -l nodes=1:ppn=10,mem=90gb,walltime=200:00:00
#PBS -e /p300s/apod/lihy/dy_data/rubish/err.out
#PBS -o /p300s/apod/lihy/dy_data/rubish/std.out
#HSCHED -s hschedd
. ~/.bash_profile
conda activate D_division
cd COVID-19

# 循环从2021年01月到2022年12月
for (( year=2021; year<=2022; year++ )); do
    for (( month=1; month<=12; month++ )); do
        # 格式化月份为两位数，例如01、02等
        month_formatted=$(printf "%02d" $month)

        # 构建输入参数和文件夹路径
        input_dir="."
        output_dir="./${year}_${month_formatted}"

        # 运行脚本
        bash static_div/script_lihy_mcan.sh $input_dir $output_dir $year $month_formatted
    done
done

