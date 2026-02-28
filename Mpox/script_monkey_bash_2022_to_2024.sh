#!/bin/bash
#PBS -q core40
#PBS -l nodes=1:ppn=10,mem=40gb,walltime=200:00:00
#PBS -e /p300s/apod/lihy/dy_data/rubish/err.out
#PBS -o /p300s/apod/lihy/dy_data/rubish/std.out
#HSCHED -s hschedd
. ~/.bash_profile
conda activate D_division
cd Mpox

# 循环从2022年01月到2023年12月
for (( year=2022; year<=2023; year++ )); do
    for (( month=1; month<=12; month++ )); do
        # 格式化月份为两位数，例如01、02等
        month_formatted=$(printf "%02d" $month)

        # 构建输入参数和文件夹路径
        input_dir="."
        output_dir="${year}_${month_formatted}"

        # 运行脚本
        bash static_div/script_monkey_mcan.sh $input_dir $output_dir $year $month_formatted
    done
done


# 循环从2024年1月到11月
for (( month=1; month<=11; month++ )); do
    # 格式化月份为两位数，例如01、02等
    month_formatted=$(printf "%02d" $month)

    # 构建输入参数和文件夹路径
    input_dir="."
    output_dir="2024_${month_formatted}"

    # 运行脚本
    bash static_div/script_monkey_mcan.sh $input_dir $output_dir 2024 $month_formatted
done


# bash /p300s/apod/lihy/dy_data/monkey/script_Division_2022_to_2024.sh
# bash ALL_distance.sh
