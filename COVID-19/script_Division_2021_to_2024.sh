#!/bin/sh
#PBS -q q512G
#PBS -l nodes=1:ppn=1,mem=110gb,walltime=96:00:00
#PBS -e /p300s/apod/lihy/dy_data/rubish/err.out
#PBS -o /p300s/apod/lihy/dy_data/rubish/std.out
#HSCHED -s hschedd

. ~/.bash_profile
conda activate D_division
cd COVID-19

generate_month_ranges() {
    local start_year=$1
    local start_month=$2
    local end_year=$3
    local end_month=$4
    local ranges=()

    local current_year=$start_year
    local current_month=$start_month
    local division=0

    while [[ $current_year -lt $end_year || ($current_year -eq $end_year && $current_month -lt $end_month) ]]; do
        next_year=$current_year
        next_month=$((current_month + 1))
        if [[ $next_month -gt 12 ]]; then
            next_month=1
            next_year=$((current_year + 1))
        fi
        ranges+=("$current_year $(printf "%02d" $current_month) $next_year $(printf "%02d" $next_month) $division")
        current_year=$next_year
        current_month=$next_month
        division=1  # 从第二次循环开始，division 设置为 1
    done

    echo "${ranges[@]}"
}

# 生成2021年01月到2024年11月的月份范围数组
month_ranges=($(generate_month_ranges 2021 01 2024 11))

# 将 month_ranges 数组每五个元素组成一个新数组
new_arrays=()
temp_array=()
count=0

for range in "${month_ranges[@]}"; do
    temp_array+=("$range")
    count=$((count + 1))
    if [[ $count -eq 5 ]]; then
        new_arrays+=("$(IFS=' '; echo "${temp_array[*]}")")
        temp_array=()
        count=0
    fi
done
# 如果 temp_array 中还有剩余的元素，将它们添加到 new_arrays 中
if [[ ${#temp_array[@]} -ne 0 ]]; then
    new_arrays+=("(${temp_array[@]})")
fi


# 定义一个函数来执行Python脚本
run_python_script() {
    local start_year=$1
    local start_month=$2
    local end_year=$3
    local end_month=$4
    local division=$5

    python dynamic_div/D_division_newname_v9.py "$start_year" "$start_month" "$end_year" "$end_month" "$division" > "log/run_dd_${start_year}_${start_month}-${end_year}_${end_month}.log" 2>&1
}

# 遍历 new_arrays 数组并调用函数
for new_array in "${new_arrays[@]}"; do
    # 打印当前的 new_array
    echo "Processing new array: $new_array"
    # 将 new_array 拆分为范围
    read -r start_year start_month end_year end_month division <<< "$new_array"
    # 调用函数
    run_python_script "$start_year" "$start_month" "$end_year" "$end_month" "$division"
done

# 执行最终的Python脚本
python ../Division_compare.py Static_division 2021 01 2024 11 > "log/run_dc_$(date +"%m-%d").log" 2>&1

# 计算熵
# 这里并未设置参数去调整计算哪个时间段的熵，需要根据具体需求在代码中进行调整
python entropy/entropy_lineage_size_v8.py >"log/run_et.log" 2>&1

