import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import sys
from matplotlib import rcParams

# 参数：文件地址、年、月
path = sys.argv[1]
path2 = path + '/D_division'
startyear = int(sys.argv[2])
startmonth = int(sys.argv[3])
endyear = int(sys.argv[4])
endmonth = int(sys.argv[5])

# 构建从startyear-startmonth到endyear-endmonth的年月列表
arg_list = []
while True:
    if startyear == endyear and startmonth == endmonth:
        break
    if startmonth != 12:
        arg_list.append([str(startyear), str(startmonth).zfill(2), str(startyear), str((startmonth + 1) % 12 or 12).zfill(2)])
    else:
        arg_list.append([str(startyear), str(startmonth).zfill(2), str(startyear + 1), '01'])
    startmonth += 1
    if startmonth == 13:
        startyear += 1
        startmonth = 1

# 保存每次支系相同的比例
year_month = []
lineage_same_ratio = []
# 是否为第一次动态划分
flag = 0
for arg1, arg2, arg3, arg4 in arg_list:
    # 存入年月
    year_month.append(f'{arg3}-{arg4}')
    if flag:
        sequence_lineage_cache = pd.read_csv(f'{path}/{arg1}_{arg2}/sequence_lineage.csv')
    else:
        sequence_lineage_cache = pd.read_csv(f'{path}/{arg1}_{arg2}/sequence_lineage_ontology.csv')

    sequence_lineage_new = pd.read_csv(f'{path2}/{arg1}_{arg2}--{arg3}_{arg4}/sequence_lineage.csv')

    # 按照lineage进行groupby，统计每个lineage的序列数量
    lineage_num_cache = sequence_lineage_cache.groupby('lineage').count()
    lineage_num_new = sequence_lineage_new.groupby('lineage').count()

    seq_cache = set(sequence_lineage_cache['sequence'])
    seq_new = set(sequence_lineage_new['sequence'])

    sequence_lineage_cache_dict = dict(zip(sequence_lineage_cache['sequence'], sequence_lineage_cache['lineage']))
    sequence_lineage_new_dict = dict(zip(sequence_lineage_new['sequence'], sequence_lineage_new['lineage']))

    # 列： sequence  lineage
    total_sequence_num = 0 # 总序列数
    diff_sequence_lineage_num = 0 # lineage不同的序列数

    for seq in seq_cache:
        if seq in seq_new:
            total_sequence_num += 1
            if sequence_lineage_cache_dict[seq] != sequence_lineage_new_dict[seq]:
                diff_sequence_lineage_num += 1

    print(f">>>{arg3}年{arg4}月<<<")
    print("统计序列数：", total_sequence_num)
    print("lineage相同的序列比例：{:.2f}%".format((total_sequence_num - diff_sequence_lineage_num) / total_sequence_num * 100))
    
    # 存入lineage相同的比例
    lineage_same_ratio.append((total_sequence_num - diff_sequence_lineage_num) / total_sequence_num)
    flag += 1

lineage_same_ratio_percent = [ratio * 100 for ratio in lineage_same_ratio]
# 输出平均比例、最高比例、最低比例
average_ratio = np.mean(lineage_same_ratio_percent)
max_ratio = np.max(lineage_same_ratio_percent)
min_ratio = np.min(lineage_same_ratio_percent)

print(f'>>平均比例: {average_ratio:.2f}%')
print(f'>>最高比例: {max_ratio:.2f}%')
print(f'>>最低比例: {min_ratio:.2f}%')
# # 使用年月数据和lineage相同的比例数据画图(横坐标为年月，纵坐标为lineage相同的百分比)
# fig, ax = plt.subplots()
# ax.plot(year_month, lineage_same_ratio, marker='o')
# ax.xaxis.set_major_locator(ticker.MultipleLocator(1))
# plt.xticks(rotation=45)
# plt.xlabel('Time')
# plt.ylabel('Percentage of Same Lineage')
# # 设置y轴范围
# plt.ylim(0.5, 1)
# plt.title('Year and Lineage Percentage Relationship')
# plt.tight_layout()
# # plt.show()
# # 保存图片
# fig.savefig(f'{path2}/lineage_same_ratio.png')
# fig.savefig(f'{path2}/lineage_same_ratio.pdf', format='pdf', bbox_inches='tight')


fig, ax = plt.subplots()
ax.plot(year_month, lineage_same_ratio, marker='o', color='blue', markersize=6, label='Lineage Same Ratio')
ax.grid(True)
ax.xaxis.set_major_locator(ticker.MultipleLocator(1))
min_ratio = min(lineage_same_ratio)
max_ratio = max(lineage_same_ratio)
padding = (max_ratio - min_ratio) * 0.5
ax.set_ylim(min_ratio - padding, max_ratio + padding)

plt.xticks(rotation=45)
plt.xlabel('Time', fontsize=12)
plt.ylabel('Percentage of Same Lineage', fontsize=12)
plt.title('Year and Lineage Percentage Relationship', fontsize=14)
ax.legend()
plt.tight_layout()

fig.savefig(f'{path2}/lineage_same_ratio.png', dpi=300)
fig.savefig(f'{path2}/lineage_same_ratio.pdf', format='pdf', bbox_inches='tight')