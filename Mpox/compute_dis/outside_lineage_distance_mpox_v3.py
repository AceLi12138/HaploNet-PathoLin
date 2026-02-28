'''
mpox版本
这里没有target和source的直接关系文件

指标：根据source和target计算团簇间距离（分析变异最小距离）
V3:加入了判断两个分布是否有显著差异的检验
'''

import pandas as pd
import os
from collections import Counter
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import scipy.stats as stats

# 位点中不在851-196355（猴痘变异有效范围）这个范围内的突变去除
def refine_snp(lineage_snp_dict):
    new_lineage_snp_dict = {}
    for key in lineage_snp_dict:
        new_lineage_snp_dict[key] = [
            i for i in lineage_snp_dict[key]
            if '(' in i and i.split('(')[0].isdigit() and 851 <= int(i.split('(')[0]) <= 196355
        ]
    return new_lineage_snp_dict

# 获取支系共性突变
def common_snp(lineage_sequence_dict, lineage_snp_dict):
    common_snp_dict = {}
    for key in lineage_snp_dict:
        # 统计每个SNP的出现次数
        snp_count = Counter(lineage_snp_dict[key])
        # 保留出现次数大于等于60%的SNP
        common_snp_dict[key] = [snp for snp in snp_count if snp_count[snp] / len(lineage_sequence_dict[key]) >= 0.6 ]
    return common_snp_dict

# 使用Jaccard系数计算两个序列的距离
def jaccard_distance(seq1, seq2):
    seq1 = set(seq1)
    seq2 = set(seq2)
    if len(seq1 | seq2) == 0:
        return 0
    return 1 - len(seq1 & seq2) / len(seq1 | seq2)

# 判断是否有父支系
def has_parent(lineage):
    # 使用空格划分lineage，如果长度小于等于1，则没有父支系
    if len(lineage.split()) <= 1:
        return None
    else:
        # 如果长度大于1，判断其第二个元素用'.'划分后的长度是否大于2
        # 若长度大于2，则有父支系；否则没有父支系
        if len(lineage.split()[1].split('.')) > 2:
            # 返回其父支系，去除最后一个'.'及后续的内容
            # 还需要拼接用空格划分的第一部分 lineage.split()[0]
            return lineage.split()[0] + ' ' + '.'.join(lineage.split()[1].split('.')[:-1])
        else:
            return None

# 支系间距离函数
def compute_lineage_distance(lineage_common_snp_dict, lineage_link=None):
    lin_link = []
    lineage_distance = []
    edge_num = 0
    loss_num = 0
    if lineage_link is None:
        for lin1 in lineage_common_snp_dict:
            if has_parent(lin1) is not None:
                lin2 = has_parent(lin1)
                if lin2 in lineage_common_snp_dict:
                    edge_num += 1
                    distance = jaccard_distance(lineage_common_snp_dict[lin1], lineage_common_snp_dict[lin2])
                    lin_link.append((lin1, lin2, distance))
                    lineage_distance.append(distance)
                else:
                    loss_num += 1
    else:
        for lin1 in lineage_common_snp_dict:
            if lin1 in lineage_link:
                lin2 = lineage_link[lin1]
                if lin2 in lineage_common_snp_dict:
                    edge_num +=1
                    distance = jaccard_distance(lineage_common_snp_dict[lin1], lineage_common_snp_dict[lin2])
                    lin_link.append((lin1, lin2, distance))
                    lineage_distance.append(distance)
                else:
                    loss_num += 1
    return lin_link, lineage_distance, edge_num, loss_num

if __name__ == '__main__':
    path_input = '/p300s/apod/lihy/dy_data/monkey'
    path_input_el = '/p300s/apod/lihy/dy_data/monkey/Static_division/D_division/2024_10--2024_11'
    path_output = '/p300s/apod/lihy/dy_data/monkey/Static_division/Outside_Lineage_Distance'

    if not os.path.exists(path_output):
        os.makedirs(path_output)

    # 读取文件中的link_lineage_final_cache.csv
    lineage_link = pd.read_csv(path_input_el + '/link_lineage_final_cache.csv')
    # 创建link字典
    lineage_link = dict(lineage_link[['target_lineage', 'source_lineage']].values)

    # Step 1: 获取序列与支系的关系
    meta = pd.read_csv(f'{path_input}/meta_total.txt', sep='\t')
    sequence_lineage = pd.read_csv(f'{path_input_el}/sequence_lineage.csv')
    sequence_lineage.columns = ['sequence', 'new_lineage']
    sequence_lineage = sequence_lineage.merge(meta[['acc_version', 'clade']], left_on='sequence', right_on='acc_version', how='left')
    sequence_lineage = sequence_lineage.rename(columns={'clade': 'pango'})
    lineage_set = set(sequence_lineage['new_lineage'])
    pango_set = set(sequence_lineage['pango'])
    sequence_lineage_dict = dict(sequence_lineage[['sequence', 'new_lineage']].values)
    sequence_pango_dict = dict(sequence_lineage[['sequence', 'pango']].values)
    lineage_sequence_dict = sequence_lineage.groupby('new_lineage')['sequence'].apply(list).to_dict()
    pango_sequence_dict = sequence_lineage.groupby('pango')['sequence'].apply(list).to_dict()
    
    # Step 2: 序列变异信息获取及处理
    mut = pd.DataFrame(columns=['col1', 'col2', 'col3'])
    chunksize = 10 ** 6
    for chunk in pd.read_csv(f'{path_input}/Mutation.txt', sep='\t', names=['col1', 'col2', 'col3'], chunksize=chunksize):
        chunk['col3'] = chunk['col3'].fillna('').str.split(';')
        mut = pd.concat([mut, chunk])
    sequence_lineage = sequence_lineage.merge(mut[['col2', 'col3']], left_on='sequence', right_on='col2', how='left')
    sequence_lineage = sequence_lineage.rename(columns={'col3': 'Mutation'})
    sequence_snp_dict = dict(sequence_lineage[['sequence', 'Mutation']].values)
    lineage_snp_dict = sequence_lineage.groupby('new_lineage')['Mutation'].apply(lambda x: [snp for sublist in x for snp in sublist]).to_dict()
    pango_snp_dict = sequence_lineage.groupby('pango')['Mutation'].apply(lambda x: [snp for sublist in x for snp in sublist]).to_dict()
    sequence_snp_dict = refine_snp(sequence_snp_dict)
    lineage_snp_dict = refine_snp(lineage_snp_dict)
    pango_snp_dict = refine_snp(pango_snp_dict)

    # Step 3: 支系共性突变（>=60%）
    lineage_common_snp_dict = common_snp(lineage_sequence_dict, lineage_snp_dict)
    pango_common_snp_dict = common_snp(pango_sequence_dict, pango_snp_dict)

    # Step 4: 计算source和target的距离（pangolin需要找父子关系）
    lin_link, lineage_distance, lineage_edge_num, lineage_loss_num = compute_lineage_distance(lineage_common_snp_dict, lineage_link)
    pan_link, pango_distance, pango_edge_num, pango_loss_num = compute_lineage_distance(pango_common_snp_dict)
    # 保存距离数据到输出目录
    pd.DataFrame(lin_link, columns=['target', 'source', 'distance']).astype({'target': str, 'source': str, 'distance': float}).to_csv(f"{path_output}/lineage_link_distance.csv", index=False)
    pd.DataFrame(pan_link, columns=['target', 'source', 'distance']).astype({'target': str, 'source': str, 'distance': float}).to_csv(f"{path_output}/pango_link_distance.csv", index=False)
    pd.Series(lineage_distance).to_csv(f"{path_output}/lineage_distance.csv", header=False)
    pd.Series(pango_distance).to_csv(f"{path_output}/pango_distance.csv", header=False)
    print(f"Inside Lineage Distance saved to {path_output}")

    # Step 5: 输出结果（打印边、损失数）&距离分布画图
    # 打印分布
    lineage_distance_db = pd.Series(lineage_distance).describe()
    pango_distance_db = pd.Series(pango_distance).describe()
    # 检测；两个分布的差异有无显著性
    # 首先判断是否为正态分布
    # 对 lineage_distance 进行 Kolmogorov-Smirnov 检验
    lineage_stat, lineage_p_value = stats.kstest(lineage_distance, 'norm')
    print(f"Lineage Distance Kolmogorov-Smirnov Test: Statistics={lineage_stat}, p-value={lineage_p_value}")

    # 对 pango_distance 进行 Kolmogorov-Smirnov 检验
    pango_stat, pango_p_value = stats.kstest(pango_distance, 'norm')
    print(f"Pango Distance Kolmogorov-Smirnov Test: Statistics={pango_stat}, p-value={pango_p_value}")

    # 判断是否符合正态分布
    lineage_is_normal = lineage_p_value > 0.05
    pango_is_normal = pango_p_value > 0.05

    if lineage_is_normal:
        print("Lineage distance: 数据符合正态分布")
    else:
        print("Lineage distance: 数据不符合正态分布")

    if pango_is_normal:
        print("Pango distance: 数据符合正态分布")
    else:
        print("Pango distance: 数据不符合正态分布")

    # 根据正态性选择适合的差异检验方法
    if lineage_is_normal and pango_is_normal:
        # 两组数据都符合正态分布，使用独立样本 t 检验
        t_stat, p_value = stats.ttest_ind(lineage_distance, pango_distance, equal_var=True)
        print(f"T-test: t-statistic={t_stat}, p-value={p_value}")
        
        if p_value < 0.05:
            print("两组数据的差异具有显著性")
        else:
            print("两组数据的差异不具有显著性")
    else:
        # 如果任意一组数据不符合正态分布，使用 Mann-Whitney U 检验
        u_stat, p_value = stats.mannwhitneyu(lineage_distance, pango_distance)
        print(f"Mann-Whitney U Test: U-statistic={u_stat}, p-value={p_value}")
        
        if p_value < 0.05:
            print("两组数据的差异具有显著性")
        else:
            print("两组数据的差异不具有显著性")

    print('>>>Lineage Distance Distribution:<<<')
    print(lineage_distance_db)
    print('>>>Pango Distance Distribution:<<<')
    print(pango_distance_db)
    print(f'lineage_edge_num: {lineage_edge_num}, lineage_loss_num: {lineage_loss_num}')
    print(f'pango_edge_num: {pango_edge_num}, pango_loss_num: {pango_loss_num}')
    # 画图
    # 设置Seaborn的样式
    sns.set(style="whitegrid", palette="deep")
    
    # 绘制分布图
    plt.figure(figsize=(14, 8))
    sns.histplot(lineage_distance, kde=True, color="#4575b4", label='Lineage Distance', stat="density", common_norm=False, linewidth=0, alpha=0.7)
    sns.histplot(pango_distance, kde=True, color="#d73027", label='Pango Distance', stat="density", common_norm=False, linewidth=0, alpha=0.7)
    sns.kdeplot(lineage_distance, color="#4575b4", label='Lineage Distance', linewidth=2)
    sns.kdeplot(pango_distance, color="#d73027", label='Pango Distance', linewidth=2)
    plt.legend(title='Legend', title_fontsize='13', fontsize='12', loc='upper right', frameon=True, facecolor='white')
    plt.title('Comparison of Lineage and Pango Distance Distributions', fontsize=18, fontweight='bold')
    plt.xlabel('Distance', fontsize=16)
    plt.ylabel('Density', fontsize=16)
    plt.tight_layout()
    # 保存图片
    plt.savefig(f'{path_output}/Lineage_Pango_Distance_Distributions.png')
    plt.savefig(f'{path_output}/Lineage_Pango_Distance_Distributions.pdf')
    # plt.show()

    # 绘制箱线图
    plt.figure(figsize=(14, 8))
    data = [lineage_distance, pango_distance]
    sns.boxplot(data=data, palette=["#4575b4", "#d73027"], width=0.6)
    plt.title('Comparison of Lineage and Pango Distance Boxplots', fontsize=18, fontweight='bold')
    plt.ylabel('Distance', fontsize=16)
    plt.xticks([0, 1], ['Lineage Distance', 'Pango Distance'], fontsize=14)
    plt.tight_layout()
    # 保存图片
    plt.savefig(f'{path_output}/Lineage_Pango_Distance_Boxplots.png')
    plt.savefig(f'{path_output}/Lineage_Pango_Distance_Boxplots.pdf')
    # plt.show()


