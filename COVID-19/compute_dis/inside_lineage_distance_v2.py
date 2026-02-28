'''
指标：根据source和target计算团簇内距离
V2：添加了对数据分布的判断以及差异比较
'''

import json
import pandas as pd
import os
from collections import Counter
import numpy as np
import matplotlib.pyplot as plt
import scipy.stats as stats
import seaborn as sns

# 位点中不在265-29674这个范围内的突变去除
def refine_snp(lineage_snp_dict):
    new_lineage_snp_dict = {}
    for key in lineage_snp_dict:
        new_lineage_snp_dict[key] = [
            i for i in lineage_snp_dict[key]
            if '(' in i and i.split('(')[0].isdigit() and 265 <= int(i.split('(')[0]) <= 29674
        ]
    return new_lineage_snp_dict

# 单体型层数获取（0为根节点）
def nodeid_to_layid(target_source_dict, source_set, target_set):
    source_target_dict = {}
    nodeid_noid_dict = {}
    num_layer = 0
    # 根节点
    for source in source_set:
        if source not in target_source_dict:
            root = source
            break
    for target in target_source_dict:
        source_target_dict.setdefault(target_source_dict[target], []).append(target)
    # 叶子节点
    leaf_nodes = target_set - source_set

    nodeid_noid_dict[root] = num_layer
    num_layer += 1
    # 逐层标号
    source_node = [root]
    while True:
        target_node = []
        for source in source_node:
            for target in source_target_dict[source]:
                nodeid_noid_dict[target] = num_layer
                target_node.append(target)
        # 去除叶子节点
        target_node = list(set(target_node) - leaf_nodes)
        if len(target_node) == 0:
            break
        source_node = target_node
        num_layer += 1
    
    return nodeid_noid_dict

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

# TODO:支系内单体型距离计算
def compute_inside_lineage_distance(lineage_sequence_dict, seq_node_dict, node_snp, nodeid_layid_dict):
    # 获取lineage_layerid_dict的关系
    lineage_node_dict = {lin:[seq_node_dict[seq] for seq in seq_list] for lin, seq_list in lineage_sequence_dict.items()}
    lineage_layerid_dict = {lin:[(node, nodeid_layid_dict[node]) for node in lineage_node_dict[lin]] for lin in lineage_node_dict}
    # 获取lineage_layerid_dict中每个lineage对应的最大的layerid和最小的layerid对应的node
    max_layerid_node = {lin:max(lineage_layerid_dict[lin], key=lambda x: x[1]) for lin in lineage_layerid_dict}
    min_layerid_node = {lin:min(lineage_layerid_dict[lin], key=lambda x: x[1]) for lin in lineage_layerid_dict}
    # 计算各个lineage的内距离
    inside_distance = []
    # 通过计算最大layerid和最小layerid对应的node的距离来计算内距离
    for lin in lineage_layerid_dict:
        distance = jaccard_distance(node_snp[max_layerid_node[lin][0]], node_snp[min_layerid_node[lin][0]])
        inside_distance.append(distance)
    return inside_distance
    


if __name__ == '__main__':
    path_input = '.'
    path_input_hf = '2024_11/out1'
    path_input_el = 'Static_division/D_division/2024_10--2024_11'
    path_output = 'Static_division/Inside_Lineage_Distance_V2'

    if not os.path.exists(path_output):
        os.makedirs(path_output)

    # PREPROCESSING
    node_snp = {}
    node_sequence = {}
    target_source_dict = {}
    with open(path_input_hf +'/haplotype_loci.json', "r") as jfile:
        cont = json.load(jfile)
    for i in cont['nodes']:
        node_snp[int(i['id'].replace('Node_',''))] = i['SNPs']
        node_sequence[int(i['id'].replace('Node_',''))] = []
        for j in i['Virus']:
            node_sequence[int(i['id'].replace('Node_',''))].append(j['acc'])
    node_snp = refine_snp(node_snp)
    seq_node_dict = {}
    for node in node_sequence:
        for seq in node_sequence[node]:
            seq_node_dict[seq] = node
    # 获取source和target之间的关系，通过source和target确定簇内最远距离
    for i in cont['links']:
        source = int(i["source"].replace('Node_',''))
        target = int(i["target"].replace('Node_',''))
        target_source_dict[target] = source
    source_set = set(target_source_dict.values())
    target_set = set(target_source_dict.keys())
    # 单体型层数标记
    nodeid_layid_dict = nodeid_to_layid(target_source_dict, source_set, target_set)

    # 读取link信息
    lineage_link = pd.read_csv(path_input_el + '/link_lineage_final_cache.csv')
    pango_link = pd.read_csv(path_input + '/pango_link.csv')
    lineage_link = dict(lineage_link[['target_lineage', 'source_lineage']].values)
    pango_link = dict(pango_link[['target', 'source']].values)

    # Step 1: 获取序列与支系的关系
    meta = pd.read_csv(f'meta_and_mut/metadata.tsv', sep='\t')
    sequence_lineage = pd.read_csv(f'{path_input_el}/sequence_lineage.csv')
    sequence_lineage.columns = ['sequence', 'new_lineage']
    sequence_lineage = sequence_lineage.merge(meta[['Accession ID', 'Lineage']], left_on='sequence', right_on='Accession ID', how='left')
    sequence_lineage = sequence_lineage.rename(columns={'Lineage': 'pango'})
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

    # Step 4: 计算inside距离
    lineage_distance = compute_inside_lineage_distance(lineage_sequence_dict, seq_node_dict, node_snp, nodeid_layid_dict)
    pango_distance = compute_inside_lineage_distance(pango_sequence_dict, seq_node_dict, node_snp, nodeid_layid_dict)
    # 保存距离数据到输出目录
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


    # # 如果是正态分布，使用t检验
    # ttest_result = stats.ttest_ind(lineage_distance, pango_distance)
    # print(f'>>>T-test result:<<<')
    # print(ttest_result)
    print('>>>Lineage Distance Distribution:<<<')
    print(lineage_distance_db)
    print('>>>Pango Distance Distribution:<<<')
    print(pango_distance_db)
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
    plt.savefig(f'{path_output}/Lineage_Pango_Inside_Distance_Distributions.png')
    plt.savefig(f'{path_output}/Lineage_Pango_Inside_Distance_Distributions.pdf', format='pdf', bbox_inches='tight')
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
    plt.savefig(f'{path_output}/Lineage_Pango_Inside_Distance_Boxplots.png')
    plt.savefig(f'{path_output}/Lineage_Pango_Inside_Distance_Boxplots.pdf', format='pdf', bbox_inches='tight')

    # plt.show()



