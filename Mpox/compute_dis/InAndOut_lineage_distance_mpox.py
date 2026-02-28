'''
mpox版本
综合考量团簇内、团簇间距离，使用公式D = i、j团簇间距离 / （团簇 i 内距离 + 团簇 j 内距离）
'''
import json
import pandas as pd
import os
from collections import Counter
import numpy as np
import matplotlib.pyplot as plt
import scipy.stats as stats
import seaborn as sns

# 位点中不在851-196355（猴痘变异有效范围）这个范围内的突变去除
def refine_snp(lineage_snp_dict):
    new_lineage_snp_dict = {}
    for key in lineage_snp_dict:
        new_lineage_snp_dict[key] = [
            i for i in lineage_snp_dict[key]
            if '(' in i and i.split('(')[0].isdigit() and 851 <= int(i.split('(')[0]) <= 196355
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

# 团簇内距离
def compute_inside_lineage_distance(lineage_sequence_dict, seq_node_dict, node_snp, nodeid_layid_dict):
    # 获取lineage_layerid_dict的关系
    lineage_node_dict = {lin:[seq_node_dict[seq] for seq in seq_list] for lin, seq_list in lineage_sequence_dict.items()}
    lineage_layerid_dict = {lin:[(node, nodeid_layid_dict[node]) for node in lineage_node_dict[lin]] for lin in lineage_node_dict}
    # 获取lineage_layerid_dict中每个lineage对应的最大的layerid和最小的layerid对应的node
    max_layerid_node = {lin:max(lineage_layerid_dict[lin], key=lambda x: x[1]) for lin in lineage_layerid_dict}
    min_layerid_node = {lin:min(lineage_layerid_dict[lin], key=lambda x: x[1]) for lin in lineage_layerid_dict}
    # 计算各个lineage的内距离
    inside_distance = {}
    # 通过计算最大layerid和最小layerid对应的node的距离来计算内距离
    for lin in lineage_layerid_dict:
        distance = jaccard_distance(node_snp[max_layerid_node[lin][0]], node_snp[min_layerid_node[lin][0]])
        inside_distance[lin] = distance
    return inside_distance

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

# 团簇间距离
def compute_outside_lineage_distance(lineage_common_snp_dict, lineage_link=None):
    lineage_distance = {}
    edge_num = 0
    loss_num = 0
    if lineage_link is None:
        for lin1 in lineage_common_snp_dict:
            if has_parent(lin1) is not None:
                lin2 = has_parent(lin1)
                if lin2 in lineage_common_snp_dict:
                    edge_num += 1
                    distance = jaccard_distance(lineage_common_snp_dict[lin1], lineage_common_snp_dict[lin2])
                    lin_set = (lin1, lin2)
                    lineage_distance[lin_set] = distance
                else:
                    loss_num += 1
    else:
        for lin1 in lineage_common_snp_dict:
            if lin1 in lineage_link:
                lin2 = lineage_link[lin1]
                if lin2 in lineage_common_snp_dict:
                    edge_num +=1
                    distance = jaccard_distance(lineage_common_snp_dict[lin1], lineage_common_snp_dict[lin2])
                    lin_set = (lin1, lin2)
                    lineage_distance[lin_set] = distance
                else:
                    loss_num += 1
    return lineage_distance, edge_num, loss_num

# In&Out距离
def compute_in_out_distance(inside_distance, outside_distance):
    in_out_distance = {}
    loss_num = 0
    for lin_set in outside_distance:
        # in_out_distance[lin_set] = outside_distance[lin_set] / (inside_distance[lin_set[0]] + inside_distance[lin_set[1]])
        denom = inside_distance[lin_set[0]] + inside_distance[lin_set[1]]
        if outside_distance[lin_set] != 0:
            in_out_distance[lin_set] = denom / outside_distance[lin_set]
        else:
            # 如果分母为0，说明有一个团簇没有内距离，为了计算指标，我们需要将这个团簇的距离设置为0.001
            loss_num += 1
    return in_out_distance, loss_num

if __name__ == '__main__':
    path_input = '.'
    path_input_hf = '2024_11/out1'
    path_input_el = 'Static_division/D_division/2024_10--2024_11'
    path_output = 'Static_division/InAndOut_Lineage_Distance'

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

    # Step 4: 计算inside距离
    lineage_inside_distance = compute_inside_lineage_distance(lineage_sequence_dict, seq_node_dict, node_snp, nodeid_layid_dict)
    pango_inside_distance = compute_inside_lineage_distance(pango_sequence_dict, seq_node_dict, node_snp, nodeid_layid_dict)

    # Step 5: 计算outside距离
    lineage_outside_distance, _, _ = compute_outside_lineage_distance(lineage_common_snp_dict, lineage_link)
    pango_outside_distance, _, _ = compute_outside_lineage_distance(pango_common_snp_dict)

    # Step 6: 计算In&Out距离
    lineage_in_out_distance, lineage_loss_num = compute_in_out_distance(lineage_inside_distance, lineage_outside_distance)
    pango_in_out_distance, pango_loss_num = compute_in_out_distance(pango_inside_distance, pango_outside_distance)

    print(f'>>Lineage Loss Number: {lineage_loss_num}')
    print(f'>>Pango Loss Number: {pango_loss_num}')

    # Step 7: 保存结果
    lineage_in_out_distance = pd.DataFrame(list(lineage_in_out_distance.items()), columns=['lineage', 'in_out_distance'])
    pango_in_out_distance = pd.DataFrame(list(pango_in_out_distance.items()), columns=['pango', 'in_out_distance'])
    lineage_in_out_distance.to_csv(f'{path_output}/lineage_in_out_distance.csv', index=False)
    pango_in_out_distance.to_csv(f'{path_output}/pango_in_out_distance.csv', index=False)
    
    # 输出分布信息
    print('>>Lineage In&Out Distance Distribution: ')
    print(lineage_in_out_distance['in_out_distance'].describe())
    print('>>Pango In&Out Distance Distribution: ')
    print(pango_in_out_distance['in_out_distance'].describe())

    # Step 8: 绘制In&Out距离分布
    sns.set(style="whitegrid", palette="deep")
    # 绘制分布图
    plt.figure(figsize=(14, 8))
    sns.histplot(lineage_in_out_distance['in_out_distance'], kde=True, color="#4575b4", label='Lineage In&Out Distance', stat="density", common_norm=False, linewidth=0, alpha=0.7)
    sns.histplot(pango_in_out_distance['in_out_distance'], kde=True, color="#d73027", label='Pango In&Out Distance', stat="density", common_norm=False, linewidth=0, alpha=0.7)
    sns.kdeplot(lineage_in_out_distance['in_out_distance'], color="#4575b4", label='Lineage In&Out Distance', linewidth=2)
    sns.kdeplot(pango_in_out_distance['in_out_distance'], color="#d73027", label='Pango In&Out Distance', linewidth=2)
    plt.legend(title='Legend', title_fontsize='13', fontsize='12', loc='upper right', frameon=True, facecolor='white')
    plt.title('Comparison of Lineage and Pango In&Out Distance Distributions', fontsize=18, fontweight='bold')
    plt.xlabel('Distance', fontsize=16)
    plt.ylabel('Density', fontsize=16)
    plt.tight_layout()
    # 保存图片
    plt.savefig(f'{path_output}/Lineage_Pango_In_Out_Distance_Distributions.png')
    plt.savefig(f'{path_output}/Lineage_Pango_In_Out_Distance_Distributions.pdf', format='pdf', bbox_inches='tight')

    # plt.show()

    
    # 创建一个新的DataFrame，包含分类和对应的In&Out距离值
    lineage_df = pd.DataFrame({
        'Category': 'Lineage',
        'In_Out_Distance': lineage_in_out_distance['in_out_distance'].values
    })

    pango_df = pd.DataFrame({
        'Category': 'Pango',
        'In_Out_Distance': pango_in_out_distance['in_out_distance'].values
    })

    # 将两个DataFrame合并
    combined_df = pd.concat([lineage_df, pango_df], ignore_index=True)

    # 绘制箱线图
    plt.figure(figsize=(14, 8))
    sns.boxplot(x='Category', y='In_Out_Distance', data=combined_df, palette=["#4575b4", "#d73027"])
    plt.title('Comparison of Lineage and Pango In&Out Distance Boxplots', fontsize=18, fontweight='bold')
    plt.ylabel('In&Out Distance', fontsize=16)
    plt.xlabel('Category', fontsize=16)
    plt.xticks(rotation=45, fontsize=16)
    plt.tight_layout()
    # 保存图片
    plt.savefig(f'{path_output}/Lineage_Pango_In_Out_Distance_Boxplots.png')
    plt.savefig(f'{path_output}/Lineage_Pango_In_Out_Distance_Boxplots.pdf', format='pdf', bbox_inches='tight')
    # plt.show()
