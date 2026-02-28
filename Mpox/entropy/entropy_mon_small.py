'''
part of entropy
'''
import json
import pandas as pd
from collections import Counter
from math import log2
import matplotlib.pyplot as plt
import seaborn as sns
import os
import copy

# 位点中不在265-29674这个范围内的突变去除
def refine_snp(lineage_snp_dict):
    new_lineage_snp_dict = {}
    for key in lineage_snp_dict:
        new_lineage_snp_dict[key] = [
            i for i in lineage_snp_dict[key]
            if '(' in i and i.split('(')[0].isdigit() and 851 <= int(i.split('(')[0]) <= 196355
        ]
    return new_lineage_snp_dict
# 计算熵：H = -Σp(x)log2p(x)
# 转化为熵
def get_entropy(lineage_snp_dict):
    lineage_entropy_dict = {}

    # 将位点中不在265-29674这个范围内的突变去除
    lineage_snp_dict = refine_snp(lineage_snp_dict)
    for key in lineage_snp_dict:
        # SNP概率
        snp_count = Counter(lineage_snp_dict[key])
        snp_p = {k: v / len(lineage_snp_dict[key]) for k, v in snp_count.items()}
        # 计算熵
        entropy = -sum([p * log2(p) for p in snp_p.values()])
        lineage_entropy_dict[key] = entropy

    return lineage_entropy_dict

# 计算单体型缺失比
def signode_loss_rate(node_sequence, seq_signode_dict, lineage_sep_dict):
    # 每个单体型的数量
    signode_count_dict = {k: len(v) for k, v in node_sequence.items()}
    # 每个支系的单体型数量
    lineage_signode_dict = {}
    for key in lineage_sep_dict:
        lineage_signode_dict[key] = [seq_signode_dict[seq] for seq in lineage_sep_dict[key]]
    # 每个支系的单体型缺失比
    lineage_signode_loss_rate = {}
    for key in lineage_signode_dict:
        if len(lineage_signode_dict[key]) == 0:
            continue
        # 单体型缺失比
        signode_count = Counter(lineage_signode_dict[key])
        signode_p = {k: v / signode_count_dict[k] for k, v in signode_count.items()}
        # 计算缺失比
        fill_rate = sum(signode_p.values()) / len(signode_p)
        lineage_signode_loss_rate[key] = 1 - fill_rate
    return lineage_signode_loss_rate

# TODO：熵计算的形式--，
def get_entropy_single(node_sequence, seq_signode_dict, lineage_sep_dict):
    # 计算支系单体型缺失比
    lineage_signode_loss_rate = signode_loss_rate(node_sequence, seq_signode_dict, lineage_sep_dict)
    # 将lineage_sep_dict转化为lineage_signode_dict，这里的signode是列表，不是集合
    lineage_signode_dict = {}
    for key in lineage_sep_dict:
        lineage_signode_dict[key] = [seq_signode_dict[seq] for seq in lineage_sep_dict[key]]
    # 计算单体型的熵
    lineage_entropy_dict = {}
    # 使用每种单体型的概率计算熵
    for key in lineage_signode_dict:
        if len(lineage_signode_dict[key]) == 0:
            print("存在支系没有序列")
            continue
        # 单体型概率
        signode_count = Counter(lineage_signode_dict[key])
        signode_p = {k: v / len(lineage_signode_dict[key]) for k, v in signode_count.items()}
        # 计算熵
        entropy = -sum([p * log2(p) for p in signode_p.values()])
        # lineage_entropy_dict[key] = entropy

        lineage_entropy_dict[key] = entropy * (1 + lineage_signode_loss_rate[key])

    return lineage_entropy_dict

if __name__ == '__main__':
    # 参数
    path_hap = '2024_11/out1'
    path_input = '.'
    path_input_el = 'Static_division/D_division/2024_10--2024_11'
    path_output = 'Static_division/entropy_png'

    # 如果不存在输出文件夹，则创建输出文件夹
    if not os.path.exists(path_output):
        os.makedirs(path_output)
    # 读取文件
    # mut = pd.read_csv(f'{path_input}/Mutation.txt', sep='\t', names=['col1', 'col2', 'col3'])
    # mut['col3'] = mut['col3'].fillna('').str.split(';')

    # 读取节点和链接数据
    with open(path_hap + '/haplotype_loci.json', "r") as jfile:
        cont = json.load(jfile)

    node_sequence = {}
    for i in cont['nodes']:
        node_id = int(i['id'].replace('Node_', ''))
        node_sequence[node_id] = [j['acc'] for j in i['Virus']]

    # 获取seq_node_dict
    seq_node_dict = {}
    for node_id, seqs in node_sequence.items():
        for seq in seqs:
            seq_node_dict[seq] = node_id
    # Mutation文件读取
    mut = pd.DataFrame(columns=['col1', 'col2', 'col3'])
    # 以块的形式读取数据
    chunksize = 10 ** 6  # 调整这个值以适应你的内存
    for chunk in pd.read_csv(f'{path_input}/Mutation.txt', sep='\t', names=['col1', 'col2', 'col3'], chunksize=chunksize):
        # 对每个块进行处理
        chunk['col3'] = chunk['col3'].fillna('').astype(str).str.split(';')
        # 将处理后的块添加到结果 DataFrame 中
        mut = pd.concat([mut, chunk])

    # mut = pd.read_csv('Mutation.txt', sep='\t')
    # TODO:这里改成meta根据序列号对seq_lineage进行clade支系补充
    meta = pd.read_csv(f'{path_input}/ncbi_gisaid_mpxv/compare_re_clade.csv')
    sequence_lineage = pd.read_csv(f'{path_input_el}/sequence_lineage.csv')
    sequence_lineage.columns = ['sequence', 'new_lineage']
    sequence_lineage = sequence_lineage.merge(meta[['ncbi', 'clade']], left_on='sequence', right_on='ncbi', how='left')

    # 删除存在空值的行
    sequence_lineage = sequence_lineage.dropna(subset=['new_lineage', 'clade'])
    # 筛选meta中sequence—_lineage存在的行
    # meta = meta[meta['Accession ID'].apply(lambda x: x in set(sequence_lineage['sequence']))]

    # 序列数量
    seq_num = len(sequence_lineage)

    # 获取支系序列字典
    lineage_sep_dict = sequence_lineage.groupby('new_lineage')['sequence'].apply(list).to_dict()
    clade_sep_dict = sequence_lineage.groupby('clade')['sequence'].apply(list).to_dict()

    # 字典转化
    # lineage_snp_dict = {}
    # clade_snp_dict = {}
    # sequence_snp_dict = dict(zip(mut['col2'], mut['col3']))
    # lineage_seqnum_dict = {}
    # clade_seqnum_dict = {}
    # lineage->sequence字典


    # TODO:用下面代码groupby替换
    sequence_lineage = sequence_lineage.merge(mut[['col2', 'col3']], left_on='sequence', right_on='col2', how='left')
    lineage_snp_dict = sequence_lineage.groupby('new_lineage')['col3'].apply(lambda x: [snp for sublist in x for snp in sublist]).to_dict()
    clade_snp_dict = sequence_lineage.groupby('clade')['col3'].apply(lambda x: [snp for sublist in x for snp in sublist]).to_dict()
    lineage_seqnum_dict = sequence_lineage['new_lineage'].value_counts().to_dict()
    clade_seqnum_dict = sequence_lineage['clade'].value_counts().to_dict()

    # TODO:返回并画出lineage和clade的序列数目分布
    # 基于lineage_seq_num画数量分布图
    lineage_seq_num = pd.Series(lineage_seqnum_dict)
    clade_seq_num = pd.Series(clade_seqnum_dict)


    # 计算统计量
    lineage_stats = lineage_seq_num.describe()
    clade_stats = clade_seq_num.describe()

    # 打印统计量
    print("Lineage Sequence Number Distribution Stats:")
    print(lineage_stats)

    print("\nclade Sequence Number Distribution Stats:")
    print(clade_stats)

    # 绘制lineage的序列数目箱线图
    plt.figure(figsize=(10, 6))
    sns.boxplot(x=lineage_seq_num, color='darkblue')
    plt.title('Lineage Sequence Number Distribution')
    plt.xlabel('Sequence Number')
    plt.savefig(f'{path_output}/lineage_seq_num_boxplot.png')
    plt.savefig(f'{path_output}/lineage_seq_num_boxplot.pdf', format='pdf', bbox_inches='tight')
    plt.clf()

    # 绘制clade的序列数目箱线图
    plt.figure(figsize=(10, 6))
    sns.boxplot(x=clade_seq_num, color='darkblue')
    plt.title('Clade Sequence Number Distribution')
    plt.xlabel('Sequence Number')
    plt.savefig(f'{path_output}/clade_seq_num_boxplot.png')
    plt.savefig(f'{path_output}/clade_seq_num_boxplot.pdf', format='pdf', bbox_inches='tight')
    plt.clf()

    # for index, row in sequence_lineage.iterrows():
    #     # 计算每个支系的序列数量
    #     lineage_seqnum_dict.setdefault(row[1], 0)
    #     lineage_seqnum_dict[row[1]] += 1
    #     lineage_snp_dict.setdefault(row[1], []).extend(sequence_snp_dict.get(row[0], []))

    # for index, row in meta.iterrows():
    #     # 计算每个clade的序列数量
    #     clade_seqnum_dict.setdefault(row['Lineage'], 0)
    #     clade_seqnum_dict[row['Lineage']] += 1
    #     clade_snp_dict.setdefault(row['Lineage'], []).extend(sequence_snp_dict.get(row['Accession ID'], []))

    old_lineage_seqnum_dict = lineage_seqnum_dict.copy()
    old_clade_seqnum_dict = clade_seqnum_dict.copy()
    # 将序列数量转化为频率
    for key in lineage_seqnum_dict.keys():
        lineage_seqnum_dict[key] /= seq_num
    for key in clade_seqnum_dict.keys():
        clade_seqnum_dict[key] /= seq_num

    lineage_entropy_dict = get_entropy(lineage_snp_dict)
    clade_entropy_dict = get_entropy(clade_snp_dict)

    lineage_signode_entropy_dict = get_entropy_single(node_sequence, seq_node_dict, lineage_sep_dict)
    clade_signode_entropy_dict = get_entropy_single(node_sequence, seq_node_dict, clade_sep_dict)

    lineage_entropy_without_weight_list = list(lineage_entropy_dict.values())
    clade_entropy_without_weight_list = list(clade_entropy_dict.values())

    # 输出lineage_signode_entropy_dict和clade_signode_entropy_dict的分布
    lineage_signode_entropy_series = pd.Series(list(lineage_signode_entropy_dict.values()))
    clade_signode_entropy_series = pd.Series(list(clade_signode_entropy_dict.values()))
    print("lineage_signode_entropy_series:",lineage_signode_entropy_series.describe())
    print("clade_signode_entropy_series:",clade_signode_entropy_series.describe())


    # 绘制lineage_signode和clade_signode的熵值分布
    plt.figure(figsize=(12, 6))
    sns.kdeplot(lineage_signode_entropy_series, color='blue', label='Lineage', linewidth=2, linestyle='-', alpha=0.7, fill=True)
    sns.kdeplot(clade_signode_entropy_series, color='red', label='clade', linewidth=2, linestyle='-', alpha=0.5, fill=True)
    plt.title('Lineage and Clade Signode Entropy Distribution', fontsize=16, fontweight='bold')
    plt.xlabel('Entropy', fontsize=14)
    plt.ylabel('Density', fontsize=14)
    plt.grid(True, linestyle='--', linewidth=0.5, alpha=0.7)
    plt.legend(loc='best', fontsize=12)
    plt.savefig(f'{path_output}/combined_signode_entropy_distribution.png', dpi=300, bbox_inches='tight')
    plt.savefig(f'{path_output}/combined_signode_entropy_distribution.pdf', format='pdf', bbox_inches='tight')
    plt.clf()


    # 创建一个合并后的 DataFrame，用于绘制箱线图
    data = pd.DataFrame({
        'Entropy': pd.concat([lineage_signode_entropy_series, clade_signode_entropy_series], ignore_index=True),
        'Category': ['Lineage'] * len(lineage_signode_entropy_series) + ['clade'] * len(clade_signode_entropy_series)
    })


    # 绘制箱线图
    plt.figure(figsize=(10, 6))
    sns.boxplot(x='Category', y='Entropy', data=data, hue='Category', palette=['#31a354', '#fc8d59'], fliersize=5, linewidth=2, legend=False)
    plt.title('Boxplot of Lineage and Clade Signode Entropy', fontsize=16, fontweight='bold')
    plt.xlabel('Category', fontsize=14)
    plt.ylabel('Entropy', fontsize=14)
    plt.grid(True, linestyle='--', linewidth=0.5, alpha=0.7)
    plt.savefig(f'{path_output}/combined_signode_entropy_boxplot.png', dpi=300, bbox_inches='tight')
    plt.savefig(f'{path_output}/combined_signode_entropy_boxplot.pdf', format='pdf', bbox_inches='tight')
    plt.clf()

