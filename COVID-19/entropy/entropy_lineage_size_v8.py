import os
import json
import pandas as pd
from collections import Counter
from math import log2
import matplotlib.pyplot as plt
import seaborn as sns
import copy

# 位点中不在265-29674这个范围内的突变去除
def refine_snp(lineage_snp_dict):
    new_lineage_snp_dict = {}
    for key in lineage_snp_dict:
        new_lineage_snp_dict[key] = [
            i for i in lineage_snp_dict[key]
            if '(' in i and i.split('(')[0].isdigit() and 265 <= int(i.split('(')[0]) <= 29674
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
    # 读取文件
    # mut = pd.read_csv(f'{path_input}/Mutation.txt', sep='\t', names=['col1', 'col2', 'col3'])
    # mut['col3'] = mut['col3'].fillna('').str.split(';')

    # 当没有path_output时创建

    if not os.path.exists(path_output):
        os.makedirs(path_output)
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

    # 初始化一个空的 DataFrame 来存储结果
    mut = pd.DataFrame(columns=['col1', 'col2', 'col3'])

    # 以块的形式读取数据
    chunksize = 10 ** 6  # 调整这个值以适应你的内存
    for chunk in pd.read_csv(f'{path_input}/Mutation.txt', sep='\t', names=['col1', 'col2', 'col3'], chunksize=chunksize):
        # 对每个块进行处理
        chunk['col3'] = chunk['col3'].fillna('').str.split(';')
        # 将处理后的块添加到结果 DataFrame 中
        mut = pd.concat([mut, chunk])

    # TODO:这里改成meta根据序列号对seq_lineage进行pango支系补充
    meta = pd.read_csv(f'{path_input}/meta_and_mut/metadata.tsv', sep='\t')
    sequence_lineage = pd.read_csv(f'{path_input_el}/sequence_lineage.csv')
    sequence_lineage.columns = ['sequence', 'new_lineage']
    sequence_lineage = sequence_lineage.merge(meta[['Accession ID', 'Lineage']], left_on='sequence', right_on='Accession ID', how='left')
    sequence_lineage = sequence_lineage.rename(columns={'Lineage': 'pango'})
    # 筛选meta中sequence—_lineage存在的行
    # meta = meta[meta['Accession ID'].apply(lambda x: x in set(sequence_lineage['sequence']))]

    # 序列数量
    seq_num = len(sequence_lineage)

    # 获取支系序列字典
    lineage_sep_dict = sequence_lineage.groupby('new_lineage')['sequence'].apply(list).to_dict()
    pango_sep_dict = sequence_lineage.groupby('pango')['sequence'].apply(list).to_dict()

    # 字典转化
    # lineage_snp_dict = {}
    # pango_snp_dict = {}
    # sequence_snp_dict = dict(zip(mut['col2'], mut['col3']))
    # lineage_seqnum_dict = {}
    # pango_seqnum_dict = {}
    # lineage->sequence字典


    # TODO:用下面代码groupby替换
    sequence_lineage = sequence_lineage.merge(mut[['col2', 'col3']], left_on='sequence', right_on='col2', how='left')
    lineage_snp_dict = sequence_lineage.groupby('new_lineage')['col3'].apply(lambda x: [snp for sublist in x for snp in sublist]).to_dict()
    pango_snp_dict = sequence_lineage.groupby('pango')['col3'].apply(lambda x: [snp for sublist in x for snp in sublist]).to_dict()
    lineage_seqnum_dict = sequence_lineage['new_lineage'].value_counts().to_dict()
    pango_seqnum_dict = sequence_lineage['pango'].value_counts().to_dict()

    # TODO:返回并画出lineage和pango的序列数目分布
    # 基于lineage_seq_num画数量分布图
    lineage_seq_num = pd.Series(lineage_seqnum_dict)
    pango_seq_num = pd.Series(pango_seqnum_dict)


    # 计算统计量
    lineage_stats = lineage_seq_num.describe()
    pango_stats = pango_seq_num.describe()

    # 打印统计量
    print("Lineage Sequence Number Distribution Stats:")
    print(lineage_stats)

    print("\nPango Sequence Number Distribution Stats:")
    print(pango_stats)

    # 绘制lineage的序列数目箱线图
    plt.figure(figsize=(10, 6))
    sns.boxplot(x=lineage_seq_num, color='darkblue')
    plt.title('Lineage Sequence Number Distribution')
    plt.xlabel('Sequence Number')
    plt.savefig(f'{path_output}/lineage_seq_num_boxplot.png')
    plt.savefig(f'{path_output}/lineage_seq_num_boxplot.pdf', format='pdf', bbox_inches='tight')
    plt.clf()

    # 绘制pango的序列数目箱线图
    plt.figure(figsize=(10, 6))
    sns.boxplot(x=pango_seq_num, color='darkblue')
    plt.title('Pango Sequence Number Distribution')
    plt.xlabel('Sequence Number')
    plt.savefig(f'{path_output}/pango_seq_num_boxplot.png')
    plt.savefig(f'{path_output}/pango_seq_num_boxplot.pdf', format='pdf', bbox_inches='tight')
    plt.clf()

    # for index, row in sequence_lineage.iterrows():
    #     # 计算每个支系的序列数量
    #     lineage_seqnum_dict.setdefault(row[1], 0)
    #     lineage_seqnum_dict[row[1]] += 1
    #     lineage_snp_dict.setdefault(row[1], []).extend(sequence_snp_dict.get(row[0], []))
        
    # for index, row in meta.iterrows():
    #     # 计算每个pango的序列数量
    #     pango_seqnum_dict.setdefault(row['Lineage'], 0)
    #     pango_seqnum_dict[row['Lineage']] += 1
    #     pango_snp_dict.setdefault(row['Lineage'], []).extend(sequence_snp_dict.get(row['Accession ID'], []))

    old_lineage_seqnum_dict = lineage_seqnum_dict.copy()
    old_pango_seqnum_dict = pango_seqnum_dict.copy()
    # 将序列数量转化为频率
    for key in lineage_seqnum_dict.keys():
        lineage_seqnum_dict[key] /= seq_num
    for key in pango_seqnum_dict.keys():
        pango_seqnum_dict[key] /= seq_num

    lineage_entropy_dict = get_entropy(lineage_snp_dict)
    pango_entropy_dict = get_entropy(pango_snp_dict)

    lineage_signode_entropy_dict = get_entropy_single(node_sequence, seq_node_dict, lineage_sep_dict)
    pango_signode_entropy_dict = get_entropy_single(node_sequence, seq_node_dict, pango_sep_dict)

    lineage_entropy_without_weight_list = list(lineage_entropy_dict.values())
    pango_entropy_without_weight_list = list(pango_entropy_dict.values())

    # 输出lineage_signode_entropy_dict和pango_signode_entropy_dict的分布
    lineage_signode_entropy_series = pd.Series(list(lineage_signode_entropy_dict.values()))
    pango_signode_entropy_series = pd.Series(list(pango_signode_entropy_dict.values()))
    print("lineage_signode_entropy_series:",lineage_signode_entropy_series.describe())
    print("pango_signode_entropy_series:",pango_signode_entropy_series.describe())

    # 绘制lineage_signode和pango_signode的熵值分布
    plt.figure(figsize=(12, 6))
    sns.kdeplot(lineage_signode_entropy_series, color='blue', label='Lineage', linewidth=2, linestyle='-', alpha=0.7, fill=True)
    sns.kdeplot(pango_signode_entropy_series, color='red', label='Pango', linewidth=2, linestyle='-', alpha=0.5, fill=True)
    plt.title('Lineage and Pango Signode Entropy Distribution', fontsize=16, fontweight='bold')
    plt.xlabel('Entropy', fontsize=14)
    plt.ylabel('Density', fontsize=14)
    plt.grid(True, linestyle='--', linewidth=0.5, alpha=0.7)
    plt.legend(loc='best', fontsize=12)
    plt.savefig(f'{path_output}/combined_signode_entropy_distribution.png', dpi=300, bbox_inches='tight')
    plt.savefig(f'{path_output}/combined_signode_entropy_distribution.pdf', format='pdf', bbox_inches='tight')
    plt.clf()

    # 创建一个合并后的 DataFrame，用于绘制箱线图
    data = pd.DataFrame({
        'Entropy': pd.concat([lineage_signode_entropy_series, pango_signode_entropy_series], ignore_index=True),
        'Category': ['Lineage'] * len(lineage_signode_entropy_series) + ['Pango'] * len(pango_signode_entropy_series)
    })


    # 绘制箱线图
    plt.figure(figsize=(10, 6))
    sns.boxplot(x='Category', y='Entropy', data=data, hue='Category', palette=['#31a354', '#fc8d59'], fliersize=5, linewidth=2, legend=False)
    plt.title('Boxplot of Lineage and Pango Signode Entropy', fontsize=16, fontweight='bold')
    plt.xlabel('Category', fontsize=14)
    plt.ylabel('Entropy', fontsize=14)
    plt.grid(True, linestyle='--', linewidth=0.5, alpha=0.7)
    plt.savefig(f'{path_output}/combined_signode_entropy_boxplot.png', dpi=300, bbox_inches='tight')
    plt.savefig(f'{path_output}/combined_signode_entropy_boxplot.pdf', format='pdf', bbox_inches='tight')
    plt.clf()


    # TODO:按照序列数量输出熵
    lineage_total_entropy = []
    pango_total_entropy = []
    for lineage in lineage_entropy_dict:
        for _ in range(int(old_lineage_seqnum_dict[lineage])):
            lineage_total_entropy.append(lineage_entropy_dict[lineage])
    for panao in pango_entropy_dict:
        for _ in range(int(old_pango_seqnum_dict[panao])):
            pango_total_entropy.append(pango_entropy_dict[panao])

    print("lineage_entropy_dict:",len(lineage_entropy_dict))
    print("pango_entropy_dict:",len(pango_entropy_dict))
    print("lineage_total_entropy:",len(lineage_total_entropy))
    print("pango_total_entropy:",len(pango_total_entropy))
    # 转换成 Pandas Series
    lineage_total_entropy_series = pd.Series(lineage_total_entropy)
    lineage_without_weight_entropy_series = pd.Series(lineage_entropy_without_weight_list)
    # 打印统计摘要
    print("lineage分布：")
    # print(lineage_total_entropy_series.describe())
    # print("lineage_without_weight分布：")
    print(lineage_without_weight_entropy_series.describe())
    # 转换成 Pandas Series
    pango_total_entropy_series = pd.Series(pango_total_entropy)
    pango_without_weight_entropy_series = pd.Series(pango_entropy_without_weight_list)
    # 打印统计摘要
    print("pango分布：")
    # print(pango_total_entropy_series.describe())
    # print("pango_without_weight分布：")
    print(pango_without_weight_entropy_series.describe())

    # 统计支系的entropy计算均值、标准差、中位数
    lineage_entropy = pd.DataFrame(lineage_entropy_dict.items(), columns=['Lineage', 'Entropy'])
    lineage_entropy['Type'] = 'Lineage'
    pango_entropy = pd.DataFrame(pango_entropy_dict.items(), columns=['Lineage', 'Entropy'])
    pango_entropy['Type'] = 'Pango'
    # 将序列频率作为新列加入
    lineage_entropy['Frequency'] = lineage_entropy['Lineage'].apply(lambda x: lineage_seqnum_dict[x])
    pango_entropy['Frequency'] = pango_entropy['Lineage'].apply(lambda x: pango_seqnum_dict[x])

    # 输出lineage_entropy和pango_entropy
    lineage_entropy.to_csv(f'{path_output}/lineage_entropy.csv', index=False)
    pango_entropy.to_csv(f'{path_output}/pango_entropy.csv', index=False)


    entropy = pd.concat([lineage_entropy, pango_entropy])
    entropy = entropy.groupby('Type').agg({'Entropy': ['mean','std', 'median']})
    # 计算序列频率加权后的lineage和pango的平均熵
    lineage_entropy['Weighted_Entropy'] = lineage_entropy['Entropy'] * lineage_entropy['Frequency']
    pango_entropy['Weighted_Entropy'] = pango_entropy['Entropy'] * pango_entropy['Frequency']
    # 加权平均熵
    print('NewLineage_Weighted_Entropy_Mean: {}'.format(lineage_entropy['Weighted_Entropy'].sum()))
    print('Pango_Weighted_Entropy_Mean: {}'.format(pango_entropy['Weighted_Entropy'].sum()))

    print(entropy)


    # 根据熵值画出直方图及分布
    # 画出Lineage的熵值直方图
    sns.histplot(lineage_entropy['Entropy'], bins = int(180/5), color = 'darkblue', edgecolor='black')
    plt.title('Lineage Entropy')
    plt.xlabel('Entropy'); plt.ylabel('Count');
    plt.savefig(f'{path_output}/lineage_entropy_histogram.png')
    # plt.show()
    plt.clf()

    # 画出Lineage的熵值分布
    sns.kdeplot(lineage_entropy['Entropy'], color = 'darkblue', linewidth=4)
    plt.title('Lineage Entropy')
    plt.xlabel('Entropy'); plt.ylabel('Density');
    plt.savefig(f'{path_output}/lineage_entropy_distribution.png')
    # plt.show()
    plt.clf()

    # 画出Pango的熵值直方图
    sns.histplot(pango_entropy['Entropy'], bins = int(180/5), color = 'darkblue', edgecolor='black')
    plt.title('Pango Entropy')
    plt.xlabel('Entropy'); plt.ylabel('Count');
    plt.savefig(f'{path_output}/pango_entropy_histogram.png')
    # plt.show()
    plt.clf()

    # 画出Pango的熵值分布
    sns.kdeplot(pango_entropy['Entropy'], color = 'darkblue', linewidth=4)
    plt.title('Pango Entropy')
    plt.xlabel('Entropy'); plt.ylabel('Density');
    plt.savefig(f'{path_output}/pango_entropy_distribution.png')
    # plt.show()
    plt.clf()


    # 全序列
    # 绘制直方图
    plt.hist(lineage_total_entropy, bins=30, color='blue', alpha=0.7)
    plt.title('Lineage Total Entropy Histogram')
    plt.xlabel('Entropy')
    plt.ylabel('Count')
    plt.savefig(f'{path_output}/lineage_total_entropy_histogram.png')
    # plt.show()
    plt.clf()

    # 绘制密度图
    sns.kdeplot(lineage_total_entropy, color='blue', shade=True)
    plt.title('Lineage Total Entropy Density Plot')
    plt.xlabel('Entropy')
    plt.ylabel('Density')
    plt.savefig(f'{path_output}/lineage_total_entropy_density.png')
    # plt.show()
    plt.clf()

    # 绘制直方图
    plt.hist(pango_total_entropy, bins=30, color='red', alpha=0.7)
    plt.title('Pango Total Entropy Histogram')
    plt.xlabel('Entropy')
    plt.ylabel('Count')
    plt.savefig(f'{path_output}/pango_total_entropy_histogram.png')
    # plt.show()
    plt.clf()

    # 绘制密度图
    sns.kdeplot(pango_total_entropy, color='red', shade=True)
    plt.title('Pango Total Entropy Density Plot')
    plt.xlabel('Entropy')
    plt.ylabel('Density')
    plt.savefig(f'{path_output}/pango_total_entropy_density.png')
    # plt.show()
    plt.clf()



    # 绘制Lineage的熵值分布
    sns.kdeplot(lineage_total_entropy, color='blue', label='Lineage', linewidth=2, linestyle='-', alpha=0.7)
    # 绘制Pango的熵值分布
    sns.kdeplot(pango_total_entropy, color='red', label='Pango', linewidth=2, linestyle='--', alpha=0.7)
    # 设置图形标题和坐标轴标签
    plt.title('Lineage and Pango Total Entropy Distribution')
    plt.xlabel('Entropy')
    plt.ylabel('Density')
    # 显示图例
    plt.legend()
    # 保存图像或显示图形
    plt.savefig(f'{path_output}/combined_total_entropy_distribution.png')
    # plt.show()
    plt.clf()

    # 绘制Lineage的熵值分布
    sns.kdeplot(lineage_entropy_without_weight_list, color='blue', label='Lineage', linewidth=2, linestyle='-', alpha=0.7)
    # 绘制Pango的熵值分布
    sns.kdeplot(pango_entropy_without_weight_list, color='red', label='Pango', linewidth=2, linestyle='-', alpha=0.7)
    # 设置图形标题和坐标轴标签
    plt.title('Lineage and Pango Total Entropy Distribution')
    plt.xlabel('Entropy')
    plt.ylabel('Density')
    # 显示图例
    plt.legend()
    # 保存图像或显示图形
    plt.savefig(f'{path_output}/combined_total_without_weight_entropy_distribution.png')
    # plt.show()
    plt.clf()


    # 使用lineage_entropy['Weighted_Entropy']和pango_entropy['Weighted_Entropy']绘制加权熵的分布
    # 绘制Lineage的熵值分布
    sns.kdeplot(lineage_entropy['Weighted_Entropy'], color='blue', label='Lineage', linewidth=2, linestyle='-', alpha=0.7)
    # 绘制Pango的熵值分布
    sns.kdeplot(pango_entropy['Weighted_Entropy'], color='red', label='Pango', linewidth=2, linestyle='--', alpha=0.7)
    # 设置图形标题和坐标轴标签
    plt.title('Lineage and Pango Weighted Entropy Distribution')
    plt.xlabel('Entropy')
    plt.ylabel('Density')
    # 调整x轴的显示范围，根据实际数据可能需要调整
    plt.xlim(0, 0.1)  # 限制x轴范围，提高图表的分辨率
    # 设置图像分辨率
    plt.gcf().set_size_inches(10, 6)  # 设置图像的尺寸（宽度、高度）
    # 显示图例
    plt.legend()
    # 保存图像或显示图形
    plt.savefig(f'{path_output}/combined_weighted_entropy_distribution.png')
    # plt.show()
    plt.clf()

    def plot_combined_distribution(data1, data2, label1, label2, title, filename):
        sns.kdeplot(data1, label=label1, color='darkblue', linewidth=2)
        sns.kdeplot(data2, label=label2, color='darkred', linewidth=2)
        plt.title(title)
        plt.xlabel('Entropy')
        plt.ylabel('Density')
        plt.legend()
        plt.savefig(f'{path_output}/{filename}')
        plt.clf()


    plot_combined_distribution(lineage_entropy['Entropy'], pango_entropy['Entropy'], 'Lineage', 'Pango', 'Lineage and Pango Entropy Distribution', 'combined_entropy_distribution.png')


