import time
import json
import sys
import math
import numpy as np
from math import log2
import pandas as pd
from collections import Counter
import networkx as nx
import igraph as ig
import leidenalg as la
import matplotlib.pyplot as plt

def my_Jaccard_similarity(u, v, snp_threshold):
    u_list = set([line.strip() for line in u]) 
    v_list = set([line.strip() for line in v])
    u_v_set_len = len(u_list | v_list)
    uv_set_len = len(u_list & v_list)
    similarity = float(uv_set_len/u_v_set_len)
    if similarity <= snp_threshold:
        similarity = 0
    return similarity


def new_node_snp(source_node, node_sequence, seq_snp, node_snp_threshold):
    new_node_snp = []
    sequence_num = len(node_sequence[source_node])
    for seq in node_sequence[source_node]:
        # 将位点中不在265-29674这个范围内的突变去除
        if seq_snp[seq][0] != '':
            seq_snp[seq] = [i for i in seq_snp[seq] if 265 <= int(i.split('(')[0]) <= 29674]
            new_node_snp.extend(seq_snp[seq])
    # 取出其中出现频率高于0.6的元素
    new_node_snp = list(set(k for k, v in Counter(new_node_snp).items() if v/sequence_num >= node_snp_threshold))
    return new_node_snp

def fix_node_snp(node_snp, node_sequence, seq_snp, node_snp_threshold=0.6):
    new_node_snp_dict = {}
    for node in node_snp:
        new_node_snp_dict[node] = new_node_snp(node, node_sequence, seq_snp, node_snp_threshold)
    return new_node_snp_dict

def networkx_node_ingroup(nodes,target_source_dict,nodeid_SNP_dict, snp_threshold=0): #group内节点之间的连接#index: node 
    G = nx.petersen_graph()
    G.clear()
    nodes_set = set(nodes)  # 将列表转换为集合
    G.add_nodes_from(nodes)
    subgroup_edge = {}
    for i in nodes:
        i = int(i)
        if i in target_source_dict:
            source_node = target_source_dict[i]
        #    target和source都在当前组内时，创建边  
            # 
            if source_node in nodes_set:
                J = my_Jaccard_similarity(nodeid_SNP_dict[source_node],nodeid_SNP_dict[i], snp_threshold=snp_threshold)
                weight = round(math.exp(J),2)
                # TODO:weight=int(weight*100*A-100)
                # TODO:函数A未指定，目前仍用weight=int(weight*100-100)
                # G.add_edge(source_node, i, weight = int(weight*100-100))
                G.add_edge(source_node, i, weight = int(weight*100-100))
                subgroup_edge[i] = source_node
    # 有组内边的G，和组内边的字典（target，source）
    return G,subgroup_edge

def networkx_subgroup(nodes,target_source_dict,nodeid_SNP_dict, snp_threshold=0): #group内节点之间的连接#index: node 
    G = nx.petersen_graph()
    G.clear()
    nodes_set = set(nodes)  # 将列表转换为集合
    G.add_nodes_from(nodes)
    subgroup_edge = {}
    for i in nodes:
        i = int(i)
        if i in target_source_dict:
            source_node = target_source_dict[i]
        #    target和source都在当前组内时，创建边  
            # 
            if source_node in nodes_set:
                J = my_Jaccard_similarity(nodeid_SNP_dict[source_node],nodeid_SNP_dict[i], snp_threshold=snp_threshold)
                if J > 0:
                    weight = round(math.exp(J),2)
                    # TODO:weight=int(weight*100*A-100)
                    # TODO:函数A未指定，目前仍用weight=int(weight*100-100)
                    # G.add_edge(source_node, i, weight = int(weight*100-100))
                    G.add_edge(source_node, i, weight = int(weight*100-100))
                    subgroup_edge[i] = source_node
    # 有组内边的G，和组内边的字典（target，source）
    return G,subgroup_edge

def find_isolated_clusters(G):
    isolated_clusters = []
    
    for subgraph in nx.connected_components(G):
        # if len(subgraph) > 1:
        isolated_clusters.append(subgraph)
    
    return isolated_clusters

# 位点中不在265-29674这个范围内的突变去除
def refine_snp(lineage_snp_dict):
    new_lineage_snp_dict = {}
    for key in lineage_snp_dict:
        new_lineage_snp_dict[key] = [
            i for i in lineage_snp_dict[key]
            if '(' in i and i.split('(')[0].isdigit() and 265 <= int(i.split('(')[0]) <= 29674
        ]
    return new_lineage_snp_dict

def get_entropy(lineage_snp_dict):
    lineage_entropy_dict = {}
    lineage_snp_dict = refine_snp(lineage_snp_dict)
    for key in lineage_snp_dict:
        # snp_list = []
        # for snp in lineage_snp_dict[key]:
        #     snp_list.extend(snp)
        # SNP概率
        snp_count = Counter(lineage_snp_dict[key])
        snp_p = {k: v / len(lineage_snp_dict[key]) for k, v in snp_count.items()}
        # 计算熵
        entropy = -sum([p * math.log2(p) for p in snp_p.values()])
        lineage_entropy_dict[key] = entropy

    return lineage_entropy_dict

# 团簇大小分布（根据group_num_seq的序列数量分布进行画图）
def group_size_distribution(group_num_seq, name):

    # 获取所有团簇的序列数量
    sequence_counts = list(group_num_seq.values())

    # 将序列数量分成十个区间
    num_bins = 10
    hist, bins = np.histogram(sequence_counts, bins=num_bins)

    # 计算每个区间的团簇数量
    bin_counts = np.zeros(num_bins)
    for count in sequence_counts:
        for i in range(num_bins):
            if i == num_bins - 1:
                if count >= bins[i]:
                    bin_counts[i] += 1
            elif bins[i] <= count < bins[i+1]:
                bin_counts[i] += 1

    # 绘制直方图
    plt.bar(bins[:-1], hist, width=np.diff(bins), align='edge', edgecolor='black', label='Bins')

    # 绘制折线图
    plt.plot(bins[:-1], bin_counts, marker='o', linestyle='-', color='b', label='Line')

    plt.xlabel('Sequence Counts')
    plt.ylabel('Number of Clusters')
    plt.title('Distribution of Cluster Sequence Counts')

    # 在每个条形上方显示数量
    for i, count in enumerate(bin_counts):
        plt.text(bins[i], hist[i] + 0.1, int(count), ha='center', va='bottom', fontsize=9)

    plt.grid(True)
    plt.legend()
    # plt.show()
    plt.savefig(f'{name}_group_size_distribution.png')
    plt.close()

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
    # 输入文件为haplotype_loci.json
    path = sys.argv[1]
    # path = './'
    # path = '/p300s/apod/lihy/dy_data/2024_02/out1/'
    node_snp = {}
    node_sequence = {}
    target_source_dict = {}
    with open(path+'haplotype_loci.json', "r") as jfile:
        cont = json.load(jfile)
    for i in cont['nodes']:
        node_snp[int(i['id'].replace('Node_',''))] = i['SNPs']
        # TODO:node_sequence
        node_sequence[int(i['id'].replace('Node_',''))] = []
        for j in i['Virus']:
            node_sequence[int(i['id'].replace('Node_',''))].append(j['acc'])

    seq_node_dict = {}
    for node in node_sequence:
        for seq in node_sequence[node]:
            seq_node_dict[seq] = node
    # TODO:更新序列SNP（使用Mutation）
    seq_snp = {}
    for node in node_sequence:
        for seq in node_sequence[node]:
            seq_snp[seq] = node_snp[node]
    # 读取Mutation文件
    # 初始化一个空的 DataFrame 来存储结果
    mut = pd.DataFrame(columns=['col1', 'col2', 'col3'])
    # 以块的形式读取数据
    chunksize = 10 ** 6  # 调整这个值以适应你的内存
    for chunk in pd.read_csv("Mutation.txt", sep='\t', names=['col1', 'col2', 'col3'], chunksize=chunksize):
        # 对每个块进行处理
        chunk['col3'] = chunk['col3'].fillna('').str.split(';')
        # 将处理后的块添加到结果 DataFrame 中
        mut = pd.concat([mut, chunk])
    # 使用col2和col3创建字典
    sequence_snp_dict = dict(zip(mut['col2'], mut['col3']))
    # 更新seq_snp
    for seq in seq_snp:
        seq_snp[seq] = sequence_snp_dict[seq]

    # node_snp = fix_node_snp(node_snp, node_sequence, seq_snp)

    for i in cont['links']:
        source = int(i["source"].replace('Node_',''))
        target = int(i["target"].replace('Node_',''))
        target_source_dict[target] = source
        # J = my_Jaccard_similarity(node_snp[source],node_snp[target])
        # weight = round(math.exp(J),2) * 100 - 100
    source_set = set(target_source_dict.values())
    target_set = set(target_source_dict.keys())
    for source in source_set:
        if source not in target_set:
            root = source
            break


    nodes = list(target_source_dict.keys()) + [root]
    G,subgroup_edge = networkx_node_ingroup(nodes,target_source_dict,node_snp) #group内节点之间的连接
    # 将 NetworkX 图转换为 iGraph 图并传递节点名称属性
    G_ig = ig.Graph(directed=True)
    G_ig.add_vertices(list(G.nodes))

    # 确保边中的顶点 ID 对应于添加的顶点
    vertex_id_map = {v: i for i, v in enumerate(G.nodes)}
    edges = [(vertex_id_map[u], vertex_id_map[v]) for u, v, d in G.edges(data=True)]

    # 调试：打印一些边的信息
    # print(f"Adding {len(edges)} edges to the graph.")

    G_ig.add_edges(edges)
    G_ig.es['weight'] = [d['weight'] for u, v, d in G.edges(data=True)]

    # 使用Leiden算法
    # la.ModularityVertexPartition: 最大化模块度（modularity）。
    # 设置较高的分辨率参数
    resolution = 60.0  # 调整此值以控制社区的大小，值越高社区越小
    # la.SignificanceVertexPartition效果最好la.SurpriseVertexPartition
    # weight后结果变差
    # partition = la.find_partition(G_ig, la.SurpriseVertexPartition)
    # partition = la.find_partition(G_ig, la.ModularityVertexPartition, weights='weight')
    # partition = la.find_partition(G_ig, la.ModularityVertexPartition)
    partition = la.find_partition(G_ig, la.RBConfigurationVertexPartition, weights='weight', resolution_parameter=resolution)
    # partition = la.find_partition(G_ig, la.RBConfigurationVertexPartition)
    # 输出对应的模块度
    print("Modularity:", partition.modularity)

    node_group_dict = {}
    community_node_dict = {}
    community_list = set()
    for node, community in enumerate(partition.membership):
        node_group_dict[G_ig.vs[node]['name']] = community
        community_node_dict.setdefault(community, []).append(G_ig.vs[node]['name'])
        community_list.add(community)
    # le_node_group_dict = node_group_dict.copy()
    # le_community_list = community_list.copy()
    # # TODO:对子团簇进行划分
    # # 当前团簇数目
    # SNP_threshold = [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    # for snp_threshold in SNP_threshold:
    #     node_group_dict = le_node_group_dict.copy()
    #     community_list = le_community_list.copy()
    #     max_group_num = max(community_list)
    #     for group in community_node_dict:
    #         if len(community_node_dict[group]) <= 2:
    #             continue
    #         subgroup_nodes = community_node_dict[group]
    #         sub_G,subgroup_edge = networkx_subgroup(subgroup_nodes,target_source_dict,node_snp, snp_threshold=snp_threshold)
    #         # 获取划分后的孤立团簇
    #         sub_group = find_isolated_clusters(sub_G)
    #         # 新的团簇
    #         for i in range(len(sub_group)):
    #             if i == 0:
    #                 continue
    #             max_group_num += 1
    #             for node in sub_group[i]:
    #                 node_group_dict[node] = max_group_num
    #                 community_list.add(max_group_num)


            

        # 获取子图

    # 绘制结果
    # ig.plot(partition, target='cls_leiden.png') 
    print(">>共{}个节点；共{}个group".format(len(node_group_dict), len(community_list)))

    # TODO：new输出group的node数量分布
    group_num_node = {}
    for i in node_group_dict.values():
        group_num_node[i] = group_num_node.get(i, 0) + 1
    # 使用pandas描述group的node数量分布
    group_num_node_pd = pd.DataFrame.from_dict(group_num_node, orient='index', columns=['node_num'])
    # 输出分布
    print("group的node数量分布：")
    print(group_num_node_pd.describe())

    # 遍历JSON数据并添加group信息
    for node in cont['nodes']:
        node_id = int(node.get("id").replace('Node_',''))
        if node_id in node_group_dict.keys():
            node["group"] = node_group_dict[node_id]

    # seq列表
    sequence_list = []
    # 获取每个group的SNP
    group_SNP_dict = {}
    # 获取每个group的序列数量
    group_num_seq = {}
    # 获取每个group的序列
    group_seq_dict = {}
    # 获取每个group的序列数量
    for node_id, group in node_group_dict.items():
        for seq in node_sequence[node_id]:
            sequence_list.append(seq)
            group_seq_dict.setdefault(group, []).append(seq)
            group_num_seq[group] = group_num_seq.get(group, 0) + 1
            group_SNP_dict.setdefault(group, []).extend(seq_snp[seq])
        

    print(">>共{}个序列".format(len(sequence_list)))
    # 计算支系熵
    lineage_entropy_dict = get_entropy_single(node_sequence, seq_node_dict, group_seq_dict)
    # lineage_entropy_dict = get_entropy(group_SNP_dict)
    # 计算均值、方差、中位数
    entropy_list = list(lineage_entropy_dict.values())
    print("支系熵均值：", np.mean(entropy_list))
    print("支系熵方差：", np.var(entropy_list))
    print("支系熵中位数：", np.median(entropy_list))

    SNP_threshold = 0.6
    group_gsnp_dict = {}
    for i in group_SNP_dict:
            # 将列表中出现频率高于SNP_threshold的元素提取出来
            group_gsnp_dict[i] = set(k for k, v in Counter(group_SNP_dict[i]).items() if v/group_num_seq[i] >= SNP_threshold)

    # 每个group平均的筛选后SNP数量
    group_snp_num = 0
    for i in group_gsnp_dict:
        group_snp_num += len(group_gsnp_dict[i])

    print("筛选后SNP数量：", group_snp_num/len(group_gsnp_dict))

    with open(path+'haplotype_loci_group.json', 'w') as json_file:
        json.dump(cont, json_file, indent = 6)

