
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 19 16:56:07 2022

@author: NGDC
"""

import time
import json
import sys
import time
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import os
import csv
from collections import Counter
import networkx as nx
from communities.algorithms import girvan_newman
import community as community_louvain
import igraph as ig
import leidenalg as la
import scipy.sparse as sp
import math
from random import randint
from memory_profiler import profile 


def plot_G(G, group_subground,subgroup_node_dict,subgroup_edge):
    nodes = G.nodes()
    color = []
    n=len(group_subground)
    for i in range(n):
        color.append('#%06X' % randint(0, 0xFFFFFF))    
    colors = []  
    node_group = {}
    for j in group_subground:
        for i in group_subground[j]:
            for k in subgroup_node_dict[i]:
                node_group[k] = j           
    for i in nodes:
        colors.append(color[node_group[i]]) 
    if len(G.nodes()) < 100:            
        pos = nx.spring_layout(G)
     #   print(G.edges())
        nx.draw(G, pos, font_size = 10, with_labels=(True), node_color = colors)
        plt.show()
    for i in G.nodes():
        if i not in subgroup_edge:
            print(i)

# def get_data_from_json(path,filename_json):#get_groupid_nodeid_date_varient_distance_from_json_csv.py   从json文件中提取数据
# #    path = 'D:\\covid19lineage\\2020.07\\network\\'   
#     with open(path+filename_json, "r") as jfile:
# #    with open(path+"haplotype_loci_group.json", "r") as jfile:
#         cont = json.load(jfile)
#     rfile = open(path+'Groupid_nodeid_seqid_date','w')
#     rfile.write('Groupid\tnodeid\tseqid\tdate\ttimemk\n')
#     rfile1 = open(path+'source_target_distance','w')
#     rfile1.write('source\ttarget\tdistance\n')
#     rfile2 = open(path+'Groupid_nodeid_SNP','w')
#     rfile2.write('Groupid\tnodeid\tSNP\n')        
#     for i in cont['nodes']:
#         for j in i['Virus']:
#           if len(j['date']) < 8:
#               continue
#           else:
#               timeArray = time.strptime(j['date'], "%Y-%m-%d")
#               t1 = time.mktime(timeArray)          
#               rfile.write('{:5d}\t{:5s}\t{:5s}\t{:5s}\t{:5f}\n'.format(i['group'],
#                         i['id'].replace('Node_',''),j['acc'],j['date'], t1))        
#         rfile2.write('{:5d}\t{:5d}\t{}\n'.format(i['group'],int(i['id'].replace('Node_','')),i['SNPs']))
#     for i in cont['links']:
#         rfile1.write('{:5d}\t{:5d}\t{:5d}\n'.format(int(i["source"].replace('Node_','')),
#                     int(i["target"].replace('Node_','')),i["distance"]))
#     rfile.close()
#     rfile1.close()
#     rfile2.close()

def get_data_from_json(path, filename_json, output_path):
    with open(path + filename_json, "r") as jfile:
        cont = json.load(jfile)

    with open(output_path + 'Groupid_nodeid_seqid_date', 'w') as rfile, \
         open(output_path + 'source_target_distance', 'w') as rfile1, \
         open(output_path + 'Groupid_nodeid_SNP', 'w') as rfile2:
            
        rfile.write('Groupid\tnodeid\tseqid\tdate\ttimemk\n')
        rfile1.write('source\ttarget\tdistance\n')
        rfile2.write('Groupid\tnodeid\tSNP\n')        

        for i in cont['nodes']:
            for j in i['Virus']:
                # if len(j['date']) < 8:

                #     continue
                # else:
                #     timeArray = time.strptime(j['date'], "%Y-%m-%d")
                #     t1 = time.mktime(timeArray)          
                #     rfile.write('{:5d}\t{:5s}\t{:5s}\t{:5s}\t{:5f}\n'.format(i['group'],
                #                 i['id'].replace('Node_', ''), j['acc'], j['date'], t1))     
                # 如果时间形式不是%Y-%m-%d，那么则为%Y-%m
                if len(j['date']) < 8:
                    timeArray = time.strptime(j['date'], "%Y-%m")
                else:
                    timeArray = time.strptime(j['date'], "%Y-%m-%d")
                t1 = time.mktime(timeArray)          
                rfile.write('{:5d}\t{:5s}\t{:5s}\t{:5s}\t{:5f}\n'.format(i['group'],
                                i['id'].replace('Node_', ''), j['acc'], j['date'], t1))   
            rfile2.write('{:5d}\t{:5d}\t{}\n'.format(i['group'], int(i['id'].replace('Node_', '')), i['SNPs']))

        for i in cont['links']:
            rfile1.write('{:5d}\t{:5d}\t{:5d}\n'.format(int(i["source"].replace('Node_', '')),
                                                        int(i["target"].replace('Node_', '')), i["distance"]))


def weight_networkx(path,filename_json):
    with open(path+filename_json, "r") as jfile:
        cont = json.load(jfile)
    rfile = open(path+'source_target_weight.pairs','a')
    node_snp = {}
    for i in cont['nodes']:
        node_snp[int(i['id'].replace('Node_',''))] = i['SNPs']      
    for i in cont['links']:
        source = int(i["source"].replace('Node_',''))
        target = int(i["target"].replace('Node_',''))
        J = my_Jaccard_similarity(node_snp[source],node_snp[target])
        weight = round(math.exp(J),2)
        print(weight)
        rfile.write('{:5d}\t{:5d}\t{:5d}\n'.format(source,target,int(weight*100)))
    rfile.close()

def weight_networkx_linkdistance(path,filename_json):   #存在问题：当变异距离大时，造成整体权重特别大，如(math.exp(-230)*100,2) = 1.2949981925089835e-98
    with open(path+filename_json, "r") as jfile:
        cont = json.load(jfile)
    rfile = open(path+'source_target_weight.pairs','a')     
    for i in cont['links']:
        source = int(i["source"].replace('Node_',''))
        target = int(i["target"].replace('Node_',''))
        J = int(i["distance"])
        weight = round(math.exp(-J),2)
        print(weight)
        rfile.write('{:5d}\t{:5d}\t{:5d}\n'.format(source,target,int(weight*100)))
    rfile.close()
def my_Jaccard_similarity(u, v):
    u_list = set([line.strip() for line in u]) 
    v_list = set([line.strip() for line in v])
    u_v_set_len = len(u_list | v_list)
    uv_set_len = len(u_list & v_list)
    if u_v_set_len == 0:
        return 0
#    u_v_set = set(u_list+v_list)
#    u_v_set_len = len(u_v_set)
#    m = 0
#    for i in u_list:         #计算交集个数
#        if i in v_list:
#           m = m+1
    similarity = float(uv_set_len/u_v_set_len)
    return similarity
# def find_alldistance_of_two_node(source_target_distance,source_node,target_node,index_S_T,r_ST):
#     index = source_target_distance.index
#     #find_alldistance_of_two_node
#     index_insource_source_node = np.where(source_target_distance['source'] == source_node)
#     index_insource_source_node = index[index_insource_source_node[0]]
#     index_intarget_source_node = np.where(source_target_distance['target'] == source_node)
#     index_intarget_source_node = index[index_intarget_source_node[0]]
#     '''
#     这里可以优化index_S_T是一个索引，无需使用np.where
#     '''
#     if index_S_T in index_insource_source_node:
#         index_delete = np.where(index_insource_source_node == index_S_T)        
#         index_insource_source_node = np.delete(index_insource_source_node, index_delete[0])
#     if index_insource_source_node.any():
#         r_insource_source_node = max(source_target_distance['distance'][index_insource_source_node])  
#     else:
#         r_insource_source_node = 0
#     if index_intarget_source_node.any():
#         r_intarget_source_node = max(source_target_distance['distance'][index_intarget_source_node])
#     else:
#         r_intarget_source_node = 0
#     '''
#     这里换成平均距离是否更好？？
#     '''
#     r_S = max([int(r_insource_source_node),int(r_intarget_source_node)])    
#     index_insource_target_node = np.where(source_target_distance['source'] == target_node)[0]    
#     index_insource_target_node = index[index_insource_target_node]
#     index_intarget_target_node = np.where(source_target_distance['target'] == target_node)[0]
#     index_intarget_target_node = index[index_intarget_target_node]   
#     if index_S_T in index_intarget_target_node:
#         index_delete = np.where(index_intarget_target_node == index_S_T)[0]
#         index_intarget_target_node = np.delete(index_intarget_target_node, index_delete)
#     '''
#     source_target_distance['distance']返回的是距离字符串的列表，应该转换为int
#     '''
#     if index_insource_target_node.any():
#         r_insource_target_node = max(source_target_distance['distance'][index_insource_target_node])    
#     else:
#         r_insource_target_node = 0
#     if index_intarget_target_node.any():
#         r_intarget_target_node = max(source_target_distance['distance'][index_intarget_target_node])   ##########bug
#     else: 
#         r_intarget_target_node = 0
#     r_T = max([int(r_insource_target_node),int(r_intarget_target_node)])    
#     #decision_source_target_group
#     r_array = [r_S,r_T, int(r_ST)]
#     if r_S != r_T:
#         if r_S == max(r_array):            
#             if r_S != r_ST:
# #                if len(index_insource_source_node[0]+index_intarget_source_node) == 1:
#                  if len(list(index_insource_source_node)+list(index_intarget_source_node)) == 1:                      
#                     return 1        # 将source_node 划分到target group中
#             else:
#                 return 0            
#      ############    
#         elif r_T == max(r_array):
#             if r_T != r_ST:
# #                if len(index_insource_target_node[0] +index_intarget_target_node) == 1:
#                  if len(list(index_insource_target_node) +list(index_intarget_target_node)) == 1:   
#                     return 2       # 将target_node 划分到source group中
#             else: 
#                 return 0 
#         else:
#             return 0 
#     else:       
#          return 0      #不做任何操作    
#    return r_S, r_T,Decision
# def find_alldistance_of_two_node(source_target_distance, source_node, target_node, index_S_T, r_ST):
#     index = source_target_distance.index
#     index_insource_source_node = index[source_target_distance['source'] == source_node]
#     index_intarget_source_node = index[source_target_distance['target'] == source_node]

#     # 删除存在的索引index_S_T
#     if index_S_T in index_insource_source_node:
#         index_insource_source_node = np.delete(index_insource_source_node, np.where(index_insource_source_node == index_S_T)[0])
#     if index_intarget_source_node.any():
#         r_intarget_source_node = np.max(source_target_distance['distance'][index_intarget_source_node])
#     else:
#         r_intarget_source_node = 0

#     r_S = r_intarget_source_node if not index_insource_source_node.any() else max(r_intarget_source_node, np.max(source_target_distance['distance'][index_insource_source_node]))

#     index_insource_target_node = index[source_target_distance['source'] == target_node]
#     index_intarget_target_node = index[source_target_distance['target'] == target_node]

#     if index_S_T in index_intarget_target_node:
#         index_intarget_target_node = np.delete(index_intarget_target_node, np.where(index_intarget_target_node == index_S_T)[0])

#     if index_insource_target_node.any():
#         r_insource_target_node = np.max(source_target_distance['distance'][index_insource_target_node])
#     else:
#         r_insource_target_node = 0

#     r_T = r_insource_target_node if not index_intarget_target_node.any() else max(r_insource_target_node, np.max(source_target_distance['distance'][index_intarget_target_node]))

#     r_array = [r_S, r_T, r_ST]
#     if r_S != r_T:
#         if r_S == max(r_array) and r_S != r_ST and len(index_insource_source_node) + len(index_intarget_source_node) == 1:
#             return 1  # 将source_node 划分到target group中
#         elif r_T == max(r_array) and r_T != r_ST and len(index_insource_target_node) + len(index_intarget_target_node) == 1:
#             return 2  # 将target_node 划分到source group中
#     else:
#         return 0
def find_alldistance_of_two_node(source_target_distance, source_node, target_node, index_S_T):
    l2 = source_target_distance['distance'][index_S_T]
    index = source_target_distance.index
    index_intarget_source_node = index[source_target_distance['target'] == source_node]
    if len(index_intarget_source_node) == 0:
        return 0
    l1 = source_target_distance['distance'][index_intarget_source_node].values[0]
    index_insource_target_node = index[source_target_distance['source'] == target_node]
    l3_list = source_target_distance['distance'][index_insource_target_node]
    if len(l3_list) >= 1:
        # 这里取最小值的原因是，与target_node作为source相连的target_node_new的距离越小，两者更可能在同一个group中
        l3 = min(l3_list) 
    else:
        return 0
    l_list = [l1, l2, l3]
    if l2 == max(l_list) or l2 == min(l_list):
        return 0
    elif l1 == max(l_list):
        return 1
    else:
        return 2

def decision_source_target_group(r_S, r_T, r_ST):
    r_array = [r_S,r_T, r_ST]
    if r_S != r_T:
        if r_S == max(r_array):
            if r_S != r_ST:
                return 1        # 将source_node 划分到target group中
            if r_S == r_ST :
                return 0
        if r_T == max(r_array):
            if r_T != r_ST:
                return 2        # 将target_node 划分到source group中
            if r_T == r_ST :
                return 0    
    else:
        return 0      #不做任何操作

def find_snp_distance_of_two_node(source_node, source_group, target_node, target_group, Groupid_nodeid_SNP, group_gsnp_dict):
    source_snp = group_gsnp_dict[source_group]
    target_snp = group_gsnp_dict[target_group]
    if len(source_snp) == 0 or len(target_snp) == 0:
        return 0
    source_node_snp = eval(Groupid_nodeid_SNP[Groupid_nodeid_SNP['nodeid'] == source_node]['SNP'].values[0])
    target_node_snp = eval(Groupid_nodeid_SNP[Groupid_nodeid_SNP['nodeid'] == target_node]['SNP'].values[0])
    # 计算杰卡德距离
    s_s_sim = my_Jaccard_similarity(source_snp, source_node_snp)
    t_s_sim = my_Jaccard_similarity(target_snp, source_node_snp)
    s_t_sim = my_Jaccard_similarity(source_snp, target_node_snp)
    t_t_sim = my_Jaccard_similarity(target_snp, target_node_snp)
    
    if s_s_sim >= t_s_sim and s_t_sim <= t_t_sim:
        return 0
    # source节点更接近target group
    elif s_s_sim < t_s_sim and s_t_sim <= t_t_sim:
        # 更新group_gsnp_dict集合
        return 1
    # target节点更接近source group
    elif s_s_sim >= t_s_sim and s_t_sim > t_t_sim:
        # 更新group_gsnp_dict集合
        return 2
    # TODO:是否考虑
    # source节点更接近target group而且target节点更接近source group的情况

# TODO: 这里考虑所有的target-source的情况，不仅仅是只连一个的情况
def find_breakpoint_estimate_cluster(Groupid_nodeid_SNP, source_target_distance, group_gsnp_dict, nodeid_noid_dict):  #找团簇之间的断点及判断断点归属团簇
    link_group = []
    index1 = Groupid_nodeid_SNP.index
    index2 = source_target_distance.index
    group_set = sorted(set(Groupid_nodeid_SNP['Groupid']))
    for i in group_set:      #all group number
        # print(i)
        index_group = np.where(Groupid_nodeid_SNP['Groupid'] == i)
        index_group = index1[index_group[0]]
        node_ingroup = Groupid_nodeid_SNP['nodeid'][index_group]
        # TODO：这里会判断很多次，如果顺序是从底部往上的话，可以按照我的node层级排序，就不会运行多次了
        # 使用nodeid_noid_dict来排序，小的排在前面
        node_ingroup = sorted(node_ingroup, key = lambda x: nodeid_noid_dict[x])
        for j in node_ingroup:    #source node
            index_source = np.where(source_target_distance['source'] == j)                    
            if index_source[0].size > 0:
                index_source = index2[index_source[0]]   
                for k in index_source:
                    target_node = source_target_distance['target'][k]
                    index_target_group = np.where(Groupid_nodeid_SNP['nodeid'] == target_node)
                    # 取第一个元素（由于Groupid_nodeid_SNP的nodeid唯一，所以列表只有一个元素）
                    index_target_group = index1[index_target_group[0]][0]
                    target_group = Groupid_nodeid_SNP['Groupid'][index_target_group]
                    if target_group != i:               ##########找到断点,i, target_group:断点所在group, j,target_node断点    ############
                        j_number = np.where(source_target_distance['source'] == j)   #the number of the target node of j 
                        '''
                        target节点作为source的情况
                        '''
                        target_node_number = np.where(source_target_distance['source'] == target_node)                        
                        link_group.append([i,target_group])  
                        '''
                        原来的source只有一个子节点
                        或者，原来的target只有一个子节点
                        ////////////////////////////这里的判断条件有问题len(target_node_number) == 1恒成立，应该为len(target_node_number[0]) == 1
                        则考虑断点划分的问题，否则不考虑
                        '''
                        # TODO:现在全考虑
                        if (len(j_number[0]) == 1) or (len(target_node_number[0]) == 1):
                            # r_ST = source_target_distance['distance'][k]      #判断连接点之间的距离 
                            # TODO:使用SNP距离判断
                            # TODO：这里没有让被判断的节点的snp脱离
                            Decision = find_snp_distance_of_two_node(j, i, target_node, target_group, Groupid_nodeid_SNP, group_gsnp_dict)
                            # Decision = find_alldistance_of_two_node(source_target_distance,j,target_node,k)        
                            if Decision == 1:                   #将source_node 划分到target group中
                                # if len(j_number[0]) == 1:
                                index_swap = np.where(Groupid_nodeid_SNP['nodeid'] == j)
                                index_swap = index1[index_swap[0]]
                                Groupid_nodeid_SNP.loc[index_swap,'Groupid'] = target_group
                            elif Decision == 2:                  # 将target_node 划分到source group中
                                ''''
                                这里的判断条件是不是有问题，len(target_node_number) == 1永远成立
                                target_node_number = np.where(source_target_distance['source'] == target_node)可能应该改为
                                target_node_number = np.where(source_target_distance['target'] == target_node)
                                ===============================================================================
                                2024/04/20
                                已修改
                                '''
                                # if len(target_node_number) == 1: 
                                # if len(target_node_number[0]) == 1:     
                                index_swap = np.where(Groupid_nodeid_SNP['nodeid'] == target_node)
                                index_swap = index1[index_swap[0]]
                                Groupid_nodeid_SNP.loc[index_swap,'Groupid'] = i
    # 这里的link_group存入的是source和target不一致的group的情况
    link_group = pd.DataFrame(link_group, columns = ['source_group','target_group'])                        
    return Groupid_nodeid_SNP, link_group
                        


# def find_breakpoint_estimate_cluster(Groupid_nodeid_SNP,source_target_distance):  #找团簇之间的断点及判断断点归属团簇
#     link_group = []
#     index1 = Groupid_nodeid_SNP.index
#     index2 = source_target_distance.index
#     group_set = sorted(set(Groupid_nodeid_SNP['Groupid']))
#     for gid,i in enumerate(group_set):      #all group number
#         print(f'{gid}/{len(group_set)}')
#         index_group = np.where(Groupid_nodeid_SNP['Groupid'] == i)
#         index_group = index1[index_group[0]]
#         node_ingroup = Groupid_nodeid_SNP['nodeid'][index_group]
#         for j in node_ingroup:    #source node
#             index_source = np.where(source_target_distance['source'] == j)                    
#             if index_source[0].size > 0:
#                 index_source = index2[index_source]   
#                 for k in index_source:
#                     target_node = source_target_distance['target'][k]
#                     index_target_group = np.where(Groupid_nodeid_SNP['nodeid'] == target_node)
#                     # 取第一个元素（由于Groupid_nodeid_SNP的nodeid唯一，所以列表只有一个元素）
#                     index_target_group = index1[index_target_group[0]][0]
#                     target_group = Groupid_nodeid_SNP['Groupid'][index_target_group]
#                     if target_group != i:               ##########找到断点,i, target_group:断点所在group, j,target_node断点    ############
#                         j_number = np.where(source_target_distance['source'] == j)   #the number of the target node of j 
#                         '''
#                         target节点作为source的情况
#                         '''
#                         target_node_number = np.where(source_target_distance['source'] == target_node)                        
#                         link_group.append([i,target_group])  
#                         '''
#                         原来的source只有一个子节点
#                         或者，原来的target只有一个子节点
#                         ////////////////////////////这里的判断条件有问题len(target_node_number) == 1恒成立，应该为len(target_node_number[0]) == 1
#                         则考虑断点划分的问题，否则不考虑
#                         '''
#                         if (len(j_number[0]) == 1) or (len(target_node_number) == 1):
#                             Decision = find_alldistance_of_two_node(source_target_distance,j,target_node,k)        
#                             if Decision == 1:                   #将source_node 划分到target group中
#                                 if len(j_number[0]) == 1:
#                                     index_swap = np.where(Groupid_nodeid_SNP['nodeid'] == j)
#                                     index_swap = index1[index_swap[0]]
#                                     Groupid_nodeid_SNP.loc[index_swap,'Groupid'] = target_group
#                             if Decision == 2:                  # 将target_node 划分到source group中
#                                 ''''
#                                 这里的判断条件是不是有问题，len(target_node_number) == 1永远成立
#                                 target_node_number = np.where(source_target_distance['source'] == target_node)可能应该改为
#                                 target_node_number = np.where(source_target_distance['target'] == target_node)
#                                 ===============================================================================
#                                 2024/04/20
#                                 已修改
#                                 '''
#                                 # if len(target_node_number) == 1: 
#                                 if len(target_node_number[0]) == 1:     
#                                     index_swap = np.where(Groupid_nodeid_SNP['nodeid'] == target_node)
#                                     index_swap = index1[index_swap[0]]
#                                     Groupid_nodeid_SNP.loc[index_swap,'Groupid'] = i
#     # 这里的link_group存入的是source和target不一致的group的情况
#     link_group = pd.DataFrame(link_group, columns = ['source_group','target_group'])                        
#     return Groupid_nodeid_SNP, link_group



def order_groupingeneration(link_group,group_lineage,group_timemk_ingeneration): ##按照时间排序一代内的group ['group','timemk']
    group_timemk_ingeneration_sort = group_timemk_ingeneration.sort_values(by = 'timemk')  
    fa_fatherorder_ch_childtimemk = []
    group_timemk_ingeneration_dict = dict(zip(group_timemk_ingeneration_sort['group'],
                                             group_timemk_ingeneration_sort['timemk']))
    for i in group_timemk_ingeneration_sort['group']:
        index = np.where(link_group['target_group'] == i)       
        father = link_group['source_group'][index[0][0]]
        faorder = group_lineage[father].split('.')[2]
        time = group_timemk_ingeneration_dict[i]
        fa_fatherorder_ch_childtimemk.append([father,faorder,i,time])
    fa_fatherorder_ch_childtimemk = pd.DataFrame(fa_fatherorder_ch_childtimemk, columns = ['father','father_order','child','timemk'])
    fa_fatherorder_ch_childtimemk.sort_values(by = 'timemk')
    num_sametimemk_counter = Counter(fa_fatherorder_ch_childtimemk['timemk'])  #查看是否有相同的时间，如果没有则按照本generation中的group时间顺序编号，否则考虑父代时间
    num_sametimemk_counter = dict(num_sametimemk_counter)
    num_sametimemk_counter = pd.DataFrame(list(num_sametimemk_counter.items()), columns = ['timemk','number'])
    index1 = num_sametimemk_counter.index
    index2 = fa_fatherorder_ch_childtimemk.index
    index_nonone_num_sametimemk = np.where(num_sametimemk_counter['number'] != 1)
    index_nonone_num_sametimemk = index1[index_nonone_num_sametimemk[0]]
    if len(index_nonone_num_sametimemk) > 1:
        for j in index_nonone_num_sametimemk:            
            time = num_sametimemk_counter['timemk'][j]
            index = np.where(fa_fatherorder_ch_childtimemk['timemk'] == time)
            index = index2[index[0]]
            temp_order = fa_fatherorder_ch_childtimemk.loc[index,:].sort_values(by = 'father_order')
            temp_order.index=sorted(temp_order.index)
            fa_fatherorder_ch_childtimemk.loc[index,:] = temp_order      
    return fa_fatherorder_ch_childtimemk   
 
def name_group_lineage(i,group_lineage,fa_fatherorder_ch_childtimemk):   #排序问题：根据每一代的所有支系按照序列提交时间排序
    order = 0
    num_group = len(fa_fatherorder_ch_childtimemk)
    for j in np.arange(num_group):
        father = fa_fatherorder_ch_childtimemk['father'][j]
        child = fa_fatherorder_ch_childtimemk['child'][j]
        root_lineage = group_lineage[father].split('.')[0]
        generation = i
        order = j+1
        father_order = group_lineage[father].split('.')[3]         
#        group_lineage[child] = f'{root_lineage}.{generation}.{order}.{father_order}'
        group_lineage[child] = f'{root_lineage}.{father_order}.{generation}.{order}'
    return group_lineage     

def name_group_lineage_order_in_generation_inonelargerlineage(link_group,root_group,group_lineage,track_generation,max_number_generation,group_timemk):  #排序问题：根据从第一代发出的大支系内部的每一代所有支系按照序列提交时间排序
    first_lineage = [i for i in group_lineage]
    for i in first_lineage:
        if i!= root_group:
            track_generation_inlineage = []
            for j in track_generation:
 #               if i in j:
#                    track_generation.remove(j)
                    track_generation_inlineage.append(j)
            N_lineage = len(track_generation_inlineage)
            for n in np.arange(2,max_number_generation):   #将同一generation中不同lineage中的所有group集中，从第二代开始。排序问题：根据第一代内每一代支系按照序列提交时间排序
                  temp_group_N_lineage = [] 
                  for N in np.arange(N_lineage):   #naming                        
                      if (len(track_generation_inlineage[N])-1) >= n:
                          temp_group_N_lineage.append(track_generation_inlineage[N][n])
                  temp_group_N_lineage_set = set(temp_group_N_lineage) #将同一generation中不同lineage中的所有group集中
                  group_timemk_ingeneration = []  
                  for l in temp_group_N_lineage_set:
                      group_timemk_ingeneration.append([l,group_timemk[l]])
                  group_timemk_ingeneration = pd.DataFrame(group_timemk_ingeneration, columns = ['group','timemk'])          
                  #按照时间排序一代内的group
                  fa_fatherorder_ch_childtimemk = order_groupingeneration(link_group,group_lineage,group_timemk_ingeneration)   #输出fa_fatherorder_ch_childtimemk 
                  group_lineage = name_group_lineage(n,group_lineage,fa_fatherorder_ch_childtimemk) #naming the group in generation,输出group_lineage
    return group_lineage 

def name_group_lineage_order_in_generation_inonegeneration_alllineage(link_group,root_group,group_lineage,
                                    track_generation,max_number_generation,N_lineage,group_timemk):   #排序问题：根据每一代的所有支系按照序列提交时间排序
     for i in np.arange(2,max_number_generation):   #将同一generation中不同lineage中的所有group集中，从第二代开始。排序问题：根据每一代的所有支系按照序列提交时间排序
         temp_group_N_lineage = []    
         for N in np.arange(N_lineage):   #naming                        
             if (len(track_generation[N])-1) >= i:
                 temp_group_N_lineage.append(track_generation[N][i])
         temp_group_N_lineage_set = set(temp_group_N_lineage) #将同一generation中不同lineage中的所有group集中        
         group_timemk_ingeneration = []        
         for l in temp_group_N_lineage_set:
             group_timemk_ingeneration.append([l,group_timemk[l]])
         group_timemk_ingeneration = pd.DataFrame(group_timemk_ingeneration, columns = ['group','timemk'])
         #按照时间排序一代内的group
         fa_fatherorder_ch_childtimemk = order_groupingeneration(link_group,group_lineage,group_timemk_ingeneration)   #输出fa_fatherorder_ch_childtimemk       
         group_lineage = name_group_lineage(i,group_lineage,fa_fatherorder_ch_childtimemk) #naming the group in generation,输出group_lineage
     return group_lineage 

# # 返回完成所有命名后的group_lineage
# def name_group_lineage_order_in_lager_firstlineage(link_group,root_group,group_lineage,track_generation,
#                                                   max_number_generation,N_lineage):  #排序问题：根据从第一代发出的大支系内部的所有支系按照序列提交时间排序
#     first_lineage = [i for i in group_lineage]    
#     first_lineage.remove(root_group)
#     for i in first_lineage:
#         order = 2
#         rent = group_lineage[i].split('.')[0]
#         for j in track_generation:
#             if i in j:
#                 '''
#                 2024/04/04
#                 这里的j中的元素是按照时间顺序排列的，所以可以直接命名
#                 但是如果1代后的节点存在分支，那么分支后的两个节点的名字是一样的，没有进行区分
#                 ======================================================================
#                 2024/04/20
#                 上面的问题已经解决。
#                 这里的order并不是按照timemk排序的，而是按照track_generation的顺序排序的
#                 这里order一般可以表示父子节点关系，但对于分叉的情况，order并不能表示父子节点关系（需要根据track_generation的顺序确定）
#                 '''
#                 for k in j:
#                     if int(k) not in group_lineage:
#                         group_lineage[int(k)] = f'{rent}.{"%04d" % order}'
#                         order += 1
#     return group_lineage 
def name_group_lineage_order_in_lager_firstlineage(link_group,root_group,group_lineage,track_generation,
                                                  max_number_generation,N_lineage, group_timemk):  #排序问题：根据从第一代发出的大支系内部的所有支系按照序列提交时间排序
    first_lineage = [i for i in group_lineage]    
    first_lineage.remove(root_group)
    # 第一支系_后代序列列表
    first_lineage_after = {}
    for i in first_lineage:
        order = 2
        rent = group_lineage[i].split('.')[0]
        for j in track_generation:
            if i in j:
                first_lineage_after.setdefault(i, set()).update(j)
        # 对后代序列列表进行排序
        first_lineage_after[i] = sorted(list(first_lineage_after[i]), key=lambda x: group_timemk[x])
        for k in first_lineage_after[i]:
            if int(k) not in group_lineage:
                group_lineage[int(k)] = f'{rent}.{"%04d" % order}'
                order += 1
    
    return group_lineage 


def name_root_lineage(root_group,group_set,group_lineage):      
    group_lineage[root_group] = f'0000.0000' #root name
    group_set.remove(root_group)
    return group_set,group_lineage
        
# # def name_first_lineage(root_group,link_group,group_lineage,group_timemk): 
#     index = link_group.index
#     index_first_lineage_target = np.where(link_group['source_group'] == root_group)
#     index_first_lineage_target = index[index_first_lineage_target[0]]
#     group_first_lineage_target = link_group['target_group'][index_first_lineage_target]
#     group_timemk_ingeneration = []  
#     for i in group_first_lineage_target:
#         group_timemk_ingeneration.append([i,group_timemk[i]])
#     group_timemk_ingeneration =  pd.DataFrame(group_timemk_ingeneration, columns = ['group','timemk']) 
#     group_timemk_ingeneration_sort = group_timemk_ingeneration.sort_values(by = 'timemk')   #按照时间排序的一代内的group
#     g = 1
#     index = group_timemk_ingeneration_sort.index
#     '''
#     按树的结构分析，如果第一层子节点是独立的，不能组成同一个支系，那么这样的处理是可行的，
#     但如果子节点不是独立的，并且可以和同层的子节点组成同一个支系，
#     那么这里的循环处理可能会出现问题，因为这里的组别可能会产生覆盖，
#     但如果这只是统计支系/组别的数量，那么这样的处理是可行的
#     ------------------------------------------------
#     2024/04/04
#     如果同一层的节点中存在相同的组别，那么时间靠后的节点会覆盖靠前的节点
#     ===============================================================================
#     2024/04/21
#     这里的group一定是互不相同的，因为它们是root的target，target是唯一的
#     '''
#     for i in index:         
#         group_lineage[group_timemk_ingeneration_sort['group'][i]] = f'{"%04d" % g}.0001'    #name
#         g +=1 
#     return group_lineage
def name_first_lineage(root_group, link_group, group_lineage, group_timemk): 
    index_first_lineage_target = link_group.index[link_group['source_group'] == root_group]
    group_first_lineage_target = link_group.loc[index_first_lineage_target, 'target_group']
    
    group_timemk_ingeneration = []

    for group_id in group_first_lineage_target:
        group_timemk_ingeneration.append([group_id, group_timemk[group_id]])

    group_timemk_ingeneration = pd.DataFrame(group_timemk_ingeneration, columns=['group', 'timemk']) 
    group_timemk_ingeneration_sort = group_timemk_ingeneration.sort_values(by='timemk')

    # 对每个group进行命名
    g = 1
    for group_id, timemk in group_timemk_ingeneration_sort.itertuples(index=False):
        group_lineage[group_id] = f'{"%04d" % g}.0001'    #name
        g += 1 

    return group_lineage


# ==========================================================================================
def judge_cycle_lineage(subgroup_node_dict, subgroup_edge,group_subground):
        node_subgroup = {}
#        change_root = 0
        for k in subgroup_node_dict:
            for j in subgroup_node_dict[k]:
                node_subgroup[j] = k        
        link_subgroup_dict = {}  
        for i in subgroup_node_dict.keys():     #target group
            node_ingroup = subgroup_node_dict[i] #target node
            node_source = [subgroup_edge[j] for j in node_ingroup if j in subgroup_edge]        # source node
            if len(node_source) > 0:
                group_source = list(set([node_subgroup[k] for k in node_source]))
                j = [k for k in group_source if k != i]
                '''
                这里的j和之前一样取了第一个元素，
                我在之间的位置选择了众数
                '''
                # targetnode的subgroup和source node的subgroup
                if len(j) > 0:
                    link_subgroup_dict[i] = j[0]                   
#        link_subgroup = pd.DataFrame(list(link_subgroup_dict.items()), columns = ['target_group','source_group'])            
        root_subgroup = [i for i in subgroup_node_dict.keys() if i not in  link_subgroup_dict][0] 
        subgroup_group ={j:i for i in group_subground for j in group_subground[i]}
        group_subground_copy = group_subground
        root_group = subgroup_group[root_subgroup]
        group_source_subgroup_dict = {}
        for j in group_subground_copy[root_group]:
            if j != root_subgroup:
               '''
               这里的group_source_subgroup_dict是一个字典，key是source group，value是target subgroup
               '''
               group_source_subgroup_dict.setdefault(subgroup_group[link_subgroup_dict[j]],[]).append(j)
            else:
               group_source_subgroup_dict.setdefault(root_group,[]).append(root_subgroup) 
        '''
        把root_group重新分组后，除了root_subgroup的其他父节点不在root_group的subgroup都划分到别的组别（父节点的组别）中
        '''
        if len(set(group_source_subgroup_dict)) > 1:
            for j in group_source_subgroup_dict:
                if j !=root_group:
                   for k in group_source_subgroup_dict[j]:
                       group_subground[j] = group_subground[j]+[k] 
                       group_subground[root_group].remove(k)
        for i in group_subground_copy:
            if i != root_group:
                group_source = []
                for j in group_subground_copy[i]:
                    if j in link_subgroup_dict:
                        group_source.append(subgroup_group[link_subgroup_dict[j]])
#                group_source = [subgroup_group[link_subgroup_dict[j]] for j in group_subground_copy[i]]
                if (len(set(group_source)) > 2) or (len(set(group_source))==2 and (i not in group_source)) :
                    group_node = {}
                    group_subgroup_temp = {}
                    for j in group_subground_copy[i]:
                        node = subgroup_node_dict[j]
                        for k in node:
                            # source的group：target的node列表
                            group_node.setdefault(subgroup_group[link_subgroup_dict[j]],[]).append(k)
                        group_subgroup_temp.setdefault(subgroup_group[link_subgroup_dict[j]],[]).append(j)
                    # 组别
                    group_source = np.array([j for j in group_node.keys()])
                    # 组别对应的target_node数量
                    node_number = np.array([len(group_node[j]) for j in group_node])
                    index = np.where(node_number == max(node_number))                    
                    temp_group_source = group_source[index[0][0]]
                    # target_node数量最多的source_group对应的target_subgroup列表
                    left_subgroup = group_subgroup_temp[temp_group_source]   
                    '''   
                    # 如果target_subgroup不在node最多的source_group对应的target_subgroup中
                    # 则把其合并到其source_group中
                    '''
                    for j in group_subground_copy[i]:            
                        if j not in left_subgroup:                        
                           group_subground[subgroup_group[link_subgroup_dict[j]]] = group_subground[subgroup_group[link_subgroup_dict[j]]]+[j] 
                           group_subground[i].remove(j)               
        subgroup_group ={j:i for i in group_subground for j in group_subground[i]}
        return group_subground,link_subgroup_dict, subgroup_group,root_subgroup


def generate_new_group_SNP(SNP_threshold,subgroup_SNP,nodeid_group_dict, subgroup_node_dict,subgroup_edge):
    #判断根部与连接节点间杰卡德，确定root是否被断开
#    max_group = max(nodeid_group_dict.values())
    A_B_J = []   #A group B group J Jaccard
    number = len(subgroup_SNP)
    A_B_J_dict = {}
    # 子集和子集之间的杰卡德相似度
    for i in np.arange(number-1):
        for j in np.arange(i+1, number):
            u = subgroup_SNP[i]
            v = subgroup_SNP[j]
            J = my_Jaccard_similarity(u, v)
            A_B_J.append([i,j,J])       #如果两个subgroup之间的杰卡德系数大于SNP_threshold，则连边
            A_B_J_dict[f'{i}_{j}'] = J
            A_B_J_dict[f'{j}_{i}'] = J
    A_B_J = pd.DataFrame(A_B_J, columns = ['A','B','J'])
    index_J = np.where(A_B_J['J'] >= SNP_threshold)
    if len(index_J[0]) > 0:
        # group_subground是对子集进行分组，将相似的子集放在一起
        group_subground = {}
        degree_node = list(set(A_B_J['A'])|set(A_B_J['B']))
        n = 0
        while (len(degree_node) > 0) :
            G = nx.petersen_graph()
            G.clear()
            G.add_nodes_from(degree_node)
            number = len(degree_node)
            for i in np.arange(number-1):
                for j in np.arange(i+1, number):
                    # 当两个节点之间的杰卡德系数大于SNP_threshold时，将两个节点连接
                    if (A_B_J_dict[f'{degree_node[i]}_{degree_node[j]}'] >= SNP_threshold):
#                        J = A_B_J_dict[f'{degree_node[i]}_{degree_node[j]}']
#                        weight = round(math.exp(J),2)                        
                        G.add_edge(degree_node[i],degree_node[j])        
#        A_B = zip(A_B_J['A'][index_J[0]],A_B_J['B'][index_J[0]])
 #           G.add_edges_from(A_B)   
 #           pos = nx.spring_layout(G)
#            nx.draw(G, pos, font_size = 10, with_labels=(True), node_color = 'red')
 #           plt.show()  
            # 计算每个节点的度（连接的边的数量，包括入度和出度）
            degree = G.degree()
            degree = dict(degree)
            degree = pd.DataFrame(list(degree.items()), columns = ['subgroup','degree'])  
            degree = degree.sort_values(by = 'degree')
            degree = degree[::-1]
            degree.index = np.arange(len(degree))
            degree_node = degree['subgroup']
            max_degree = degree_node[0]
            degree_node = degree_node.drop([0])           
            list_subgroup = []
            list_subgroup = list_subgroup + [max_degree]
            degree_node_copy = degree_node
            for i in degree_node_copy:
                index_list = degree_node.index
                TF = 1
                for j in list_subgroup:
                    '''
                    相似性高，则纳入该子集；
                    相似性低，则不纳入该子集；
                    直到把所有的子集都纳入到list_subgroup中
                    '''
                    # 如果有一个节点的杰卡德系数小于SNP_threshold(相似性)，则TF = 0，子集不变
                    # 若TF = 1，则将子集加入到list_subgroup中
                    TF = TF * (A_B_J_dict[f'{i}_{j}'] >= SNP_threshold)
                if TF:
                    list_subgroup = list_subgroup + [i]
                    index_delete = np.where(degree_node == i)
                    index_delete = index_list[index_delete[0]]
                    degree_node = degree_node.drop(index_delete)
            degree_node = degree_node.tolist()       
#                    print(degree_node)
#                    print(index_list)
            group_subground[n] = list_subgroup
            n += 1            #加数量判断
    else:
        group_subground = {}
        for i in subgroup_SNP:
            group_subground[i] = [i]
 #   maxgroup = max(nodeid_group_dict.values())
    n = len(group_subground)
    if n > 1:
     ####################### 判断支系循环情况,若不需要判断，此段可删除，不影响程序运行
    #      group_subground,link_subgroup_dict, subgroup_group,root_subgroup = judge_cycle_lineage(subgroup_node_dict, subgroup_edge,group_subground)
    #      M = 1
    #      while M == 1:
    #         M = 0
    #         group_subground = group_subground
    #         for i in group_subground:
    #             if len(group_subground[i]) > 1:
    #                 g = nx.petersen_graph()
    #                 g.clear()
    #                 g.add_nodes_from(group_subground[i]) 
    #                 # 父子subgroup都在该组时，创建边
    #                 for j in group_subground[i]:
    #                     if j in link_subgroup_dict:
    #                         if link_subgroup_dict[j] in group_subground[i]:
    #                             g.add_edge(link_subgroup_dict[j],j)
    #                 degree = g.degree()
    #                 degree = dict(degree)
    #                 degree = pd.DataFrame(list(degree.items()), columns = ['subgroup','degree'])  
    #                 index_list = degree.index
    #                 zero_node_index = np.where(degree['degree'] == 0)
    #                 if len(zero_node_index[0]) > 0:
    #                     degree = g.degree()
    #                     degree = dict(degree)
    #                     group=[]
    #                     for l in degree:
    #                         if l in link_subgroup_dict:                                
    #                             group.append(subgroup_group[link_subgroup_dict[l]]) 
    #                     if root_subgroup in group_subground[i]:                          
    #                        group.append(i)
    #                        if len(set(group)) > 1:
    #                           M = 1
    #                           group_subground,link_subgroup_dict, subgroup_group,root_subgroup = judge_cycle_lineage(subgroup_node_dict, subgroup_edge,group_subground)
    #                     else:                                                 
    #                         if (len(set(group)) > 2) or (len(set(group))==2 and (i not in group)):
    #                            M = 1
    #                            group_subground,link_subgroup_dict, subgroup_group,root_subgroup = judge_cycle_lineage(subgroup_node_dict, subgroup_edge,group_subground)
    # #                       break
     ##############################################################################################
         n = len(group_subground)
         for i in np.arange(1, n):
                maxgroup = max(nodeid_group_dict.values())
                for j in group_subground[i]:
                    for k in subgroup_node_dict[j]:
                        nodeid_group_dict[k] = maxgroup + 1
    return nodeid_group_dict,group_subground

def networkx_node_ingroup(nodes,source_target_distance,nodeid_SNP_dict): #group内节点之间的连接
    target_index_dict = dict(zip(source_target_distance['target'],source_target_distance['target'].index)) #node: index
    source_index_dict = dict(zip(source_target_distance['source'].index, source_target_distance['source'])) #index: node 
    G = nx.petersen_graph()
    G.clear()
    G.add_nodes_from(nodes)
    subgroup_edge = {}
    for i in nodes:
        i = int(i)
        if i in target_index_dict:
           index = target_index_dict[i] 
           source_node = source_index_dict[index]
        #    target和source都在当前组内时，创建边
           if source_node in nodes:                 
               J = my_Jaccard_similarity(nodeid_SNP_dict[source_node],nodeid_SNP_dict[i])
               weight = round(math.exp(J),2)
               G.add_edge(source_node, i, weight = int(weight*100))
               subgroup_edge[i] = source_node
    # 有组内边的G，和组内边的字典（target，source）
    return G,subgroup_edge

def subgroup_SNPpro(subgroup_node_dict,nodeid_SNP_dict): #集中每个subgroup中节点的SNP
    subgroup_SNP = {}
    '''
    这里SNP不正确
    ================================================
    修改至循环里
    '''
    # SNP = []
    for i in subgroup_node_dict:
        SNP = []
        for k in subgroup_node_dict[i]:
#            k = str(k)
            SNP = SNP + nodeid_SNP_dict[k]
        subgroup_SNP[i] = list(set(SNP))
    return subgroup_SNP

def link_subgroup(G, subgroup_node_dict):   #一个group内部不同subgroup之间的连接关系
    edges = list(G.edges())
    E = [[i[0], i[1]] for i in edges]
    source_target = pd.DataFrame(E, columns = ['source','target'])
    link_group = []
    index = source_target.index
#    group_set = sorted(subgroup_node_dict.keys())
    for i in subgroup_node_dict:     
        node_ingroup = subgroup_node_dict[i]
        for j in node_ingroup:    #source node
            index_source = np.where(source_target['source'] == j)          
            if index_source[0].size > 0:
                index_source = index[index_source[0]]
                for k in index_source:
                    target_node = source_target['target'][k]
                    if target_node not in node_ingroup:
                        for l in subgroup_node_dict:
                            if (target_node in subgroup_node_dict[l]) & (i != l):
                                link_group.append([i,l]) ##########找到断点,i, target_node:断点所在group, j,target_node断点    ############
    link_group = pd.DataFrame(link_group, columns = ['source_group','target_group'])                        
    return link_group
def find_root_group(link_subgroup):
    target = set(link_subgroup['target_group'])
    for i in set(link_subgroup['source_group']):
        if i not in target:
           root = i 
           break
    return root

# 返回每个支系内容、支系数量、最大支系长度
def generation_group_list(link_group):   #lineage 数量 #从叶子节点开始跟踪团簇变异路径 #找到所有叶子节点
    N_lineage = 0  #lineage 数量
    number_generation_ofalineage = []  #每一个lineage的传播代数 generation
#    root_subgroup_generation = [] 
    '''
    link_group['target_group']中的元素只会对应一个值，
    这个值是link_group['source_group']中最后一个出现的键对应的值。
    但如果不出现target_group重复的情况，这里的代码无误
    =================================================
    2024/04/20
    代码无误
    =================================================
    2024/04/24
    这里需要看下len(link_group['target_group'])和len(set(link_group['target_group']))的值是否相等
    ==> 验证两者相等
    '''
    target_source_dict = dict(zip(link_group['target_group'],link_group['source_group']))
    source_group = set(link_group['source_group'])
    track_generation = []
    for j in target_source_dict:   #link_group['target_group']
        target = j
        groupingeneration_list = []
#        number_generation_ofalineage = []  #每一个lineage的传播代数 generation
        # 从没有子节点的节点开始跟踪团簇变异路径
        if target not in source_group: 
            groupingeneration_list = np.append(groupingeneration_list,target)
            source = target_source_dict[target]
            groupingeneration_list = np.append(groupingeneration_list,source)
            while(source in target_source_dict):
                target = source
                source = target_source_dict[target]
                # print(j, source, target)
                groupingeneration_list = np.append(groupingeneration_list, source)           
            else:  
                # 记录支系及长度 
                track_generation.append(groupingeneration_list[::-1])
                number_generation_ofalineage.append(len(groupingeneration_list))
                N_lineage += 1
    max_number_generation = max(number_generation_ofalineage)    
    return track_generation, N_lineage, max_number_generation

def number_generation_to_root_subgroup(track_generation):
    for i in track_generation:
        N = 0
        group_number_generation = {}
        for j in i:
            group_number_generation[j] = N
            N += 1
    return group_number_generation

def Jaccard_root_group_SNP(root_subgroup,subgroup_SNP):   #计算
    J_r_g = {}
    u = subgroup_SNP[root_subgroup]
    for i in subgroup_SNP:
        v = subgroup_SNP[i]
        J = my_Jaccard_similarity(u, v)
        J_r_g[i] = J
    return J_r_g        
 
# # def link_grouppro(Groupid_nodeid_SNP,group_node_dict,source_target_distance):   
# #    source_target = source_target_distance
#     target_source_dict = dict(zip(source_target_distance['target'],source_target_distance['source']))
#     node_group_dict = dict(zip(Groupid_nodeid_SNP['nodeid'],Groupid_nodeid_SNP['Groupid']))
#     link_group = []
#     for i in group_node_dict.keys():     #target group
#         node_ingroup = group_node_dict[i] #target node
#         node_source = [target_source_dict[j] for j in node_ingroup if j in target_source_dict]        # source node
#         if len(node_source) > 0:
#            group_source = list(set([node_group_dict[k] for k in node_source]))
#         #    print(i)
#         #    print(group_source)
#            j = [k for k in group_source if k != i]
#            '''
#            这里j为什么只取第一个元素呢，
#            如果group_source中有多个元素呢
#            ---------------------------------------
#            2024/04/04
#            这里可以考虑取j集合中的众数，
#            或者把j中的每个元素于组别i分别存入link_group中
#            =================================================
#            2024/04/20
#            已修改为将j中的众数存入link_group中
#            '''
#            if len(j) > 0:
#             #    这里的link_group存入的是source和target不一致的group的情况，但是没有考虑完全
#                 # link_group.append([j[0],i])
#             #    计算j中的众数
#                 j_most = Counter(j).most_common(1)
#                 link_group.append([j_most[0][0],i])
#         #    print(link_group)
#     link_group = pd.DataFrame(link_group, columns = ['source_group','target_group'])                        
#     return link_group
# TODO：根据该组内根节点的source_node的group确定
# def link_grouppro(Groupid_nodeid_SNP, group_node_dict, source_target_distance):   
#     target_source_dict = dict(zip(source_target_distance['target'], source_target_distance['source']))
#     source_group_dict = dict(zip(Groupid_nodeid_SNP['nodeid'], Groupid_nodeid_SNP['Groupid']))
#     link_group = []

#     for target_group in group_node_dict.keys():     
#         target_nodes = group_node_dict[target_group] 
#         source_nodes = [target_source_dict[node] for node in target_nodes if node in target_source_dict]

#         if len(source_nodes) > 0:
#             source_groups = list(set([source_group_dict[node] for node in source_nodes]))
#             most_common_group = Counter([k for k in source_groups if k != target_group]).most_common(1)

#             if most_common_group:
#                 link_group.append([most_common_group[0][0], target_group])

#     link_group = pd.DataFrame(link_group, columns=['source_group', 'target_group'])                        
#     return link_group
def link_grouppro(Groupid_nodeid_SNP, group_node_dict, source_target_distance, nodeid_noid_dict):   
    target_source_dict = dict(zip(source_target_distance['target'], source_target_distance['source']))
    source_group_dict = dict(zip(Groupid_nodeid_SNP['nodeid'], Groupid_nodeid_SNP['Groupid']))
    link_group = []
    # 根节点组别
    root_set = set(source_group_dict.keys()) - set(target_source_dict.keys())
    root_group = source_group_dict[list(root_set)[0]]
    for target_group in group_node_dict.keys(): 
        if target_group == root_group:
            continue    
        target_nodes = group_node_dict[target_group] 
        min_num_layer = len(target_source_dict) + 1
        for node in target_nodes:
            if nodeid_noid_dict[node] < min_num_layer:
                min_num_layer = nodeid_noid_dict[node]
                final_node = node
        link_group.append([source_group_dict[target_source_dict[final_node]], target_group])

    link_group = pd.DataFrame(link_group, columns=['source_group', 'target_group'])                        
    return link_group

# 修正网络
def fix_groupnet(group_node_dict, cache_nodeid_group_dict, nodeid_group_dict, source_target_distance):
    target_source_dict = dict(zip(source_target_distance['target'], source_target_distance['source']))
    for group_i in group_node_dict.keys():
        nodes = group_node_dict[group_i]
        # 叶子节点
        # 取出该节点所有作为source的索引对应的target，若所有target都不在该组内，则该节点为叶子节点
        leaf = []
        # 找到根节点和叶子节点
        for node in nodes:
            if node in target_source_dict:
                if target_source_dict[node] not in nodes:
                    root = node
            else:
                root = node 
            # 找到叶子节点
            if node not in source_target_distance['source']:
                leaf.append(node)
            else:
                if all([target not in nodes for target in source_target_distance['target'][source_target_distance['source'] == node]]):
                    leaf.append(node)
        if len(nodes) > 1:
            for target_node in leaf:
                alive_group =[] #已经存在的组别
                track_node = [] #记录已经遍历过的节点
                # new
                while target_node != root:
                    source_node = target_source_dict[target_node]
                    track_node.append(target_node)
                    if nodeid_group_dict[target_node] == nodeid_group_dict[source_node]:
                        target_node = source_node
                        continue
                    else:
                        # 父子组别不同，并且
                        alive_group.append(nodeid_group_dict[target_node])
                        if nodeid_group_dict[source_node] in alive_group:
                            # 吸收子节点，直到source_node的组别与target相同
                            for node_track in track_node[::-1]:
                                if nodeid_group_dict[node_track] == nodeid_group_dict[source_node]:
                                    break
                                nodeid_group_dict[node_track] = nodeid_group_dict[source_node]
                            # 删除target_node的组别
                            alive_group.remove(nodeid_group_dict[target_node])
                    target_node = source_node
                    
    return nodeid_group_dict
                        



def refine_group_SNP(Groupid_nodeid_SNP,group_node_dict, source_target_distance,SNP_threshold):
    # 计时开始
    start = time.time()
    SNP_threshold = SNP_threshold
    group_set = sorted(set(Groupid_nodeid_SNP['Groupid']))
    SNP = []
    for i in  Groupid_nodeid_SNP['SNP']:
       snp = []
       if i != '[]':
            for j in eval(i):   
                snp.append(j.strip())
       SNP.append(snp)
           
    nodeid_SNP_dict = dict(zip([i for i in Groupid_nodeid_SNP['nodeid']],SNP))
    SNP = []    
    nodeid_group_dict = dict(zip(Groupid_nodeid_SNP['nodeid'],Groupid_nodeid_SNP['Groupid']))

    for i in group_set:  #逐group处理
        print(f'{i+1}/{len(group_set)}')
        nodes = [int(j) for j in group_node_dict[i]]  #group内的节点
        G,subgroup_edge = networkx_node_ingroup(nodes,source_target_distance,nodeid_SNP_dict) #group内节点之间的连接
        # TODO:这里换了方法（Leiden算法）,使用了权重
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
        partition = la.find_partition(G_ig, la.ModularityVertexPartition, weights='weight')
        # 将分区结果转换为与之前相同的格式
        subgroup_node_dict = {}
        for node, community in enumerate(partition.membership):
            if community not in subgroup_node_dict:
                subgroup_node_dict[community] = []
            subgroup_node_dict[community].append(G_ig.vs[node]['name'])

        subgroup_SNP = subgroup_SNPpro(subgroup_node_dict,nodeid_SNP_dict)  #subgroup:SNP
        nodeid_group_dict,group_subground = generate_new_group_SNP(SNP_threshold,subgroup_SNP,nodeid_group_dict,subgroup_node_dict,subgroup_edge)
        nodeid_group = pd.DataFrame(list(nodeid_group_dict.items()), columns = ['node','group'])

    Groupid_nodeid_SNP['nodeid'] = nodeid_group['node']
    Groupid_nodeid_SNP['Groupid'] = nodeid_group['group']
    # 计时结束
    end = time.time()
    print('Running time: %s Seconds'%(end-start))
    return Groupid_nodeid_SNP, nodeid_SNP_dict, nodeid_group_dict
#def sequence_lineage(Groupid_nodeid_SNP, group_lineage, path,filename_json):
# 返回支系序列（列表）及其对应的支系
def sequence_lineage(Groupid_nodeid_SNP, group_lineage, Groupid_nodeid_seqid_date):        
    node_sequence = {}
#    with open(path+filename_json, "r") as jfile:
#         cont = json.load(jfile)    
#    for i in cont['nodes']:
#        node = int(i['id'].replace('Node_',''))
#        for j in i['Virus']: 
#            sequence = j["acc"]
#            node_sequence.setdefault(node,[]).append(sequence)
    index =Groupid_nodeid_seqid_date.index
    for i in index:
        node_sequence.setdefault(Groupid_nodeid_seqid_date['nodeid'][i],[]).append(Groupid_nodeid_seqid_date['seqid'][i])        
    node_group = dict(zip(Groupid_nodeid_SNP['nodeid'],Groupid_nodeid_SNP['Groupid']))        
    sequence = []
    lineage = []
    for i in node_sequence:
        acc = node_sequence[i]
        sequence.append(acc)
        group = node_group[i]
        linea = group_lineage[group]
        lineage.append(linea)
    Sequence_lineage = pd.DataFrame(zip(sequence,lineage), columns = ['sequence','lineage'])        
    return Sequence_lineage   

# 把小于序列规定数量的组别合并到其对应的source组别中
def merge_small_lineage(sequence_number, link_group, Groupid_nodeid_seqid_date, group_node_dict, Groupid_nodeid_SNP, group_gsnp_dict, merge_similarity):
    node_sequence = {}
    index = Groupid_nodeid_seqid_date.index
    for i in index:
        node_sequence.setdefault(Groupid_nodeid_seqid_date['nodeid'][i],[]).append(Groupid_nodeid_seqid_date['seqid'][i])            
    group_number_sequence_small = {}
    for i in group_node_dict:
        number = 0
        for j in group_node_dict[i]:
            # print(j in node_sequence)
            if j in node_sequence:
                number += len(node_sequence[j])
        # number是一个组别中的序列数量
        if number < sequence_number:
           group_number_sequence_small[i] = number
    link_group_dict = dict(zip(link_group['target_group'],link_group['source_group']))
    index = Groupid_nodeid_SNP.index
    for i in group_number_sequence_small:
        # 把小于序列规定数量的组别合并到其对应的source组别中
        if i in link_group_dict:
            # TODO:当source_group和target_group的杰卡德系数大于SNP_threshold时，才能合并
            temp_value = link_group_dict[i]
            # 计算source_group和target_group的杰卡德系数
            # 均不为空时计算杰卡德系数
            J = my_Jaccard_similarity(group_gsnp_dict[temp_value], group_gsnp_dict[i])
            if J >= merge_similarity:
                index_group = np.where(Groupid_nodeid_SNP['Groupid'] == i)
    #           Groupid_nodeid_SNP['Groupid'][index[index_group]] = link_group_dict[i]             #source_group
    #           temp_value = link_group_dict[i]
    #           Groupid_nodeid_SNP['Groupid'][index[index_group]] = temp_value
                for f in index_group[0]:
                
                #    TODO:这里可能需要修改
                #    Groupid_nodeid_SNP['Groupid'][index[f]] = temp_value             #source_group
                    Groupid_nodeid_SNP.loc[index[f], 'Groupid'] = temp_value
            
    return Groupid_nodeid_SNP



def save_mutation_for_each_lineage(group_lineage, Groupid_nodeid_SNP, nodeid_SNP_dict):    
    index = Groupid_nodeid_SNP.index
    lineage_mutaion = {}
    for i in group_lineage:
        lineage_mutaion[group_lineage[i]] = []    
    for i in index:
        node = Groupid_nodeid_SNP['nodeid'][i]
        group = Groupid_nodeid_SNP['Groupid'][i]
        lineage_mutaion[group_lineage[group]] = lineage_mutaion[group_lineage[group]] + nodeid_SNP_dict[node]
    for i in lineage_mutaion:
        lineage_mutaion[i] = set(lineage_mutaion[i])   
    return lineage_mutaion

def create_root_kids_dict(Groupid_nodeid_SNP,source_target_distance):
    target_source_dict = dict(zip(source_target_distance['target'],source_target_distance['source']))
    group_node_dict = {}
    index = Groupid_nodeid_SNP.index
    for i in index:
        group_node_dict.setdefault(Groupid_nodeid_SNP['Groupid'][i],[]).append(Groupid_nodeid_SNP['nodeid'][i])
    node_group_dict = dict(zip(Groupid_nodeid_SNP['nodeid'],Groupid_nodeid_SNP['Groupid']))
    
    root_kids_dict = {}
    for group in group_node_dict:
        nodes = group_node_dict[group]
        # 找到根节点
        for node in nodes:
            if node in target_source_dict:
                if target_source_dict[node] not in nodes:
                    root = node
                    break
            else:
                root = node 
                break
        root_kids_dict[root] = nodes
    return root_kids_dict

# TODO：这里层数小的是根节点，层数大的是叶子节点
def nodeid_to_noid(source_target_distance):
    target_source_dict = dict(zip(source_target_distance['target'],source_target_distance['source']))
    source_target_dict = {}
    nodeid_noid_dict = {}
    num_layer = 0
    source_set = set(source_target_distance['source'])
    # 根节点
    for source in source_set:
        if source not in target_source_dict:
            root = source
            break
    for target in target_source_dict:
        source_target_dict.setdefault(target_source_dict[target], []).append(target)
    # 叶子节点
    leaf_nodes = set(source_target_distance['target']) - set(source_target_distance['source'])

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

# 位点中不在265-29674这个范围内的突变去除
def refine_snp(lineage_snp_dict):
    new_lineage_snp_dict = {}
    for key in lineage_snp_dict:
        new_lineage_snp_dict[key] = [
            i for i in lineage_snp_dict[key]
            if '(' in i and i.split('(')[0].isdigit() and 265 <= int(i.split('(')[0]) <= 29674
        ]
    return new_lineage_snp_dict

    
def get_group_gsnp(path_mut, Groupid_nodeid_SNP, group_node_dict, node_sequence, SNP_threshold=0):
    # 提取所有的序列
    group_seq_dict = {}
    seq_list = []
    for group in group_node_dict:
        group_seq_dict[group] = []
        for node in group_node_dict[group]:
            seq_list.extend(node_sequence[node])
            group_seq_dict[group].extend(node_sequence[node])
    group_num_seq = {}
    for i in group_seq_dict:
        group_num_seq[i] = len(group_seq_dict[i])
    
    # SNP
    seq_snp ={}
    # 初始化一个空的 DataFrame 来存储结果
    mut = pd.DataFrame(columns=['col1', 'col2', 'col3'])
    # 以块的形式读取数据
    chunksize = 10 ** 6  # 调整这个值以适应你的内存
    for chunk in pd.read_csv(f"{path_mut}Mutation.txt", sep='\t', names=['col1', 'col2', 'col3'], chunksize=chunksize):
        # 对每个块进行处理
        chunk['col3'] = chunk['col3'].fillna('').str.split(';')
        # 将处理后的块添加到结果 DataFrame 中
        mut = pd.concat([mut, chunk])
    # 使用col2和col3创建字典
    sequence_snp_dict = dict(zip(mut['col2'], mut['col3']))
    # 更新seq_snp
    for seq in seq_list:
        seq_snp[seq] = sequence_snp_dict[seq]

    group_gsnp_dict = {}
    group_snp_dict = {}
    # index = Groupid_nodeid_SNP.index 
    # for i in np.arange(len(Groupid_nodeid_SNP['Groupid'])):
    #     group_snp_dict.setdefault(Groupid_nodeid_SNP
    #                                 ['Groupid'][index[i]],[]).extend(eval(Groupid_nodeid_SNP['SNP'][index[i]]))
    for i in group_seq_dict:
        group_snp_dict[i] = []
        for seq in group_seq_dict[i]:
            group_snp_dict[i].extend(seq_snp[seq])

    # TODO:位点中不在265-29674这个范围内的突变去除
    group_snp_dict = refine_snp(group_snp_dict)

    for i in group_snp_dict:
        # 将列表中出现频率高于SNP_threshold的元素提取出来
        group_gsnp_dict[i] = set(k for k, v in Counter(group_snp_dict[i]).items() if v/group_num_seq[i] >= SNP_threshold)
    return group_gsnp_dict


if __name__ == '__main__':
#    argc = len(sys.argv)
#    if argc == 0:
#        path = '.'
#    else :
#        path = sys.argv[1]
    # TODO:获取命令行参数(年、月、输出文件夹)   eg:2024\01
    avg1 = sys.argv[1]
    avg2 = sys.argv[2]
    avg3 = sys.argv[3]
    print(avg1 , avg2 , avg3)

    # for pidx in range(1,3):
    #读取数据
    # TODO：FOR Linux
    path_mut = './'
    path = f'./{avg1}_{avg2}/out1/'     
    output_path = f'{avg3}/{avg1}_{avg2}/'
    # 确保output_path存在
    if not os.path.exists(output_path):
        os.makedirs(output_path)
    # path = 'p1/'
    # output_path = 'p1/'
    # if os.path.exists(path+'Groupid_nodeid_SNP'):
    #    os.remove(path+'Groupid_nodeid_SNP')
    # if os.path.exists(path+'source_target_distance'):
    #    os.remove(path+'source_target_distance')    
    # if os.path.exists(path+'Groupid_nodeid_seqid_date'):
    #   os.remove(path+'Groupid_nodeid_seqid_date')   
    # TODO：FOR Linux
    filename_json = "haplotype_loci_group.json"
    SNP_threshold = 0.6
    merge_similarity = 0.6
    # merge_similarity = 0
    # TODO:这里的数目需要确定
    sequence_number = 10 # 支系中含有的最少的序列数量
    get_data_from_json(path,filename_json, output_path)
    Groupid_nodeid_SNP =  pd.read_csv(output_path+'Groupid_nodeid_SNP',sep = '\t')
    source_target_distance = pd.read_csv(output_path+'source_target_distance',sep = '\t')   
    source_target_distance.columns=['source','target','distance']
    # 把source_target_distance中的distance的数据类型转换为int
    # 将无法转换为数字的值转换为NaN
    # source_target_distance['distance'] = pd.to_numeric(source_target_distance['distance'], errors='coerce')
    # most_frequent = source_target_distance['distance'].mode()[0]
    # # 将NaN替换为最频繁出现的值
    # source_target_distance['distance'] = source_target_distance['distance'].fillna(most_frequent)
    # # 将distance列转换为整数
    # source_target_distance['distance'] = source_target_distance['distance'].astype(int)
    Groupid_nodeid_seqid_date = pd.read_csv(output_path+'Groupid_nodeid_seqid_date', sep = '\t') 
    nodeid_noid_dict = nodeid_to_noid(source_target_distance)

    # Groupid_nodeid_SNP,link_group = find_breakpoint_estimate_cluster(Groupid_nodeid_SNP,source_target_distance)  #输出更新Groupid_nodeid_SNP  找团簇之间的断点及判断断点归属团簇
    # TODO:获取组别->筛选SNP字典
    time_s = time.time()
    # TODO:断点归属
    node_sequence = {}
    index = Groupid_nodeid_seqid_date.index
    for i in index:
        node_sequence.setdefault(Groupid_nodeid_seqid_date['nodeid'][i],[]).append(Groupid_nodeid_seqid_date['seqid'][i])            

    group_node_dict = {}
    index = Groupid_nodeid_SNP.index 
    for i in np.arange(len(Groupid_nodeid_SNP['Groupid'])):
        group_node_dict.setdefault(Groupid_nodeid_SNP
                                    ['Groupid'][index[i]],[]).append(Groupid_nodeid_SNP['nodeid'][index[i]])
    group_gsnp_dict = get_group_gsnp(path_mut, Groupid_nodeid_SNP, group_node_dict, node_sequence, SNP_threshold=0.6)
    Groupid_nodeid_SNP,link_group = find_breakpoint_estimate_cluster(Groupid_nodeid_SNP, source_target_distance, group_gsnp_dict, nodeid_noid_dict)
    
    # Groupid_nodeid_SNP,link_group = find_breakpoint_estimate_cluster(Groupid_nodeid_SNP, source_target_distance)  #输出更新Groupid_nodeid_SNP  找团簇之间的断点及判断断点归属团簇
    time_end = time.time()
    print('Running time: %s Seconds'%(time_end-time_s))
    # 统计粗粒度划分的组别节点及组别根节点
    # root_kids_dict = create_root_kids_dict(Groupid_nodeid_SNP,source_target_distance)
    print('over 1!!!!!!!!!!!!!!!!!!!')
    ########################切换序列提交时间################
#    path1 = 'D:\\李洪宇课题\\metadata_2022_08_15_16_03_57\\'
#    metadata =  pd.read_csv(path1+'metadata.tsv',sep = '\t')
#    sequence_submissiontime = dict(zip(metadata['Related ID'],metadata['Submission Date']))
#    metadata = []
#    index = Groupid_nodeid_seqid_date.index
#    for i in index:
#        if Groupid_nodeid_seqid_date['seqid'][i] in sequence_submissiontime:
#           Groupid_nodeid_seqid_date['timemk'][i] = time.mktime(time.strptime(sequence_submissiontime[Groupid_nodeid_seqid_date['seqid'][i]], "%Y-%m-%d")) 
#        else:
#           Groupid_nodeid_seqid_date['timemk'][i] = time.mktime(time.strptime('2020-07-30', "%Y-%m-%d"))   
#    sequence_submissiontime = {}
    
#根据更新Groupid_nodeid_SNP，判断group内部是否需要分割出更精细的group
    group_node_dict = {}
    index = Groupid_nodeid_SNP.index 
    for i in np.arange(len(Groupid_nodeid_SNP['Groupid'])):
        group_node_dict.setdefault(Groupid_nodeid_SNP
                                    ['Groupid'][index[i]],[]).append(Groupid_nodeid_SNP['nodeid'][index[i]])  
    # cache_nodeid_group_dict = dict(zip(Groupid_nodeid_SNP['nodeid'],Groupid_nodeid_SNP['Groupid']))
    # Groupid_nodeid_SNP, nodeid_SNP_dict, nodeid_group_dict = refine_group_SNP(Groupid_nodeid_SNP, group_node_dict,source_target_distance,SNP_threshold)
    # TODO:不进行进一步地细分
    SNP_tmp = []
    for i in  Groupid_nodeid_SNP['SNP']:
       snp = []
       if i != '[]':
            for j in eval(i):   
                snp.append(j.strip())
       SNP_tmp.append(snp)
           
    nodeid_SNP_dict = dict(zip([i for i in Groupid_nodeid_SNP['nodeid']],SNP_tmp))
    nodeid_group_dict = dict(zip(Groupid_nodeid_SNP['nodeid'],Groupid_nodeid_SNP['Groupid']))
    # 处理中间节点突出的情况
    # nodeid_group_dict = fix_groupnet(group_node_dict, cache_nodeid_group_dict, nodeid_group_dict, source_target_distance)
    # 使用nodeid_group_dict更新Groupid
    Groupid_nodeid_SNP['Groupid'] = Groupid_nodeid_SNP['nodeid'].map(nodeid_group_dict)
    Groupid_nodeid_seqid_date['Groupid'] = Groupid_nodeid_seqid_date['nodeid'].map(nodeid_group_dict)
    print('over 2!!!!!!!!!!!!!!!')
    group_node_dict = {}
    for i in np.arange(len(Groupid_nodeid_SNP['Groupid'])):
        group_node_dict.setdefault(Groupid_nodeid_SNP
                                    ['Groupid'][i],[]).append(Groupid_nodeid_SNP['nodeid'][i]) 
    link_group = link_grouppro(Groupid_nodeid_SNP,group_node_dict,source_target_distance, nodeid_noid_dict) 
    print('over 3!!!!!!!!!!!!!!!!!')
    print("团簇数量是：",len(set(Groupid_nodeid_SNP['Groupid'])))
    ############判断每个支系中序列数量，并将支系中序列数量少的支系合并##############
    group_gsnp_dict = get_group_gsnp(path_mut, Groupid_nodeid_SNP, group_node_dict, node_sequence, SNP_threshold=0.6)
    # TODO: 这里需要合并的支系数量待定
    Groupid_nodeid_SNP = merge_small_lineage(sequence_number, link_group, 
                        Groupid_nodeid_seqid_date, group_node_dict,Groupid_nodeid_SNP, group_gsnp_dict, merge_similarity)
    print("团簇数量是：",len(set(Groupid_nodeid_SNP['Groupid'])))
    # 获得nodeid_group_dict
    nodeid_group_dict = dict(zip(Groupid_nodeid_SNP['nodeid'],Groupid_nodeid_SNP['Groupid']))
    # 使用nodeid_group_dict更新Groupid
    Groupid_nodeid_seqid_date['Groupid'] = Groupid_nodeid_seqid_date['nodeid'].map(nodeid_group_dict)
    print('over 4!!!!!!!!!!!!!!!!!')
    group_node_dict = {}
    for i in np.arange(len(Groupid_nodeid_SNP['Groupid'])):
        group_node_dict.setdefault(Groupid_nodeid_SNP
                                    ['Groupid'][i],[]).append(Groupid_nodeid_SNP['nodeid'][i]) 
    link_group = link_grouppro(Groupid_nodeid_SNP,group_node_dict,source_target_distance, nodeid_noid_dict)  
    print('over 5!!!!!!!!!!!!!!!!!')    
#name lineage：root, first_generation, and more generation
    group_node_dict = {}
    group_set = sorted(set(Groupid_nodeid_SNP['Groupid']))
    max_group = max(group_set)
    group_lineage = {}
    group_timemk = []
    node_timemk = []
#    node_set = sorted(set(Groupid_nodeid_seqid_date['nodeid']))
#    index_time = Groupid_nodeid_seqid_date.index
#    for i in Groupid_nodeid_SNP.index:
#        index_node_innode_i = np.where(Groupid_nodeid_seqid_date['nodeid'] == Groupid_nodeid_SNP['nodeid'][i])
#        min_timemk_innode = min(Groupid_nodeid_seqid_date['timemk'][index_time[index_node_innode_i[0]]])
#        node_timemk.append(min_timemk_innode) 
    node_timemk = {}   
    '''
    这里想把相同的nodeid的timemk取最小值，但是这里的nodeid是有重复的，
    这里的取index的做法并不能完成这个功能，
    想要实现目标操作可以
    for i, nodeid in enumerate(Groupid_nodeid_seqid_date['nodeid']):
        node_timemk.setdefault(nodeid,[]).append(Groupid_nodeid_seqid_date['timemk'][i])
    ====================================================================================
    2024.04.14
    已修改为
    for i, nodeid in enumerate(Groupid_nodeid_seqid_date['nodeid']):
        node_timemk.setdefault(nodeid,[]).append(Groupid_nodeid_seqid_date['timemk'][i])
    '''     
    # for i in Groupid_nodeid_seqid_date['nodeid'].index:
    #     node_timemk.setdefault(i,[]).append(Groupid_nodeid_seqid_date['timemk'][i])
    for i, nodeid in enumerate(Groupid_nodeid_seqid_date['nodeid']):
        node_timemk.setdefault(nodeid,[]).append(Groupid_nodeid_seqid_date['timemk'][i])
    for i in node_timemk:
        node_timemk[i] = min(node_timemk[i])
    # 使用一个大的默认值
    default_value = float('inf')
    for i in Groupid_nodeid_SNP['nodeid'].index:
        nodeid = Groupid_nodeid_SNP['nodeid'][i]
        Groupid_nodeid_SNP.loc[i,'timemk'] = node_timemk.get(nodeid, default_value)
        # 存在nodeid不在node_timemk中的情况
        # Groupid_nodeid_SNP.loc[i,'timemk'] = node_timemk[Groupid_nodeid_SNP['nodeid'][i]]
#    Groupid_nodeid_SNP['timemk'] = node_timemk   
    node_timemk = []
#    node_set = []
    target = set(link_group['target_group'])
    index = Groupid_nodeid_SNP.index
    for i in group_set:
        index_node_ingroupi = np.where(Groupid_nodeid_SNP['Groupid'] == i)
        min_timemk_ingroup = min(Groupid_nodeid_SNP['timemk'][index[index_node_ingroupi[0]]])
        group_timemk.append([i,min_timemk_ingroup])
        if i not in target:
            root_group = i
    index = []
    target = set()
    print('over 5!!!!!!!!!!!!!!!!!!!')
    # 每个组别中最早被发现的时间
    group_timemk = pd.DataFrame(group_timemk, columns = ['group','timemk'])
    group_timemk = dict(zip(group_timemk['group'],group_timemk['timemk']))
    group_set,group_lineage = name_root_lineage(root_group,group_set,group_lineage) #root_lineage name    
    group_set = []
    group_lineage = name_first_lineage(root_group,link_group,group_lineage,group_timemk)#first generattion########### 
    group_first_lineage = pd.DataFrame(list(group_lineage.items()), columns = ['group','lineage'])
    # 组别&名称
    group_first_lineage.to_csv(output_path+'group_first_lineage.csv',index = False)    
    group_first_lineage = []
    # 返回每个支系内容、支系数量、最大支系长度
    track_generation, N_lineage, max_number_generation = generation_group_list(link_group) #从叶子节点开始跟踪团簇变异路径 #找到所有叶子节点
    #####逐generation处理并命名
#    group_lineage = name_group_lineage_order_in_generation_inonegeneration_alllineage(link_group,root_group,group_lineage,
#                                                                        track_generation,max_number_generation,N_lineage)
    
#   for i in np.arange(2,max_number_generation):   #将同一generation中不同lineage中的所有group集中，从第二代开始。排序问题：根据每一代的所有支系按照序列提交时间排序
#       temp_group_N_lineage = []    
#       for N in np.arange(N_lineage):   #naming                        
#           if (len(track_generation[N])-1) >= i:
#               temp_group_N_lineage.append(track_generation[N][i])
#       temp_group_N_lineage_set = set(temp_group_N_lineage) #将同一generation中不同lineage中的所有group集中        
#       group_timemk_ingeneration = []        
#       for l in temp_group_N_lineage_set:
#           group_timemk_ingeneration.append([l,group_timemk[l]])
#       group_timemk_ingeneration = pd.DataFrame(group_timemk_ingeneration, columns = ['group','timemk'])
        #按照时间排序一代内的group
#       fa_fatherorder_ch_childtimemk = order_groupingeneration(link_group,group_lineage,group_timemk_ingeneration)   #输出fa_fatherorder_ch_childtimemk       
#       group_lineage = name_group_lineage(i,group_lineage,fa_fatherorder_ch_childtimemk) #naming the group in generation,输出group_lineage
    ###############################################################
    #排序问题：根据从第一代发出的大支系内部的每一代所有支系按照序列提交时间排序
    # group_lineage = name_group_lineage_order_in_generation_inonelargerlineage(link_group,root_group,
#                      group_lineage,track_generation,max_number_generation,group_timemk)
    # 返回完成所有命名后的group_lineage
    # group_lineage = name_group_lineage_order_in_lager_firstlineage(link_group,root_group,group_lineage,track_generation,
    #                                             max_number_generation,N_lineage)
    # 按时间命名/2024.04.20
    group_lineage = name_group_lineage_order_in_lager_firstlineage(link_group,root_group,group_lineage,track_generation,
                                                max_number_generation,N_lineage,group_timemk)
#    group_lineage = name_group_lineage_order_in_generation_inonelargerlineage(link_group,root_group,
#                                                  group_lineage,track_generation,max_number_generation,group_timemk)
    
#保存支系之间的连接关系
    print('over 6!!!!!!!!!!!!!!!!!!!')
    track_generation = []
    target_source_groupdict = dict(zip(link_group['target_group'],link_group['source_group']))
    # TODO:new_name:第一代支系+父亲id+孩子id
    # group_lineage_oldname = group_lineage.copy()
    # for i in group_lineage_oldname:
    #     if group_lineage_oldname[i] == '0000.0000':
    #         group_lineage[i] = '0000.0000.0000'
    #     else:
    #         father_lineage = group_lineage_oldname[target_source_groupdict[i]]
    #         group_lineage[i] = group_lineage_oldname[i].split('.')[0] + '.' + father_lineage.split('.')[1] + '.' + group_lineage_oldname[i].split('.')[1]
    print('over 7!!!!!!!!!!!!!!!!!!!')
    lineage_linkdict = {}
    for i in target_source_groupdict:
        lineage_linkdict[group_lineage[i]] = group_lineage[target_source_groupdict[i]]
    lineage_link = pd.DataFrame(list(lineage_linkdict.items()), columns=['target_lineage','source_lineage'])
    # target和source分别对应的支系
    lineage_link.to_csv(output_path+'lineage_link_ontology.csv',index = False) 
    lineage_link = []
    lineage_linkdict = {}
    target_source_groupdict = {}
    # 输出支系变异位点(并没有设置SNP阈值)
    lineage_mutaion = save_mutation_for_each_lineage(group_lineage, Groupid_nodeid_SNP, nodeid_SNP_dict)
    lineage_mutaion = pd.DataFrame(list(lineage_mutaion.items()), columns = ['lineage','mutation'])
    lineage_mutaion.to_csv(output_path+'lineage_mutaion_ontology.csv',index = False)
    lineage_mutaion = []
#sequence lineage
    # 返回支系序列（列表）及其对应的支系
    Sequence_lineage = sequence_lineage(Groupid_nodeid_SNP, group_lineage, Groupid_nodeid_seqid_date)
#    Sequence_lineage0 = pd.DataFrame()
    Sequence_lineage0 = {}
    n=0
    N =0    
    # 把支系列表中的序列和支系对应起来
    for i in Sequence_lineage['sequence']:  
        for j in i:
#            Sequence_lineage0.loc[n,'sequence'] = j
#            Sequence_lineage0.loc[n,'lineage'] = Sequence_lineage['lineage'][N]                        
#            n += 1
            Sequence_lineage0[j] = Sequence_lineage['lineage'][N]
            
        N += 1
#输出支系、时间
#    lineage_timemk = {}
#    for i in group_timemk:
#        lineage_timemk[group_lineage[i]] = group_timemk[i]
#    lineage_timemk = pd.DataFrame(list(lineage_timemk.items()), columns = ['lineage','timemk'])    
#保存文件
#    num_sametimemk_counter = pd.DataFrame(list(num_sametimemk_counter.items()), columns = ['timemk','number'])
    group_lineage = pd.DataFrame(list(group_lineage.items()),columns = ['group','lineage'])
    print("共产生了",len(set(group_lineage['lineage'])),"个支系")
    # 组别&支系
    group_lineage.to_csv(output_path+'group_lineage_ontology.csv', index = False)
    # 支系
    group_lineage['lineage'].to_csv(output_path+'lineage_list_ontology.csv', index = False, header = False)
    Sequence_lineage0 =  pd.DataFrame(list(Sequence_lineage0.items()),columns = ['sequence','lineage'])
    # 序列名称&支系
    Sequence_lineage0.to_csv(output_path+'sequence_lineage_ontology.csv',index = False)
    
#   lineage_timemk.to_csv(path+'lineage_timemk_ontology.csv',index = False)      
    # 重新写入Groupid_nodeid_SNP和Groupid_nodeid_seqid_date
    Groupid_nodeid_SNP.to_csv(output_path+'Groupid_nodeid_SNP',index = False,sep = '\t')
    Groupid_nodeid_seqid_date.to_csv(output_path+'Groupid_nodeid_seqid_date',index = False,sep = '\t')
    print(f'All over!!!')

