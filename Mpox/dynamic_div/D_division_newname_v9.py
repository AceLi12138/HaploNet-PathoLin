"""
Created on Wed Sep 14 20:30:26 2022

@author: NGDC
"""
    
    
import time
import calendar
from datetime import datetime
import sys
import time
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import os
import csv
from collections import Counter
import networkx as nx
import math

'''
new_lineage_split:新支系中小于n1的支系之一；
to_lineage:转化数量最多的新支系之一；
lineage_link:target/source对应的lineage。
'''
def is_father_child(new_lineage_split,to_lineage, lineage_link):
#    to_lineage_split = [i for i in to_lineage.split('.')]
#    if int(new_lineage_split[0]) == int(to_lineage_split[0]):
#        if int(new_lineage_split[3]) == int(to_lineage_split[1]):
#           if int(new_lineage_split[2]) == int(to_lineage_split[2])-1: 
#               return True
#           else:
#               return False
#        elif int(new_lineage_split[1]) == int(to_lineage_split[3]):
#            if int(new_lineage_split[2]) == int(to_lineage_split[2])+1: 
#                return True
#            else:
#                return False
    #   如果new_lineage_split是to_lineage的父/子支系，则返回True，否则返回False
      if new_lineage_split in lineage_link:
         if lineage_link[new_lineage_split] == to_lineage:
             return True
         else:
             return False
      else:
          if to_lineage in lineage_link:
              if lineage_link[to_lineage] == new_lineage_split:
                  return True
              else:
                  return False
          else:
              return False
      '''
      由于上述判断已经完成return，所以不会执行后续操作
      '''
      if to_lineage in lineage_link:
          if lineage_link[to_lineage] == new_lineage_split:
             return True
          else:
             return False
      else:
         if new_lineage_split in lineage_link:
              if lineage_link[new_lineage_split] == to_lineage:
                 return True
              else:
                 return False
         else:
             return False

def link_lineagepro(lineage_sequence_new_dict,sequence_node_new,source_target_distance,lineage_node_dict_ori):   #出错###########################
 
    node_lineage_ori_dict = {int(j):i for i in lineage_node_dict_ori for j in lineage_node_dict_ori[i]}    
    lineage_node_dict = {}
    node_lineage = {}
    for i in lineage_sequence_new_dict:
        for j in lineage_sequence_new_dict[i]:   
            lineage_node_dict.setdefault(i,[]).append(sequence_node_new[j])
            node_lineage[int(sequence_node_new[j])] = i
    target_source_dict = dict(zip(source_target_distance['target'],source_target_distance['source']))
    link_lineage = {}
#    link_lineage1 = {}
    for i in lineage_node_dict:     #target group
        node_ingroup = set(lineage_node_dict[i]) #target node
        node_source = [target_source_dict[int(j)] for j in node_ingroup if int(j) in target_source_dict]        # source node
        if i in lineage_node_dict_ori:
            node_source_ori = [target_source_dict[int(j)] for j in lineage_node_dict_ori[i] if int(j) in target_source_dict]    
            if len(node_source_ori) > 0:
                group_source_ori = list(set([node_lineage_ori_dict[k] for k in node_source_ori])) 
                group_source_ori.remove(i)
        if len(node_source) > 0:
            group_source = list(set([node_lineage[k] for k in node_source]))
            j = [k for k in group_source if k != i]
            if len(j) == 1:
                link_lineage[i] = j[0]
            print(j)
            if len(j) > 1:
                for l in j: 
                   if l in group_source_ori:
                      print(group_source_ori)
                      if l in link_lineage:  #判断循环
                          A = link_lineage[l]
                          if A in link_lineage :
                              if link_lineage[A] == i:
                                  continue
                              else:  
                                  link_lineage[i] = l
                          else:
                             link_lineage[i] = l
                      else:
                          link_lineage[i] = l                  
#                link_lineage1[j[0]] = i
#                link_lineage[j[0]] = i
#                link_lineage.append([j[0],i])
#判断双向连边
    link_lineage_list = pd.DataFrame(list(link_lineage.items()),columns=['T','S'])
    index = link_lineage_list.index   
    for i in index:
        T = link_lineage_list['T'][i]
        if T in link_lineage:
            S = link_lineage[T]
#            del link_lineage[S]
        if S in link_lineage:
            if link_lineage[S] == T:
               del link_lineage[T]               
#                t_g = int(T.split('.')[2]) #####判断代数
#                s_g = int(S.split('.')[2])
#                if t_g > s_g:
#                    del link_lineage[S]
#                else:
#                    del link_lineage[T]
                
    return link_lineage

# TODO:修改完成
# 返回new之后的支系更换名字的字典；序列->支系对应关系
def name_first_lineage(lineage_absorbed_toroot_new,link_lineage,lineage_mintime_new,lineage_sequence_new_dict,
                       newlineage_cachelineage,sequence_lineage_final,max_lineagenum_cache,cachelineage_newlineage): #如果第一代被根部吸收，则子代沿用后续排名序号，
                                                                        #如若没有后代，则该序号不在使用，后续支系在此基础上+1, 
    root_group = '0000.0000'
    link_group = pd.DataFrame(list(link_lineage.items()), columns = ['target_group','source_group'])
    index = link_group.index
    index_first_lineage_target = np.where(link_group['source_group'] == root_group)
    index_first_lineage_target = index[index_first_lineage_target[0]]
    group_first_lineage_target = link_group['target_group'][index_first_lineage_target]
    rawname_newname = {} 
    # 在旧支系的基础上重新命名新支系
    # TODO：cache中最大第一支系
    g = max_lineagenum_cache 
    order = [0] 
    # 新的第一代支系重命名
    for i in group_first_lineage_target:
        lineage = i
        lineage_name = 1
        if lineage in newlineage_cachelineage:     
            cachelineageinlineage = dict(Counter(newlineage_cachelineage[lineage]).most_common())
            for j in cachelineageinlineage:
                newlineage = Counter(cachelineage_newlineage[j])                
                lineage_max = max(newlineage, key = lambda x:newlineage[x])
                if lineage_max == lineage:
                    if (j not in lineage_absorbed_toroot_new) and (j not in order):
                        lineage_name = j
                        break
        # TODO：这里要改成第一代+代数+父系序号+支系序号，如果是第一代的话，应该是第一代+1+0+1
        if lineage_name == 1:
            g = g + 1
            while f'{"%04d" % g}.0001' in order:
                g = g + 1            
            lineage_name = f'{"%04d" % g}.0001' 
            # print(lineage_name)
        rawname_newname[lineage] = lineage_name
        order.append(lineage_name)
        # TODO：这里的sequence_lineage_final只存入了第一代支系序列的命名
        for j in lineage_sequence_new_dict[lineage]:
            sequence_lineage_final[j] = lineage_name
#        else:
#            g = g + 1
#            if f'{"%04d" % g}.0001' in order:
##                g = g + 1                
#            lineage_name = f'{"%04d" % g}.0001' 
#            print(lineage_name)
#            rawname_newname[lineage] = lineage_name
#            order.append(lineage_name)
#        for j in lineage_sequence_new_dict[lineage]:
#            sequence_lineage_final[j] = lineage_name
    rawname_newname[root_group] =  root_group
    # print(rawname_newname)
    return  rawname_newname, sequence_lineage_final

# 返回支系轨迹、数量、最多传播代数
def generation_group_list(link_lineage):   #lineage 数量 #从叶子节点开始跟踪团簇变异路径 #找到所有叶子节点
    N_lineage = 0  #lineage 数量
    number_generation_ofalineage = []  #每一个lineage的传播代数 generation
#    root_subgroup_generation = [] 
    link_group = pd.DataFrame(list(link_lineage.items()), columns = ['target_group','source_group'])             
    target_source_dict = dict(zip(link_group['target_group'],link_group['source_group']))
    source_group = set(link_group['source_group'])
    track_generation = []
    for j in target_source_dict:   #link_group['target_group']
        target = j
        groupingeneration_list = []
#        number_generation_ofalineage = []  #每一个lineage的传播代数 generation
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
                track_generation.append(groupingeneration_list[::-1])
                number_generation_ofalineage.append(len(groupingeneration_list))
                N_lineage += 1
    # TODO:遍历track_generation，为每个source和target的lineage添加代数
    # new
    if len(number_generation_ofalineage) >0:          
        max_number_generation = max(number_generation_ofalineage)    
    else:
        max_number_generation = 0
    return track_generation, N_lineage, max_number_generation


def name_lineage(lineage_mintime_new,track_generation,max_number_generation,N_lineage,
                 rawname_newname,newlineage_cachelineage,sequence_lineage_final,cachelineage_newlineage, max_lineagenum_cache):  #排序问题：根据从第一代发出的大支系内部的所有支系按照序列提交时间排序
    first_lineage = [i for i in rawname_newname]  
    # TODO：根支系改名
    # new
    root_group = '0000.0000'
    stab_order = {}    
    stab_lineage_number = {}   
    # 给rawname_newname中的newname对应的编号先导入stab_order中
    for i in rawname_newname:
        stab_order.setdefault(rawname_newname[i].split('.')[0], [])
        stab_order[rawname_newname[i].split('.')[0]].append(rawname_newname[i].split('.')[-1])  
    same_loss = 0
    final_process_lineage = {}
    for i in first_lineage:
        if i!= root_group:
           named_lineage = [0]
        #    order = [0]
        #    第一支系下的后代数量
        #    g = lineage_number[i] 
           first_lineage_number = rawname_newname[i].split('.')[0]
           order = stab_order.setdefault(first_lineage_number, [])
           g = stab_lineage_number.setdefault(first_lineage_number, 0)
           for j in track_generation:
               if i in j:
                #  除了第一代支系和根支系还存在其他支系
                 if len(j) > 2:   
                   # TODO:这里可以获取层数,我们可以把层数初始定为2,在循环中逐个加1
                   for k in j[2:]:
                       if k not in named_lineage:
                           lineage = k
                           named_lineage.append(lineage)
                           lineage_name = 1
                        #    TODO：split的内容可能要换
                           first_lineage_number = rawname_newname[i].split('.')[0]
                        #    print(lineage)
                        #    print(lineage in newlineage_cachelineage)
                           if lineage in newlineage_cachelineage:
                               if len(newlineage_cachelineage[lineage]) > 0:
                                  cachelineageinlineage = dict(Counter(newlineage_cachelineage[lineage]).most_common())
                                  # 获取排序后的键
                                  sorted_keys = [k for k, v in sorted(cachelineageinlineage.items(), key=lambda item: item[1], reverse=True)]
                                  max_value = cachelineageinlineage[sorted_keys[0]]
                                  max_keys = [k for k, v in cachelineageinlineage.items() if v == max_value]
                                  for l in max_keys:
                                    #   TODO：为什么都要求最大值了还是会重复命名呢？？
                                      newlineage = Counter(cachelineage_newlineage[l])  
                                      lineage_max = max(newlineage, key = lambda x:newlineage[x]) 
                                      if lineage_max == lineage:
                                        # TODO:这里的模式需要改变,我们需要获取第几层,父支系的最后一个序号
                                        # TODO:父支系的最后一个序号可以通过j的前一个元素获取,可以使用enumerate,但是需要判断上一个元素是否被更改(可以用rawname_newname来查看)
                                            # TODO:如果元素没有被更改,则直接使用,如果被更改,则需要获取更改后的元素作为父节点
                                        # TODO:最后需要获取每个第一支系的每一层有多少支系(通过link获取每一层支系最后一位的最大值)
                                          if l.split('.')[-1] in order and l.split('.')[0] == first_lineage_number:
                                              same_loss += 1
                                              continue                                   
                                          else:
                                              if l.split('.')[0] == first_lineage_number:
                                                  lineage_name = l
                                                  #   后代支系的命名
                                                  rawname_newname[lineage] = lineage_name    
                                                  order.append(lineage_name.split('.')[-1])

                                                  for jj in lineage_sequence_new_dict[lineage]:
                                                      sequence_lineage_final[jj] = lineage_name 
                                                  break
                                  if lineage_name == 1:
                                      final_process_lineage.setdefault(first_lineage_number,[]).append(lineage) 
                            # 新支系（无旧支系转化）  
                               else:
                                   #   TODO:这里应该放到最后
                                   final_process_lineage.setdefault(first_lineage_number,[]).append(lineage) 
                            
           stab_lineage_number[first_lineage_number] = g
           stab_order[first_lineage_number] = order

    for i in final_process_lineage:
        first_lineage_number = i
        g = stab_lineage_number[first_lineage_number]
        order = stab_order[first_lineage_number]
        for j in final_process_lineage[i]:
            lineage = j
            g = g + 1     
            while f'{"%04d" % g}' in order:
                g = g + 1
            lineage_name = f'{first_lineage_number}.{"%04d" % g}'       
            rawname_newname[lineage] = lineage_name   
            for jj in lineage_sequence_new_dict[lineage]:
                sequence_lineage_final[jj] = lineage_name
    # print(stab_lineage_number)   
    # print(stab_order)
    print("Sameloss Number:",same_loss)
    return rawname_newname,sequence_lineage_final

def lineage_link_absorb(absorbed_lineage,lineage_link):
    for i in absorbed_lineage:
#        del lineage_link[i]
        # 如果absorbed_lineage的键在lineage_link中,则把爷爷节点和孙子节点连接起来(削去该支系作为sorce的可能)
        # 最用del删除该该支系作为target的可能
        for j in lineage_link:
            if lineage_link[j] == i:
               lineage_link[j] = absorbed_lineage[i]
        del lineage_link[i]
    return lineage_link


#def 输出支系继承关系():
    
    
    

    
    
    
    
    ########调整原支系中序列分布
if __name__ == '__main__':
#    argc = len(sys.argv)
#    if argc == 0:
#       path = '.'
#    else:  
#      path = sys.argv[1]
#      key_word = sys.argv[2]
#      time0 = sys.argv[3]
    avg1 = sys.argv[1]
    avg2 = sys.argv[2]
    avg3 = sys.argv[3]
    avg4 = sys.argv[4]
    # 是否首次动态命名
    key_word = int(sys.argv[5])
    # print(key_word, type(key_word))
    # 参数
    n0 = 0.1 #0.1
    n1 = 0.6  #n0,n1不相同
    N = 5 #支系中应含有的序列数目

    # path = './final_file/'
    path_cache = f'Static_division/{avg1}_{avg2}/'
    path_new = f'Static_division/{avg3}_{avg4}/'
    path_out = f'Static_division/D_division/{avg1}_{avg2}--{avg3}_{avg4}/'

    # 检查是否存在path_out文件夹，没有则创建
    if not os.path.exists(path_out):
        os.makedirs(path_out)
    
    # time0 = '2021-11-30'
    time0 = f'{avg1}-{avg2}'
    # 将字符串转换为日期对象
    date = datetime.strptime(time0, "%Y-%m")
    # 获取该月份的最后一天
    _, last_day = calendar.monthrange(date.year, date.month)
    time0 = time0 + '-' + str(last_day)
    tima1 = time.mktime(time.strptime(time0, "%Y-%m-%d"))  
    print(time0)
    '''
    sequence_lineage_ontology.csv               序列名称&支系
    group_lineage_ontology.csv                  组别&支系
    lineage_list_ontology.csv                   支系
    lineage_link_ontology.csv                  target和source分别对应的支系
    group_first_lineage.csv                     组别和名称
    支系名称的命名规则：
    0002.0005->0002是第1代的第几个节点，0005是按时间排序的第几个支系（该支系排序）
    ''' 
    # TODO:如果老文件使用了动态划分得到了新的sequence_lineage_ontology.csv，这里的sequence_lineage_ontology.csv应该被替换
    if key_word == 1:
        print('>>>基于动态划分结果再次进行动态划分<<<')
        sequence_lineage_cache_file = pd.read_csv(path_cache+'sequence_lineage.csv', dtype=str)    #存储的支系文件
    else:
        print('>>>首次动态划分<<<')
        sequence_lineage_cache_file = pd.read_csv(path_cache+'sequence_lineage_ontology.csv', dtype=str)    #存储的支系文件
    sequence_lineage_new_file = pd.read_csv(path_new+'sequence_lineage_ontology.csv', dtype=str)  #新产生的文件
    #group_first_lineage_cache = pd.read_csv(path+'group_lineage_ontology.csv', dtype=str)
    #group_lineage_new = pd.read_csv(path+'group_lineage_ontology_new.csv', dtype=str)
    lineage_first_group_cachefile = pd.read_csv(path_cache+'group_first_lineage.csv',sep = ',', dtype=str)
    sequence_time_chache = pd.read_csv(path_cache+'Groupid_nodeid_seqid_date',sep = '\t', dtype=str)
    sequence_time_new = pd.read_csv(path_new+'Groupid_nodeid_seqid_date',sep = '\t', dtype=str)
    lineage_link = pd.read_csv(path_new+'lineage_link_ontology.csv', dtype=str)
    lineage_link = dict(zip(lineage_link['target_lineage'],lineage_link['source_lineage']))
    sequence_node_new = dict(zip(sequence_time_new['seqid'],sequence_time_new['nodeid']))
    source_target_distance = pd.read_csv(path_new+'source_target_distance',sep = '\t') #新文件
    sequence_time_chache_dict = dict(zip(sequence_time_chache['seqid'],sequence_time_chache['timemk']))
    sequence_time_chache = []
    sequence_time_new_dict = dict(zip(sequence_time_new['seqid'],sequence_time_new['timemk']))
    sequence_time_new = []
    sequence_lineage_final = {}    #最后输出的修正支系名称的文件
    link_lineage_final = {}
    lineage_sequence_cache_dict = {}
    sequence_lineage_new_dict = dict(zip(sequence_lineage_new_file['sequence'],
                                     sequence_lineage_new_file['lineage']))
    sequence_lineage_cache_dict = dict(zip(sequence_lineage_cache_file['sequence'],
                                         sequence_lineage_cache_file['lineage']))
    # 支系名称->序列列表
    for i in sequence_lineage_cache_dict:
        lineage_sequence_cache_dict.setdefault(sequence_lineage_cache_dict[i],[]).append(i)
    # TODO：最大第一支系的序号
    max_lineagenum_cache = max([int(i.split('.')[0]) for i in lineage_sequence_cache_dict])
    lineage_sequence_new_dict = {}
    for i in sequence_lineage_new_dict:
      lineage_sequence_new_dict.setdefault(sequence_lineage_new_dict[i],[]).append(i)
  
#    index = sequence_lineage_cache_file.index
#    for i in index:
#      lineage_sequence_cache_dict.setdefault(sequence_lineage_cache_file['lineage'][i],[]).append(
#          sequence_lineage_cache_file['sequence'][i])
#    max_lineagenum_cache = max([int(i.split('.')[0]) for i in lineage_sequence_cache_dict])  
#    sequence_lineage_new_dict = dict(zip(sequence_lineage_new_file['sequence'],
#                                         sequence_lineage_new_file['lineage']))
#    sequence_lineage_cache_dict = dict(zip(sequence_lineage_cache_file['sequence'],
#                                         sequence_lineage_cache_file['lineage']))
    # 旧支系->新支系（这里的新旧支系可能是相同的）
    cachelineage_newlineage = {}
    for i in lineage_sequence_cache_dict:
        for j in lineage_sequence_cache_dict[i]:
            if j in sequence_lineage_new_dict:
                cachelineage_newlineage.setdefault(i,[]).append(sequence_lineage_new_dict[j])
    # 支系名称->序列数量
    cachelineage_sequence_number_dict = {}
    for i in lineage_sequence_cache_dict:
        cachelineage_sequence_number_dict[i] = len(lineage_sequence_cache_dict[i])
    newlineage_sequence_number_dict = {}
#    lineage_sequence_new_dict = {}
#    index = sequence_lineage_new_file.index
#    for i in index:
#      lineage_sequence_new_dict.setdefault(sequence_lineage_new_file['lineage'][i],[]).append(
#          sequence_lineage_new_file['sequence'][i])
    for i in lineage_sequence_new_dict:
        newlineage_sequence_number_dict[i] = len(lineage_sequence_new_dict[i])
    #lineage_first_group_cache = dict(zip(group_first_lineage_cache['lineage'],group_first_lineage_cache['group']))
    #lineage_group_new = dict(zip(group_lineage_new['lineage'],group_lineage_new['group']))
    # 支系名称->节点列表->去除重复节点的列表
    lineage_node_dict_ori = {}
    for i in lineage_sequence_new_dict:
         for j in lineage_sequence_new_dict[i]:   
             lineage_node_dict_ori.setdefault(i,[]).append(sequence_node_new[j])
    for i in lineage_node_dict_ori:
        lineage_node_dict_ori[i] = [j for j in set(lineage_node_dict_ori[i])]    
    absorbed_lineage = {}  #在新划分支系中被吸收到其他支系中，被吸收支系：吸收的支系
    '''
    这里的划分规则是将新支系中的少数支系划分到多数支系中，但是这里的多数支系是指占比大于n1的支系（代码中未体现含量最高的支系要比例大于n1）
    '''
    for i in cachelineage_newlineage:   #矫正原支系中少数被划分到其他支系的少数序列，将划分出去的少数序列放回到原支系中    
        # 新的支系->新的支系占自己所有数量的比例
        newlineage_sequence_persent = {} 
        lineage_counter = Counter(cachelineage_newlineage[i])
        for j in lineage_counter:
            number = lineage_counter[j]  #有多少原支系序列被重新分配到新的支系中
            # 新支系中来源于支系i的比例
            newlineage_sequence_persent[j] = number/newlineage_sequence_number_dict[j]
        newlineage_sequence_persent = pd.DataFrame(list(newlineage_sequence_persent.items()),columns = ['lineage','percent'])
        index = newlineage_sequence_persent.index
        index_less_n1 = np.where(newlineage_sequence_persent['percent'] <= n1)
        # 存入转化数量最多的新支系
        newlineage_tolineage_list = []
        max_values = max(lineage_counter.values())
        for j in lineage_counter:
            if lineage_counter[j] == max_values:
                newlineage_tolineage_list.append(j)
    #    max_persent = max(newlineage_sequence_persent['percent'])    
    #    index_max = np.where(newlineage_sequence_persent['percent'] == max_persent)   
        if len(index_less_n1[0]) > 0:
            for j in index_less_n1[0]:
               new_lineage = newlineage_sequence_persent['lineage'][index[j]]
            #    if new_lineage == '0001.0292':
            #        print(new_lineage)
    #           sequence_interlineage = set(lineage_sequence_cache_dict[i])|set(lineage_sequence_new_dict[new_lineage])
                # 旧支系包含的序列和新支系（比例小于n1）包含的序列的交集
                # 旧支系中转化为新支系的序列集合
               sequence_interlineage = set(lineage_sequence_cache_dict[i]) & set(lineage_sequence_new_dict[new_lineage])
            #    print(len(sequence_interlineage))
               '''
               如果存在多个转化数量最多的新支系那么我们需要判断把上述交集中的序列放到哪个支系中
               这里没有考虑交集中的序列可以划分到不同支系的情况
               '''
               if len(newlineage_tolineage_list) > 1:
                #    这里转化为集合没有必要，newlineage_tolineage_list的元素字典的键，是唯一的
                   newlineage_tolineage = set(newlineage_tolineage_list)
    #               new_lineage_split = [m for m in new_lineage.split('.')]
                   new_lineage_split = new_lineage

                    # TODO:支系命名方式改变后这里需要改变
                    # new
                    # 转化数量最大的支系是第一代的第几个节点
                   firstlineage = []
    #               father = []
    #               generation = []
                    # 转化数量最大的支系在时间上是第几个节点
                   order = []
                   for k in newlineage_tolineage:
                       firstlineage.append(k.split('.')[0])
    #                   father.append(k.split('.')[1])
    #                   generation.append(k.split('.')[2])
                       order.append(k.split('.')[1])
    #               generation_set = set(generation)
    #               if (len(generation_set) == 1) and generation[0] == new_lineage_split[2]:
                   '''
                   将占比在新支系中少于n1的序列放回到原支系转化占比大的支系中
                   如果newlineage_tolineage_list[0]也是小于n1的支系呢
                   '''
                    # TODO:这里把序列的支系进行了改变，把占比小于n1的支系的序列放回到原支系中占比大的支系中
                    # TODO：这里只会让支系的相似度提高
                   for k in sequence_interlineage:
                          sequence_lineage_new_dict[k] = newlineage_tolineage_list[0]  #将占比少的序列放回到原支系中占比大的支系中                                            
    #               elif len(generation_set) > 1:
                   key = 0
                   for h in newlineage_tolineage:
                        #    判断是否是父子支系
                           key0 = is_father_child(new_lineage_split,h, lineage_link)
                           '''
                           这里为什么确定是父子节点之后就要进行父对子序列吸收，
                           这里的函数如果是子父节点，则进行子对父序列吸收（但如果父节点消失/被吸收后，谱系图中子节点不就成为一个重新开始的谱系了吗？）
                           ===================================================
                           2024/05/04
                           无论是父子节点还是子父节点，都是将占比少的支系放回到占比大的支系中，而且这样并不会影响谱系图的连通性
                           '''
                           if key0:
                               key = key + 1
                               for k in sequence_interlineage:
                                   sequence_lineage_new_dict[k] = h                                                                    
                               break
    #              if key == 0:
    #                        index1 = np.where(generation == new_lineage_split[2])
    #                        if len(index1[0]) > 0:
    #                           for k in sequence_interlineage:
    #                              sequence_lineage_new_dict[k] = newlineage_sequence_persent['lineage'][index1[0][0]]  #将占比少的序列放回到原支系中占比大的支系中                    
            #  当最大支系只有一个时，无需判断转入
               else:
                   for k in sequence_interlineage:
                       sequence_lineage_new_dict[k] = newlineage_tolineage_list[0]  #将占比少的序列放回到原支系中占比大的支系中                                           
    #再次判断大小,合并小的支系到父系
    lineage_sequence_new_dict0 = lineage_sequence_new_dict
    lineage_sequence_new_dict = {}
    # 这里的sequence_lineage_new_dict根据父子节点判定更改了某些序列的支系
    for i in sequence_lineage_new_dict:
        lineage_sequence_new_dict.setdefault(sequence_lineage_new_dict[i],[]).append(i)
#    absorbed_lineage = {}
    # TODO:absorbed_lineage这里要存入被吸收的支系，以及其对应的source支系
    for i in lineage_sequence_new_dict0:
        if i not in lineage_sequence_new_dict:
           absorbed_lineage[i] = lineage_link[i]
    # TODO：命名方式修改之后，这里需要修改
    # new
    for i in lineage_sequence_new_dict:
        # 把新支系中的序列数目小于N的支系及其父支系记录到absorbed_lineage中，并把这些支系中的序列放回到父支系中
        '''
        接上述父节点被吸收的情况，
        如果父节点被吸收，而子节点序列数量不够N，那么子节点的序列应该被放回到父节点中，
        但是这里的父节点已经要被吸收了，这些放到父节点的序列就会消失，
        所以这里需要判断父节点是否在absorbed_lineage中，如果在则需要循环判断父节点的父节点是否在absorbed_lineage中，
        直到不存在于absorbed_lineage中的父节点，将序列放到这个父节点中
        =========================================================
        2024/05/04
        这段代码是没有问题的
        '''
        # TODO:这里的N决定了多少序列数量的支系会被吸收
        if len(lineage_sequence_new_dict[i]) <= N:
           if i !='0000.0000':
              father = lineage_link[i] 
              absorbed_lineage[i] = father
              for j in lineage_sequence_new_dict[i]:
                  sequence_lineage_new_dict[j] = father
    # 返回新的支系连接关系
    # TODO：这里支系被吸收后父子关系变了，按理说命名也需要改变
    # new
    lineage_link  = lineage_link_absorb(absorbed_lineage,lineage_link)
    lineage_sequence_new_dict = {}
    for i in sequence_lineage_new_dict:
        lineage_sequence_new_dict.setdefault(sequence_lineage_new_dict[i],[]).append(i)       
    #判断连接关系  
    #lineage_node_dict_ori = {}
    #for i in lineage_sequence_new_dict:
    #     for j in lineage_sequence_new_dict[i]:   
    #         lineage_node_dict_ori.setdefault(i,[]).append(sequence_node_new[j])         
    #for i in lineage_node_dict_ori:
    #    lineage_node_dict_ori[i] = [j for j in set(lineage_node_dict_ori[i])]
    #node_lineage_dict = {}
    #for i in lineage_node_dict_ori:
    #    for j in lineage_node_dict_ori[i]:
    #        node_lineage_dict[j] = i
    #lineage_node_dict_ori = {}
    #for i in node_lineage_dict:
    #    lineage_node_dict_ori.setdefault(node_lineage_dict[i],[]).append(i)  
      
    #link_lineage = link_lineagepro(lineage_sequence_new_dict,sequence_node_new,source_target_distance,lineage_node_dict_ori)
    link_lineage = lineage_link
    lineage_mintime_new = {}
    lineage_mintime_cache = {}
    # 每个支系的最早时间
    for i in lineage_sequence_new_dict:
        time = []
        time = [sequence_time_new_dict[j] for j in lineage_sequence_new_dict[i]]
        lineage_mintime_new[i] = min(time)
    for i in lineage_sequence_cache_dict:
        time = []
        time = [sequence_time_chache_dict[j] for j in lineage_sequence_cache_dict[i]]
        lineage_mintime_cache[i] = min(time)
    #对新文件支系命名调整
    #root lineage
    absorb_sequence_root = []
    '''
    以下内容用于比较新旧支系中的序列，根据支系序列比例判断是否需要将新支系中的序列放回到原支系中
    '''

    '''
    这里为什么保留序列的条件是序列没有改变支系
    或者时间大于tima1
    或者是新出现的序列呢？
    ======================================
    2024/05/04
    无误
    '''
    # 将更新后的根支系与原根支系对比(这些序列原来就是根支系)
    # 形式为支系->序列列表
    # TODO：命名方式变后这里需要改变
    # new
    for i in lineage_sequence_new_dict['0000.0000']:
        if i in lineage_sequence_cache_dict['0000.0000']: #判断原文件中的序列
            sequence_lineage_final[i] = '0000.0000'
        elif float(sequence_time_new_dict[i]) >= tima1:   #判断新加入的新文件中的序列
            sequence_lineage_final[i] = '0000.0000'
        else:        #判断吸收原支系中其他的序列
            absorb_sequence_root.append(i)
    root_absorb_lineage_sequence = {}
    # 这些支系在--原来--的序列支系关系中的支系->序列列表（这里序列在新的支系关系中已经被划分到根支系）
    # TODO:存在于旧支系（非根系），但在新支系根系中的序列
    # TODO：root_absorb_lineage_sequence存入的是{序列在旧支系中的支系，序列列表}
    for i in absorb_sequence_root:
        if i in sequence_lineage_cache_dict:
           root_absorb_lineage_sequence.setdefault(sequence_lineage_cache_dict[i],[]).append(i)
        else:
           sequence_lineage_final[i] = '0000.0000'       
    lost_home_seq = {}
    for i in root_absorb_lineage_sequence:      #判断吸收的原文件中的序列
    #    n_chache = len(root_absorb_lineage_sequence[i])/cachelineage_sequence_number_dict[i]
        '''
        如果被吸收的支系的序列比例大于n1(说明这些新的序列可以保留到划分的支系下),则保留这些支系的序列到根支系中
        （新:说明在cache->new中划分到根支系（原来--不是--根支系的序列）时，占比（基于new根支系）大于n1的支系要保留到根支系中）
        '''
        n_new = len(root_absorb_lineage_sequence[i])/newlineage_sequence_number_dict['0000.0000']
        # TODO：可能————这里有部分序列没有被吸收（可能被忽略了）
        if n_new >= n1:
            for j in root_absorb_lineage_sequence[i]:
                sequence_lineage_final[j] = '0000.0000'    
        # TODO:>>>>>>>>>>>>>>>>>>>>>>>>>>这里是新加的部分<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
        else:
            lost_home_seq[i] = root_absorb_lineage_sequence[i]

    # 将原根支系与更新后的根支系对比，将不在新根支系的序列保留。
    # 形式为new支系->序列列表
    # TODO：root_split存入的是{序列在新根系中的支系，序列列表}
    root_split = {}   #判断原文件根支系劈裂到新支系的序列#判断从根部支系划分出去的序列 
    for i in lineage_sequence_cache_dict['0000.0000']:
        if (i in sequence_lineage_new_dict) and (i not in lineage_sequence_new_dict['0000.0000']):
            root_split.setdefault(sequence_lineage_new_dict[i],[]).append(i)
    # 从cache的根支系分离出去的支系，如果该支系的序列比例小于n1，则将该支系的序列放回到根支系中
    for i in root_split:
        n_new = len(root_split[i])/newlineage_sequence_number_dict[i]
        # TODO：这里是旧支系，不会有没有考虑到的支系
        if n_new <= n1:
            for j in root_split[i]:
                sequence_lineage_final[j] = '0000.0000' 

                
    
    #first lineage
    #判断被吸收的第一代
    lineage_first_group_cache = []
    if key_word == 0:   #第一次动态划分
       for i in lineage_first_group_cachefile['lineage']:
            lineage_first_group_cache.append(i) 
    else:    #在第一次动态划分的基础上，第二次及后须在第一次划分的基础上划分
       lineage_link_cache = pd.read_csv(path_cache+'link_lineage_final_cache.csv', dtype=str)
       lineage_link_cache_dict = dict(zip(lineage_link_cache['target_lineage'],lineage_link_cache['source_lineage']))
       for i in lineage_link_cache_dict:
           if lineage_link_cache_dict[i] == '0000.0000':
               lineage_first_group_cache.append(i)
    lineage_link_cache = []
    lineage_link_cache_dict = {}
    # 当该支系转化为根支系的比例大于0.8时，保留该支系->转化为根支系的序列列表
    lineage_absorbed_toroot_new = {}
    for i in lineage_first_group_cache:
        if i != '0000.0000':
           if i in lineage_sequence_cache_dict: 
                # 第一代转化为根系的序列数量
                number_inter = len(set(lineage_sequence_cache_dict[i]) & set(lineage_sequence_new_dict['0000.0000']))
                # new中第一代支系转化为cache中根支系的数量--除以--cache中第一代支系的数量的比例
                '''
                第一代转化为根支系比例大于0.8的支系及其序列
                为什么这里转化比例大于0.8的支系要保留这个支系呢，不应该合并到根支系吗？
                ==================================================================
                2024/05/04
                代码没问题，逻辑还是有问题 <- 为什么这里转化比例大于0.8的支系要保留这个支系呢，不应该合并到根支系吗？
                '''
                # TODO：为什么这里转化比例大于0.8的支系要保留这个支系呢，不应该合并到根支系吗？？？？
                # TODO：这里的疑问最大，这样做是为了让这个支系不消失吗？
                if (number_inter/cachelineage_sequence_number_dict[i]) >= n0:      ########参数
                    lineage_absorbed_toroot_new[i] = set(lineage_sequence_cache_dict[i]) & set(lineage_sequence_new_dict['0000.0000'])
    for i in lineage_absorbed_toroot_new:
        for j in lineage_absorbed_toroot_new[i]:
            sequence_lineage_final[j] = i
        link_lineage_final[i] = '0000.0000'            
    newlineage_cachelineage = {}   #新支系中包含的原有支系
    for i in lineage_sequence_new_dict:
        newlineage_cachelineage[i] = []
        for j in lineage_sequence_new_dict[i]:
            if j in sequence_lineage_cache_dict:
                newlineage_cachelineage.setdefault(i,[]).append(sequence_lineage_cache_dict[j]) 
    cachelineage_newlineage = {}   #原支系中包含的新支系           
    for i in lineage_sequence_cache_dict:
        cachelineage_newlineage[i]=[]
        for j in lineage_sequence_cache_dict[i]:
            if j in sequence_lineage_new_dict:
                cachelineage_newlineage.setdefault(i,[]).append(sequence_lineage_new_dict[j]) 
                
    #lineage_node_dict_ori = {}
    #for i in lineage_sequence_new_dict:
    #     for j in lineage_sequence_new_dict[i]:   
    #         lineage_node_dict_ori.setdefault(i,[]).append(sequence_node_new[j])         
    #for i in lineage_node_dict_ori:
    #    lineage_node_dict_ori[i] = [j for j in set(lineage_node_dict_ori[i])]
    #node_lineage_dict = {}
    #for i in lineage_node_dict_ori:
    #    for j in lineage_node_dict_ori[i]:
    #        node_lineage_dict[j] = i
    #lineage_node_dict_ori = {}
    #for i in node_lineage_dict:
    #    lineage_node_dict_ori.setdefault(node_lineage_dict[i],[]).append(i)
    # TODO：上面的只需要改根支系，别的都正常
    #link_lineage = link_lineagepro(lineage_sequence_new_dict,sequence_node_new,source_target_distance,lineage_node_dict_ori)
    rawname_newname,sequence_lineage_final = name_first_lineage(lineage_absorbed_toroot_new,link_lineage,lineage_mintime_new,lineage_sequence_new_dict,
                                                                    newlineage_cachelineage,sequence_lineage_final,max_lineagenum_cache,cachelineage_newlineage)
    # 返回支系轨迹、数量、最多传播代数
    track_generation, N_lineage, max_number_generation = generation_group_list(link_lineage)
    
    rawname_newname,sequence_lineage_final = name_lineage(lineage_mintime_new,track_generation,max_number_generation,N_lineage,
                                                              rawname_newname,newlineage_cachelineage,sequence_lineage_final,cachelineage_newlineage, max_lineagenum_cache)
    
    # 判断link_lineage_final的键中是否存在用'.'分割时（第一部分，第三部分）与其他的键相同的情况
    # Check if any keys in link_lineage_final have matching first and third parts when split by '.'
    keys = list(link_lineage.keys())
    duplicated_keys = []

    for i in range(len(keys)):
        key_i_parts = keys[i].split('.')
        for j in range(i + 1, len(keys)):
            key_j_parts = keys[j].split('.')
            if key_i_parts[0] == key_j_parts[0] and key_i_parts[-1] == key_j_parts[-1]:
                duplicated_keys.append((keys[i], keys[j]))

    if duplicated_keys:
        print("Found keys with matching first and third parts:")
        for key_pair in duplicated_keys:
            print(key_pair)
    else:
        print("No matching keys found.")


    # 输出新名字和旧名字集合的数量是否相等
    if len(rawname_newname) == len(set(rawname_newname.values())):
        print("新名字和旧名字集合的数量相等")
    else:
        print("新名字和旧名字集合的数量不相等")
        print("旧名称数量:",len(rawname_newname), "；新名称数量:",len(set(rawname_newname.values())))

    # 输出rawname_newname中重复的新名字（值）
    new_name_counts = Counter(rawname_newname.values())
    duplicate_new_names = [name for name, count in new_name_counts.items() if count > 1]

    if duplicate_new_names:
        print("Duplicate new names found in rawname_newname:")
        for name in duplicate_new_names:
            print(name)
    else:
        print("No duplicate new names found in rawname_newname.")
    #判断连接关系
#    link_lineage_final
    for i in rawname_newname:
       if i in link_lineage:   
          if link_lineage[i] in rawname_newname:       
               S = link_lineage[i]
               T = i 
               S_new = rawname_newname[S]
               T_new = rawname_newname[T]
               link_lineage_final[T_new] = S_new
            #    if S == '0000.0000' and T_new in link_lineage and link_lineage[T_new] !='0000.0000':
            #        continue
            #    else:
            #        link_lineage_final[T_new] = S_new
        # 这里的else不会执行，所有的支系都在rawname_newname中
          else:
                print(1)
                S = link_lineage[i]
                while S not in rawname_newname:
                   T = link_lineage[S]
                   S = T
                S_new = rawname_newname[S]
                T_new = rawname_newname[T]
                link_lineage_final[T_new] = S_new


    # 判断link_lineage_final中的是否存在循环，link_lineage_final的键为target，值为source，一个target只能对应一个source，一个source可以有多个target
    # Check for cycles in link_lineage_final using networkx
    # G = nx.DiGraph(link_lineage_final.items())
    # if nx.is_directed_acyclic_graph(G):
    #     print("No cycles detected in link_lineage_final.")
    # else:
    #     print("Cycles detected in link_lineage_final:")
    #     cycles = list(nx.simple_cycles(G))
    #     print(cycles)

    # # 给link_lineage_final的key和value用点分割后在中间加入0000
    # new_link_lineage_final = {}
    # for key ,value in link_lineage_final.items():
    #     new_key = key.split('.')[0] +'.0000.'+ key.split('.')[1]
    #     new_value = value.split('.')[0] +'.0000.'+ value.split('.')[1]
    #     new_link_lineage_final[new_key] = new_value
    # link_lineage_final = new_link_lineage_final

    # 这里需要根据link_lineage_final来判断RRRR.FFFF.CCCC中的FFFF是否需要更改，如果需要更改则记录需要修正的支系并在后续修正sequence_lineage_final


    link_lineage_final = pd.DataFrame(list(link_lineage_final.items()),columns=['target_lineage','source_lineage'])
    link_lineage_final.to_csv(path_new+'link_lineage_final_cache.csv', index = False) 
    link_lineage_final.to_csv(path_out+'link_lineage_final_cache.csv', index = False) 
    # TODO:让无家可归的序列回到原支系中
    # TODO:从输出结果来看，不需要这个处理
    for i in lost_home_seq:
        if i in link_lineage_final:
            for j in lost_home_seq[i]:
                sequence_lineage_final[j] = i
        else:
            for j in lost_home_seq[i]:
                # TODO:这里也需要更改
                # new
                sequence_lineage_final[j] = '0000.0000'
    # 输出支系总数量
    print("支系数量：",len(link_lineage_final) + 1)
    #输出所有支系名称
    # rawname_newname = pd.DataFrame(list(rawname_newname.items()),columns=['raw_lineage','new_lineage'])
    # rawname_newname.to_csv(path_new+'rawname_newname.csv', index = False)
    # rawname_newname.to_csv(path_out+'rawname_newname.csv', index = False)
    sequence_lineage_new = pd.DataFrame(list(sequence_lineage_final.items()),columns=['sequence','lineage'])
    sequence_lineage_new.to_csv(path_new+'sequence_lineage.csv', index = False)
    sequence_lineage_new.to_csv(path_out+'sequence_lineage.csv', index = False)
      
    print('over!!!')
