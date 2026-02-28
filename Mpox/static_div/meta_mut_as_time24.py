# -*- coding: utf-8 -*-
"""
Created on Thu Feb  9 17:32:00 2023

@author: NGDC
"""



import sys
import numpy as np
#import matplotlib.pyplot as plt
import pandas as pd
import os
import csv
##筛选出截至时间点的序列，并构建单体型网络所需要的数据结构

if __name__ == '__main__':
#    print(sys.argv)
    argc = len(sys.argv)
    if argc == 0:
        path1 = '.'   
        path2 = '.' 
    else :
        path1 = sys.argv[1]#meta_total.txt文件路径
        path2 = sys.argv[2]#结果输出路径
        arg3 = sys.argv[3]#年份
        arg4 = sys.argv[4]#月分
        
#    path1 = '/xtdisk/apod/lina/dynamicname_cov2019/'  
#    path2 = '/xtdisk/apod/lina/dynamicname_cov2019/2021_10/data/'
    print(path1)
    print(path2)
    print(arg3)
    print(arg4) 
    output_dir = path2 + '/data/'
    output_dir2 = path2 + '/out1/'
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(output_dir2, exist_ok=True)   
    time = [arg3,arg4,'31']    
    meta = open(path1 + '/meta_total.txt', 'r', encoding='utf-8') 
    mutation = {i.split('\t')[1].strip():i for i in open(path1 + '/Mutation.txt','r')}
    meta_new = open(path2+'/data/' + 'meta', 'w', encoding='utf-8')
    mutation_new = open(path2+'/data/' + 'mut', 'w', encoding='utf-8')
    n=0
    for i in meta:
        split0 = i.split('\t')
        sequence = split0[0].strip()
        t = split0[1].split('-')
        if len(t)>=2:
         if (len(t[0].strip())==4) & (len(t[1].strip())==2):   
          if sequence in mutation:            
            if t[0].strip() < time[0]:  
              # print(split0[1],split0[7],split0[12])               
              meta_new.write(i)
              mutation_new.write(mutation[sequence])
              print(t)
            if (t[0].strip() == time[0]) and (t[1].strip() <= time[1]):
              meta_new.write(i)
              mutation_new.write(mutation[sequence])
              print(t)                       
          print(n)
          n += 1
    meta_new.close()
    mutation_new.close()
    
