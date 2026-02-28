'''
代码目的：过滤SNP文件中的非（ATCG-）碱基
'''
import pandas as pd
import sys


def filter_snps(snp_list):
    """过滤非ATCG-碱基的SNP记录"""
    filtered_snps = []
    for snp in snp_list:
        if '->' in snp:
            parts = snp.split('->')
            if len(parts) > 1 and set(parts[1].split(')')[0]) <= set('ATCG-'):
                filtered_snps.append(snp)
    return filtered_snps


if __name__ == '__main__':
    # 输入文件地址
    path_input = sys.argv[1]
    path_output = sys.argv[2]
    # 读取Mutation文件
    chunksize = 10 ** 6
    all_chunks = []
    for chunk in pd.read_csv(f'{path_input}/Mutation.txt', sep='\t', names=['col1', 'col2', 'col3'], chunksize=chunksize):
        chunk['col3'] = chunk['col3'].fillna('').str.split(';')
        all_chunks.append(chunk)

    # 合并所有数据块
    mut = pd.concat(all_chunks)

    # 过滤SNPs
    mut['col3'] = mut['col3'].apply(lambda x: filter_snps(x))

    # TODO:过滤0.05的突变
    # 统计所有突变 
    all_snps = []
    for snp_list in mut['col3']:
        all_snps.extend(snp_list)
    all_snps = pd.Series(all_snps).value_counts()
    # 筛选出变异频率小于0.05的突变
    low_freq_snps = all_snps[all_snps < 0.05].index
    # 删除mut中的低频变异
    mut['col3'] = mut['col3'].apply(lambda x: [snp for snp in x if snp not in low_freq_snps])


    # 将第三列的列表合并为字符串
    mut['col3'] = mut['col3'].apply(lambda x: ';'.join(x))

    # 保存处理后的数据
    mut.to_csv(f'{path_output}/Mutation.txt', sep='\t', index=False, header=False)
    
    print("Mutation Filter Over!")
