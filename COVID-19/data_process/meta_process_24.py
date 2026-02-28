import pandas as pd
import sys

path = sys.argv[1]
path_out = sys.argv[2]
# 读取原始文件
df = pd.read_csv(path + '/metadata.tsv', delimiter='\t')
mut = pd.read_csv(path + '/Mutation.txt', delimiter='\t', names=['col1', 'col2', 'col3'])
mut_set = set(mut['col2'])
# 删除不需要的列
df.drop(columns=['Lineage', 'Sequence Length', 'Sequence Quality',
                 'Quality Assessment', 'Create Time', 'Last Update Time'], inplace=True)

# 仅保留mut中存在序列的信息
df = df[df['Accession ID'].apply(lambda x: x in mut_set)]

# 重新排列列的顺序
df = df[['Virus Strain Name', 'Accession ID', 'Data Source', 'Related ID', 'Host', 'Nuc.Completeness', 'Location' ,'Sample Collection Date', 'Originating Lab', 'Submission Date', 'Submitting Lab']]
# TODO:剩余的标签：Location split，.fasta
# 增加一列根据data source列的值和Acceession ID，确定链接
# 如果data source是GenBank，则链接为https://www.ncbi.nlm.nih.gov/nuccore/{Accession ID}
# 如果data source是GISAID，则链接为https://www.gisaid.org
df['link'] =  df.apply(lambda x: f'https://www.ncbi.nlm.nih.gov/nuccore/{x["Accession ID"]}' if x['Data Source'] == 'GenBank' else 'https://www.gisaid.org', axis=1)
# 为df增加一列，用于存储Location split后的结果
df['Country'] = df['Location'].apply(lambda x: x.split('/')[0])
# 增加一列.fasta
df['fasta'] = df['Accession ID'].apply(lambda x: x + '.fasta')
# 对Accession ID列进行格式调整
# df['Accession ID'] = df['Accession ID'].apply(lambda x: f'https://www.ncbi.nlm.nih.gov/nuccore/{x}')

# 对Originating Lab列进行格式调整
# df['Originating Lab'] = df['Virus Strain Name'].apply(lambda x: x.split('/')[-1])

# 对Data Source列进行格式调整
# df['Data Source'] = df['Data Source'].apply(lambda x: 'https://www.ncbi.nlm.nih.gov/' if x == 'GenBank' else 'https://www.gisaid.org/')

# # 对Host列进行格式调整
# df['Host'] = df['Host'].apply(lambda x: 'Human' if x == 'Homo sapiens' else x)


# 
# 保存处理后的文件
df.to_csv(path_out + 'meta_total.txt', sep='\t', index=False)
