import pandas as pd

# 读取原始文件
df = pd.read_csv('original_meta/meta.txt', delimiter='\t')
# 读取 compare_re_clade.csv 文件
compare_re_clade = pd.read_csv('ncbi_gisaid_mpxv/compare_re_clade.csv')
mut = pd.read_csv('original_mut/mutations.txt', delimiter='\t', names=['col1', 'col2', 'col3'])
mut_set = set(mut['col1'])
# TODO：处理meta.txt文件
# 删除不需要的列
df.drop(columns=['id', 'accession', 'species', 'genus', 'family', 'nuc_completeness', 'protein', 'genotype', 'host',
       'isolation_source', 'length', 'release_date', 'genbank_title',
       'sequence_type', 'data_source', 'is_controlled', 'isolate',
       'release_date_source'], inplace=True)

# 仅保留mut中存在序列的信息
df = df[df['acc_version'].apply(lambda x: x in mut_set)]

# acc_version列去重
df.drop_duplicates(subset='acc_version', inplace=True)

# 重新排列列的顺序
df = df[['acc_version', 'collection_date', 'country']]

# 当行中存在缺失值时，去除该行
df.dropna(inplace=True)

# 筛出collection_date列中只包含年月的行，并将他们的日设置为01，对于其他格式的日期，保留原格式
df['collection_date'] = df['collection_date'].apply(lambda x: x if len(x) > 7 else x + '-01')

# 根据 acc_version 列和 ncb 列进行内连接
filtered_meta_total = pd.merge(df, compare_re_clade, left_on='acc_version', right_on='ncbi', how='inner')

# TODO：处理mutations.txt文件
# 重新排列列的顺序
mut = mut[['col2', 'col1', 'col3']]

# 如果mut中的col3列存在'>',则将其替换为'->'
mut['col3'] = mut['col3'].apply(lambda x: x.replace('>', '->'))



# 保存处理后的文件
filtered_meta_total.to_csv('meta_total.txt', sep='\t', index=False)
mut.to_csv('original_mut/process_mut/Mutation.txt', sep='\t', index=False, header=False)

print(f"筛选后的数据行数: {len(filtered_meta_total)}")
