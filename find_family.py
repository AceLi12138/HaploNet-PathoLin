'''
输出家系信息
'''
import pandas as pd
import sys
# 通过递归查询，找到所有与输入家系相关的家系祖先
def find_family(lineage_name, link_lineage_dict):
    family = [lineage_name]
    current = lineage_name
    while current in link_lineage_dict:
        parent = link_lineage_dict[current]
        family.append(parent)
        current = parent

    return family[::-1]


if __name__ == '__main__':
    # 获取参数
    path_head = sys.argv[1]
    year = sys.argv[2]
    month = sys.argv[3]
    path = path_head + '/Static_division/' + year + '_' + month + '/'
    link_file = path + 'link_lineage_final_cache.csv'
    
    # 读取家系关联信息
    # 这里的link_lineage包含两列target_lineage和source_lineage，分别表示家系的父子关系
    link_lineage = pd.read_csv(link_file)
    # 转化为字典
    link_lineage_dict = link_lineage.set_index('target_lineage')['source_lineage'].to_dict()

    # 终端输入需要查询的家系名称
    lineage_name = input('Enter lineage name: ')

    # 如果lineage_name不在link_lineage中，并且不是根家系，输出错误信息
    if lineage_name not in link_lineage_dict and lineage_name != '0000.0000':
        print('Lineage not found.')
    elif lineage_name == '0000.0000':
        print("It'the Root lineage.")
    else:
        # 递归查询家系
        family = find_family(lineage_name, link_lineage_dict)
        # 使用"->"链接family中的元素
        print(" -> ".join(family))
