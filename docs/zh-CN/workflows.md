# PathoLin 工作流

本文档与主 README 使用同一叙述结构，但对每一步执行入口做了更细化说明。

## 使用说明

### 环境配置

```bash
cd /path/to/HaploNet-PathoLin
conda create --name patholin python=3.8
conda activate patholin
pip install -r requirements.txt
```

## COVID-19 数据

该流程用于将 SARS-CoV-2 的持续数据更新转化为可动态维护的谱系结果。

### 数据预处理

- 数据目录：`COVID-19/meta_and_mut`
- 元数据文件名：`metadata.tsv`
- 突变信息文件名：`Mutation.txt`

```bash
bash COVID-19/meta_mut_preprocess.sh
```

### 谱系划分

- 可按需修改脚本中的循环时间范围。

```bash
bash COVID-19/script_lihy_mcanbash_2021_to_2022.sh
```

### 谱系动态命名

- 可按需修改脚本中的循环时间范围。

```bash
bash COVID-19/script_Division_2021_to_2024.sh
```

### 结果比较

- 熵比较已包含在 `COVID-19/script_Division_2021_to_2024.sh`。
- 聚类综合距离 D 比较：

```bash
bash COVID-19/ALL_distance.sh
```

## Mpox 数据

该流程在 Mpox 场景沿用相同逻辑，便于在不同病原体分析中保持一致操作方式。

### 数据预处理

- 元数据文件名：`Mpox/original_meta/meta.txt`
- 突变信息文件名：`Mpox/original_mut/mutations.txt`
- 谱系信息文件名：`Mpox/ncbi_gisaid_mpxv/compare_re_clade.csv`

```bash
bash Mpox/meta_mut_preprocess.sh
```

### 数据预处理与谱系划分

- 可按需修改脚本中的循环时间范围。

```bash
bash Mpox/script_monkey_bash_2022_to_2024.sh
```

### 谱系动态命名

- 可按需修改脚本中的循环时间范围。

```bash
bash Mpox/script_Division_2022_to_2024.sh
```

### 结果比较

- 熵比较已包含在 `Mpox/script_Division_2022_to_2024.sh`。
- 聚类综合距离 D 比较：

```bash
bash Mpox/ALL_distance.sh
```

## 其他用法

### 快速谱系识别（PathoLin-GRU）

```bash
cd HaploGRU
python predicter.py
```

如需在其他物种上训练：

```bash
pip install wandb
cd HaploGRU
python snp_lineage_dl.py
wandb sweep sweep.yaml
```

训练前请先在 `HaploGRU/config.py` 更新 `sequence_lineage` 和 `mutations` 路径。

### 家系查询

```bash
python find_family.py [Arg1] [Arg2] [Arg3]
```

- Arg1：`COVID-19` 或 `Mpox`
- Arg2：参考文件夹年份
- Arg3：参考文件夹月份

### 动态与参考结果一致性比较

```bash
python Division_compare.py <path> <startY> <startM> <endY> <endM>
```

示例：

```bash
python Division_compare.py Static_division 2022 01 2024 11
```

## 可选：最小示例与校验

以下命令用于快速冒烟测试，不替代上面的完整已验证流程。

```bash
python scripts/run_minimal_mpox_demo.py
python scripts/verify_minimal_outputs.py --mode minimal-mpox
```
