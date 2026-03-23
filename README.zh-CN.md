# HaploLin

HaploLin 是一个基于单倍型网络拓扑的病原体自动化、动态谱系划分与命名框架。
从持续累积的突变到稳定可追踪的谱系标签，HaploLin 提供了一条可落地的完整流程。

语言切换：[English](README.md) | [中文](README.zh-CN.md)

## 流程总览

<p align="center">
  <img src="img/workflow.jpg" alt="HaploLin 流程图" width="900" />
</p>
<p align="center"><em>图：HaploLin 从数据预处理到动态谱系命名的完整流程。</em></p>

## 使用说明

### 环境配置

```bash
cd /path/to/HaploNet-PathoLin
conda create --name HaploLin python=3.8
conda activate HaploLin
pip install -r requirements.txt
```

## COVID-19 数据

这一部分描述 SARS-CoV-2 从原始数据到谱系划分和动态命名的完整链路。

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

- 熵比较：已包含在 `COVID-19/script_Division_2021_to_2024.sh`
- 聚类综合距离 D 比较：

```bash
bash COVID-19/ALL_distance.sh
```

## Mpox 数据

这一部分在 Mpox 场景下沿用同一逻辑，便于在不同病原体任务中保持一致的操作习惯。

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

- 熵比较：已包含在 `Mpox/script_Division_2022_to_2024.sh`
- 聚类综合距离 D 比较：

```bash
bash Mpox/ALL_distance.sh
```

## 其他用法

### 快速谱系识别（HaploLin-GRU）

使用训练好的模型进行 SARS-CoV-2 谱系识别：

```bash
cd HaploGRU
python predicter.py
```

支持单条/多条序列谱系识别，以及基于突变文件的谱系识别。
当你不想运行全流程、只需要快速给出谱系结果时，这个入口更高效。

如需用于其他物种，可使用动态划分后生成的数据集重新训练：

```bash
pip install wandb
cd HaploGRU
python snp_lineage_dl.py
wandb sweep sweep.yaml
```

说明：

- 在 `HaploGRU/config.py` 中，将 `sequence_lineage` 与 `mutations` 改为你的数据路径。
- `HaploGRU/sweep.yaml` 中参数范围可自定义。

### 家系查询

```bash
python find_family.py [Arg1] [Arg2] [Arg3]
```

- Arg1：数据类型（`COVID-19` 或 `Mpox`）
- Arg2：参考文件夹年份
- Arg3：参考文件夹月份

运行后按提示输入要查询的谱系名称。

## 可选：最小示例与校验

以下脚本仅用于快速冒烟测试，不替代上述已验证工作流。

```bash
python scripts/run_minimal_mpox_demo.py
python scripts/verify_minimal_outputs.py --mode minimal-mpox
```

## 详细文档

- 工作流细节：[docs/zh-CN/workflows.md](docs/zh-CN/workflows.md)
- 数据可得性说明：[docs/zh-CN/data-availability.md](docs/zh-CN/data-availability.md)

## 引用

稿件元数据将在投稿/接收后更新。

## 联系方式

- `lihongyu2025@ia.ac.cn`

## 许可证

MIT License，见 [LICENSE](LICENSE)。
