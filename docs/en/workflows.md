# PathoLin Workflows

This document follows the same narrative style as the main README, but expands each step for execution clarity.

## Usage Instructions

### Environment Configuration

```bash
cd /path/to/HaploNet-PathoLin
conda create --name patholin python=3.8
conda activate patholin
pip install -r requirements.txt
```

## COVID-19 Data

This workflow turns SARS-CoV-2 sequence updates into dynamically maintained lineage assignments.

### Data Preprocessing

- Data storage directory: `COVID-19/meta_and_mut`
- Metadata filename: `metadata.tsv`
- Mutation information filename: `Mutation.txt`

```bash
bash COVID-19/meta_mut_preprocess.sh
```

### Lineage Division

- Modify loop timeframe as needed.

```bash
bash COVID-19/script_lihy_mcanbash_2021_to_2022.sh
```

### Lineage Dynamic Naming

- Modify loop timeframe as needed.

```bash
bash COVID-19/script_Division_2021_to_2024.sh
```

### Result Comparison

- Entropy comparison is already included in `COVID-19/script_Division_2021_to_2024.sh`.
- Cluster comprehensive distance D comparison:

```bash
bash COVID-19/ALL_distance.sh
```

## Mpox Data

This workflow reuses the same logic in Mpox so the operation pattern stays consistent.

### Data Preprocessing

- Metadata filename: `Mpox/original_meta/meta.txt`
- Mutation information filename: `Mpox/original_mut/mutations.txt`
- Lineage information filename: `Mpox/ncbi_gisaid_mpxv/compare_re_clade.csv`

```bash
bash Mpox/meta_mut_preprocess.sh
```

### Data Preprocessing and Lineage Division

- Modify loop timeframe as needed.

```bash
bash Mpox/script_monkey_bash_2022_to_2024.sh
```

### Lineage Dynamic Naming

- Modify loop timeframe as needed.

```bash
bash Mpox/script_Division_2022_to_2024.sh
```

### Result Comparison

- Entropy comparison is already included in `Mpox/script_Division_2022_to_2024.sh`.
- Cluster comprehensive distance D comparison:

```bash
bash Mpox/ALL_distance.sh
```

## Other Usage

### Rapid Lineage Identification (PathoLin-GRU)

```bash
cd HaploGRU
python predicter.py
```

For custom species training:

```bash
pip install wandb
cd HaploGRU
python snp_lineage_dl.py
wandb sweep sweep.yaml
```

Remember to update `sequence_lineage` and `mutations` in `HaploGRU/config.py`.

### Family Query

```bash
python find_family.py [Arg1] [Arg2] [Arg3]
```

- Arg1: `COVID-19` or `Mpox`
- Arg2: reference folder year
- Arg3: reference folder month

### Dynamic-vs-Reference Consistency Tool

```bash
python Division_compare.py <path> <startY> <startM> <endY> <endM>
```

Example:

```bash
python Division_compare.py Static_division 2022 01 2024 11
```

## Optional Minimal Demo and Validation

These helper commands are for quick smoke checks and do not replace the validated full workflows above.

```bash
python scripts/run_minimal_mpox_demo.py
python scripts/verify_minimal_outputs.py --mode minimal-mpox
```
