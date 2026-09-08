# batch_seqList 使用示例

## 快速开始

### 1. 基本使用（使用默认参数）

```bash
batch_seqList -i input.xlsx -o output_dir
```

这将使用默认参数：
- `prime5`: OH
- `prime3`: OH
- `mod`: 无修饰
- `ion_mode`: - (负离子模式)
- `seq_type`: auto (自动检测)

### 2. 指定离子模式

```bash
batch_seqList -i input.xlsx -o output_dir --ion_mode +
```

### 3. 指定序列类型

```bash
# 纯RNA序列
batch_seqList -i input.xlsx -o output_dir --seq_type RNA

# 纯DNA序列
batch_seqList -i input.xlsx -o output_dir --seq_type DNA

# RNADNA混合序列
batch_seqList -i input.xlsx -o output_dir --seq_type RNADNA

# 自动检测（默认）
batch_seqList -i input.xlsx -o output_dir --seq_type auto
```

### 4. 使用修饰

#### RNA修饰
```bash
batch_seqList -i input.xlsx -o output_dir --mod "Gm(0);Am(1)"
```
这表示：
- 第0位（第一个核苷酸）使用Gm修饰
- 第1位（第二个核苷酸）使用Am修饰

#### DNA修饰（新格式）
```bash
batch_seqList -i input.xlsx -o output_dir --mod "d[m1Gm(0)];d[m1Am(1)]"
```
这表示：
- 第0位使用DNA修饰m1Gm（格式：`d[修饰名(位点)]`）
- 第1位使用DNA修饰m1Am

#### 混合修饰（RNA和DNA）
```bash
batch_seqList -i input.xlsx -o output_dir --mod "Gm(0);d[m1Gm(2)]"
```
这表示：
- 第0位使用RNA修饰Gm
- 第2位使用DNA修饰m1Gm

### 5. 指定5'和3'端修饰

```bash
batch_seqList -i input.xlsx -o output_dir --prime5 Ac --prime3 P
```

### 6. 指定m/z范围

```bash
batch_seqList -i input.xlsx -o output_dir \
  --negminmz 400 \
  --neghighestmz 1800 \
  --posminmz 600 \
  --poshighestmz 4000
```

### 7. 指定生成特定仪器的inclusion list

```bash
# 只生成QE的inclusion list
batch_seqList -i input.xlsx -o output_dir --instrument QE

# 只生成Lumos的inclusion list
batch_seqList -i input.xlsx -o output_dir --instrument Lumos

# 生成所有文件（默认）
batch_seqList -i input.xlsx -o output_dir --instrument both
```

### 8. 完整示例

```bash
batch_seqList -i sequences.xlsx -o results \
  --prime5 OH \
  --prime3 OH \
  --mod "Gm(0);d[m1Am(1)]" \
  --ion_mode - \
  --seq_type RNADNA \
  --negminmz 500 \
  --neghighestmz 2000 \
  --instrument both
```

## 输入文件格式

### Excel文件要求

必须包含以下列：
- **Name**: 序列名称/标识符
- **Sequence**: RNA/DNA序列字符串

可选列（如果不在命令行提供）：
- **prime5**: 5'端修饰（如：OH, Ac）
- **prime3**: 3'端修饰（如：OH, P）
- **mod** 或 **modification**: 修饰字符串（如：`Gm(0);Am(1)` 或 `Gm(0);d[m1Gm(2)]`）
- **ion_mode**: 离子模式（+ 或 -）
- **seq_type**: 序列类型（RNA, DNA, RNADNA, 或 auto）

### 示例Excel文件内容

| Name | Sequence | prime5 | prime3 | mod | ion_mode | seq_type |
|------|----------|--------|--------|-----|----------|----------|
| RNA_seq1 | AUCG | OH | OH | | - | RNA |
| DNA_seq1 | dAdTdCdG | OH | OH | | - | DNA |
| Mixed_seq1 | AdTUCGdC | OH | OH | | - | RNADNA |
| RNA_mod | AUCG | OH | OH | Gm(0);Am(1) | - | RNA |
| Mixed_mod | AdTUCGdC | OH | OH | Gm(0);d[m1Gm(2)] | - | RNADNA |

## 输出文件

### 每个序列的单独文件

对于每个序列，会生成以下文件（根据 `--instrument` 参数）：

1. **{name}_{ion_mode}_targetList.csv**: 目标前体信息（总是生成）
   - 包含序列、电荷态、m/z值、化学式等信息

2. **{name}_{ion_mode}_QE.csv**: QE仪器inclusion list（如果指定QE或both）

3. **{name}_{ion_mode}_Lumos.csv**: Lumos仪器inclusion list（如果指定Lumos或both）

### 合并文件（所有序列）

此外，还会自动生成合并所有序列的文件：

1. **merged_{ion_mode}_targetList.csv**: 所有序列合并的目标前体信息
   - 包含所有序列的前体离子信息，方便查看和比较

2. **merged_{ion_mode}_QE.csv**: 所有序列合并的QE inclusion list
   - 包含所有序列的QE inclusion list，可以直接导入仪器

3. **merged_{ion_mode}_Lumos.csv**: 所有序列合并的Lumos inclusion list
   - 包含所有序列的Lumos inclusion list，可以直接导入仪器

**注意**: 合并文件会自动生成，无需额外参数。如果只需要合并文件，可以删除单独的序列文件。

### 输出文件示例

**targetList.csv** 格式：
```csv
name,seqID,massID,isSingleSeq,sequence,ion_type,charge,mono_mz,highest_mz,formula
['RNA_seq1'],1,1,True,AUCG,M1-,1,1222.203500,1222.203600,C(38)H(48)N(15)O(26)P(3)
['RNA_seq1'],1,1,True,AUCG,M2-,2,610.598250,610.598300,C(38)H(48)N(15)O(26)P(3)
```

## 实际使用场景

### 场景1：处理纯RNA序列列表

```bash
# 创建Excel文件，包含Name和Sequence列
# 然后运行：
batch_seqList -i rna_sequences.xlsx -o rna_results --seq_type RNA --ion_mode -
```

### 场景2：处理RNADNA混合序列

```bash
batch_seqList -i mixed_sequences.xlsx -o mixed_results \
  --seq_type RNADNA \
  --ion_mode - \
  --mod "Gm(0);d[m1Am(2)]"
```

### 场景3：从Excel文件读取每行的不同参数

如果Excel文件包含 `prime5`, `prime3`, `mod`, `ion_mode`, `seq_type` 列，每行可以使用不同的参数：

```bash
# 不提供命令行参数，让脚本从Excel读取
batch_seqList -i sequences_with_params.xlsx -o results
```

### 场景4：批量处理，使用命令行参数统一设置

```bash
# 所有序列使用相同的参数
batch_seqList -i sequences.xlsx -o results \
  --prime5 OH \
  --prime3 P \
  --ion_mode + \
  --seq_type auto
```

## 查看帮助信息

```bash
batch_seqList --help
```

这将显示完整的参数说明和使用示例。
