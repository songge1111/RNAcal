# batch_seqList 快速使用指南

## 最简单的使用示例

### 1. 准备Excel输入文件

创建一个Excel文件（如 `my_sequences.xlsx`），至少包含两列：
- **Name**: 序列名称
- **Sequence**: 序列字符串

示例：

| Name | Sequence |
|------|----------|
| seq1 | AUCG |
| seq2 | dAdTdCdG |
| seq3 | AdTUCGdC |

### 2. 运行命令

```bash
batch_seqList -i my_sequences.xlsx -o results
```

这将在 `results` 目录下生成所有序列的前体离子信息文件。

## 常用示例

### 示例1：处理RNA序列（负离子模式）

```bash
batch_seqList -i rna_sequences.xlsx -o rna_output --ion_mode - --seq_type RNA
```

### 示例2：处理RNADNA混合序列，带修饰

```bash
batch_seqList -i mixed_sequences.xlsx -o mixed_output \
  --ion_mode - \
  --seq_type RNADNA \
  --mod "Gm(0);d[m1Gm(2)]"
```

说明：
- `Gm(0)`: 第0位使用RNA修饰Gm
- `d[m1Gm(2)]`: 第2位使用DNA修饰m1Gm（注意新格式：`d[修饰名(位点)]`）

### 示例3：从Excel文件读取每行参数

如果Excel文件包含参数列，每行可以使用不同参数：

**Excel文件内容：**
| Name | Sequence | prime5 | prime3 | mod | ion_mode | seq_type |
|------|----------|--------|--------|-----|----------|----------|
| seq1 | AUCG | OH | OH | Gm(0) | - | RNA |
| seq2 | dAdTdCdG | OH | P | d[m1Am(1)] | + | DNA |

**运行命令：**
```bash
batch_seqList -i sequences.xlsx -o output
# 不提供命令行参数，脚本会从Excel读取每行的参数
```

### 示例4：指定m/z范围和仪器

```bash
batch_seqList -i sequences.xlsx -o output \
  --ion_mode - \
  --negminmz 400 \
  --neghighestmz 1800 \
  --instrument QE
```

## 输出文件说明

### 每个序列的单独文件

每个序列会生成3个文件（根据 `--instrument` 参数）：

1. **{name}_neg_targetList.csv** - 目标前体信息（总是生成）
2. **{name}_neg_QE.csv** - QE仪器inclusion list（如果指定QE或both）
3. **{name}_neg_Lumos.csv** - Lumos仪器inclusion list（如果指定Lumos或both）

### 合并文件（所有序列）

此外，还会生成合并所有序列的文件：

1. **merged_neg_targetList.csv** - 所有序列合并的目标前体信息
2. **merged_neg_QE.csv** - 所有序列合并的QE inclusion list
3. **merged_neg_Lumos.csv** - 所有序列合并的Lumos inclusion list

这些合并文件包含了所有序列的结果，方便批量导入仪器。

## 修饰格式说明

### RNA修饰
```
Gm(0);Am(1)
```
- 第0位：Gm修饰
- 第1位：Am修饰

### DNA修饰（新格式）
```
d[m1Gm(0)];d[m1Am(1)]
```
- 第0位：DNA修饰m1Gm（格式：`d[修饰名(位点)]`）
- 第1位：DNA修饰m1Am

### 混合修饰
```
Gm(0);d[m1Gm(2)]
```
- 第0位：RNA修饰Gm
- 第2位：DNA修饰m1Gm

## 查看完整帮助

```bash
batch_seqList --help
```

## 示例文件

项目目录中已包含示例文件：
- `example_input.xlsx` - 示例输入文件
- 运行后查看 `example_output/` 目录中的输出文件
