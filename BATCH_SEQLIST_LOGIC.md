# batch_seqList-vcurrent.py 逻辑说明

## 参数优先级逻辑

脚本的参数使用遵循以下优先级规则：

### 1. 命令行参数（最高优先级）
如果通过命令行提供了参数（如 `--prime5`, `--prime3`, `--mod`, `--ion_mode`），则：
- 这些参数将**全局应用**到所有序列
- **不会**从 Excel 文件中读取这些参数（即使 Excel 中有对应列）

### 2. Excel 文件列（次优先级）
如果命令行**没有**提供某个参数，且 Excel 文件中有对应列：
- 对**每一行**的序列，使用该行对应列的值
- 支持多种列名格式（不区分大小写）：
  - `prime5`: prime5, Prime5, PRIME5, 5prime, 5'
  - `prime3`: prime3, Prime3, PRIME3, 3prime, 3'
  - `mod`: mod, Mod, MOD, modification, Modification, MODIFICATION, mods, Mods, MODS, modifications, Modifications, MODIFICATIONS
  - `ion_mode`: ion_mode, Ion_Mode, ION_MODE, ionMode, IonMode, ion, Ion, ION, mode, Mode, MODE

### 3. 默认值（最低优先级）
如果命令行**没有**提供参数，且 Excel 文件中也**没有**对应列，则使用硬编码的默认值：
- `prime5`: "OH"
- `prime3`: "OH"
- `mod`: {} (空字典)
- `ion_mode`: "-"

## 示例场景

### 场景 1：仅使用默认值
```bash
python batch_seqList-vcurrent.py -i input.xlsx
```
- Excel 文件只有 `Name` 和 `Sequence` 列
- 所有序列使用默认参数：prime5="OH", prime3="OH", mod={}, ion_mode="-"

### 场景 2：命令行参数 + Excel 列
```bash
python batch_seqList-vcurrent.py -i input.xlsx --prime5 Ac --ion_mode +
```
- `prime5` 和 `ion_mode` 使用命令行参数（全局）
- Excel 中的 `prime5` 和 `ion_mode` 列将被忽略
- 如果 Excel 有 `prime3` 或 `mod` 列，每行使用对应行的值

### 场景 3：Excel 列（每行不同参数）
```bash
python batch_seqList-vcurrent.py -i input.xlsx
```
- Excel 文件包含列：Name, Sequence, prime5, prime3, mod, ion_mode
- 第1行序列使用第1行的 prime5, prime3, mod, ion_mode
- 第2行序列使用第2行的 prime5, prime3, mod, ion_mode
- 以此类推

### 场景 4：混合使用
```bash
python batch_seqList-vcurrent.py -i input.xlsx --prime3 P
```
- `prime3` 使用命令行参数（全局，忽略 Excel 中的 prime3 列）
- 其他参数（prime5, mod, ion_mode）如果 Excel 中有对应列，则使用 Excel 中的值；否则使用默认值

## m/z 范围参数

m/z 范围参数（`--negminmz`, `--neghighestmz`, `--posminmz`, `--poshighestmz`）：
- **只能**通过命令行参数设置
- 不支持从 Excel 文件读取
- 默认值：
  - 负离子模式：500 - 2000
  - 正离子模式：800 - 5000
