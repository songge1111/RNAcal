# 打包说明 - batch_seqList-vcurrent.py

## 逻辑确认

您的理解**基本正确**，但有一个小细节需要澄清：

### 实际逻辑流程：

1. **命令行参数（最高优先级）**
   - 如果提供了命令行参数（如 `--prime5`, `--prime3`, `--mod`, `--ion_mode`）
   - 这些参数会**全局应用**到所有序列
   - **不会**从 Excel 读取这些参数（即使 Excel 中有对应列）

2. **Excel 文件列（次优先级）**
   - 如果命令行**没有**提供某个参数
   - 且 Excel 文件中有对应列
   - 则对**每一行**的序列，使用该行对应列的值

3. **默认值（最低优先级）**
   - 如果命令行**没有**提供参数
   - 且 Excel 文件中也**没有**对应列
   - 则使用硬编码的默认值：
     - `prime5`: "OH"
     - `prime3`: "OH"
     - `mod`: {} (空字典)
     - `ion_mode`: "-"

**注意**：默认值不是从 Excel 第一行读取的，而是硬编码的。如果 Excel 中有列，每行会使用对应行的值。

## 打包为可执行文件

### 可以打包！

这个脚本可以打包成可执行文件，在 Windows 和 Mac 上都能使用。

### 依赖项

脚本的主要依赖：
- `pandas` - 处理 Excel 文件
- `openpyxl` - 读取 Excel 文件
- `RNA_utils_vcurrent` - 项目内部模块
- 标准库：`csv`, `argparse`, `sys`, `os`

### Windows 打包（.exe）

使用 PyInstaller：

```bash
# 安装 PyInstaller（如果还没有）
pip install pyinstaller

# 打包为单文件可执行程序
pyinstaller --onefile --name batch_seqList batch_seqList-vcurrent.py

# 或者打包为目录形式（推荐，启动更快）
pyinstaller --name batch_seqList batch_seqList-vcurrent.py
```

**注意事项**：
- 需要确保 `RNA_utils_vcurrent.py` 和相关的 `configfiles` 目录在打包时被包含
- 如果 `RNA_utils_vcurrent` 依赖配置文件，需要将这些文件也打包进去

### Mac 打包

#### 方式 1：命令行工具（.sh 或直接可执行）

```bash
# 打包为单文件可执行程序
pyinstaller --onefile --name batch_seqList batch_seqList-vcurrent.py

# 或者打包为 .app 应用
pyinstaller --name batch_seqList --windowed batch_seqList-vcurrent.py
```

#### 方式 2：创建 shell 脚本包装器

创建一个 `batch_seqList.sh` 文件：

```bash
#!/bin/bash
# 获取脚本所在目录
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
cd "$SCRIPT_DIR"
python3 batch_seqList-vcurrent.py "$@"
```

然后设置执行权限：
```bash
chmod +x batch_seqList.sh
```

### 推荐的打包方式（包含依赖）

如果需要包含 `RNA_utils_vcurrent` 和相关配置文件，创建一个 `.spec` 文件：

```python
# batch_seqList.spec
# -*- mode: python ; coding: utf-8 -*-

block_cipher = None

a = Analysis(
    ['batch_seqList-vcurrent.py'],
    pathex=[],
    binaries=[],
    datas=[
        ('RNA_utils_vcurrent.py', '.'),
        ('configfiles', 'configfiles'),  # 如果需要配置文件
    ],
    hiddenimports=['pandas', 'openpyxl'],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[],
    win_no_prefer_redirects=False,
    win_private_assemblies=False,
    cipher=block_cipher,
    noarchive=False,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='batch_seqList',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=True,  # 命令行工具，显示控制台
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name='batch_seqList',
)
```

然后使用：
```bash
pyinstaller batch_seqList.spec
```

### 测试打包后的程序

打包后，测试是否正常工作：

```bash
# Windows
batch_seqList.exe -i test.xlsx --help

# Mac/Linux
./batch_seqList -i test.xlsx --help
```

### 常见问题

1. **找不到模块错误**：确保所有依赖的 Python 文件都被包含在打包中
2. **配置文件路径问题**：如果使用相对路径，确保配置文件在正确的位置
3. **文件大小较大**：PyInstaller 打包会包含 Python 解释器和所有依赖，文件会比较大（通常 50-200MB）

### 建议

对于命令行工具，推荐：
- 使用 `--onefile` 创建单文件可执行程序（方便分发）
- 或者使用 `--name` 创建目录形式（启动更快，但需要整个目录）
