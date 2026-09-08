# 部署说明

## 部署状态

✅ **已成功部署到系统PATH**

## 使用方法

现在您可以在Mac的任意目录下使用 `batch_seqList` 命令：

```bash
# 查看帮助信息
batch_seqList --help

# 基本使用
batch_seqList -i input.xlsx -o output_dir

# 指定参数
batch_seqList -i input.xlsx -o output_dir --ion_mode - --seq_type auto

# 使用修饰参数（支持新格式 d[修饰名(位点)]）
batch_seqList -i input.xlsx -o output_dir --mod "Gm(0);d[Am(1)]"
```

## 部署位置

- **脚本位置**: `/Users/songge/RNA/RNAcalculator/batch_seqList-vcurrent.py`
- **命令链接**: `~/bin/batch_seqList` → 脚本位置
- **PATH配置**: `~/bin` 已添加到 `~/.zshrc` 的 PATH 中

## 验证部署

运行以下命令验证：

```bash
# 检查命令是否可用
which batch_seqList

# 应该输出: /Users/songge/bin/batch_seqList

# 测试帮助信息
batch_seqList --help
```

## 注意事项

1. **首次使用**: 如果在新终端中无法使用，请运行：
   ```bash
   source ~/.zshrc
   ```
   或者重新打开终端窗口。

2. **依赖模块**: 脚本会自动找到 `RNA_utils_vcurrent.py` 模块（位于同一目录）。

3. **配置文件**: 脚本需要 `configfiles` 目录中的配置文件，确保这些文件在脚本目录中。

## 更新脚本

如果需要更新脚本，只需修改 `/Users/songge/RNA/RNAcalculator/batch_seqList-vcurrent.py`，符号链接会自动指向最新版本。

## 卸载

如果需要卸载，运行：

```bash
rm ~/bin/batch_seqList
```

然后从 `~/.zshrc` 中删除 `export PATH="$HOME/bin:$PATH"` 这一行（如果不再需要 ~/bin 目录）。
