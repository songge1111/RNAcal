#!/bin/bash
# 部署脚本：将 batch_seqList-vcurrent.py 添加到系统PATH中

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_NAME="batch_seqList-vcurrent.py"
TARGET_NAME="batch_seqList"

# 检查脚本是否存在
if [ ! -f "$SCRIPT_DIR/$SCRIPT_NAME" ]; then
    echo "Error: $SCRIPT_NAME not found in $SCRIPT_DIR"
    exit 1
fi

# 确保脚本有执行权限
chmod +x "$SCRIPT_DIR/$SCRIPT_NAME"

# 创建 ~/bin 目录（如果不存在）
if [ ! -d "$HOME/bin" ]; then
    mkdir -p "$HOME/bin"
    echo "Created ~/bin directory"
fi

# 创建符号链接
LINK_PATH="$HOME/bin/$TARGET_NAME"
if [ -L "$LINK_PATH" ]; then
    echo "Removing existing symlink: $LINK_PATH"
    rm "$LINK_PATH"
elif [ -f "$LINK_PATH" ]; then
    echo "Warning: $LINK_PATH already exists as a regular file"
    echo "Backing up to ${LINK_PATH}.backup"
    mv "$LINK_PATH" "${LINK_PATH}.backup"
fi

# 创建新的符号链接
ln -s "$SCRIPT_DIR/$SCRIPT_NAME" "$LINK_PATH"
echo "Created symlink: $LINK_PATH -> $SCRIPT_DIR/$SCRIPT_NAME"

# 检查 ~/bin 是否在 PATH 中
if [[ ":$PATH:" != *":$HOME/bin:"* ]]; then
    echo ""
    echo "Warning: ~/bin is not in your PATH"
    echo "Please add the following line to your shell configuration file:"
    echo ""
    if [ -f "$HOME/.zshrc" ]; then
        echo "  echo 'export PATH=\"\$HOME/bin:\$PATH\"' >> ~/.zshrc"
        echo "  source ~/.zshrc"
    elif [ -f "$HOME/.bash_profile" ]; then
        echo "  echo 'export PATH=\"\$HOME/bin:\$PATH\"' >> ~/.bash_profile"
        echo "  source ~/.bash_profile"
    else
        echo "  echo 'export PATH=\"\$HOME/bin:\$PATH\"' >> ~/.bashrc"
        echo "  source ~/.bashrc"
    fi
    echo ""
else
    echo "~/bin is already in your PATH"
fi

echo ""
echo "Deployment completed!"
echo "You can now use 'batch_seqList' command from anywhere."
echo ""
echo "Test it with:"
echo "  batch_seqList --help"
