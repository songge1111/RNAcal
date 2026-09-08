import sys
import os

# 将项目根目录添加到Python路径
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import re
from RNA_utils_vcurrent import mono_molecular_mass_calculator

filepath = 'prime3_termini.ini'

def update_termini_file():
    # 读取文件
    with open(filepath, 'r') as file:
        lines = file.readlines()

    # 处理每一行
    updated_lines = []
    for line in lines:
        line = line.strip()
        if line.startswith('@PRIME3_TERMINI_NUM='):
            updated_lines.append(line)
        elif line.startswith('T'):
            parts = line.split('=')
            if len(parts) == 2:
                nt_info = parts[1].split('|')
                if len(nt_info) >= 2:
                    nt = nt_info[0]
                    formula = nt_info[1]
                    
                    # 计算 mono mass
                    mono_mass = mono_molecular_mass_calculator(formula)
                    
                    # 创建更新后的行
                    updated_line = f"{parts[0]}={nt}|{formula}|{mono_mass:.7f}|"
                    updated_lines.append(updated_line)
                else:
                    updated_lines.append(line)  # 如果格式不正确，保持原样
            else:
                updated_lines.append(line)  # 如果格式不正确，保持原样
        else:
            updated_lines.append(line)  # 保留其他行

    # 写回文件
    with open(filepath, 'w') as file:
        for line in updated_lines:
            file.write(line + '\n')


if __name__ == '__main__':
    # 调用函数更新文件
    update_termini_file()