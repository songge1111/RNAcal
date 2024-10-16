import os

# 定义全局变量
# 注意:这里的全局变量只在当前模块(configpath.py)内可见
# 如果其他模块需要访问这些变量,需要使用 'import' 语句导入,
# 或者在函数内使用 'global' 关键字声明
global BASE_DIR, mod_ini_path, element_ini_path, losstype_ini_path, prime5_termini_ini_path, prime3_termini_ini_path, dna_residue_ini_path, rna_residue_ini_path

# 设置基础目录
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# 设置各配置文件路径
mod_ini_path = os.path.join(BASE_DIR, 'configfiles', 'modification.ini')
element_ini_path = os.path.join(BASE_DIR, 'configfiles', 'element.ini')
losstype_ini_path = os.path.join(BASE_DIR, 'configfiles', 'losstype_vcurrent.ini')
prime5_termini_ini_path = os.path.join(BASE_DIR, 'configfiles', 'prime5_termini.ini')
prime3_termini_ini_path = os.path.join(BASE_DIR, 'configfiles', 'prime3_termini.ini')
dna_residue_ini_path = os.path.join(BASE_DIR, 'configfiles', 'dna_residue.ini')
rna_residue_ini_path = os.path.join(BASE_DIR, 'configfiles', 'rna_residue.ini')

icon_path = os.path.join(BASE_DIR, 'icons', 'RNAcal_icon1.png')
# 将配置文件目录添加到sys.path中
# 这样做的目的是让Python能够在这个目录中查找并导入模块
# sys.path.append(os.path.dirname(mod_ini_path))

