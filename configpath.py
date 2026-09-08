import os
import sys

# 定义全局变量
# 注意:这里的全局变量只在当前模块(configpath.py)内可见
# 如果其他模块需要访问这些变量,需要使用 'import' 语句导入,
# 或者在函数内使用 'global' 关键字声明
global BASE_DIR, rna_mod_ini_path, dna_mod_ini_path, aa_ini_path, element_ini_path, losstype_ini_path, \
    prime5_termini_ini_path, prime3_termini_ini_path, dna_residue_ini_path, \
    rna_residue_ini_path, manual_path, isotope_dat_path, image_path, \
    isotope_modeler_setting_json_path

# 设置基础目录（支持 PyInstaller 打包后的路径）
if getattr(sys, 'frozen', False):
    BASE_DIR = getattr(sys, '_MEIPASS', os.path.dirname(os.path.abspath(sys.executable)))
else:
    BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# 设置各配置文件路径
rna_mod_ini_path = os.path.join(BASE_DIR, 'configfiles', 'rna_modification.ini')
dna_mod_ini_path = os.path.join(BASE_DIR, 'configfiles', 'dna_modification.ini')
element_ini_path = os.path.join(BASE_DIR, 'configfiles', 'element.ini')
aa_ini_path = os.path.join(BASE_DIR, 'configfiles', 'aa.ini')
losstype_ini_path = os.path.join(BASE_DIR, 'configfiles', 'losstype_vcurrent.ini')
prime5_termini_ini_path = os.path.join(BASE_DIR, 'configfiles', 'prime5_termini.ini')
prime3_termini_ini_path = os.path.join(BASE_DIR, 'configfiles', 'prime3_termini.ini')
dna_residue_ini_path = os.path.join(BASE_DIR, 'configfiles', 'dna_residue.ini')
rna_residue_ini_path = os.path.join(BASE_DIR, 'configfiles', 'rna_residue.ini')
manual_path = os.path.join(BASE_DIR, 'configfiles', 'manual.md')

icon_path = os.path.join(BASE_DIR, 'icons', 'RNAcal.png')
image_path = os.path.join(BASE_DIR, 'images')

isotope_dat_path = os.path.join(BASE_DIR, 'configfiles', 'ISOTOPE_new.DAT')
isotope_modeler_setting_json_path = os.path.join(BASE_DIR, 'jsonfiles', 'isotope_modeler_settings.json')
